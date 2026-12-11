import os
import glob
import sys
import yaml
from git import Repo
from snakemake.logging import logger

SCRIPT_DIR = os.path.join(SNAKEFILE_DIR, "scripts")


# Cleanup tiers for maybe_temp(). Each large intermediate is assigned a tier so
# they can be deleted or kept independently via the `cleanup_intermediates`
# config key (see maybe_temp / _enabled_cleanup_tiers below).
#
# NOTE: `merged_pod5` and `split_pod5` are opt-in with a caveat. The POD5 files
# are recorded as paths in squiggy-session.json; deleting them mid-run leaves
# that session file pointing at files that no longer exist. Enable them only
# when you do not need to reopen the run in Squiggy/Positron.
_CLEANUP_TIERS = {
    "cascade",  # bam/aln, bam/tagged (redundant near-copies of bam/final)
    "basecall",  # bam/rebasecall (GPU-hours to regenerate)
    "fastq",  # fq/
    "merged_pod5",  # pod5/ (pre-demux merged per-sample)
    "demux_scratch",  # demux/warpdemux_output, demux/read_ids
    "split_pod5",  # demux/pod5 (WDX-split per-sample POD5)
}


# modkit per-read extraction modes. `modkit extract` has two subcommands and
# they answer different questions, so this is a list rather than a bool:
#   calls  one row per PASSING call, after thresholds  (large)
#   full   one row per read x position, pre-threshold  (very large)
_MODKIT_EXTRACT_MODES = {"calls", "full"}


def _enabled_cleanup_tiers():
    """Resolve `cleanup_intermediates` config into a set of enabled tier names.

    Accepts a bool or a list of tier names:
      - True         -> all tiers enabled
      - False/absent -> no tiers (opt-in default; nothing auto-deleted)
      - list         -> only the named tiers
    """
    cfg = config.get("cleanup_intermediates", False)
    if cfg is True:
        return set(_CLEANUP_TIERS)
    if not cfg:
        return set()
    unknown = set(cfg) - _CLEANUP_TIERS
    if unknown:
        sys.exit(
            f"Unknown cleanup_intermediates tier(s): {sorted(unknown)}. "
            f"Valid tiers: {sorted(_CLEANUP_TIERS)}"
        )
    return set(cfg) & _CLEANUP_TIERS


def maybe_temp(path, tier="cascade"):
    """Mark path as temp() only when its cleanup tier is enabled."""
    return temp(path) if tier in _enabled_cleanup_tiers() else path


def is_warpdemux_enabled():
    """Check if WarpDemuX (WDX) demultiplexing is enabled in config."""
    return config.get("warpdemux", {}).get("enabled", False)


def is_ldx_enabled():
    """Check if escapepod CRF (LDX) demultiplexing is enabled in config."""
    return config.get("ldx", {}).get("enabled", False)


def is_demux_enabled():
    """Check if any signal-level barcode demultiplexing backend is enabled.

    The two backends are mutually exclusive: they fill the same per-sample
    `barcode` field and their rules write the same outputs (read-id lists,
    per-sample uBAM, per-run demux summary), so enabling both would make the DAG
    ambiguous.
    """
    if is_warpdemux_enabled() and is_ldx_enabled():
        sys.exit(
            "Config enables both `warpdemux` and `ldx` demultiplexing. "
            "These are alternative backends for the same step: enable exactly one."
        )
    return is_warpdemux_enabled() or is_ldx_enabled()


# Reference helpers live here (rather than in drna-reference.smk) because
# common.smk is included first and rules defined here reference them at parse
# time.


def get_reference():
    """Path to the reference FASTA symlinked into the output directory.

    The user's reference is never written to: link_reference symlinks it under
    `reference/` in outdir so the .fai and minimap2 index land there instead.
    """
    return os.path.join(outdir, "reference", "reference.fa")


def get_raw_reference():
    """The user's reference FASTA, as configured.

    Distinct from get_reference(): that one is the symlink under outdir, which
    does not exist until link_reference runs. Anything that has to read the
    reference at PARSE time — the similarity size guard below — must use this.
    """
    return config["fasta"]


def get_alignment_mode():
    """Alignment mode: 'transcriptome' (default) or 'genome'."""
    mode = config.get("alignment", {}).get("mode", "transcriptome")
    if mode not in ("transcriptome", "genome"):
        sys.exit(f"alignment.mode must be 'transcriptome' or 'genome', got: {mode!r}")
    return mode


def get_minimap2_preset():
    """Return the minimap2 preset flags for the configured alignment mode.

    An explicit `alignment.preset` in config overrides the mode default.

    transcriptome: -ax map-ont          (reads map colinearly to transcripts)
    genome:        -ax splice -uf -k14  (spliced alignment; -uf forces the
                                         transcript strand, correct for dRNA
                                         where read orientation is known)
    """
    explicit = config.get("alignment", {}).get("preset")
    if explicit:
        return explicit
    if get_alignment_mode() == "genome":
        return "-ax splice -uf -k14"
    return "-ax map-ont"


def parse_samples_tsv(fl):
    """
    Parse TSV-format sample file (sample_id, data_path[, read_ids]).

    The optional third column is a newline-delimited file of read ids; only those
    reads are basecalled (dorado --read-ids). Use it to pull one sample out of a
    pooled run that was demultiplexed elsewhere, without copying any signal.
    """
    samples = {}
    with open(fl) as f:
        for l in f:
            line = l.rstrip()
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) not in (2, 3):
                print(
                    "samples file must have 2 or 3 columns, sample_id, data_path and "
                    "optional read_ids, separated by whitespace",
                    file=sys.stderr,
                )
                sys.exit(f"found {line}")
            sample, path = fields[:2]
            read_ids = fields[2] if len(fields) == 3 else None
            if sample in samples:
                if read_ids != samples[sample]["read_ids"]:
                    sys.exit(
                        f"sample {sample} lists different read_ids files across rows"
                    )
                samples[sample]["path"].add(path)
            else:
                samples[sample] = {
                    "path": {path},
                    "barcode": None,
                    "run_id": None,
                    "read_ids": read_ids,
                }
    return samples


def parse_samples_yaml(fl):
    """
    Parse YAML-format sample file with barcode assignments.

    YAML format:
    runs:
      - path: /path/to/pooled/run
        barcode_kit: "WDX4_rna004_v1_0"  # optional, uses config default
        samples:
          sample_name: "barcode04"
          another_sample: "barcode05"

      - path: /path/to/non-demux/run
        samples:
          direct_sample: ~  # null barcode = no demux
    """
    samples = {}
    with open(fl) as f:
        data = yaml.safe_load(f)

    if "runs" not in data:
        sys.exit(f"YAML samples file must contain 'runs' key: {fl}")

    for run_idx, run in enumerate(data["runs"]):
        if "path" not in run:
            sys.exit(f"Run {run_idx} missing 'path' in samples file: {fl}")
        if "samples" not in run:
            sys.exit(f"Run {run_idx} missing 'samples' in samples file: {fl}")

        run_path = run["path"]
        # Create a unique run_id from the path (last directory component)
        run_id = os.path.basename(run_path.rstrip("/"))
        barcode_kit = run.get(
            "barcode_kit", config.get("warpdemux", {}).get("barcode_kit")
        )

        for sample_name, barcode in run["samples"].items():
            if sample_name in samples:
                sys.exit(f"Duplicate sample name '{sample_name}' in samples file: {fl}")
            if not (isinstance(barcode, str) or barcode is None):
                sys.exit(
                    f"Invalid barcode for '{sample_name}': {barcode!r} "
                    "(expected a barcode string or null)"
                )

            samples[sample_name] = {
                "path": {run_path},
                "barcode": barcode,
                "run_id": run_id,
                "barcode_kit": barcode_kit,
            }

    return samples


def parse_samples(fl):
    """
    Parse sample file, detecting format based on extension.
    .yml/.yaml files use YAML format with barcode support.
    Other files use TSV format.
    """
    if fl.endswith(".yml") or fl.endswith(".yaml"):
        return parse_samples_yaml(fl)
    else:
        return parse_samples_tsv(fl)


def get_pipeline_commit():
    try:
        repo = Repo(PIPELINE_DIR)
        return repo.head.commit
    except Exception:
        return None


def get_pipeline_version():
    """
    Get comprehensive pipeline version information from git.

    Returns dict with commit, tag, branch, and dirty status.
    """
    try:
        repo = Repo(PIPELINE_DIR)
        commit = repo.head.commit

        # Find tags pointing to current commit
        tags = [tag.name for tag in repo.tags if tag.commit == commit]

        # Get branch name (None if detached HEAD)
        try:
            branch = repo.active_branch.name
        except TypeError:
            branch = None

        return {
            "git_commit": str(commit),
            "git_tag": tags[0] if tags else None,
            "git_branch": branch,
            "git_dirty": repo.is_dirty(),
        }
    except Exception:
        return {
            "git_commit": None,
            "git_tag": None,
            "git_branch": None,
            "git_dirty": None,
        }


def format_config_values():
    x = []
    x.append("Config settings:")
    for k, v in config.items():
        if k == "opts":
            x.append(f"\t{k}:")
            for cmd, opts in v.items():
                x.append(f"\t\t{cmd}: {opts}")
        else:
            x.append(f"\t{k}: {v}")
    return "\n".join(x)


def report_metadata():
    from snakemake.logging import logger

    cid = get_pipeline_commit()
    if cid is not None:
        logger.info(f"Pipeline commit: {cid}")
    else:
        logger.warning("Pipeline commit: unable to resolve git commit")
    logger.info(format_config_values())


def find_raw_inputs(sample_dict):
    """
    Parse through directories listed in the samples file and identify pod5 files
    to process. Stores input file paths in the dictionary for each sample.
    """
    POD5_DIRS = ["pod5_pass", "pod5_fail", "pod5"]
    ext = ".pod5"

    for sample, info in sample_dict.items():
        raw_fls = []
        for path in info["path"]:
            for subdir in POD5_DIRS:
                data_path = os.path.join(path, subdir, "*" + ext)
                fls = glob.glob(data_path)
                raw_fls += fls
        if len(raw_fls) == 0:
            sys.exit(
                f"No input files found for sample: {sample}. "
                "Please check the path in the samples file"
            )
        sample_dict[sample]["raw_files"] = raw_fls

    return sample_dict


# set up global samples dictionary to be used throughout pipeline
outdir = config["output_directory"]

_reuse_from = config.get("reuse_outputs_from")
if _reuse_from:
    _reuse_from = os.path.realpath(_reuse_from)
    # Guard: source must exist
    if not os.path.isdir(_reuse_from):
        sys.exit(f"reuse_outputs_from: directory not found: {_reuse_from}")
    # Guard: must not be same as outdir
    os.makedirs(outdir, exist_ok=True)
    if os.path.realpath(_reuse_from) == os.path.realpath(outdir):
        sys.exit("reuse_outputs_from cannot be the same as output_directory")

    _REUSE_DIRS = ["pod5", "demux", "bam/rebasecall", "fq"]
    for _subdir in _REUSE_DIRS:
        _src = os.path.join(_reuse_from, _subdir)
        _dst = os.path.join(os.path.realpath(outdir), _subdir)
        if not os.path.isdir(_src):
            continue  # skip missing (e.g., demux/ when demux disabled)
        os.makedirs(os.path.dirname(_dst), exist_ok=True)
        if os.path.exists(_dst):
            if os.path.islink(_dst) and os.path.realpath(_dst) == os.path.realpath(
                _src
            ):
                continue  # already linked correctly
            sys.exit(f"reuse_outputs_from: {_dst} already exists. Remove it first.")
        os.symlink(os.path.realpath(_src), _dst)
        print(f"reuse_outputs_from: {_subdir}/ -> {os.path.realpath(_src)}")
    del _reuse_from, _REUSE_DIRS

samples = parse_samples(config["samples"])
samples = find_raw_inputs(samples)


# Define target files for rule all
def pipeline_outputs():
    outs = expand(
        os.path.join(
            outdir, "summary", "tables", "{sample}", "{sample}.bcerror.tsv.gz"
        ),
        sample=samples.keys(),
    )

    outs += expand(
        os.path.join(
            outdir, "summary", "tables", "{sample}", "{sample}.align_stats.tsv.gz"
        ),
        sample=samples.keys(),
    )

    outs += expand(
        os.path.join(
            outdir, "summary", "tables", "{sample}", "{sample}.{values}.bg.gz"
        ),
        sample=samples.keys(),
        values=["cpm", "counts"],
    )

    # Read-level QC: length/quality distributions and transcript completeness
    outs += expand(
        os.path.join(
            outdir, "summary", "tables", "{sample}", "{sample}.read_qc.tsv.gz"
        ),
        sample=samples.keys(),
    )

    outs += expand(
        os.path.join(
            outdir,
            "summary",
            "tables",
            "{sample}",
            "{sample}.transcript_coverage.tsv.gz",
        ),
        sample=samples.keys(),
    )

    # Alignment summary straight from samtools, for the metrics get_align_stats
    # does not compute (error rate, indel counts, per-cycle quality)
    outs += expand(
        os.path.join(
            outdir, "summary", "tables", "{sample}", "{sample}.samtools_stats.txt.gz"
        ),
        sample=samples.keys(),
    )

    # modkit pileup, bgzip-compressed and tabix-indexed (always produced)
    outs += expand(
        os.path.join(outdir, "summary", "modkit", "{sample}", "{sample}.pileup.bed.gz"),
        sample=samples.keys(),
    )

    outs += expand(
        os.path.join(
            outdir, "summary", "modkit", "{sample}", "{sample}.pileup.bed.gz.tbi"
        ),
        sample=samples.keys(),
    )

    # Per-sample modification totals. Small, and the reason the per-read tables
    # below can stay off: this answers "what did the model call, and how often".
    outs += expand(
        os.path.join(
            outdir, "summary", "modkit", "{sample}", "{sample}.mod_summary.tsv"
        ),
        sample=samples.keys(),
    )

    # Optional per-read modification tables (large outputs, opt-in via
    # `modkit.extract`; see get_modkit_extract_modes)
    outs += expand(
        os.path.join(
            outdir, "summary", "modkit", "{sample}", "{sample}.mod_{mode}.tsv.gz"
        ),
        sample=samples.keys(),
        mode=get_modkit_extract_modes(),
    )

    # Optional remora per-read signal metrics (requires a kmer level table)
    if config.get("remora_kmer_table"):
        outs += expand(
            os.path.join(
                outdir, "summary", "tables", "{sample}", "{sample}.remora.tsv.gz"
            ),
            sample=samples.keys(),
        )

    # Reference sequence similarity QC. Quadratic in the number of DISTINCT
    # reference sequences even after collapsing, so it is opt-in and additionally
    # size-guarded; see want_reference_similarity.
    if want_reference_similarity():
        outs.append(os.path.join(outdir, "summary", "qc", "reference_similarity.tsv"))
        outs.append(
            os.path.join(outdir, "summary", "qc", "reference_similarity.clusters.tsv")
        )

    # Where the run's reads went, as one table. Pipeline-level, always produced.
    outs.append(os.path.join(outdir, "summary", "read_attrition.tsv.gz"))

    # Squiggy session file for loading samples in Positron
    outs.append(os.path.join(outdir, "squiggy-session.json"))

    return outs


wildcard_constraints:
    sample="|".join(samples.keys()),
    # `modkit extract` subcommand, for the shared modkit_extract rule
    mode="|".join(sorted(_MODKIT_EXTRACT_MODES)),


def get_demux_run_ids():
    """Run ids that have at least one barcoded sample, or [] when demux is off."""
    if not is_demux_enabled():
        return []
    return sorted(
        {
            info["run_id"]
            for info in samples.values()
            if info.get("barcode") and info.get("run_id")
        }
    )


def get_demux_summaries(wildcards=None):
    """Per-run demux summaries. Empty when demux is off, which read_attrition
    reads as "no barcode gate" rather than "no reads assigned"."""
    return expand(
        os.path.join(outdir, "demux", "read_ids", "{run_id}", "demux_summary.tsv.gz"),
        run_id=get_demux_run_ids(),
    )


# various additional helper functions
def get_raw_inputs(wildcards):
    return samples[wildcards.sample]["raw_files"]


def get_basecalling_dir(wildcards):
    return samples[wildcards.sample]["path"]


def get_modified_bases():
    """Parse modification names from the dorado opts string.

    Returns list of modification names, e.g. ["pseU", "m5C", "inosine_m6A"].
    """
    dorado_opts = config.get("opts", {}).get("dorado", "")
    if "--modified-bases" not in dorado_opts:
        return []
    # extract tokens after --modified-bases until the next flag or end of string
    parts = dorado_opts.split("--modified-bases")[1].split()
    mods = []
    for part in parts:
        if part.startswith("--"):
            break
        mods.append(part)
    return mods


def count_fasta_seqs(path):
    """Count records in a FASTA by '>' lines. Returns None if unreadable."""
    try:
        with open(path) as f:
            return sum(1 for line in f if line.startswith(">"))
    except OSError:
        return None


def get_similarity_max_mismatch():
    """Hamming distance for collapsing near-identical reference sequences.

    0 collapses exact duplicates only, which is lossless.
    """
    return config.get("qc", {}).get("reference_similarity_max_mismatch", 0)


def want_reference_similarity():
    """Whether to emit the reference similarity QC matrix.

    Alignment count is quadratic in the number of DISTINCT reference sequences,
    and the downstream heatmap stops being legible well before it gets slow, so
    a large reference is skipped with a warning rather than silently costing
    hours and gigabytes. That guard matters more here than in the aa-tRNA-seq
    pipeline: `alignment.mode: transcriptome` invites a whole transcriptome,
    which is two orders of magnitude past what this can align.
    """
    qc = config.get("qc", {})
    if not qc.get("reference_similarity", False):
        return False

    max_seqs = qc.get("reference_similarity_max_seqs", 2000)
    if not max_seqs:
        return True

    # Collapsing is an explicit opt-in to a large reference: the matrix is then
    # reported over cluster representatives, so it does not grow with input size
    if get_similarity_max_mismatch() > 0:
        return True

    n_seqs = count_fasta_seqs(get_raw_reference())
    if n_seqs is None:
        # Reference not readable yet; include the target rather than drop QC
        return True

    if n_seqs > max_seqs:
        logger.warning(
            f"Skipping reference similarity QC: {get_raw_reference()} has "
            f"{n_seqs} sequences (limit {max_seqs}). Raise or null out "
            f"qc.reference_similarity_max_seqs to run it anyway, and consider "
            f"setting qc.reference_similarity_max_mismatch to collapse "
            f"near-identical sequences."
        )
        return False

    return True


def get_modkit_extract_modes():
    """Resolve `modkit.extract` into a sorted list of extraction modes.

    Empty by default. The pileup and `modkit summary` between them answer the
    per-position and per-sample questions for a fraction of the size, so a
    per-read table is something you ask for when you have a per-read question.
    """
    modkit_config = config.get("modkit", {})

    legacy = [k for k in ("extract_calls", "extract_full") if k in modkit_config]
    if legacy:
        sys.exit(
            f"modkit.{{{','.join(sorted(legacy))}}} is no longer supported. "
            f"Use a single list instead, e.g. `modkit: {{extract: [calls, full]}}`."
        )

    modes = modkit_config.get("extract", []) or []
    if isinstance(modes, str):
        modes = [modes]
    unknown = set(modes) - _MODKIT_EXTRACT_MODES
    if unknown:
        sys.exit(
            f"Unknown modkit.extract mode(s): {sorted(unknown)}. "
            f"Valid modes: {sorted(_MODKIT_EXTRACT_MODES)}"
        )
    return sorted(set(modes))


def get_modkit_edge_filter():
    """Bases at each read end whose modification calls are ignored.

    Applies to the `modkit extract` tables only, NOT to the pileup. That is a
    modkit 0.6.4 constraint, not a choice: `pileup --edge-filter` additionally
    requires `--modified-bases`, which would restrict the pileup to only the
    enumerated modifications and silently drop the rest. See modkit_pileup in
    drna-modifications.smk.
    """
    return config.get("modkit", {}).get("edge_filter", 10)


def get_modkit_threshold_opts():
    """
    Build modkit threshold options from config.
    Uses optimized thresholds based on ModkitOpt (Sneddon et al. 2025).
    See https://github.com/comprna/modkitopt for threshold optimization.
    """
    opts = []
    modkit_config = config.get("modkit", {})
    if modkit_config:
        # Global filter threshold for canonical base confidence
        filter_thresh = modkit_config.get("filter_threshold")
        if filter_thresh is not None:
            opts.append(f"--filter-threshold {filter_thresh}")
        # Per-modification pass thresholds (mod code or ChEBI ID)
        mod_thresholds = modkit_config.get("mod_thresholds", {})
        if mod_thresholds:
            for mod_code, threshold in mod_thresholds.items():
                if threshold is not None:
                    opts.append(f"--mod-thresholds {mod_code}:{threshold}")
    return " ".join(opts)


def sample_needs_demux(sample):
    """Check if a sample is routed by WarpDemuX, i.e. has its own split POD5.

    LDX samples have a barcode too but no POD5 of their own: the split happens on
    the basecalled uBAM, so see sample_is_ldx.
    """
    return is_warpdemux_enabled() and samples[sample].get("barcode") is not None


def sample_is_ldx(sample):
    """Check if a sample is demultiplexed by the escapepod (LDX) backend."""
    return is_ldx_enabled() and samples[sample].get("barcode") is not None


def get_ldx_pod5_source(sample):
    """Raw signal of an LDX sample: the run's one POD5 directory, else its files.

    There is no per-sample POD5 on the LDX path, and none is written: every
    sample of a run points at the run's own signal.
    """
    # Not get_run_pod5_dirs(): that lives in demux.smk, which is included after
    # this file, and the squiggy rule below calls this at parse time.
    run_path = sorted(samples[sample]["path"])[0]
    dirs = [
        os.path.join(run_path, d)
        for d in ("pod5_pass", "pod5_fail", "pod5")
        if os.path.isdir(os.path.join(run_path, d))
    ]
    return dirs[0] if len(dirs) == 1 else list(samples[sample]["raw_files"])


def get_sample_pod5(wildcards):
    """
    Return the signal store of a sample.
    LDX: the raw run. WarpDemuX with a barcode: the split POD5. Otherwise the
    merged POD5 from the merge_pods rule (or a directory of links).
    """
    if sample_is_ldx(wildcards.sample):
        return get_ldx_pod5_source(wildcards.sample)
    return _sample_pod5_path(wildcards.sample)


def merge_pod5_enabled():
    """`merge_pod5: false` stages symlinks to the source pod5s instead of a merged copy."""
    return bool(config.get("merge_pod5", True))


def _sample_pod5_path(sample):
    """POD5 input of one sample: split file (demux), merged file, or a directory of links."""
    if sample_needs_demux(sample):
        return os.path.join(outdir, "demux", "pod5", sample, f"{sample}.pod5")
    if not merge_pod5_enabled():
        return os.path.join(outdir, "pod5", sample, "links")
    return os.path.join(outdir, "pod5", sample, f"{sample}.pod5")


def get_all_final_bams():
    """Return list of all final BAM files for all samples."""
    return expand(
        os.path.join(outdir, "bam", "final", "{sample}", "{sample}.bam"),
        sample=samples.keys(),
    )


def get_all_sample_pod5s():
    """Return list of the per-sample POD5 file each sample's signal derives from."""
    paths = []
    for sample in samples.keys():
        if sample_is_ldx(sample):
            src = get_ldx_pod5_source(sample)
            found = [src] if isinstance(src, str) else src
        else:
            found = [_sample_pod5_path(sample)]
        paths.extend(p for p in found if p not in paths)
    return paths


rule generate_squiggy_session:
    """
    Generate squiggy session JSON file for loading samples in Positron.

    Creates a session file with absolute paths to POD5, BAM, and FASTA files
    along with MD5 checksums for integrity verification.
    """
    input:
        bams=get_all_final_bams(),
        pod5s=get_all_sample_pod5s(),
        fasta=get_reference(),
    output:
        session=os.path.join(outdir, "squiggy-session.json"),
    log:
        os.path.join(outdir, "logs", "generate_squiggy_session.log"),
    params:
        src=SCRIPT_DIR,
        samples=" ".join(samples.keys()),
        outdir=outdir,
    shell:
        """
        python {params.src}/generate_squiggy_session.py \
            --samples {params.samples} \
            --output-dir {params.outdir} \
            --fasta {input.fasta} \
            --output {output.session} \
            --no-checksums \
            2>&1 | tee {log}
        """
