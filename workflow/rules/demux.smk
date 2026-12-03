"""
Signal-level barcode demultiplexing. Loaded when either backend is enabled; at
most one may be (see is_demux_enabled).

  warpdemux : WarpDemuX DTW/fingerprint classifier ("barcode04"). Classifies
              into a table, parsed into a read->barcode mapping and applied with
              `pod5 filter` to cut the POD5 per sample. Each split POD5 is then
              basecalled on its own.
  ldx       : escapepod CTC-CRF barcode basecaller, LDX barcodes ("ldx01").
              One fused pass detects, basecalls and matches each read, recording
              the assignment in a `.p5s` sidecar beside the raw POD5. No POD5 is
              written at all: the run is basecalled once, whole, and the split
              happens on the resulting uBAM.

The LDX route exists to keep exactly one copy of the signal on disk. Routing
reads into per-barcode POD5s duplicates the whole run for the life of the
analysis; a sidecar is a few MB and leaves the raw POD5 untouched, which also
makes a re-demux (new model, new margin) cost nothing but the pass itself.

Both backends converge on the per-sample unaligned BAM
(`bam/rebasecall/{sample}/{sample}.rbc.bam`); everything downstream is identical.
A ruleorder picks which rule supplies it.

The aa-tRNA-seq pipeline's second LDX axis (FDX, a 5' index) and its 3' adapter
split (EDX) are tRNA-assay specific and deliberately not carried over.
"""

import pandas as pd
import re
from pathlib import Path
import gzip

sys.path.insert(0, SCRIPT_DIR)
from barcode_names import BarcodeVocabularyError, resolve_to_bundle

# Backend-neutral helpers (run layout)


def get_run_ids():
    """Get unique run_ids for samples that require demultiplexing."""
    run_ids = set()
    for sample, info in samples.items():
        if info.get("barcode") and info.get("run_id"):
            run_ids.add(info["run_id"])
    return list(run_ids)


def get_run_path(run_id):
    """Get the path for a run_id."""
    for sample, info in samples.items():
        if info.get("run_id") == run_id:
            # Return first path from the set
            return list(info["path"])[0]
    return None


# `{run_id}` may only be a run this samples file names. Without this a path such
# as `demux/read_ids/{run_id}/classifications.csv` can also match with
# run_id = "run/sub", and Snakemake evaluates an input function that cannot
# resolve it before settling on the right rule: a logged error on every dry-run
# and one candidate away from an ambiguous-rule failure.
wildcard_constraints:
    run_id="|".join(re.escape(r) for r in get_run_ids()) or r"$^",


def get_samples_for_run(run_id):
    """Get list of sample names assigned to a run."""
    return [
        sample
        for sample, info in samples.items()
        if info.get("run_id") == run_id and info.get("barcode")
    ]


def get_barcodes_for_run(run_id):
    """Get barcode->sample mapping for a run."""
    return {
        info["barcode"]: sample
        for sample, info in samples.items()
        if info.get("run_id") == run_id and info.get("barcode")
    }


def get_barcode_kit_for_run(run_id):
    """Get the barcode kit for a run."""
    for sample, info in samples.items():
        if info.get("run_id") == run_id:
            return info.get("barcode_kit")
    return config.get("warpdemux", {}).get("barcode_kit")


def get_run_raw_inputs(wildcards):
    """Get all POD5 files for a run directory (for Snakemake DAG tracking)."""
    POD5_DIRS = ["pod5_pass", "pod5_fail", "pod5"]
    ext = ".pod5"
    run_path = get_run_path(wildcards.run_id)

    raw_fls = []
    for subdir in POD5_DIRS:
        data_path = os.path.join(run_path, subdir, "*" + ext)
        fls = glob.glob(data_path)
        raw_fls += fls

    if len(raw_fls) == 0:
        sys.exit(
            f"No input files found for run: {wildcards.run_id} at {run_path}. "
            "Please check the path in the samples file"
        )
    return raw_fls


def get_run_pod5_dirs(run_id):
    """Get existing POD5 subdirectories for a run (for shell commands)."""
    POD5_DIRS = ["pod5_pass", "pod5_fail", "pod5"]
    run_path = get_run_path(run_id)
    return [
        os.path.join(run_path, d)
        for d in POD5_DIRS
        if os.path.isdir(os.path.join(run_path, d))
    ]


def get_sample_run_raw_inputs(wildcards):
    """Get all raw POD5 files for a sample's run (for Snakemake DAG tracking)."""
    run_id = samples[wildcards.sample]["run_id"]
    POD5_DIRS = ["pod5_pass", "pod5_fail", "pod5"]
    ext = ".pod5"
    run_path = get_run_path(run_id)

    raw_fls = []
    for subdir in POD5_DIRS:
        data_path = os.path.join(run_path, subdir, "*" + ext)
        fls = glob.glob(data_path)
        raw_fls += fls

    if len(raw_fls) == 0:
        sys.exit(
            f"No input files found for run: {run_id} at {run_path}. "
            "Please check the path in the samples file"
        )
    return raw_fls


rule warpdemux:
    """
    Run WarpDemuX barcode demultiplexing directly on raw POD5 files.
    """
    input:
        get_run_raw_inputs,
    output:
        outdir=maybe_temp(
            directory(os.path.join(outdir, "demux", "warpdemux_output", "{run_id}")),
            tier="demux_scratch",
        ),
        done=maybe_temp(
            os.path.join(outdir, "demux", "warpdemux_output", "{run_id}", ".done"),
            tier="demux_scratch",
        ),
    log:
        os.path.join(outdir, "logs", "warpdemux", "{run_id}"),
    threads: config.get("warpdemux", {}).get("threads", 16)
    params:
        model=lambda wildcards: get_barcode_kit_for_run(wildcards.run_id),
        save_boundaries=lambda wildcards: (
            "true"
            if config.get("warpdemux", {}).get("save_boundaries", True)
            else "false"
        ),
        pod5_dirs=lambda wildcards: " ".join(get_run_pod5_dirs(wildcards.run_id)),
    shell:
        """
        warpdemux demux \
            -i {params.pod5_dirs} \
            -o {output.outdir} \
            -m {params.model} \
            -j {threads} \
            --save_boundaries {params.save_boundaries} 2>&1 | tee {log}
        touch {output.done}
        """


rule parse_warpdemux:
    """
    Parse WarpDemuX predictions and create a barcode mapping file per run.
    """
    input:
        demux_done=os.path.join(
            outdir, "demux", "warpdemux_output", "{run_id}", ".done"
        ),
        demux_dir=os.path.join(outdir, "demux", "warpdemux_output", "{run_id}"),
    output:
        mapping=maybe_temp(
            os.path.join(
                outdir, "demux", "read_ids", "{run_id}", "barcode_mapping.tsv.gz"
            ),
            tier="demux_scratch",
        ),
        summary=maybe_temp(
            os.path.join(
                outdir, "demux", "read_ids", "{run_id}", "demux_summary.tsv.gz"
            ),
            tier="demux_scratch",
        ),
    log:
        os.path.join(outdir, "logs", "parse_warpdemux", "{run_id}"),
    run:
        # WarpDemuX creates a timestamped subdirectory, find it
        demux_base = Path(input.demux_dir)
        subdirs = [
            d
            for d in demux_base.iterdir()
            if d.is_dir() and d.name.startswith("warpdemux_")
        ]
        if subdirs:
            pred_dir = subdirs[0] / "predictions"
        else:
            pred_dir = demux_base / "predictions"
        all_predictions = []
        for pred_file in pred_dir.glob("*.csv.gz"):
            with gzip.open(pred_file, "rt") as f:
                df = pd.read_csv(f, comment=None)
                # Handle #read_id column name
                df.columns = [c.lstrip("#") for c in df.columns]
                all_predictions.append(df)
        predictions = (
            pd.concat(all_predictions, ignore_index=True)
            if all_predictions
            else pd.DataFrame(columns=["read_id", "predicted_barcode"])
        )
        # Convert numeric barcode (e.g., 7) to barcode format (e.g., "barcode07")
        predictions["predicted_barcode"] = predictions["predicted_barcode"].apply(
            lambda x: f"barcode{int(x):02d}" if x != -1 else "unclassified"
        )
        # Write the full mapping file
        predictions[["read_id", "predicted_barcode"]].to_csv(
            output.mapping, sep="\t", index=False, compression="gzip"
        )
        # Write summary statistics. The `pct` column matches the schema the
        # aa-tRNA-seq pipeline's demux backends emit, so read_attrition.py and
        # the QC report read one format regardless of which pipeline wrote it.
        summary_data = (
            predictions.groupby("predicted_barcode")
            .size()
            .reset_index(name="n_reads")
        )
        total = summary_data["n_reads"].sum()
        summary_data["pct"] = (
            (100 * summary_data["n_reads"] / total).round(2) if total else 0.0
        )
        summary_data.to_csv(
            output.summary, sep="\t", index=False, compression="gzip"
        )


def get_sample_barcode_mapping(wildcards):
    """Get the barcode mapping file for a sample's run."""
    run_id = samples[wildcards.sample]["run_id"]
    return os.path.join(outdir, "demux", "read_ids", run_id, "barcode_mapping.tsv.gz")


rule extract_sample_reads:
    """
    Extract read IDs for a specific sample based on its barcode assignment.
    """
    input:
        mapping=get_sample_barcode_mapping,
    output:
        read_ids=maybe_temp(
            os.path.join(outdir, "demux", "read_ids", "{sample}", "{sample}.txt"),
            tier="demux_scratch",
        ),
    log:
        os.path.join(outdir, "logs", "extract_sample_reads", "{sample}"),
    params:
        barcode=lambda wildcards: samples[wildcards.sample]["barcode"],
    run:
        # Read the mapping file and filter for this sample's barcode
        mapping = pd.read_csv(input.mapping, sep="\t", compression="gzip")
        sample_reads = mapping[mapping["predicted_barcode"] == params.barcode][
            "read_id"
        ]
        with open(output.read_ids, "w") as f:
            for read_id in sample_reads:
                f.write(f"{read_id}\n")


def get_sample_read_ids(wildcards):
    """Get the read ID file for a sample."""
    return os.path.join(
        outdir, "demux", "read_ids", wildcards.sample, f"{wildcards.sample}.txt"
    )


def get_sample_pod5_dirs(wildcards):
    """Get POD5 directories for a sample's run (for shell commands)."""
    run_id = samples[wildcards.sample]["run_id"]
    return " ".join(get_run_pod5_dirs(run_id))


rule split_pod5:
    """
    Filter raw POD5 files by sample using read IDs from demultiplexing.
    """
    input:
        pod5=get_sample_run_raw_inputs,
        read_ids=get_sample_read_ids,
    output:
        maybe_temp(
            os.path.join(outdir, "demux", "pod5", "{sample}", "{sample}.pod5"),
            tier="split_pod5",
        ),
    log:
        os.path.join(outdir, "logs", "split_pod5", "{sample}"),
    params:
        pod5_dirs=get_sample_pod5_dirs,
    shell:
        """
        pod5 filter {params.pod5_dirs} --ids {input.read_ids} --missing-ok --output {output} 2>&1 | tee {log}
        """


# ---------------------------------------------------------------------------
# LDX (escapepod) backend. Only the rules above this line are WarpDemuX's.
# ---------------------------------------------------------------------------


def get_ldx_model():
    """Path to the CRF bundle directory, resolved against the pipeline dir.

    Config carries a repo-relative path so it stays portable, but Snakemake runs
    with the working directory set by the caller, so relative paths cannot be
    handed to the shell as-is.
    """
    model = config.get("ldx", {}).get("model")
    if not model:
        sys.exit(
            "ldx.enabled is true but ldx.model is unset. Point it at a CRF "
            "bundle directory, e.g. "
            "resources/models/demux/barcode_crf_ldx16_rna004@v0.1.0"
        )
    if not os.path.isabs(model):
        model = os.path.join(PIPELINE_DIR, model)
    if not os.path.isdir(model):
        sys.exit(
            f"ldx.model is not a directory: {model}\n"
            "escapepod CRF models are self-describing BUNDLES (metadata.json "
            "plus the ONNX graphs it names), not a single file."
        )
    # The nbc16 family is retired, and refused rather than merely undocumented.
    # nbc16 and ldx16 are separate RETRAINS whose calls differ on ~8% of reads,
    # so a run demultiplexed with one is not comparable to a run demultiplexed
    # with the other, and nothing downstream records which was used.
    if os.path.basename(model).startswith("barcode_crf_nbc"):
        sys.exit(
            f"ldx.model points at a retired nbc bundle: {os.path.basename(model)}\n"
            "This pipeline runs the ldx16 panel, whose references are named "
            "`ldx01`..`ldx16`. nbc16 is a different retrain, so switching is not "
            "a rename and results are not comparable across it.\n"
            "Use resources/models/demux/barcode_crf_ldx16_rna004@v0.1.0."
        )
    return model


def get_sample_ldx_code(sample):
    """The code a sample's barcode has in the bundle's own vocabulary.

    The code is matched against the `barcode` column of classifications.csv,
    which carries the bundle's own names. Resolved against the CONFIGURED bundle
    so that a samples file and a model that disagree are caught while the DAG is
    built, rather than by the "no reads were assigned" guard in
    select_demux_reads.py, which fires only after the demux pass and the
    whole-run basecall have been paid for.
    """
    try:
        return resolve_to_bundle(samples[sample]["barcode"], get_ldx_model())
    except BarcodeVocabularyError as exc:
        sys.exit(f"sample {sample!r}: {exc}")


def validate_ldx_barcodes():
    """Fail at DAG time if a sample names a code the bundle does not emit."""
    for sample in samples:
        if sample_is_ldx(sample):
            get_sample_ldx_code(sample)


def get_ldx_gate_args():
    """`--gate NATS` for the configured lattice margin gate, if any.

    escpod gates on `--min-crf-margin` itself; re-applying the same gate while
    selecting reads changes nothing and keeps the selection correct for a CSV
    written without it.
    """
    margin = config.get("ldx", {}).get("min_crf_margin")
    return f"--gate {margin}" if margin is not None else ""


def escpod_device_args():
    """Device placement for `escpod demux`.

    Passed EXPLICITLY in both directions rather than leaning on `auto`: a missing
    GPU under `auto` silently runs on the CPU (a ~20x slowdown that still
    produces correct output, so it looks like success). `--device gpu` is a
    requirement and fails when it cannot be met.
    """
    if not config.get("ldx", {}).get("gpu", False):
        return "--device cpu"
    return "--device gpu --method cnn"


def get_escpod_bin():
    """The escpod binary `escapepod_demux` runs.

    GPU placement needs a build with the crf-gpu/cnn-gpu features, which the
    portable artifact lacks. Set `ldx.escpod` to point at one; otherwise `escpod`
    is taken from PATH. Checked while the DAG is built, so a missing binary fails
    before any job is queued.
    """
    cfg = config.get("ldx", {})
    binary = cfg.get("escpod") or "escpod"
    if os.path.sep in binary:
        if not os.path.isfile(binary):
            sys.exit(f"ldx.escpod does not exist: {binary}")
        return binary
    if cfg.get("gpu", False):
        sys.exit(
            "ldx.gpu is true but ldx.escpod is unset. Point ldx.escpod at a "
            "GPU-enabled escpod build (the portable one on PATH has no GPU "
            "support), or set ldx.gpu: false to run demux on the CPU."
        )
    return binary


def ldx_sample_constraint():
    """Regex matching exactly the samples the LDX rules may claim.

    The rules below produce the same per-sample paths as `rebasecall` and
    `extract_sample_reads` and win them by ruleorder, which would otherwise also
    capture the un-barcoded samples of a mixed run: samples with no barcode to
    split on. Constraining the wildcard leaves those to `rebasecall`, and makes
    these rules unmatchable on a WarpDemuX run rather than merely outranked.
    """
    if not is_ldx_enabled():
        return r"$^"
    names = [re.escape(s) for s, info in samples.items() if info.get("barcode")]
    return "|".join(names) if names else r"$^"


def get_ldx_run_samples(run_id):
    """The barcoded samples of one LDX run: the ones the run BAM is cut into."""
    return [
        s
        for s, info in samples.items()
        if info["run_id"] == run_id and info.get("barcode")
    ]


def get_sample_run_split_parents(wildcards):
    """Locate the split-read parent map for a sample's run."""
    run_id = samples[wildcards.sample]["run_id"]
    return os.path.join(outdir, "demux", "read_ids", run_id, "split_parents.tsv")


def get_run_split_read_ids(wildcards):
    return [
        os.path.join(outdir, "demux", "read_ids", s, f"{s}.txt")
        for s in get_ldx_run_samples(wildcards.run_id)
    ]


rule escapepod_demux:
    """
    Demultiplex LDX barcodes with escapepod's fused CTC-CRF pipeline.

    One pass over the raw POD5 does detect -> prep -> basecall -> match, and
    `--annotate` records each read's barcode in a `.p5s` sidecar. With no
    -d/--output-dir this is the only routing output: no per-barcode POD5 is
    written, so the run is never duplicated. The split is taken later, on the
    basecalled uBAM (see split_ldx_ubam).

    Pointed at a DIRECTORY, escpod (>= 0.19.0) writes ONE collection sidecar for
    the whole directory (`<run>/pod5/` gets `<run>/pod5.p5s`), which is why
    params.pod5_dirs passes directories rather than a glob. The sidecar lives
    next to the raw data because escpod binds it to the POD5s' footer UUIDs and
    sizes; re-demuxing replaces the `barcode` column in place, so changing the
    model or margin needs no cleanup. A POD5 replaced under the same name leaves
    a collection escpod refuses to read: delete the `.p5s` and re-run with
    `--forcerun escapepod_demux`.

    No --barcodes or --method override is passed beyond the device: the bundle
    carries its own references and pins the boundary detector it was calibrated
    against, and overriding either silently degrades the calls.

    classifications.csv is kept: it is the read->barcode source the basecall and
    split rules read (there is no routed POD5 to recover it from), and the only
    per-read record of how the call went. Under `ldx.ref_scores` it carries the
    lattice's own log P(barcode | signal), the score `ldx.min_crf_margin` gates on.
    """
    input:
        get_run_raw_inputs,
    output:
        classifications=os.path.join(
            outdir, "demux", "read_ids", "{run_id}", "classifications.csv"
        ),
        summary=os.path.join(
            outdir, "demux", "read_ids", "{run_id}", "demux_summary.tsv.gz"
        ),
    log:
        os.path.join(outdir, "logs", "escapepod_demux", "{run_id}"),
    threads: config.get("ldx", {}).get("threads", 16)
    params:
        model=lambda wildcards: get_ldx_model(),
        escpod=lambda wildcards: get_escpod_bin(),
        min_margin=config.get("ldx", {}).get("min_margin", 0),
        # `--ref-scores` gives classifications.csv crf_logp / crf_margin /
        # crf_best columns. Needs escpod >= 0.12.0; an older binary rejects the
        # flag outright, which is the failure mode we want.
        ref_scores=(
            "--ref-scores" if config.get("ldx", {}).get("ref_scores", True) else ""
        ),
        # Gates on that score. Either flag implies --ref-scores upstream.
        min_crf_margin=(
            f"--min-crf-margin {config['ldx']['min_crf_margin']}"
            if config.get("ldx", {}).get("min_crf_margin") is not None
            else ""
        ),
        min_crf_prob=(
            f"--min-crf-prob {config['ldx']['min_crf_prob']}"
            if config.get("ldx", {}).get("min_crf_prob") is not None
            else ""
        ),
        # Boundary gating. Unset means "whatever the bundle declares". Given
        # here, these are OVERRIDES: what is written in config wins.
        boundary_margin=(
            f"--boundary-margin {config['ldx']['boundary_margin']}"
            if config.get("ldx", {}).get("boundary_margin") is not None
            else ""
        ),
        clamp_max_shift=(
            f"--clamp-max-shift {config['ldx']['clamp_max_shift']}"
            if config.get("ldx", {}).get("clamp_max_shift") is not None
            else ""
        ),
        device=escpod_device_args(),
        pod5_dirs=lambda wildcards: " ".join(get_run_pod5_dirs(wildcards.run_id)),
        summarize_awk=os.path.join(SCRIPT_DIR, "summarize_demux.awk"),
    shell:
        """
        # escpod opens --classifications with a plain create(), so a missing
        # parent directory is a bare ENOENT. Snakemake removes a failed rule's
        # outputs along with their directories, so recreate them for any retry.
        mkdir -p $(dirname {output.classifications}) $(dirname {output.summary})

        {params.escpod} demux {params.pod5_dirs} \
            --model {params.model} \
            --annotate \
            --classifications {output.classifications} \
            --min-margin {params.min_margin} \
            {params.ref_scores} \
            {params.min_crf_margin} \
            {params.min_crf_prob} \
            {params.boundary_margin} \
            {params.clamp_max_shift} \
            {params.device} \
            --threads {threads} 2>&1 | tee {log}

        # escpod prints its per-barcode tally to the log only, so tabulate the
        # same counts into a file the QC report can read. The awk program lives
        # in workflow/scripts/: a `shell:` block is a Python string, so a "\n"
        # written inline reaches awk as a real newline.
        awk -F, -f {params.summarize_awk} {output.classifications} \
            | gzip >{output.summary}
        """


rule ldx_run_read_ids:
    """
    The reads demux assigned to ANY of this run's samples.

    This is the `--read-ids` list rebasecall_ldx_run hands dorado, so it bounds
    the GPU work to reads some sample will actually own: unclassified reads and
    reads of a barcode no sample claims are never basecalled. Every sample's
    count is recorded beside it.
    """
    input:
        csv=os.path.join(outdir, "demux", "read_ids", "{run_id}", "classifications.csv"),
    output:
        read_ids=maybe_temp(
            os.path.join(
                outdir, "demux", "read_ids", "{run_id}", "assigned_read_ids.txt"
            ),
            tier="demux_scratch",
        ),
        summary=os.path.join(
            outdir, "demux", "read_ids", "{run_id}", "assigned_summary.tsv"
        ),
    log:
        os.path.join(outdir, "logs", "ldx_run_read_ids", "{run_id}"),
    params:
        src=SCRIPT_DIR,
        gate=get_ldx_gate_args(),
        samples=lambda wildcards: " ".join(
            f"--sample {s}={get_sample_ldx_code(s)}"
            for s in get_ldx_run_samples(wildcards.run_id)
        ),
    shell:
        """
        python {params.src}/select_demux_reads.py \
            --classifications {input.csv} \
            {params.gate} \
            {params.samples} \
            --output {output.read_ids} \
            --summary {output.summary} \
            2>&1 | tee {log}
        """


rule rebasecall_ldx_run:
    """
    Basecall a whole LDX run in one dorado pass, straight off the raw POD5.

    The WarpDemuX path basecalls each sample's split POD5 separately because that
    split is what `pod5 filter` produced. Here there is no split POD5, since demux
    left only a sidecar, so the run is basecalled whole and cut up afterwards, on
    the uBAM.

    `--read-ids` restricts the pass to reads demux assigned to one of this run's
    samples (ldx_run_read_ids), so no GPU time is spent on output nothing reads.
    """
    input:
        pod5=get_run_raw_inputs,
        read_ids=rules.ldx_run_read_ids.output.read_ids,
        mod_models=rules.download_mod_models.output.sentinel,
    output:
        bam=maybe_temp(
            os.path.join(
                outdir, "bam", "rebasecall_run", "{run_id}", "{run_id}.rbc.bam"
            ),
            tier="basecall",
        ),
    log:
        os.path.join(outdir, "logs", "rebasecall_ldx_run", "{run_id}"),
    params:
        model=config["base_calling_model"],
        dorado_opts=config["opts"]["dorado"],
        models_dir=os.path.join(PIPELINE_DIR, "resources", "models"),
        run_path=lambda wildcards: get_run_path(wildcards.run_id),
    shell:
        """
        if [[ "${{CUDA_VISIBLE_DEVICES:-}}" ]]; then
            echo "CUDA_VISIBLE_DEVICES $CUDA_VISIBLE_DEVICES"
            export CUDA_VISIBLE_DEVICES
        fi

        dorado basecaller --models-directory {params.models_dir} {params.dorado_opts} \
            --read-ids {input.read_ids} --recursive \
            {params.model} {params.run_path} >{output.bam}
        """


rule ldx_split_parent_map:
    """
    Record which basecalled reads are split children, and of whom.

    dorado splits a concatenated signal read into several reads, each with a NEW
    read id and its origin in the `pi` tag. Those ids appear in no classifications
    row (demux only ever saw the parent), so a split that keyed on the CSV alone
    would drop every split child, silently. One scan here lets the per-sample
    extraction give each child its parent's barcode.
    """
    input:
        bam=os.path.join(
            outdir, "bam", "rebasecall_run", "{run_id}", "{run_id}.rbc.bam"
        ),
    output:
        parents=maybe_temp(
            os.path.join(outdir, "demux", "read_ids", "{run_id}", "split_parents.tsv"),
            tier="demux_scratch",
        ),
    log:
        os.path.join(outdir, "logs", "ldx_split_parent_map", "{run_id}"),
    threads: 4
    shell:
        """
        samtools view -@ {threads} {input.bam} \
            | awk -v OFS='\\t' \
                '{{ for (i = 12; i <= NF; i++) if ($i ~ /^pi:Z:/) {{ print $1, substr($i, 6); break }} }}' \
                >{output.parents} 2>{log}
        """


rule extract_ldx_sample_reads:
    """
    List the reads belonging to one sample: those demux assigned its barcode,
    plus any split children of those reads.

    A split child inherits its parent's assignment. The parent id itself is not
    in the BAM (dorado replaces the read with its children), so keeping it in the
    list is harmless and keeps this file a faithful record of what demux assigned.
    The script fails loudly when a sample ends up with no reads at all.
    """
    input:
        csv=lambda wildcards: os.path.join(
            outdir,
            "demux",
            "read_ids",
            samples[wildcards.sample]["run_id"],
            "classifications.csv",
        ),
        parents=get_sample_run_split_parents,
    output:
        read_ids=maybe_temp(
            os.path.join(outdir, "demux", "read_ids", "{sample}", "{sample}.txt"),
            tier="demux_scratch",
        ),
    log:
        os.path.join(outdir, "logs", "extract_ldx_sample_reads", "{sample}"),
    wildcard_constraints:
        sample=ldx_sample_constraint(),
    params:
        src=SCRIPT_DIR,
        gate=get_ldx_gate_args(),
        code=lambda wildcards: get_sample_ldx_code(wildcards.sample),
    shell:
        """
        python {params.src}/select_demux_reads.py \
            --classifications {input.csv} \
            {params.gate} \
            --sample {wildcards.sample}={params.code} \
            --parents {input.parents} \
            --output {output.read_ids} \
            2>&1 | tee {log}
        """


rule split_ldx_run:
    """
    Cut every sample's unaligned BAM out of the run-level basecall, in one pass.

    The run BAM is unindexed, so picking a sample's reads out of it means
    decompressing the whole flowcell; `samtools view -N` per sample did that once
    per sample. This reads it once and routes each record to every sample whose
    read-id list names it. The directory is scratch: `split_ldx_ubam` links each
    sample's file to its final path and Snakemake deletes the rest.
    """
    input:
        bam=os.path.join(
            outdir, "bam", "rebasecall_run", "{run_id}", "{run_id}.rbc.bam"
        ),
        read_ids=get_run_split_read_ids,
    output:
        temp(
            directory(
                os.path.join(outdir, "bam", "rebasecall_run", "{run_id}", "split")
            )
        ),
    log:
        os.path.join(outdir, "logs", "split_ldx_run", "{run_id}"),
    threads: 4
    params:
        src=SCRIPT_DIR,
        samples=lambda wildcards, input, output: " ".join(
            f"--sample {s}={ids}={output[0]}/{s}.rbc.bam"
            for s, ids in zip(get_ldx_run_samples(wildcards.run_id), input.read_ids)
        ),
    shell:
        """
        python {params.src}/split_ubam_by_sample.py \
            --bam {input.bam} \
            {params.samples} \
            --threads {threads} 2>&1 | tee {log}
        """


rule split_ldx_ubam:
    """
    Put one sample's unaligned BAM, cut by split_ldx_run, where `rebasecall`
    would have put it, so everything downstream cannot tell which backend
    produced it. A hardlink, so the scratch directory can go without taking the
    data with it.
    """
    input:
        split=lambda wildcards: os.path.join(
            outdir,
            "bam",
            "rebasecall_run",
            samples[wildcards.sample]["run_id"],
            "split",
        ),
    output:
        maybe_temp(
            os.path.join(outdir, "bam", "rebasecall", "{sample}", "{sample}.rbc.bam"),
            tier="basecall",
        ),
    log:
        os.path.join(outdir, "logs", "split_ldx_ubam", "{sample}"),
    wildcard_constraints:
        sample=ldx_sample_constraint(),
    shell:
        """
        ln -f {input.split}/{wildcards.sample}.rbc.bam {output} 2>{log}
        """


# Route the two backends. They overlap on three outputs (the per-sample read-id
# list, the per-sample uBAM and the per-run demux summary), so each needs an
# explicit winner. is_demux_enabled() has already rejected a config that turns on
# both. The LDX rules are additionally constrained to barcoded samples
# (ldx_sample_constraint), so on a WarpDemuX run they cannot match at all and
# these orderings are belt and braces.
if is_ldx_enabled():

    ruleorder: extract_ldx_sample_reads > extract_sample_reads
    ruleorder: split_ldx_ubam > rebasecall
    ruleorder: escapepod_demux > parse_warpdemux

    # Every configured code against the bundle that has to emit it, now rather
    # than after the demux pass and the whole-run basecall have run.
    validate_ldx_barcodes()
    get_escpod_bin()

else:

    ruleorder: extract_sample_reads > extract_ldx_sample_reads
    ruleorder: rebasecall > split_ldx_ubam
    ruleorder: parse_warpdemux > escapepod_demux
