# CLAUDE.md

Guidance for Claude Code (claude.ai/code) when working in this repository.

## Project overview

A Snakemake pipeline for processing Oxford Nanopore direct RNA (dRNA) sequencing
data: basecalling with modification calls, alignment to a transcriptome or
genome, per-position modification pileups, and coverage.

It is a sibling of
[aa-tRNA-seq-pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline). The two
share a basecalling front end but this one aligns full-length transcripts with
minimap2 and has **no** tRNA-specific machinery: no charging classification
(remora/leech), no adapter tagging, no tRNA reference building/validation, no EDX
3'-adapter splitting, and no tRNA-coordinate conversion. When porting improvements
from the tRNA pipeline, keep that boundary in mind — those subsystems do not
belong here.

## Setup

```bash
pixi install
pixi run setup   # one-time: dorado, models, escpod, remora, pod5, WarpDemuX (single node)
```

## Running

```bash
pixi run dry-run        # dry run with test config
pixi run test           # local, 4 cores
pixi run test-slurm     # SLURM
pixi run test-lsf       # LSF
pixi run snakemake --configfile=config/my-run.yml --cores 8
```

Always dry-run before a real run: `pixi run dry-run` (or with a specific
`--configfile`).

## Architecture

```
workflow/
├── Snakefile                       # entry point; includes rule modules, conditionally loads demux
├── rules/
│   ├── common.smk                  # sample parsing, reference/alignment helpers, cleanup tiers, outputs
│   ├── drna-reference.smk          # symlink + index the reference (link_reference, minimap2_index)
│   ├── drna-process.smk            # merge → rebasecall → fastq → minimap2 → inject tags → finalize
│   ├── drna-modifications.smk      # modkit pileup/summary/extract, coverage
│   ├── drna-qc.smk                 # bcerror, align stats, read QC, samtools stats, attrition, similarity
│   ├── drna-report.smk             # quarto QC reports (never in `rule all`; needs the `report` env)
│   ├── demux.smk                   # WarpDemuX or LDX/escapepod (loaded when either is enabled)
│   └── clean.smk                   # on-demand cleanup of intermediates
├── report/qc-report.qmd            # combined QC report
├── qc/reference-similarity.qmd     # standalone similarity deep-dive
└── scripts/                        # python helpers called by rules
```

### Pipeline flow

```
POD5 → merge_pods → rebasecall (dorado) → ubam_to_fastq → minimap2_align →
       inject_ubam_tags → finalize_bam → summaries (modkit, coverage, QC)
```

`finalize_bam` takes the tag-injected BAM directly — there is no classification
or adapter stage between alignment and the final output. Every downstream
analysis rule consumes `bam/final/{sample}/{sample}.bam`.

### Demultiplexing

`warpdemux` and `ldx` are mutually exclusive backends (`is_demux_enabled()` exits
if both are on). WarpDemuX splits the POD5 per sample; LDX writes no POD5 at all —
it basecalls the run once and splits the uBAM, landing each sample at the path
`rebasecall` would use (`ruleorder` + `ldx_sample_constraint()` pick the winner).
LDX is single-axis by design: the aa-tRNA-seq pipeline's FDX (5' index) and EDX
(3' adapter) machinery does not belong here. `escpod` is pinned by `escpod_version` in `config-base.yml` (checksums in
`scripts/setup-tools.sh`) and installed by `pixi run setup`; the CRF model is vendored under
`resources/models/demux/`, not downloaded. Tests: `tests/`, `pixi run dry-run-ldx`.

### modkit

All modkit invocations target **0.6.4** (`ont-modkit >=0.6.1`). Its CLI differs
from 0.4.x in ways that bite: `--only-tabs` no longer exists (all-tab output is
the default), `--bgzf` writes Tabix-ready output directly, `--mapped`/`--pass`
are now `--mapped-only`/`--pass-only`, and `pileup --edge-filter` additionally
requires `--modified-bases`. That last one is why `modkit.edge_filter` applies to
the extract tables but NOT the pileup — enabling it there would silently restrict
the pileup to only the enumerated modifications. Do not "fix" that asymmetry
without declaring the mod codes.

`modkit.extract` is a list (`[]`, `[calls]`, `[full]`, or both), not the pair of
booleans it used to be; the old `extract_calls`/`extract_full` keys are a hard
error. One rule, `modkit_extract`, serves both via a `{mode}` wildcard.

### Alignment

`get_minimap2_preset()` in `common.smk` maps `alignment.mode`:
- `transcriptome` → `-ax map-ont`
- `genome` → `-ax splice -uf -k14`

`alignment.preset` overrides the mode default; `alignment.junc_bed` supplies known
junctions for genome mode. The samtools filter is `-F 4` (drop unmapped only) by
default, not the strand-restrictive filter the tRNA pipeline uses.

### Reference handling

The reference FASTA is never written in place. `link_reference` symlinks it into
`<output_directory>/reference/reference.fa` and builds the `.fai` and `.mmi`
there. Downstream rules always reference `get_reference()`.

## Configuration

- `config/config-base.yml` — defaults, included by the Snakefile
- run configs override and must set `samples`, `output_directory`, `fasta`
- `config/README.md` — cleanup tiers and `reuse_outputs_from`

Opt-in outputs (off by default; expensive or large): `modkit.extract`,
`remora_kmer_table`, `qc.reference_similarity` (additionally size-guarded by
`qc.reference_similarity_max_seqs`; see `want_reference_similarity()`).

## Development

```bash
pixi run fmt            # snakefmt
pixi run lint-python    # ruff
pixi run lint-yaml
```

- Processing rules → `drna-process.smk`; modification/coverage → `drna-modifications.smk`;
  QC/stats → `drna-qc.smk`; report rendering → `drna-report.smk`; helpers →
  `common.smk`; python → `workflow/scripts/`.
- Update `pipeline_outputs()` in `common.smk` when a rule produces a new final output.
- The pipeline tracks the git commit for reproducibility (`get_pipeline_commit()`).
- Report rules must stay out of `pipeline_outputs()`: they need the `report` pixi
  environment (quarto + R), which the default environment deliberately lacks.

```bash
pixi run -e report render-qc   # render QC reports for the test config
```

## Key outputs

Per sample under `output_directory`:
- `bam/final/{sample}/{sample}.bam` — aligned reads with MM/ML modification tags
- `summary/modkit/{sample}/{sample}.pileup.bed.gz` (+ `.tbi`) — modification pileup
- `summary/modkit/{sample}/{sample}.mod_summary.tsv` — per-sample mod totals
- `summary/tables/{sample}/{sample}.{counts,cpm}.bg.gz` — coverage
- `summary/tables/{sample}/{sample}.bcerror.tsv.gz` — base calling errors
- `summary/tables/{sample}/{sample}.align_stats.tsv.gz` — per-stage read counts
- `summary/tables/{sample}/{sample}.read_qc.tsv.gz` — length/quality/completeness
  distributions
- `summary/tables/{sample}/{sample}.transcript_coverage.tsv.gz` — per-transcript
  completeness (transcriptome mode only)
- `summary/tables/{sample}/{sample}.samtools_stats.txt.gz` — `samtools stats`

Pipeline-level: `summary/read_attrition.tsv.gz`, `squiggy-session.json`,
`manifest.json`, and `reports/qc_report.html` when rendered.
