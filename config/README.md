# Configuration

`config-base.yml` is included by the Snakefile and holds defaults. A run-specific
config passed with `--configfile` overrides those keys and must set at least:

- `samples` — path to a TSV or YAML sample sheet
- `output_directory` — where all outputs are written
- `fasta` — reference transcriptome or genome

## Cleanup tiers

`cleanup_intermediates` controls which large intermediates are wrapped in
Snakemake's `temp()` and therefore deleted automatically once nothing downstream
needs them. It accepts:

- `false` (default) — nothing is auto-deleted
- `true` — all tiers enabled
- a list of tier names — only those tiers

| tier | directories removed | notes |
| --- | --- | --- |
| `cascade` | `bam/aln`, `bam/tagged` | near-duplicate copies of `bam/final`; cheapest win |
| `basecall` | `bam/rebasecall` | GPU-hours to regenerate |
| `fastq` | `fq/` | cheap to regenerate from the rebasecalled uBAM |
| `merged_pod5` | `pod5/` | merged per-sample POD5 |
| `demux_scratch` | `demux/warpdemux_output`, `demux/read_ids` | WarpDemuX scratch |
| `split_pod5` | `demux/pod5` | per-sample POD5 after barcode splitting |

Always kept: `summary/`, `bam/final/`, `reference/`, `logs/`, and the JSON
manifest and session files.

**Caveat on the POD5 tiers.** `merged_pod5` and `split_pod5` delete the POD5 files
whose paths are recorded in `squiggy-session.json`. The session file will still be
written, but it will point at files that no longer exist. Enable those two tiers
only when you do not need to reopen the run in Squiggy/Positron, and note that
re-running signal-level analysis would require regenerating them.

An unknown tier name is a hard error rather than a silent no-op, so typos surface
immediately.

## On-demand cleanup

`rules/clean.smk` provides a `clean` rule that removes the same directories plus
`demux/` wholesale, for reclaiming space on an already-completed run:

```bash
snakemake clean --configfile=config/my-run.yml --cores 1
```

It reports what it removed and how much space it reclaimed. Symlinked directories
(as created by `reuse_outputs_from`) have only the link removed, never the shared
source they point at.

## Reusing a previous run

`reuse_outputs_from` takes the `output_directory` of a completed run and symlinks
its reference-independent outputs (`pod5`, `demux`, `bam/rebasecall`, `fq`) into
the new output directory, skipping merging, basecalling, FASTQ extraction, and
demultiplexing. Both runs must use the same samples and raw data — only the
reference may differ. This is the fast path for realigning to a new annotation.

## QC report

`report.custom_include` takes a path to a `.qmd` file, whose contents are
appended to the end of the rendered QC report. `report.sample_order` fixes the
order samples appear in report facets and tables; unlisted samples follow.

Reports are not part of a normal run — they need the `report` pixi environment:

```bash
pixi install -e report
pixi run -e report snakemake render_all_qc_reports \
    --configfile=config/my-run.yml --cores 1
```

## Reference similarity QC

`qc.reference_similarity` is off by default and, when on, additionally guarded:

| key | default | effect |
| --- | --- | --- |
| `reference_similarity` | `false` | master switch |
| `reference_similarity_max_seqs` | `2000` | skip with a warning above this many records; `null` disables the guard |
| `reference_similarity_max_mismatch` | `0` | additionally collapse sequences within this Hamming distance |

Exact duplicates are always collapsed before aligning, which is lossless — the
matrix is expanded back to every input name. Setting `max_mismatch` above 0 is
lossy: the matrix is reported over cluster representatives instead, and
`reference_similarity.clusters.tsv` records what was merged. Because that bounds
the output size independently of the input size, it also lifts the `max_seqs`
guard.

Hamming distance requires equal lengths, so sequences differing by an indel never
collapse regardless of `max_mismatch`.

## modkit per-read tables

`modkit.extract` is a list, empty by default:

```yaml
modkit:
  extract: [calls]     # or [full], or [calls, full]
```

`calls` emits one row per passing modification call; `full` emits one row per
read x position including canonical and below-threshold ones. Both are two to
three orders of magnitude larger than the pileup. The always-produced
`mod_summary.tsv` and the pileup answer the per-sample and per-position questions
without them.

The older `modkit.extract_calls` / `modkit.extract_full` booleans are a hard
error rather than a silent no-op, so a stale config surfaces immediately.
