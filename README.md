# drna-pipeline

**Documentation: <https://rnabioco.github.io/drna-pipeline/>**

A Snakemake pipeline for processing Oxford Nanopore direct RNA (dRNA) sequencing
data: basecalling with modification calls, spliced or transcriptome alignment,
per-position modification pileups, and coverage.

It is a sibling of
[aa-tRNA-seq-pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline), which
handles aminoacylated tRNA. The two share a basecalling front end but diverge at
the aligner: this pipeline uses minimap2 against a transcriptome or genome and
has no tRNA charging classification, adapter tagging, or tRNA reference building.

## Pipeline flow

```
POD5 files
  -> merge_pods            merge per-sample POD5
  -> rebasecall            dorado, with modified bases + move tables
  -> ubam_to_fastq         extract reads for alignment
  -> minimap2_align        transcriptome (map-ont) or genome (splice)
  -> inject_ubam_tags      restore MM/ML tags lost in the FASTQ round-trip
  -> finalize_bam          bam/final/{sample}/{sample}.bam
```

Downstream of the final BAM: modkit pileups and per-sample modification
summaries, coverage bedGraphs, base calling error frequencies, alignment stats,
read length/quality/completeness distributions, a read attrition table, and an
optional Squiggy session file. QC reports are rendered separately with quarto —
see [QC reports](#qc-reports).

Pooled runs can be demultiplexed by one of two alternative backends (enable at
most one; enabling both is an error):

- `warpdemux.enabled: true` — WarpDemuX classifies from raw signal and the POD5
  is split per sample before basecalling.
- `ldx.enabled: true` — escapepod's CRF barcode basecaller (LDX barcodes,
  `ldx01`..`ldx16`) records each read's barcode in a sidecar beside the raw
  POD5. The run is basecalled once, whole, and the resulting uBAM is cut per
  sample, so no POD5 is ever copied or split. Needs `escpod` (>= 0.19) on PATH
  (or `ldx.escpod`); `pixi run dry-run-ldx` exercises it on a committed fixture.
  The aa-tRNA-seq pipeline's 5' FDX index and 3' EDX adapter split are not
  supported here.

Barcoded samples are given in a YAML samples file (`samples: {name: "ldx01"}`).

## Setup

```bash
pixi install

# One-time: downloads dorado, basecalling models, remora, pod5, and WarpDemuX.
# Run once from a single node to avoid races on a shared filesystem.
pixi run setup
```

## Running

```bash
pixi run dry-run                                    # dry run with the test config
pixi run test                                       # locally, 4 cores
pixi run test-slurm                                 # SLURM
pixi run test-lsf                                   # LSF

# directly
pixi run snakemake --configfile=config/my-run.yml --cores 8
```

## QC reports

Reports are quarto documents rendered from the summary tables. They live in a
separate `report` pixi environment: quarto plus the R stack is several hundred
MB, and no compute node running the pipeline needs any of it.

```bash
pixi install -e report          # one-time, downloads quarto + R
pixi run -e report render-qc    # renders for the test config

pixi run -e report snakemake render_all_qc_reports \
    --configfile=config/my-run.yml --cores 1
```

Produces `reports/qc_report.html` (and `reports/reference_similarity.html` when
that QC is enabled) under `output_directory`. Every section guards on its inputs,
so a partial run renders with the missing sections noted rather than failing.

Point `report.custom_include` at a `.qmd` file to append your own analysis to the
end of the report.

## Configuration

`config/config-base.yml` holds defaults; a run-specific config overrides them and
must set at least `samples`, `output_directory`, and `fasta`.

### Alignment mode

The one setting to get right is `alignment.mode`:

| mode | minimap2 preset | use when |
| --- | --- | --- |
| `transcriptome` (default) | `-ax map-ont` | reference is a transcriptome FASTA; reads align colinearly |
| `genome` | `-ax splice -uf -k14` | reference is genomic; reads span introns |

`-uf` forces alignment to the forward transcript strand, which is correct for
direct RNA where read orientation is known. Set `alignment.preset` to override
the mode default, and `alignment.junc_bed` to supply known junctions in genome
mode.

The reference FASTA is symlinked into `<output_directory>/reference/` and indexed
there, so the directory holding your reference does not need to be writable.

### Samples

TSV (no header), two columns. Repeated sample IDs merge their reads:

```
sample1    /path/to/run1
sample2    /path/to/run2
```

An optional third column is a file of read ids (one per line). Only those reads are
basecalled (`dorado --read-ids`), which pulls one sample out of a pooled run that was
demultiplexed elsewhere. Set `merge_pod5: false` to symlink the source pod5 files
instead of writing a merged copy of the signal data:

```
sample1    /path/to/pooled/run    /path/to/sample1.read_ids.txt
```

Or YAML, when demultiplexing:

```yaml
runs:
  - path: /path/to/pooled/run
    barcode_kit: "WDX4_rna004_v1_0"
    samples:
      sample_a: "barcode04"
      sample_b: "barcode05"
```

### Optional outputs

Off by default because they are expensive or large:

- `modkit.extract` — per-read modification tables. A list, empty by default;
  accepts `calls` (one row per passing call) and `full` (one row per read x
  position, pre-threshold). These are two to three orders of magnitude larger
  than the pileup, so reach for them when you have a genuinely per-read question.
  The always-on `mod_summary.tsv` plus the pileup cover the rest.
- `remora_kmer_table` — set to a kmer level table path to emit per-read signal metrics
- `qc.reference_similarity` — all-vs-all reference similarity. Identical sequences
  are collapsed first, but the work is still quadratic in the number of *distinct*
  sequences, so it is additionally skipped above
  `qc.reference_similarity_max_seqs` (default 2000). Set
  `qc.reference_similarity_max_mismatch` to collapse near-identical sequences too
  and lift that guard.

## Disk management

Large intermediates can be deleted automatically during a run via
`cleanup_intermediates` (a bool, or a list of tier names: `cascade`, `basecall`,
`fastq`, `merged_pod5`, `demux_scratch`, `split_pod5`). See
[config/README.md](config/README.md) for the tier-to-directory mapping.

To reclaim space after a run has finished:

```bash
snakemake clean --configfile=config/my-run.yml --cores 1
```

## Key outputs

Per sample, under `output_directory`:

- `bam/final/{sample}/{sample}.bam` — aligned reads with MM/ML modification tags
- `summary/modkit/{sample}/{sample}.pileup.bed.gz` (+ `.tbi`) — per-position
  modification pileup, bgzf-compressed and tabix-indexed
- `summary/modkit/{sample}/{sample}.mod_summary.tsv` — per-sample modification
  totals and call rates
- `summary/tables/{sample}/{sample}.{counts,cpm}.bg.gz` — coverage bedGraphs
- `summary/tables/{sample}/{sample}.bcerror.tsv.gz` — base calling error frequencies
- `summary/tables/{sample}/{sample}.align_stats.tsv.gz` — read counts per stage,
  including `mod_tagged` (reads that still carry an `MM` tag)
- `summary/tables/{sample}/{sample}.read_qc.tsv.gz` — binned distributions of read
  length, aligned fraction, MAPQ, Q score, transcript coverage and poly(A) length
- `summary/tables/{sample}/{sample}.transcript_coverage.tsv.gz` — per transcript:
  reads, mean covered fraction, and the fraction of reads reaching each end
  (transcriptome mode only)
- `summary/tables/{sample}/{sample}.samtools_stats.txt.gz` — `samtools stats` output

Pipeline-level:

- `summary/read_attrition.tsv.gz` — where every read was lost, one row per gate
- `reports/qc_report.html` — rendered separately, see [QC reports](#qc-reports)
- `squiggy-session.json` — session file for loading samples in Squiggy/Positron
- `manifest.json` — config, tool versions, and git provenance for the run
