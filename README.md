# drna-pipeline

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

Downstream of the final BAM: modkit pileups, coverage bedGraphs, base calling
error frequencies, alignment stats, and an optional Squiggy session file.

With `warpdemux.enabled: true`, signal-level demultiplexing runs first and splits
the POD5 per sample before basecalling.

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

- `modkit.extract_calls` / `modkit.extract_full` — per-read modification calls
- `remora_kmer_table` — set to a kmer level table path to emit per-read signal metrics
- `qc.reference_similarity` — all-vs-all reference similarity. Identical sequences
  are collapsed before aligning, but the work is still O(n²) in the number of
  *distinct* reference sequences: fine for a small targeted reference, infeasible
  for a whole transcriptome. `qc.reference_similarity_max_mismatch` additionally
  collapses near-identical sequences by Hamming distance (lossy — the matrix is
  reported over cluster representatives, with membership in
  `summary/qc/reference_similarity.clusters.tsv`).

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
- `summary/modkit/{sample}/{sample}.pileup.bed.gz` — per-position modification pileup
- `summary/tables/{sample}/{sample}.{counts,cpm}.bg.gz` — coverage bedGraphs
- `summary/tables/{sample}/{sample}.bcerror.tsv.gz` — base calling error frequencies
- `summary/tables/{sample}/{sample}.align_stats.tsv.gz` — read counts per stage

Pipeline-level:

- `squiggy-session.json` — session file for loading samples in Squiggy/Positron
- `manifest.json` — config, tool versions, and git provenance for the run
