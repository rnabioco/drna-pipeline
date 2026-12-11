# Getting started

## Setup

```bash
pixi install

# One-time: downloads dorado, basecalling models, escpod, remora, pod5, and WarpDemuX.
# Run once from a single node to avoid races on a shared filesystem.
pixi run setup
```

`escpod` is pinned by `escpod_version` in `config/config-base.yml` and its download is
checked against a pinned SHA-256. The LDX demultiplexing model is vendored in
`resources/models/demux/` and is not downloaded.

## Running

Always dry-run first.

```bash
pixi run dry-run                                    # dry run with the test config
pixi run test                                       # locally, 4 cores
pixi run test-slurm                                 # SLURM
pixi run test-lsf                                   # LSF

# directly
pixi run snakemake --configfile=config/my-run.yml --cores 8
```

A run config overrides `config/config-base.yml` and must set `samples`,
`output_directory` and `fasta`. See [Configuration](configuration.md).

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

Every downstream analysis rule consumes `bam/final/{sample}/{sample}.bam`.
