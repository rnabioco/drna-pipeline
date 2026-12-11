# drna-pipeline

A Snakemake pipeline for processing Oxford Nanopore direct RNA (dRNA) sequencing
data: basecalling with modification calls, spliced or transcriptome alignment,
per-position modification pileups, and coverage.

<figure markdown="span">
  ![Subway map of the pipeline: POD5 input runs through basecalling, alignment and BAM finalization, then splits into modification, coverage and QC lines that end at a QC report. Optional WarpDemuX and LDX demultiplexing lines join before basecalling.](assets/drna-pipeline.svg)
  <figcaption>Dashed lines are optional. Drawn with <a href="https://github.com/mikemartinez99/slitherFlow">slitherFlow</a>.</figcaption>
</figure>

It is a sibling of
[aa-tRNA-seq-pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline), which
handles aminoacylated tRNA. The two share a basecalling front end but diverge at
the aligner: this pipeline uses minimap2 against a transcriptome or genome and
has no tRNA charging classification, adapter tagging, or tRNA reference building.

## Where to go next

- [Getting started](getting-started.md): install, set up and run the test config.
- [Configuration](configuration.md): alignment mode, sample sheets, optional
  outputs and disk management.
- [Demultiplexing](demultiplexing.md): WarpDemuX and LDX for pooled runs.
- [Outputs](outputs.md): what each run writes, and how to render the QC reports.
