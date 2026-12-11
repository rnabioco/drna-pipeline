# Configuration

`config/config-base.yml` holds defaults; a run-specific config overrides them and
must set at least `samples`, `output_directory`, and `fasta`.

## Alignment mode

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

## Samples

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

Or YAML, when demultiplexing (see [Demultiplexing](demultiplexing.md)):

```yaml
runs:
  - path: /path/to/pooled/run
    barcode_kit: "WDX4_rna004_v1_0"
    samples:
      sample_a: "barcode04"
      sample_b: "barcode05"
```

## Optional outputs

Off by default because they are expensive or large:

- `modkit.extract`: per-read modification tables. A list, empty by default;
  accepts `calls` (one row per passing call) and `full` (one row per read x
  position, pre-threshold). These are two to three orders of magnitude larger
  than the pileup, so reach for them when you have a genuinely per-read question.
- `remora_kmer_table`: set to a kmer level table path to emit per-read signal metrics.
- `qc.reference_similarity`: all-vs-all reference similarity. Identical sequences
  are collapsed first, but the work is still quadratic in the number of *distinct*
  sequences, so it is skipped above `qc.reference_similarity_max_seqs` (default 2000).

## Disk management

`cleanup_intermediates` deletes large regenerable intermediates during a run. It
is `false` (default), `true` (all tiers), or a list of tier names:

| tier | directories removed | notes |
| --- | --- | --- |
| `cascade` | `bam/aln`, `bam/tagged` | near-duplicate copies of `bam/final`; cheapest win |
| `basecall` | `bam/rebasecall`, `bam/rebasecall_run` | GPU-hours to regenerate |
| `fastq` | `fq/` | cheap to regenerate from the rebasecalled uBAM |
| `merged_pod5` | `pod5/` | merged per-sample POD5 |
| `demux_scratch` | `demux/warpdemux_output`, `demux/read_ids` | WarpDemuX and LDX scratch |
| `split_pod5` | `demux/pod5` | per-sample POD5 after barcode splitting |

Always kept: `summary/`, `bam/final/`, `reference/`, `logs/`, and the JSON
manifest and session files.

!!! warning "The POD5 tiers"
    `merged_pod5` and `split_pod5` delete the POD5 files whose paths are recorded in
    `squiggy-session.json`, so the session file will point at files that no longer
    exist. Enable them only when you do not need to reopen the run in Squiggy/Positron.

To reclaim space after a run has finished:

```bash
snakemake clean --configfile=config/my-run.yml --cores 1
```

## Reusing a previous run

`reuse_outputs_from` takes the `output_directory` of a completed run and symlinks
its reference-independent outputs (`pod5`, `demux`, `bam/rebasecall`, `fq`) into
the new output directory, skipping merging, basecalling, FASTQ extraction, and
demultiplexing. Both runs must use the same samples and raw data; only the
reference may differ. This is the fast path for realigning to a new annotation.
