# Outputs

Per sample, under `output_directory`:

| file | contents |
| --- | --- |
| `bam/final/{sample}/{sample}.bam` | aligned reads with MM/ML modification tags |
| `summary/modkit/{sample}/{sample}.pileup.bed.gz` (+ `.tbi`) | per-position modification pileup, bgzf-compressed and tabix-indexed |
| `summary/modkit/{sample}/{sample}.mod_summary.tsv` | per-sample modification totals and call rates |
| `summary/tables/{sample}/{sample}.{counts,cpm}.bg.gz` | coverage bedGraphs |
| `summary/tables/{sample}/{sample}.bcerror.tsv.gz` | base calling error frequencies |
| `summary/tables/{sample}/{sample}.align_stats.tsv.gz` | read counts per stage, including `mod_tagged` |
| `summary/tables/{sample}/{sample}.read_qc.tsv.gz` | binned distributions of read length, aligned fraction, MAPQ, Q score, transcript coverage and poly(A) length |
| `summary/tables/{sample}/{sample}.transcript_coverage.tsv.gz` | per-transcript completeness (transcriptome mode only) |
| `summary/tables/{sample}/{sample}.samtools_stats.txt.gz` | `samtools stats` output |

Pipeline-level:

| file | contents |
| --- | --- |
| `summary/read_attrition.tsv.gz` | where every read was lost, one row per gate |
| `reports/qc_report.html` | rendered separately, see below |
| `squiggy-session.json` | session file for loading samples in Squiggy/Positron |
| `manifest.json` | config, tool versions, and git provenance for the run |

## QC reports

Reports are quarto documents rendered from the summary tables. They live in a
separate `report` pixi environment: quarto plus the R stack is several hundred MB,
and no compute node running the pipeline needs any of it.

```bash
pixi install -e report          # one-time, downloads quarto + R
pixi run -e report render-qc    # renders for the test config

pixi run -e report snakemake render_all_qc_reports \
    --configfile=config/my-run.yml --cores 1
```

This produces `reports/qc_report.html` (and `reports/reference_similarity.html` when
that QC is enabled). Every section guards on its inputs, so a partial run renders
with the missing sections noted rather than failing. Point `report.custom_include`
at a `.qmd` file to append your own analysis.
