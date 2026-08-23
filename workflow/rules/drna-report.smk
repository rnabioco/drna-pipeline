"""
Quarto QC reports.

These rules are NOT in `pipeline_outputs()` and so are not built by a normal
run. Rendering needs quarto and an R stack (tidyverse, gt, ComplexHeatmap) that
the default pixi environment deliberately does not carry — putting it there
would make every compute node solve and download several hundred MB of R for a
run that never renders anything.

Render them explicitly, after a run has produced the tables:

    pixi run -e report render-qc                       # test config
    pixi run -e report snakemake render_qc_report \\
        --configfile=config/my-run.yml --cores 1

Every section of the report guards on its inputs existing, so a partial run
renders with the missing sections replaced by a note rather than failing.
"""


rule render_qc_report:
    """
    Render the combined QC report across all samples.

    `input:` lists only what is always produced. Optional outputs (reference
    similarity, the pileup, demux summaries) are discovered by the report at
    render time instead — declaring them here would make the report
    unbuildable for any run that turned them off, which is the common case.
    """
    input:
        align_stats=expand(
            os.path.join(
                outdir, "summary", "tables", "{sample}", "{sample}.align_stats.tsv.gz"
            ),
            sample=samples.keys(),
        ),
        read_qc=expand(
            os.path.join(
                outdir, "summary", "tables", "{sample}", "{sample}.read_qc.tsv.gz"
            ),
            sample=samples.keys(),
        ),
        transcripts=expand(
            os.path.join(
                outdir,
                "summary",
                "tables",
                "{sample}",
                "{sample}.transcript_coverage.tsv.gz",
            ),
            sample=samples.keys(),
        ),
        bcerror=expand(
            os.path.join(
                outdir, "summary", "tables", "{sample}", "{sample}.bcerror.tsv.gz"
            ),
            sample=samples.keys(),
        ),
        mod_summary=expand(
            os.path.join(
                outdir, "summary", "modkit", "{sample}", "{sample}.mod_summary.tsv"
            ),
            sample=samples.keys(),
        ),
        attrition=os.path.join(outdir, "summary", "read_attrition.tsv.gz"),
    output:
        html=os.path.join(outdir, "reports", "qc_report.html"),
    log:
        os.path.join(outdir, "logs", "report", "qc_report.log"),
    resources:
        mem_mb=16000,
        runtime=60,
    params:
        template=os.path.join(SNAKEFILE_DIR, "report", "qc-report.qmd"),
        config_file=workflow.configfiles[0],
        custom_include=config.get("report", {}).get("custom_include", ""),
    shell:
        """
        # The report ends with `{{{{< include _custom.qmd >}}}}`, which quarto
        # resolves at render time and fails on if absent — so the file is always
        # created, empty when nothing was configured.
        custom_include="{params.custom_include}"
        custom_target="$(dirname {params.template})/_custom.qmd"
        if [ -n "$custom_include" ] && [ -f "$custom_include" ]; then
            cp "$custom_include" "$custom_target"
        else
            : >"$custom_target"
        fi

        CONFIG_ABS=$(realpath {params.config_file})
        mkdir -p $(dirname {output.html}) $(dirname {log})
        OUTPUT_DIR_ABS=$(realpath $(dirname {output.html}))
        LOG_ABS=$(realpath {log})

        cd $(dirname {params.template}) \
            && quarto render $(basename {params.template}) \
                -P config_file:$CONFIG_ABS \
                --output-dir $OUTPUT_DIR_ABS \
                --output $(basename {output.html}) \
                2>&1 | tee $LOG_ABS

        rm -f "$custom_target"
        """


rule render_reference_similarity_report:
    """
    Standalone deep-dive on the reference similarity matrix.

    Separate from the QC report, which carries only a heatmap and the top pairs:
    this one also reports the collapsed-cluster membership, which is what you
    need when deciding whether two references should be quantified together.

    Only buildable when `qc.reference_similarity` is on and the reference passed
    the size guard; see want_reference_similarity() in common.smk.
    """
    input:
        matrix=os.path.join(outdir, "summary", "qc", "reference_similarity.tsv"),
        clusters=os.path.join(
            outdir, "summary", "qc", "reference_similarity.clusters.tsv"
        ),
    output:
        html=os.path.join(outdir, "reports", "reference_similarity.html"),
    log:
        os.path.join(outdir, "logs", "report", "reference_similarity.log"),
    resources:
        mem_mb=16000,
        runtime=60,
    params:
        template=os.path.join(SNAKEFILE_DIR, "qc", "reference-similarity.qmd"),
    shell:
        """
        MATRIX_ABS=$(realpath {input.matrix})
        CLUSTERS_ABS=$(realpath {input.clusters})
        mkdir -p $(dirname {output.html}) $(dirname {log})
        OUTPUT_DIR_ABS=$(realpath $(dirname {output.html}))
        LOG_ABS=$(realpath {log})

        cd $(dirname {params.template}) \
            && quarto render $(basename {params.template}) \
                -P similarity_matrix:$MATRIX_ABS \
                -P clusters:$CLUSTERS_ABS \
                --output-dir $OUTPUT_DIR_ABS \
                --output $(basename {output.html}) \
                2>&1 | tee $LOG_ABS
        """


rule render_all_qc_reports:
    """Render every report this run can produce."""
    input:
        os.path.join(outdir, "reports", "qc_report.html"),
        (
            [os.path.join(outdir, "reports", "reference_similarity.html")]
            if want_reference_similarity()
            else []
        ),
