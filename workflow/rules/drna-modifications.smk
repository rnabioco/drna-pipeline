"""
Modification calling and coverage analysis for dRNA-seq.

Uses modkit for RNA modification detection and deeptools for coverage.

All outputs are in native reference coordinates. The aa-tRNA-seq pipeline piped
every output through convert_to_trna_coords.py to strip adapter offsets; there
are no adapters in the dRNA reference, so positions are reported as-is.
"""


rule bam_to_coverage:
    """Per-base coverage in raw counts and CPM-normalized form."""
    input:
        bam=rules.finalize_bam.output.bam,
        bai=rules.finalize_bam.output.bai,
    output:
        counts=os.path.join(
            outdir, "summary", "tables", "{sample}", "{sample}.counts.bg.gz"
        ),
        cpm=os.path.join(outdir, "summary", "tables", "{sample}", "{sample}.cpm.bg.gz"),
        counts_tmp=temp(
            os.path.join(outdir, "summary", "tables", "{sample}", "{sample}.counts.bg")
        ),
        cpm_tmp=temp(
            os.path.join(outdir, "summary", "tables", "{sample}", "{sample}.cpm.bg")
        ),
    log:
        os.path.join(outdir, "logs", "bg", "{sample}.txt"),
    threads: 4
    params:
        bg_opts=config["opts"].get("coverage", ""),
    shell:
        """
        bamCoverage \
            -b {input.bam} \
            -o {output.cpm_tmp} \
            --normalizeUsing CPM \
            --outFileFormat bedgraph \
            -bs 1 \
            -p {threads} \
            {params.bg_opts} 2>>{log}

        bamCoverage \
            -b {input.bam} \
            -o {output.counts_tmp} \
            --outFileFormat bedgraph \
            -bs 1 \
            -p {threads} \
            {params.bg_opts} 2>>{log}

        gzip -c {output.counts_tmp} >{output.counts}
        gzip -c {output.cpm_tmp} >{output.cpm}
        """


rule modkit_pileup:
    """Aggregate per-position modification calls across reads."""
    input:
        bam=rules.finalize_bam.output.bam,
        bai=rules.finalize_bam.output.bai,
        fasta=get_reference(),
        fai=get_reference() + ".fai",
    output:
        bed=os.path.join(
            outdir, "summary", "modkit", "{sample}", "{sample}.pileup.bed.gz"
        ),
    log:
        os.path.join(outdir, "logs", "modkit", "pileup", "{sample}"),
    threads: 4
    params:
        threshold_opts=get_modkit_threshold_opts(),
    shell:
        """
        modkit pileup \
            --threads {threads} \
            --log-filepath {log} \
            --ref {input.fasta} \
            {params.threshold_opts} \
            {input.bam} - \
            | gzip -c >{output.bed}
        """


rule modkit_extract_calls:
    """
    Extract per-read modification calls with optimized thresholds.

    Opt-in via `modkit.extract_calls: true` — this output is large.
    """
    input:
        bam=rules.finalize_bam.output.bam,
        bai=rules.finalize_bam.output.bai,
        fasta=get_reference(),
        fai=get_reference() + ".fai",
    output:
        tsv=os.path.join(
            outdir, "summary", "modkit", "{sample}", "{sample}.mod_calls.tsv.gz"
        ),
    log:
        os.path.join(outdir, "logs", "modkit", "extract_calls", "{sample}"),
    threads: 4
    params:
        threshold_opts=get_modkit_threshold_opts(),
        edge_filter=config.get("modkit", {}).get("edge_filter", 10),
    shell:
        """
        modkit extract calls \
            --threads {threads} \
            --reference {input.fasta} \
            --log-filepath {log} \
            --edge-filter {params.edge_filter} \
            --mapped --pass \
            {params.threshold_opts} \
            {input.bam} - \
            | gzip -c >{output.tsv}
        """


rule modkit_extract_full:
    """
    Extract full per-read, per-position modification information.

    Opt-in via `modkit.extract_full: true` — this output is very large.
    """
    input:
        bam=rules.finalize_bam.output.bam,
        bai=rules.finalize_bam.output.bai,
        fasta=get_reference(),
        fai=get_reference() + ".fai",
    output:
        tsv=os.path.join(
            outdir, "summary", "modkit", "{sample}", "{sample}.mod_full.tsv.gz"
        ),
    log:
        os.path.join(outdir, "logs", "modkit", "extract_full", "{sample}"),
    threads: 4
    params:
        edge_filter=config.get("modkit", {}).get("edge_filter", 10),
    shell:
        """
        modkit extract full \
            --threads {threads} \
            --reference {input.fasta} \
            --log-filepath {log} \
            --edge-filter {params.edge_filter} \
            --mapped-only \
            {input.bam} - \
            | gzip -c >{output.tsv}
        """
