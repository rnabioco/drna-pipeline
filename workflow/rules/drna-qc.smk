"""
Quality control metrics for dRNA-seq: base calling errors, alignment stats,
optional reference similarity, and optional per-read signal metrics.

Positions are reported in native reference coordinates (no adapter offsets).
"""


rule base_calling_error:
    """
    Extract per-position base calling error metrics.

    The --offset-5p/--offset-3p arguments used by the aa-tRNA-seq pipeline to strip
    adapter regions are omitted; they default to 0, so positions are reported
    1-indexed across the full reference sequence.
    """
    input:
        bam=rules.finalize_bam.output.bam,
        bai=rules.finalize_bam.output.bai,
        fasta=get_reference(),
    output:
        tsv=os.path.join(
            outdir, "summary", "tables", "{sample}", "{sample}.bcerror.tsv.gz"
        ),
    log:
        os.path.join(outdir, "logs", "bcerror", "{sample}"),
    params:
        src=SCRIPT_DIR,
    shell:
        """
        python {params.src}/get_bcerror_freqs.py \
            {input.bam} \
            {input.fasta} \
            {output.tsv} \
            2>&1 | tee {log}
        """


rule align_stats:
    """Read counts at each stage: unmapped, aligned, final."""
    input:
        unmapped=rules.rebasecall.output,
        aligned=rules.minimap2_align.output.bam,
        final=rules.finalize_bam.output.bam,
    output:
        tsv=os.path.join(
            outdir, "summary", "tables", "{sample}", "{sample}.align_stats.tsv.gz"
        ),
    log:
        os.path.join(outdir, "logs", "stats", "{sample}.align_stats"),
    params:
        src=SCRIPT_DIR,
    shell:
        """
        python {params.src}/get_align_stats.py \
            -o {output.tsv} \
            -a unmapped aligned final \
            -i {wildcards.sample} \
            -b {input.unmapped} \
            {input.aligned} \
            {input.final}
        """


rule compute_reference_similarity:
    """
    Compute a pairwise sequence similarity matrix for the reference FASTA to
    identify potential cross-mapping.

    Opt-in via `qc.reference_similarity: true`. This is an all-vs-all global
    alignment and therefore O(n^2) in the number of reference sequences — practical
    for a small targeted reference, infeasible for a whole transcriptome.
    """
    input:
        fasta=get_reference(),
    output:
        matrix=os.path.join(outdir, "summary", "qc", "reference_similarity.tsv"),
        clusters=os.path.join(
            outdir, "summary", "qc", "reference_similarity.clusters.tsv"
        ),
    log:
        os.path.join(outdir, "logs", "qc", "reference_similarity.log"),
    # Only ~1.5x from threading even at 16 cores: parasail is a ctypes binding
    # that holds the GIL during marshalling, and the TSV write is serial. The
    # real win is collapsing duplicates, so do not over-request cores here.
    threads: 4
    resources:
        mem_mb=8000,
        runtime=120,
    params:
        src=SCRIPT_DIR,
        max_mismatch=get_similarity_max_mismatch(),
    shell:
        """
        python {params.src}/compute_seq_similarity.py \
            {input.fasta} \
            {output.matrix} \
            --threads {threads} \
            --max-mismatch {params.max_mismatch} \
            --clusters {output.clusters} \
            2>&1 | tee {log}
        """


rule remora_signal_stats:
    """
    Extract per-read signal metrics with remora.

    Opt-in: only produced when `remora_kmer_table` is set to a kmer level table.
    See https://github.com/nanoporetech/kmer_models/tree/master/rna004
    """
    input:
        bam=rules.finalize_bam.output.bam,
        bai=rules.finalize_bam.output.bai,
        pod5=get_sample_pod5,
    output:
        tsv=os.path.join(
            outdir, "summary", "tables", "{sample}", "{sample}.remora.tsv.gz"
        ),
    log:
        os.path.join(outdir, "logs", "remora", "{sample}"),
    params:
        src=SCRIPT_DIR,
        kmer=config.get("remora_kmer_table", ""),
        opts=config["opts"].get("remora", ""),
    shell:
        """
        python {params.src}/extract_signal_metrics.py \
            --pod5_dir {input.pod5} \
            --bam {input.bam} \
            --kmer {params.kmer} \
            --sample_name {wildcards.sample} \
            {params.opts} \
            | gzip -c \
                >{output.tsv}
        """
