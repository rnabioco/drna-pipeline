"""
Quality control metrics for dRNA-seq.

Positions are reported in native reference coordinates (no adapter offsets).

What each rule answers, since the names do not make it obvious:

  base_calling_error       per reference position: which base was called, how
                           often it was wrong
  align_stats              per sample: read counts and length/quality/MAPQ
                           summaries at each pipeline stage
  read_qc                  per sample: read length, quality and transcript
                           completeness DISTRIBUTIONS, plus per-transcript
                           coverage. align_stats reports the mean and median of
                           the same quantities; this reports their shape, which
                           for dRNA is the interesting part — 3' bias and
                           truncation are visible in the tail, not the mean.
  samtools_stats           per sample: the metrics neither of the above
                           computes — error rate, indel counts and lengths,
                           per-cycle quality
  read_attrition           pipeline-level: where every read went. See the
                           script docstring.
  compute_reference_similarity   opt-in: which references reads can cross-map
                                 between
  remora_signal_stats      opt-in: per-read signal metrics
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
    """
    Read counts at each stage: unmapped (i.e. rebasecalled), aligned, final,
    and mod_tagged.

    `mod_tagged` counts reads in the FINAL bam carrying an `MM` tag, not every
    read in it — hence `--require-tag`. Without it that row would equal `final`
    by construction and the tag-injection gate would report zero loss whether or
    not the MM/ML tags actually survived the FASTQ round-trip. Nothing else in
    the pipeline notices that failure: `modkit pileup` on an untagged BAM exits
    0 and writes an empty BED.
    """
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
            -a unmapped aligned final mod_tagged \
            --require-tag - - - MM \
            -i {wildcards.sample} \
            -b {input.unmapped} \
            {input.aligned} \
            {input.final} \
            {input.final}
        """


rule read_qc:
    """
    Read length, quality and transcript-completeness distributions.

    The dRNA-specific metric here is how much of a transcript a read covers.
    Direct RNA sequences 3' -> 5' and stops when the motor detaches, so reads
    are truncated at the 5' end and the fraction reaching the annotated 5' end
    is the assay's completeness signal. Reference-relative metrics are omitted
    under `alignment.mode: genome`, where a contig is a chromosome and the
    distance to its start means nothing; see the script docstring.
    """
    input:
        bam=rules.finalize_bam.output.bam,
        bai=rules.finalize_bam.output.bai,
    output:
        distributions=os.path.join(
            outdir, "summary", "tables", "{sample}", "{sample}.read_qc.tsv.gz"
        ),
        transcripts=os.path.join(
            outdir,
            "summary",
            "tables",
            "{sample}",
            "{sample}.transcript_coverage.tsv.gz",
        ),
    log:
        os.path.join(outdir, "logs", "qc", "read_qc", "{sample}.log"),
    resources:
        mem_mb=8000,
        runtime=120,
    params:
        src=SCRIPT_DIR,
        mode=get_alignment_mode(),
        tolerance=config.get("qc", {}).get("full_length_tolerance", 50),
    shell:
        """
        python {params.src}/read_qc.py \
            --bam {input.bam} \
            --sample {wildcards.sample} \
            --mode {params.mode} \
            --full-length-tolerance {params.tolerance} \
            --out-distributions {output.distributions} \
            --out-transcripts {output.transcripts} \
            2>&1 | tee {log}
        """


rule samtools_stats:
    """
    samtools' own alignment summary, kept verbatim.

    Not redundant with align_stats: that script computes read counts and
    length/quality/MAPQ summaries, but nothing anywhere in this pipeline
    reported mismatch rate, indel counts and lengths, or per-cycle quality. The
    raw output is kept rather than parsed because it is a few hundred KB, every
    section is potentially useful, and MultiQC reads this format directly.
    """
    input:
        bam=rules.finalize_bam.output.bam,
        bai=rules.finalize_bam.output.bai,
        fasta=get_reference(),
    output:
        stats=os.path.join(
            outdir, "summary", "tables", "{sample}", "{sample}.samtools_stats.txt.gz"
        ),
    log:
        os.path.join(outdir, "logs", "qc", "samtools_stats", "{sample}.log"),
    threads: 4
    resources:
        mem_mb=8000,
        runtime=120,
    shell:
        """
        samtools stats -@ {threads} --reference {input.fasta} {input.bam} 2>{log} \
            | gzip -c >{output.stats}
        """


rule read_attrition:
    """
    Where this run's reads were lost, as one table.

    Always produced. Every gate's loss was already derivable by differencing
    rows across files, which is exactly why nobody did it — see the script
    docstring for the aa-tRNA-seq run where that cost 12.37% for months.
    """
    input:
        align_stats=expand(
            os.path.join(
                outdir, "summary", "tables", "{sample}", "{sample}.align_stats.tsv.gz"
            ),
            sample=samples.keys(),
        ),
        demux=get_demux_summaries,
    output:
        tsv=os.path.join(outdir, "summary", "read_attrition.tsv.gz"),
    log:
        os.path.join(outdir, "logs", "stats", "read_attrition.log"),
    params:
        src=SCRIPT_DIR,
        demux_arg=lambda wildcards, input: (
            f"--demux-summary {' '.join(input.demux)}" if input.demux else ""
        ),
    shell:
        """
        python {params.src}/read_attrition.py \
            --align-stats {input.align_stats} \
            {params.demux_arg} \
            --output {output.tsv} 2>&1 | tee {log}
        """


rule compute_reference_similarity:
    """
    Compute a pairwise sequence similarity matrix for the reference FASTA to
    identify potential cross-mapping.

    Opt-in via `qc.reference_similarity: true`, and additionally size-guarded —
    see want_reference_similarity() in common.smk. Alignment count is quadratic
    in the number of sequences, so the script collapses identical sequences
    before aligning (lossless) and, when `qc.reference_similarity_max_mismatch`
    is set, additionally collapses near-identical ones by Hamming distance.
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
