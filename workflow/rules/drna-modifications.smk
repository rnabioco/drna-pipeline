"""
Modification calling and coverage analysis for dRNA-seq.

Uses modkit for RNA modification detection and deeptools for coverage.

All outputs are in native reference coordinates. The aa-tRNA-seq pipeline piped
every output through convert_to_trna_coords.py to strip adapter offsets; there
are no adapters in the dRNA reference, so positions are reported as-is.

Three things are always produced and two are opt-in, and the split is
deliberate:

  pileup       per position x modification, bgzf + tabix. The default answer
               to "what is modified where".
  mod_summary  per sample x modification totals and call rates. Kilobytes.
               The default answer to "did the model call anything, and how
               often" — which is the question a per-read table was usually
               being generated to answer.
  extract      per read. `modkit.extract: [calls]` and/or `[full]`. Two to
               three orders of magnitude larger than the pileup, so this is
               something you turn on when you have a genuinely per-read
               question (phasing calls along a read, co-occurrence, per-read
               thresholding), not as a default.

`--edge-filter` applies to the extract tables but NOT to the pileup, which is a
modkit constraint rather than a choice — see modkit_pileup below.

All commands here are written against modkit 0.6.4 (the `ont-modkit >=0.6.1`
pin). Its CLI differs from the 0.4.x series in ways that matter:

  - `--only-tabs` no longer exists. All-tab bedMethyl became the default, so
    columns 11-18 are no longer space-separated and a generic TSV reader parses
    the pileup correctly without help.
  - `--bgzf` writes Tabix-ready output directly, so there is no bgzip pipe.
  - `--mapped`/`--pass` are now spelled `--mapped-only`/`--pass-only`. The old
    names still resolve as aliases, but the canonical ones are used here so the
    next version bump fails loudly rather than quietly changing meaning.
  - `pileup --edge-filter` gained a `--modified-bases` requirement.

Verify against `modkit <subcommand> --help` from the pixi environment before
changing any flag here — a modkit on `$PATH` outside pixi may be a different
major version with a different CLI.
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
    """
    Aggregate per-position modification calls across reads.

    bgzf-compressed and indexed: a transcriptome-scale pileup is tens of
    millions of rows, and every consumer of it (IGV, pysam/tabix, rtracklayer)
    wants to read one transcript rather than decompress the whole file. bgzf
    stays readable by anything that reads gzip, so this costs nothing. modkit
    writes it directly with `--bgzf`, so there is no pipe to bgzip and no
    re-sort — modkit walks contigs in header order and emits each contig's
    positions ascending, which is exactly what tabix requires.

    NOTE: no `--edge-filter` here, unlike the extract rule, and that asymmetry
    is forced. In modkit 0.6.4 `pileup --edge-filter` additionally REQUIRES
    `--modified-bases`, which restricts the pileup to only the listed
    modifications — so enabling the edge filter here would silently drop every
    modification not enumerated, from a config key whose name says nothing about
    that. Losing whole modifications is a worse failure than counting calls in
    the terminal bases, so the filter stays off until the mods are declared
    explicitly. Compare a pileup against an extract table with this in mind:
    near read ends they will disagree.
    """
    input:
        bam=rules.finalize_bam.output.bam,
        bai=rules.finalize_bam.output.bai,
        fasta=get_reference(),
        fai=get_reference() + ".fai",
    output:
        bed=os.path.join(
            outdir, "summary", "modkit", "{sample}", "{sample}.pileup.bed.gz"
        ),
        tbi=os.path.join(
            outdir, "summary", "modkit", "{sample}", "{sample}.pileup.bed.gz.tbi"
        ),
    log:
        os.path.join(outdir, "logs", "modkit", "pileup", "{sample}"),
    threads: 8
    resources:
        mem_mb=16000,
        runtime=240,
    params:
        threshold_opts=get_modkit_threshold_opts(),
    shell:
        """
        # `modkit pileup` refuses to write over an existing file and, unlike
        # `modkit extract`, has no --force. On any rerun the previous output is
        # still there, so clear it first or every rerun fails.
        rm -f {output.bed} {output.tbi}

        modkit pileup \
            --threads {threads} \
            --log-filepath {log} \
            --reference {input.fasta} \
            --bgzf \
            {params.threshold_opts} \
            {input.bam} {output.bed}

        tabix -p bed {output.bed}
        """


rule modkit_summary:
    """
    Per-sample modification totals and call rates.

    Cheap (it samples reads rather than reading them all) and small enough to
    open in a text editor, so it runs for every sample every run. This is what
    makes the per-read tables genuinely optional: "which modifications were
    called and at what rate" no longer requires materializing one row per read
    per position to find out.

    `--no-sampling` is deliberately NOT set: on a whole transcriptome the
    sampled estimate is what you want, and the exact totals are in the pileup.
    """
    input:
        bam=rules.finalize_bam.output.bam,
        bai=rules.finalize_bam.output.bai,
    output:
        tsv=os.path.join(
            outdir, "summary", "modkit", "{sample}", "{sample}.mod_summary.tsv"
        ),
    log:
        os.path.join(outdir, "logs", "modkit", "summary", "{sample}"),
    threads: 4
    resources:
        mem_mb=8000,
        runtime=60,
    params:
        threshold_opts=get_modkit_threshold_opts(),
    shell:
        """
        modkit summary \
            --threads {threads} \
            --log-filepath {log} \
            --tsv \
            {params.threshold_opts} \
            {input.bam} >{output.tsv}
        """


rule modkit_extract:
    """
    Per-read modification tables. Opt-in via `modkit.extract`.

    One rule for both `modkit extract` subcommands, which previously were two
    near-identical rules. They differ in exactly two ways, both handled by
    params:

      calls  one row per PASSING call. Thresholds apply, so this is the
             per-read view of what the pileup aggregates.
      full   one row per read x position, INCLUDING canonical and
             below-threshold positions. Thresholds do not apply — that is the
             point of `full`, so passing them would be wrong rather than
             merely redundant.

    `--edge-filter` applies to both, and matches the pileup's.
    """
    input:
        bam=rules.finalize_bam.output.bam,
        bai=rules.finalize_bam.output.bai,
        fasta=get_reference(),
        fai=get_reference() + ".fai",
    output:
        tsv=os.path.join(
            outdir, "summary", "modkit", "{sample}", "{sample}.mod_{mode}.tsv.gz"
        ),
    log:
        os.path.join(outdir, "logs", "modkit", "extract_{mode}", "{sample}"),
    threads: 4
    resources:
        mem_mb=48000,
        runtime=360,
    params:
        edge_filter=get_modkit_edge_filter(),
        # `--pass-only` and the thresholds apply to `calls` only. `full` has no
        # threshold flags at all in modkit 0.6.4 — reporting every position
        # regardless of confidence is the point of it, so passing them would be
        # an error rather than merely redundant.
        mode_opts=lambda wildcards: (
            f"--pass-only {get_modkit_threshold_opts()}"
            if wildcards.mode == "calls"
            else ""
        ),
    shell:
        """
        modkit extract {wildcards.mode} \
            --threads {threads} \
            --reference {input.fasta} \
            --log-filepath {log} \
            --edge-filter {params.edge_filter} \
            --mapped-only \
            {params.mode_opts} \
            {input.bam} - \
            | gzip -c >{output.tsv}
        """
