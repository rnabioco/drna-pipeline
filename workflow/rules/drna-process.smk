"""
Core processing rules for direct RNA (dRNA) sequencing data.

Flow:
  POD5 -> merge_pods -> rebasecall (dorado) -> ubam_to_fastq
       -> minimap2_align -> inject_ubam_tags -> finalize_bam

Alignment uses minimap2 rather than bwa: dRNA reads are full-length transcripts
and need either colinear long-read alignment against a transcriptome or spliced
alignment against a genome. See get_minimap2_preset() in common.smk.

Modification tags (MM/ML) emitted by dorado are lost in the FASTQ round-trip, so
inject_ubam_tags transfers them from the unaligned BAM back onto the aligned
records. That BAM is the final output; there is no charging classification or
adapter-tagging stage.
"""


rule merge_pods:
    """
    merge pod5s into a single pod5
    """
    input:
        get_raw_inputs,
    output:
        maybe_temp(
            os.path.join(outdir, "pod5", "{sample}", "{sample}.pod5"),
            tier="merged_pod5",
        ),
    log:
        os.path.join(outdir, "logs", "merge_pods", "{sample}"),
    threads: 12
    shell:
        """
        pod5 merge -t {threads} -f -o {output} {input}
        """


rule link_pods:
    """
    Stage a directory of symlinks to a sample's pod5 files (merge_pod5: false).

    `pod5 merge` writes a full copy of the signal data, which for a multi-hundred
    GiB run is a duplicate of the canonical files. dorado reads a directory of
    pod5s directly, so link them instead. Names are prefixed with an index so
    files from different runs of one sample cannot collide.
    """
    input:
        get_raw_inputs,
    output:
        directory(os.path.join(outdir, "pod5", "{sample}", "links")),
    log:
        os.path.join(outdir, "logs", "link_pods", "{sample}"),
    shell:
        """
        mkdir -p {output}
        i=0
        for f in {input}; do
            ln -sfn "$(realpath "$f")" "{output}/$(printf '%05d' $i)_$(basename "$f")"
            i=$((i + 1))
        done
        """


rule download_mod_models:
    """
    Download dorado modified bases models if not already present.
    Runs once on the submission node before basecalling to avoid
    race conditions from parallel GPU jobs downloading simultaneously.
    """
    output:
        sentinel=os.path.join(PIPELINE_DIR, "resources", "models", ".mod_models_ready"),
    params:
        models_dir=os.path.join(PIPELINE_DIR, "resources", "models"),
        base_model=config["dorado_model"],
        mod_bases=get_modified_bases(),
    shell:
        """
        for mod in {params.mod_bases}; do
            model="{params.base_model}_${{mod}}@v1"
            model_path="{params.models_dir}/$model"
            if [ -f "$model_path/.downloaded" ]; then
                echo "Model $model already downloaded"
            else
                echo "Downloading $model..."
                dorado download --model "$model" --models-directory {params.models_dir}
                touch "$model_path/.downloaded"
                echo "Downloaded $model"
            fi
        done
        touch {output.sentinel}
        """


rule rebasecall:
    """
    rebasecall with dorado, emitting move tables and modified base calls
    """
    input:
        pod5=get_sample_pod5,
        mod_models=rules.download_mod_models.output.sentinel,
    output:
        maybe_temp(
            os.path.join(outdir, "bam", "rebasecall", "{sample}", "{sample}.rbc.bam"),
            tier="basecall",
        ),
    log:
        os.path.join(outdir, "logs", "rebasecall", "{sample}"),
    params:
        model=config["base_calling_model"],
        dorado_opts=config["opts"]["dorado"],
        models_dir=os.path.join(PIPELINE_DIR, "resources", "models"),
        read_ids=lambda wc: (
            f"--read-ids {samples[wc.sample]['read_ids']}"
            if samples[wc.sample].get("read_ids")
            else ""
        ),
    shell:
        """
        if [[ "${{CUDA_VISIBLE_DEVICES:-}}" ]]; then
            echo "CUDA_VISIBLE_DEVICES $CUDA_VISIBLE_DEVICES"
            export CUDA_VISIBLE_DEVICES
        fi

        dorado basecaller --models-directory {params.models_dir} {params.dorado_opts} {params.read_ids} {params.model} {input.pod5} >{output}
        """


rule ubam_to_fastq:
    """
    extract reads from bam into FASTQ format for alignment
    """
    input:
        rules.rebasecall.output,
    output:
        maybe_temp(
            os.path.join(outdir, "fq", "{sample}", "{sample}.fq.gz"),
            tier="fastq",
        ),
    log:
        os.path.join(outdir, "logs", "ubam_to_fastq", "{sample}"),
    shell:
        """
        samtools fastq {input} | gzip >{output}
        """


rule minimap2_align:
    """
    Align dRNA reads with minimap2.

    Preset comes from alignment.mode (transcriptome -> map-ont, genome -> spliced).
    An optional junction BED (alignment.junc_bed) improves splice-site accuracy in
    genome mode.

    Note the filter is `-F 4` (drop unmapped) by default rather than the
    strand-restrictive filter used for adapter-flanked tRNA: dRNA reads can align to
    either genomic strand, and spliced alignments legitimately produce supplementary
    records.
    """
    input:
        reads=os.path.join(outdir, "fq", "{sample}", "{sample}.fq.gz"),
        mmi=rules.minimap2_index.output.mmi,
        fasta=get_reference(),
    output:
        bam=maybe_temp(
            os.path.join(outdir, "bam", "aln", "{sample}", "{sample}.aln.bam"),
            tier="cascade",
        ),
        bai=maybe_temp(
            os.path.join(outdir, "bam", "aln", "{sample}", "{sample}.aln.bam.bai"),
            tier="cascade",
        ),
    log:
        os.path.join(outdir, "logs", "minimap2_align", "{sample}"),
    threads: 16
    params:
        preset=get_minimap2_preset(),
        mm2_opts=config["opts"].get("minimap2", ""),
        filter_opts=config["opts"].get("samtools_filter", "-F 4"),
        junc_bed=lambda wc: (
            f"--junc-bed {config['alignment']['junc_bed']}"
            if config.get("alignment", {}).get("junc_bed")
            else ""
        ),
    shell:
        """
        minimap2 -t {threads} {params.preset} {params.junc_bed} {params.mm2_opts} \
            {input.mmi} {input.reads} 2>{log} \
            | samtools view {params.filter_opts} -Sb - \
            | samtools sort -m 2G -@ 4 -o {output.bam}

        samtools index {output.bam}
        """


rule inject_ubam_tags:
    """
    Transfer all tags from the unaligned BAM (dorado) to the aligned BAM by read ID.

    This restores the MM/ML modified-base tags and the move table that are dropped
    when reads round-trip through FASTQ for alignment.

    The @RG arguments are not cosmetic. `--all-tags` copies dorado's per-read
    `RG:Z:` onto records in a BAM whose header minimap2 built fresh from the
    reference, and which therefore declares no read groups at all. Without the
    repair every read points at an @RG that does not exist — invalid SAM that
    `samtools quickcheck` accepts and Picard/GATK reject — while dorado's
    basecall-model provenance is lost from the header. transfer_tags.py carries
    the source's @RG lines across and overwrites only SM/LB/BC with our
    identity, leaving `ID` alone because that is what the per-read tags point at.
    """
    input:
        source_bam=rules.rebasecall.output,
        target_bam=rules.minimap2_align.output.bam,
        target_bai=rules.minimap2_align.output.bai,
    output:
        bam=maybe_temp(
            os.path.join(outdir, "bam", "tagged", "{sample}", "{sample}.tagged.bam"),
            tier="cascade",
        ),
        bai=maybe_temp(
            os.path.join(
                outdir, "bam", "tagged", "{sample}", "{sample}.tagged.bam.bai"
            ),
            tier="cascade",
        ),
    log:
        os.path.join(outdir, "logs", "inject_ubam_tags", "{sample}"),
    threads: 4
    params:
        src=SCRIPT_DIR,
        # `or ""` rather than a default: an empty string makes transfer_tags
        # leave the field as dorado wrote it, which is the right behaviour for
        # a non-demuxed run that has no barcode to record.
        rg_library=lambda wildcards: samples[wildcards.sample].get("run_id") or "",
        rg_barcode=lambda wildcards: samples[wildcards.sample].get("barcode") or "",
        commit=lambda wildcards: get_pipeline_commit() or "unknown",
    shell:
        """
        python {params.src}/transfer_tags.py \
            --all-tags \
            --threads {threads} \
            --source {input.source_bam} \
            --target {input.target_bam} \
            --output {output.bam} \
            --rg-sample "{wildcards.sample}" \
            --rg-library "{params.rg_library}" \
            --rg-barcode "{params.rg_barcode}" \
            --comment "drna-pipeline commit {params.commit}"

        samtools index -@ {threads} {output.bam}
        """


rule finalize_bam:
    """
    Produce the final BAM for downstream analysis.

    Hardlinks the tag-injected BAM so that temp() cleanup of upstream BAMs does not
    break downstream consumers.
    """
    input:
        bam=rules.inject_ubam_tags.output.bam,
        bai=rules.inject_ubam_tags.output.bai,
    output:
        bam=os.path.join(outdir, "bam", "final", "{sample}", "{sample}.bam"),
        bai=os.path.join(outdir, "bam", "final", "{sample}", "{sample}.bam.bai"),
    log:
        os.path.join(outdir, "logs", "finalize_bam", "{sample}"),
    shell:
        """
        ln -f $(realpath {input.bam}) {output.bam}
        ln -f $(realpath {input.bai}) {output.bai}
        echo "Hardlinked tagged BAM as final" >{log}
        """
