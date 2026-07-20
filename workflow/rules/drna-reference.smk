"""
Reference setup for dRNA-seq alignment.

Unlike the aa-tRNA-seq pipeline there is no adapter structure to validate or
build: the reference is whatever transcriptome or genome FASTA the user
supplies. It is symlinked into the output directory so that generated index
files (.fai, .mmi) are written next to the link rather than polluting (or
requiring write access to) the user's reference directory.

Helper functions (get_reference, get_alignment_mode, get_minimap2_preset) live
in common.smk because it is included first.
"""


rule link_reference:
    """
    Symlink the configured reference FASTA into the output directory and index it.

    Keeps the user's reference tree read-only while giving downstream rules a
    single stable path.
    """
    input:
        fasta=config["fasta"],
    output:
        fasta=get_reference(),
        fai=get_reference() + ".fai",
    log:
        os.path.join(outdir, "logs", "reference", "link.log"),
    shell:
        """
        mkdir -p $(dirname {output.fasta})
        ln -sf $(realpath {input.fasta}) {output.fasta}
        samtools faidx {output.fasta} 2>&1 | tee {log}
        """


rule minimap2_index:
    """
    Build a minimap2 index for the reference.

    The index must be built with the same -k/-w as the alignment preset, so the
    preset flags are passed through here as well. For small references this is
    fast enough to be near-free; for a full genome it saves re-indexing on every
    alignment job.
    """
    input:
        fasta=get_reference(),
    output:
        mmi=get_reference() + ".mmi",
    log:
        os.path.join(outdir, "logs", "reference", "minimap2_index.log"),
    threads: 8
    params:
        preset=get_minimap2_preset(),
    shell:
        """
        minimap2 -t {threads} {params.preset} -d {output.mmi} {input.fasta} \
            2>&1 | tee {log}
        """
