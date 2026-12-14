// Flattened exon annotation ("exonic_part" features) for DEXSeq-style counting with featureCounts.
// Runs bin/dexseq_prepare_annotation2.py, the DKFZ copy of vivekbhr/Subread_to_DEXSeq with the
// transcript list removed from the attributes (avoids memory blow-up), as in the original workflow.
process DEXSEQ_ANNOTATION {
    tag "${meta.id}"
    label 'process_single'
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/5f/5f3e6fbbab7a2e4b6e1d57be3e4aa40b18810e3a72b7d6a8c0fcbb2bf0cc7c63/data'
        : 'community.wave.seqera.io/library/bioconductor-dexseq_htseq_python:dfa2c806cf6767c6'}"

    input:
    tuple val(meta), path(gtf)

    output:
    tuple val(meta), path("*.dexseq.gff"), emit: gff
    tuple val("${task.process}"), val('htseq'), eval('python -c "import HTSeq; print(HTSeq.__version__)"'), topic: versions, emit: versions_htseq

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: gtf.name.replaceAll(/\.gtf(\.gz)?$/, '')
    // Aggregate gene IDs are joined from a Python set: pin the hash seed so the
    // output (and every downstream exon count table) is reproducible.
    """
    PYTHONHASHSEED=0 dexseq_prepare_annotation2.py \\
        ${args} \\
        ${gtf} \\
        ${prefix}.dexseq.gff
    """

    stub:
    def prefix = task.ext.prefix ?: gtf.name.replaceAll(/\.gtf(\.gz)?$/, '')
    """
    touch ${prefix}.dexseq.gff
    """
}
