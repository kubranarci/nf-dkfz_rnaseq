// GTEx gene model collapse (one transcript per gene, overlapping exon regions removed).
// RNA-SeQC 2 expects a collapsed annotation; the original workflow used RNA-SeQC 1 with a
// "nogene" GTF instead. bin/collapse_annotation.py is the GTEx script with the bx-python
// IntervalTree replaced by a pure Python one (identical output, verified), so it runs in
// the same python/numpy container as DEXSEQ_ANNOTATION.
process GTF_COLLAPSE {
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
    tuple val(meta), path("*.collapsed.gtf"), emit: gtf
    tuple val("${task.process}"), val('python'), eval('python --version | sed "s/Python //"'), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: gtf.name.replaceAll(/\.gtf(\.gz)?$/, '')
    """
    collapse_annotation.py \\
        ${args} \\
        ${gtf} \\
        ${prefix}.collapsed.gtf
    """

    stub:
    def prefix = task.ext.prefix ?: gtf.name.replaceAll(/\.gtf(\.gz)?$/, '')
    """
    touch ${prefix}.collapsed.gtf
    """
}
