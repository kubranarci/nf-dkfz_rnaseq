// Converts SOPHIA structural variants (WGS) to Arriba's -d format (bin/convert_sophia_svs.awk,
// from DKFZ-ODCF/nf-arriba). Arriba uses them to annotate fusions with genomic support.
process ARRIBA_SOPHIA_SVS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/../../../nf-core/arriba/arriba/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/27/27475cdcdbcc8c0ffb6b5ca8c2e6567dbe490edb96f5df4e8f01f4f95912dcd3/data' :
        'community.wave.seqera.io/library/arriba_wget:a3e48cf793a0b654' }"

    input:
    tuple val(meta), path(sophia_svs)

    output:
    tuple val(meta), path("*.structural_variants.tsv"), emit: svs
    tuple val("${task.process}"), val('awk'), eval('awk --version 2>&1 | head -1 | sed "s/,.*//"'), topic: versions, emit: versions_awk

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    zcat -f ${sophia_svs} | convert_sophia_svs.awk > ${prefix}.structural_variants.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.structural_variants.tsv
    """
}
