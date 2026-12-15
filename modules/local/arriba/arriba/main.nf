// Origin: nf-core/modules arriba/arriba at 025a6f7, kept locally with all Arriba modules in modules/local/arriba.
// Local changes: per-sample chimeric file and structural variants (-d) in the input tuple instead of
// passing the cytobands file as -d (an nf-core bug: -d is Arriba's WGS SV input); known fusions used for -k and -t.
process ARRIBA_ARRIBA {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/27/27475cdcdbcc8c0ffb6b5ca8c2e6567dbe490edb96f5df4e8f01f4f95912dcd3/data' :
        'community.wave.seqera.io/library/arriba_wget:a3e48cf793a0b654' }"

    input:
    // chimers: STAR Chimeric.out.sam/BAM (--chimOutType SeparateSAMold), [] for WithinBAM
    // structural_variants: per-sample WGS SVs for -d (e.g. converted SOPHIA calls) or []
    tuple val(meta),  path(bam), path(bai), path(chimers), path(structural_variants)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(gtf)
    path(blacklist)
    path(known_fusions)
    path(protein_domains)

    output:
    tuple val(meta), path("*.fusions.tsv")          , emit: fusions
    tuple val(meta), path("*.fusions.discarded.tsv"), emit: fusions_fail
    path "versions.yml"                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    def blacklist_arg       = blacklist       ? "-b ${blacklist}"       : "-f blacklist"
    // known fusions improve sensitivity (-k) and tag known fusions in the output (-t), as in nf-arriba
    def known_fusions_arg   = known_fusions   ? "-k ${known_fusions} -t ${known_fusions}" : ""
    def sv_arg              = structural_variants ? "-d ${structural_variants}" : ""
    def protein_domains_arg = protein_domains ? "-p ${protein_domains}" : ""
    def chimers_arg         = chimers         ? "-c ${chimers}"         : "" //chimers can be withinbam 

    """
    arriba \\
        -x ${bam} \\
        ${chimers_arg} \\
        -a ${fasta} \\
        -g ${gtf} \\
        -o ${prefix}.fusions.tsv \\
        -O ${prefix}.fusions.discarded.tsv \\
        ${blacklist_arg} \\
        ${known_fusions_arg} \\
        ${sv_arg} \\
        ${protein_domains_arg} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        arriba: \$(arriba -h | grep 'Version:' 2>&1 |  sed 's/Version:\s//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo stub > ${prefix}.fusions.tsv
    echo stub > ${prefix}.fusions.discarded.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        arriba: \$(arriba -h | grep 'Version:' 2>&1 |  sed 's/Version:\s//')
    END_VERSIONS
    """
}
