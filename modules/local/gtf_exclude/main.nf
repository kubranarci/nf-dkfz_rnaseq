// Port of the GENE_MODELS_EXCLUDE step of DKFZ-ODCF/RNAseqWorkflow
// (prepare_reference_data/prepare_gencode_annotation.sh):
// gene records on chrX, chrY, chrM/MT and all rRNA genes. These genes are left out of the
// library size estimation of the FPKM/TPM ("customLibSize") columns and of the Kallisto TPM rescaling.
process GTF_EXCLUDE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8'}"

    input:
    tuple val(meta), path(gtf)

    output:
    tuple val(meta), path("*.chrXYMT.rRNA.gtf"), emit: gtf
    tuple val("${task.process}"), val('grep'), eval('grep --version | sed "1!d; s/.* //"'), topic: versions, emit: versions_grep

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: gtf.name.replaceAll(/\.gtf(\.gz)?$/, '')
    // Same selection as the original: grep -P "^chr[X|Y|MT]|\brRNA" | awk '$3=="gene"'.
    // Extended with Ensembl-style contig names (X, Y, MT) so non-'chr' GTFs work too.
    def regex = task.ext.args ?: '^chr[X|Y|MT]|^(X|Y|MT)\\t|\\brRNA'
    """
    zcat -f ${gtf} \\
        | grep -P '${regex}' \\
        | grep -P '^[^\\t]*\\t[^\\t]*\\tgene\\t' \\
        > ${prefix}.chrXYMT.rRNA.gtf || true

    if [ ! -s ${prefix}.chrXYMT.rRNA.gtf ]; then
        echo "WARNING: no chrX/chrY/chrM or rRNA genes found in ${gtf}. Library sizes will not exclude any gene." >&2
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: gtf.name.replaceAll(/\.gtf(\.gz)?$/, '')
    """
    touch ${prefix}.chrXYMT.rRNA.gtf
    """
}
