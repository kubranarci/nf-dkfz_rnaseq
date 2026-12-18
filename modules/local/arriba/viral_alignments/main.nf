process ARRIBA_VIRAL_ALIGNMENTS {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/arriba:2.5.1--h87b9561_0' :
        'quay.io/biocontainers/arriba:2.5.1--h87b9561_0' }"

    input:
    tuple val(meta), path(bam), path(bai)
    val viral_contigs   // regular expression matching viral contig names

    output:
    tuple val(meta), path("*_virus_alignments.bam"), path("*_virus_alignments.bam.bai"), emit: viral_bam
    path "versions.yml"                                                                , emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    export VIRAL_CONTIGS='${viral_contigs}'

    # Pre check to see if any viral reads exist
    # first viral contig with reads; awk reads all lines (no head), so no broken pipe under pipefail
    HAS_VIRUS=\$(samtools idxstats ${bam} | awk -v vc="\$VIRAL_CONTIGS" '!found && \$3>0 && match(\$1,vc) {print \$1; found=1}')

    if [ -z "\$HAS_VIRUS" ]; then
        # No viruses found. Generate an empty BAM containing only the header.
        samtools view -H ${bam} | samtools view -O "BAM,level=9" --write-index -o ${prefix}_virus_alignments.bam##idx##${prefix}_virus_alignments.bam.bai
    else
        # Viruses found. Extract them safely.
        # Using awk OFS instead of tabs in the print statement prevents Groovy string interpolation errors
        samtools idxstats ${bam} | \\
        awk -v OFS='\\t' -v contigs="\$VIRAL_CONTIGS" '\$3 > 0 && match(\$1, contigs) {print \$1, 0, \$2}' | \\
        samtools view -F 2048 -M -L /dev/stdin -O "BAM,level=9" --write-index -o ${prefix}_virus_alignments.bam##idx##${prefix}_virus_alignments.bam.bai ${bam}
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_virus_alignments.bam ${prefix}_virus_alignments.bam.bai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}
