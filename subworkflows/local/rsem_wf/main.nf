//
// RUN_RSEM
//

include { RSEM_CALCULATEEXPRESSION  } from '../../../modules/nf-core/rsem/calculateexpression/main'

workflow RSEM_WF {
    take:
    transcipts          // channel [val(meta), bam]
    fasta               // channel: [val(meta), fasta]
    gencode_gtf_ch      // channel: [val(meta), gtf]
    rsem_index          // channel: [val(meta), index]  given or built by PREPARE_GENOME
 
    main:

    versions = channel.empty()
    multiqc_files = channel.empty()


    RSEM_CALCULATEEXPRESSION(
        transcipts,
        rsem_index.map { _meta, idx -> idx }
    )
    multiqc_files = multiqc_files.mix(RSEM_CALCULATEEXPRESSION.out.stat)

    emit:
    versions
    multiqc_files

}