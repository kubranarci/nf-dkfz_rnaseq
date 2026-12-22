//
// RUN_QC
//

include { FINGERPRINTING    } from '../../../modules/local/fingerprinting/main'
include { RNASEQC           } from '../../../modules/local/rnaseqc/main'
include { QC_JSON           } from '../../../modules/local/qc_json/main'
include { RUSTQC            } from '../../../modules/nf-core/rustqc/main'
include { isSkipped         } from '../utils_nfcore_rnaseqprofiling_pipeline'
workflow QC_WF {
    take:
    ch_star_sorted_mkdup_bam     // channel: [val(meta), bam, bai ]
    fasta                        // channel: [val(meta), fasta]
    fai                          // channel: [val(meta), fai]
    fingerprinting               // channel: bed
    gtf                          // channel: [val(meta), gtf]       GENCODE annotation (RustQC)
    rnaseqc_gtf                  // channel: [val(meta), gtf]       collapsed gene model (RNA-SeQC 2)
    flagstat                     // channel: [val(meta), txt]

    main:

    versions = channel.empty()
    multiqc_files = channel.empty()
    infer_experiment = channel.empty()

    if (isSkipped("fingerprinting")) {
        log.info "Skipping fingerprinting as requested with --skip_tools."
    } else if (!params.fingerprinting_sites) {
        log.warn "No --fingerprinting_sites given: skipping fingerprinting (sample swap detection)."
    } else {
        FINGERPRINTING(
            ch_star_sorted_mkdup_bam,
            fingerprinting
        )
        versions = versions.mix(FINGERPRINTING.out.versions)
    }

    ch_rnaseqc_metrics = channel.empty()
    if (isSkipped("rnaseqc")){
        log.info "Skipping RNA-SeQC as requested with --skip_tools."
    }else{
        RNASEQC(
            ch_star_sorted_mkdup_bam,
            rnaseqc_gtf,
            fasta,
            fai
        )
        multiqc_files = multiqc_files.mix(RNASEQC.out.metrics)
        ch_rnaseqc_metrics = RNASEQC.out.metrics
    }

    if (isSkipped("qcjson")){
        log.info "Skipping the QC JSON report as requested with --skip_tools."
    }else if (isSkipped("rnaseqc")){
        log.warn "The QC JSON report needs RNA-SeQC metrics: skipping it because rnaseqc is skipped."
    }else{
        // join on the sample id: the metas of the two channels may differ
        QC_JSON(
            ch_rnaseqc_metrics
                .map { meta, metrics -> [ meta.id, meta, metrics ] }
                .join(flagstat.map { meta, stats -> [ meta.id, stats ] })
                .map { _id, meta, metrics, stats -> [ meta, metrics, stats ] }
        )
        versions = versions.mix(QC_JSON.out.versions)  
        multiqc_files = multiqc_files.mix(QC_JSON.out.json)

    }

    if (isSkipped("rustqc")){
        log.info "Skipping RustQC as requested with --skip_tools."
    }else{
        // RustQC also gives the Qualimap rnaseq metrics (the pipeline runs no separate Qualimap)
        RUSTQC(
            ch_star_sorted_mkdup_bam,
            gtf
        )
        multiqc_files = multiqc_files.mix(RUSTQC.out.dupradar,
                                        RUSTQC.out.samtools, 
                                        RUSTQC.out.featurecounts,
                                        RUSTQC.out.qualimap,
                                        RUSTQC.out.preseq,
                                        RUSTQC.out.rseqc)
        // RSeQC infer_experiment report: the library strandedness of the sample
        infer_experiment = RUSTQC.out.rseqc
            .map { meta, files -> [ meta, [ files ].flatten().find { f -> f.name.endsWith('.infer_experiment.txt') } ] }
            .filter { _meta, report -> report != null }
    }    


    emit:
    versions
    multiqc_files
    infer_experiment    // channel: [ val(meta), txt ]  RSeQC infer_experiment report (RustQC)

}