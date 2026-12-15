/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { FASTQC                 } from '../modules/nf-core/fastqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_dkfz_rnaseq_pipeline'
include { STAR_WF                } from '../subworkflows/local/star_wf/main'
include { STAR_ARRIBA_WF         } from '../subworkflows/local/star_arriba_wf/main'
include { KALLISTO_WF            } from '../subworkflows/local/kallisto_wf/main'
include { ARRIBA_WF              } from '../subworkflows/local/arriba_wf/main'
include { QC_WF                  } from '../subworkflows/local/qc_wf/main'
include { RSEM_WF                } from '../subworkflows/local/rsem_wf/main'
include { SALMON_WF              } from '../subworkflows/local/salmon_wf/main'
include { FEATURECOUNTS_WF as FEATURECOUNTS_PLAIN   } from '../subworkflows/local/featurecounts_wf/main'
include { FEATURECOUNTS_WF as  FEATURECOUNTS_DEXSEQ } from '../subworkflows/local/featurecounts_wf/main'
include { PREPARE_GENOME            } from '../subworkflows/local/prepare_genome/main'
include { BAM_TO_FASTQ              } from '../subworkflows/local/bam_to_fastq/main'
include { isSkipped                 } from '../subworkflows/local/utils_nfcore_dkfz_rnaseq_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow DKFZ_RNASEQ {

    take:
    ch_input // channel: samplesheet read in from --input
    main:

    //
    // SUBWORKFLOW: samples given as BAM are converted back to FASTQ (re-alignment)
    //
    ch_input_by_type = ch_input.branch { meta, _files ->
        bam: meta.from_bam
        fastq: true
    }
    BAM_TO_FASTQ(ch_input_by_type.bam)
    ch_samplesheet = ch_input_by_type.fastq.mix(BAM_TO_FASTQ.out.reads)

    //
    // SUBWORKFLOW: resolve or derive all reference files
    //
    PREPARE_GENOME()
    fasta_ch           = PREPARE_GENOME.out.fasta
    fai_ch             = PREPARE_GENOME.out.fai
    gtf_ch             = PREPARE_GENOME.out.gtf
    gencode_gtf_ch     = PREPARE_GENOME.out.annotation_gtf
    gencode_exclude_ch = PREPARE_GENOME.out.exclude_gtf
    gencode_dexseq_ch  = PREPARE_GENOME.out.dexseq_gff
    rnaseqc_gtf_ch     = PREPARE_GENOME.out.rnaseqc_gtf
    transcriptome_ch   = PREPARE_GENOME.out.transcript_fasta

    star_ch                 = params.star  ? channel.fromPath(params.star, checkIfExists: true).map { file -> tuple([id: file.getSimpleName()], file) }.collect() : channel.empty()
    kallisto_ch             = params.kallisto_index  ? channel.fromPath(params.kallisto_index, checkIfExists: true).map { file -> tuple([id: file.getSimpleName()], file) }.collect() : channel.empty()
    rsem_ch                 = params.rsem_index  ? channel.fromPath(params.rsem_index, checkIfExists: true).map { file -> tuple([id: file.getSimpleName()], file) }.collect() : channel.empty()
    salmon_ch               = params.salmon_index  ? channel.fromPath(params.salmon_index, checkIfExists: true).map { file -> tuple([id: file.getSimpleName()], file) }.collect() : channel.empty()
    fingerprinting_sites_ch = params.fingerprinting_sites ? channel.fromPath(params.fingerprinting_sites, checkIfExists: true).collect() : channel.empty()

    // arriba reference channels (database files are resolved in PREPARE_GENOME)
    star_arriba_index_ch    = params.star_arriba_index ? channel.fromPath(params.star_arriba_index, checkIfExists: true).map { file -> tuple([id: file.getSimpleName()], file) }.collect() : channel.empty()
    fasta_with_virus_ch     = params.fasta_with_virus  ? channel.fromPath(params.fasta_with_virus, checkIfExists: true).map { file -> tuple([id: file.getSimpleName()], file) }.collect() : channel.empty()
    arriba_gtf_ch           = params.arriba_gtf        ? channel.fromPath(params.arriba_gtf, checkIfExists: true).map { file -> tuple([id: file.getSimpleName()], file) }.collect() : gencode_gtf_ch

    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()

    if (isSkipped("fastqc")) {
        log.info "Skipping FastQC as requested with --skip_tools."
    } else {
        FASTQC (
            ch_samplesheet
        )
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.html.map{ _meta, files -> files })
        ch_versions = ch_versions.mix(FASTQC.out.versions)
    }
    //
    // Without STAR only the FASTQ based tools run (FastQC, Salmon, Kallisto, standalone Arriba).
    // Re-alignment of existing BAM files: give them in the samplesheet 'bam' column instead.
    //
    def run_star = !isSkipped("star")
    ch_mkdup_bam      = channel.empty()
    ch_unsorted_bam   = channel.empty()
    ch_transcript_bam = channel.empty()
    ch_flagstat       = channel.empty()
    ch_main_star_index = star_ch

    if (!run_star) {
        log.warn "Skipping STAR alignment as requested with --skip_tools: alignment QC, featureCounts, DEXSeq, RSEM and Arriba (integrated mode) are not run."
    } else {
        STAR_WF (
            ch_samplesheet,
            star_ch,
            fasta_ch,
            gtf_ch
        )
        ch_multiqc_files = ch_multiqc_files.mix(STAR_WF.out.multiqc_files.map{ _meta, files -> files })
        ch_versions = ch_versions.mix(STAR_WF.out.versions)

        ch_mkdup_bam       = STAR_WF.out.ch_star_sorted_mkdup_bam
        ch_unsorted_bam    = STAR_WF.out.ch_star_unsorted_bam
        ch_transcript_bam  = STAR_WF.out.ch_star_transcripts
        ch_flagstat        = STAR_WF.out.flagstat
        ch_main_star_index = STAR_WF.out.index
    }

    if (!run_star) {
        // reported above
    } else if (isSkipped("qc")) {
        log.info "Skipping all alignment QC (fingerprinting, RNA-SeQC, Qualimap, RustQC, QC JSON) as requested with --skip_tools."
    } else {
        QC_WF(
            ch_mkdup_bam,
            ch_unsorted_bam,
            fasta_ch,
            fai_ch,
            fingerprinting_sites_ch,
            gencode_gtf_ch,
            rnaseqc_gtf_ch,
            ch_flagstat
        )
        ch_multiqc_files = ch_multiqc_files.mix(QC_WF.out.multiqc_files.map{ _meta, files -> files })
        ch_versions = ch_versions.mix(QC_WF.out.versions)
    }

    if (!run_star) {
        // reported above
    } else if (isSkipped("featurecounts")){
        log.info "Skipping featureCounts (gene level) as requested with --skip_tools."
    }else{
        FEATURECOUNTS_PLAIN(
            ch_mkdup_bam,
            gencode_gtf_ch,
            gencode_gtf_ch,
            gencode_exclude_ch,
            'gene'
        )
        ch_versions = ch_versions.mix(FEATURECOUNTS_PLAIN.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(FEATURECOUNTS_PLAIN.out.multiqc_files.map{ _meta, files -> files })
           
    }

    if (!run_star) {
        // reported above
    } else if (isSkipped("dexseq")){
        log.info "Skipping featureCounts (DEXSeq exonic parts) as requested with --skip_tools."
    }else{
        FEATURECOUNTS_DEXSEQ(
            ch_mkdup_bam,
            gencode_gtf_ch,
            gencode_dexseq_ch,
            gencode_exclude_ch,
            'exon'
        )
        ch_versions = ch_versions.mix(FEATURECOUNTS_DEXSEQ.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(FEATURECOUNTS_DEXSEQ.out.multiqc_files.map{ _meta, files -> files })

    }


    if (isSkipped("arriba") || (!run_star && params.arriba_mode == 'integrated')){
        log.info isSkipped("arriba") ? "Skipping Arriba as requested with --skip_tools." : "Skipping Arriba: --arriba_mode integrated needs the STAR alignment."
    }
    else
    {
        def arriba_standalone = params.arriba_mode == 'standalone'
        // --viral_contigs false (or an empty value) switches viral detection off
        def use_viral         = arriba_standalone && params.viral_contigs instanceof CharSequence && params.viral_contigs.toString().trim()

        if (arriba_standalone) {
            STAR_ARRIBA_WF(
                ch_samplesheet,
                star_arriba_index_ch,
                ch_main_star_index,
                fasta_ch,
                fasta_with_virus_ch,
                PREPARE_GENOME.out.viral_fasta,
                arriba_gtf_ch,
                use_viral
            )
            ch_versions      = ch_versions.mix(STAR_ARRIBA_WF.out.versions)
            ch_multiqc_files = ch_multiqc_files.mix(STAR_ARRIBA_WF.out.multiqc_files.map{ _meta, files -> files })
            ch_arriba_alignments = STAR_ARRIBA_WF.out.bam
            ch_arriba_fasta      = STAR_ARRIBA_WF.out.fasta_with_virus
        } else {
            // RNAseqWorkflow style: main duplicate-marked BAM + chimeric BAM
            ch_arriba_alignments = ch_mkdup_bam
                .map { meta, bam, bai -> [ meta.id, meta, bam, bai ] }
                .join(STAR_WF.out.ch_chimeric_mkdup_bam.map { meta, bam, bai -> [ meta.id, bam, bai ] })
                .map { _id, meta, bam, bai, chimeric_bam, _chimeric_bai -> [ meta, bam, bai, chimeric_bam ] }
            ch_arriba_fasta      = fasta_ch
        }

        ARRIBA_WF(
            ch_arriba_alignments,
            ch_arriba_fasta,
            arriba_gtf_ch,
            PREPARE_GENOME.out.arriba_blacklist,
            PREPARE_GENOME.out.arriba_known,
            PREPARE_GENOME.out.arriba_cytobands,
            PREPARE_GENOME.out.arriba_domains,
            params.arriba_mode,
            use_viral
        )
        ch_versions = ch_versions.mix(ARRIBA_WF.out.versions)
    }

    if (!run_star) {
        // reported above
    } else if (isSkipped("rsem")){
        log.info "Skipping RSEM as requested with --skip_tools."
    }
    else
    {
        RSEM_WF(
            ch_transcript_bam,
            fasta_ch,
            gtf_ch,
            rsem_ch
        )
        ch_multiqc_files = ch_multiqc_files.mix(RSEM_WF.out.multiqc_files.map{ _meta, files -> files })
        ch_versions = ch_versions.mix(RSEM_WF.out.versions)

    }

    if (isSkipped("salmon")){
        log.info "Skipping Salmon as requested with --skip_tools."
    }
    else
    {
        SALMON_WF(
            ch_samplesheet,
            fasta_ch,
            salmon_ch,
            transcriptome_ch,
            gencode_gtf_ch
        )
        ch_multiqc_files = ch_multiqc_files.mix(SALMON_WF.out.multiqc_files.map{ _meta, files -> files })
        ch_versions = ch_versions.mix(SALMON_WF.out.versions)

    }
 


    if (isSkipped("kallisto")) {
        log.info "Skipping Kallisto as requested with --skip_tools."
    }
    else 
    {
        KALLISTO_WF(
            ch_samplesheet,
            transcriptome_ch,
            gencode_exclude_ch,
            gencode_gtf_ch,
            kallisto_ch
        )
        ch_versions = ch_versions.mix(KALLISTO_WF.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(KALLISTO_WF.out.multiqc_files.map{ _meta, files -> files })

    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:  'dkfz_rnaseq_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }


    //
    // MODULE: MultiQC
    //
    ch_multiqc_config        = channel.fromPath(
        "$projectDir/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_custom_config = params.multiqc_config ?
        channel.fromPath(params.multiqc_config, checkIfExists: true) :
        channel.empty()
    ch_multiqc_logo          = params.multiqc_logo ?
        channel.fromPath(params.multiqc_logo, checkIfExists: true) :
        channel.empty()

    summary_params      = paramsSummaryMap(
        workflow, parameters_schema: "nextflow_schema.json")
    ch_workflow_summary = channel.value(paramsSummaryMultiqc(summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
        file(params.multiqc_methods_description, checkIfExists: true) :
        file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
    ch_methods_description                = channel.value(
        methodsDescriptionText(ch_multiqc_custom_methods_description))

    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true
        )
    )

    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        []
    )

    emit:multiqc_report = MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
