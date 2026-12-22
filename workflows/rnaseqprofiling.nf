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
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_rnaseqprofiling_pipeline'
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
include { isSkipped                 } from '../subworkflows/local/utils_nfcore_rnaseqprofiling_pipeline'
include { inspectBam                } from '../subworkflows/local/utils_nfcore_rnaseqprofiling_pipeline'
include { adapterClippingOn         } from '../subworkflows/local/utils_nfcore_rnaseqprofiling_pipeline'
include { rsemEnabled               } from '../subworkflows/local/utils_nfcore_rnaseqprofiling_pipeline'
include { inferStrandedness         } from '../subworkflows/local/utils_nfcore_rnaseqprofiling_pipeline'
include { strandednessRow           } from '../subworkflows/local/utils_nfcore_rnaseqprofiling_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow RNASEQPROFILING {

    take:
    ch_input // channel: samplesheet read in from --input
    main:

    //
    // Samples given as BAM (samplesheet column 'bam'):
    //   --bam_input aligned (default)  a BAM aligned with STAR is used as the alignment: the STAR
    //                                  alignment is skipped, the BAM is sorted and duplicate marked
    //                                  again. Any other BAM is re-aligned.
    //   --bam_input realign            every BAM is converted to FASTQ and re-aligned.
    // FASTQ for FastQC, Salmon, Kallisto and Arriba is made from a STAR BAM only if
    // one of these tools runs.
    //
    ch_input_by_type = ch_input.branch { meta, _files ->
        bam: meta.from_bam
        fastq: true
    }

    ch_bam_by_aligner = ch_input_by_type.bam
        .map { meta, bams ->
            if (params.bam_input == 'realign') {
                if (meta.transcriptome_bam) {
                    error("${meta.id}: 'transcriptome_bam' is only used with --bam_input aligned")
                }
                return [ meta + [ star_bam: false ], bams ]
            }
            def info = bams.collect { bam -> inspectBam(bam) }
            def star = info.collect { i -> i.star }.unique()
            if (star.size() > 1) {
                error("${meta.id}: BAM files aligned with STAR and with other tools cannot be mixed in one sample")
            }
            if (!star[0]) {
                if (meta.transcriptome_bam) {
                    error("${meta.id}: 'transcriptome_bam' needs a BAM aligned with STAR in the 'bam' column")
                }
                log.warn "${meta.id}: BAM not aligned with STAR (no STAR @PG header line): it is re-aligned."
                return [ meta + [ star_bam: false ], bams ]
            }
            if (bams.size() > 1) {
                error("${meta.id}: give one (merged) STAR BAM per sample, found ${bams.size()}")
            }
            if (info[0].paired == null) {
                error("${meta.id}: ${bams[0].name} contains no reads")
            }
            [ meta + [ star_bam: true, single_end: !info[0].paired ], bams ]
        }
        .branch { meta, _bams ->
            star: meta.star_bam
            other: true
        }

    def fastq_tools = !isSkipped('fastqc') || !isSkipped('salmon') || !isSkipped('kallisto') ||
        !isSkipped('arriba')
    BAM_TO_FASTQ(
        ch_bam_by_aligner.other.mix(fastq_tools ? ch_bam_by_aligner.star : channel.empty())
    )
    ch_converted = BAM_TO_FASTQ.out.reads.branch { meta, _reads ->
        star: meta.star_bam
        other: true
    }

    // aligned with STAR by this pipeline
    ch_samplesheet = ch_input_by_type.fastq.mix(ch_converted.other)
    // FastQC, Salmon, Kallisto, Arriba: also the reads of the STAR BAMs
    ch_fastq_reads = ch_samplesheet.mix(ch_converted.star)
    // STAR BAMs used as the alignment, and their transcriptome BAMs (RSEM)
    ch_star_bam = ch_bam_by_aligner.star
        .map { meta, bams -> [ meta.findAll { k, _v -> k != 'transcriptome_bam' }, bams[0] ] }
    ch_star_bam_transcriptome = ch_bam_by_aligner.star
        .filter { meta, _bams -> meta.transcriptome_bam }
        .map { meta, _bams -> [ meta.findAll { k, _v -> k != 'transcriptome_bam' }, file(meta.transcriptome_bam) ] }

    //
    // SUBWORKFLOW: resolve or derive all reference files
    //
    PREPARE_GENOME(ch_samplesheet)
    fasta_ch           = PREPARE_GENOME.out.fasta
    fai_ch             = PREPARE_GENOME.out.fai
    gtf_ch             = PREPARE_GENOME.out.gtf
    gencode_gtf_ch     = PREPARE_GENOME.out.annotation_gtf
    gencode_exclude_ch = PREPARE_GENOME.out.exclude_gtf
    gencode_dexseq_ch  = PREPARE_GENOME.out.dexseq_gff
    rnaseqc_gtf_ch     = PREPARE_GENOME.out.rnaseqc_gtf
    transcriptome_ch   = PREPARE_GENOME.out.transcript_fasta

    star_ch                 = PREPARE_GENOME.out.star_index
    kallisto_ch             = PREPARE_GENOME.out.kallisto_index
    rsem_ch                 = PREPARE_GENOME.out.rsem_index
    salmon_ch               = PREPARE_GENOME.out.salmon_index
    fingerprinting_sites_ch = params.fingerprinting_sites ? channel.fromPath(params.fingerprinting_sites, checkIfExists: true).collect() : channel.empty()

    // Arriba references (database files, genome + viral genomes, STAR index) from PREPARE_GENOME
    arriba_gtf_ch           = params.arriba_gtf        ? channel.fromPath(params.arriba_gtf, checkIfExists: true).map { file -> tuple([id: file.getSimpleName()], file) }.collect() : gencode_gtf_ch

    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()

    if (isSkipped("fastqc")) {
        log.info "Skipping FastQC as requested with --skip_tools."
    } else {
        FASTQC (
            ch_fastq_reads
        )
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.html.map{ _meta, files -> files })
        ch_versions = ch_versions.mix(FASTQC.out.versions)
    }
    //
    // Without STAR only the FASTQ based tools run (FastQC, Salmon, Kallisto, Arriba).
    // STAR BAMs given in the samplesheet are not used then either.
    //
    def run_star = !isSkipped("star")
    ch_mkdup_bam      = channel.empty()
    ch_transcript_bam = channel.empty()
    ch_flagstat       = channel.empty()
    ch_strandedness   = channel.empty()   // [ id, forward | reverse | unstranded | undetermined ]

    if (!run_star) {
        log.warn "Skipping STAR alignment as requested with --skip_tools: alignment QC, featureCounts, DEXSeq and RSEM are not run."
    } else {
        STAR_WF (
            ch_samplesheet,
            ch_star_bam,
            star_ch,
            fasta_ch,
            gtf_ch
        )
        ch_multiqc_files = ch_multiqc_files.mix(STAR_WF.out.multiqc_files.map{ _meta, files -> files })
        ch_versions = ch_versions.mix(STAR_WF.out.versions)

        ch_mkdup_bam       = STAR_WF.out.ch_star_sorted_mkdup_bam
        ch_transcript_bam  = STAR_WF.out.ch_star_transcripts.mix(ch_star_bam_transcriptome)
        ch_flagstat        = STAR_WF.out.flagstat

        // what a STAR BAM given in the samplesheet cannot provide
        ch_bam_by_aligner.star.subscribe { meta, _bams ->
            if (rsemEnabled() && !meta.transcriptome_bam) {
                log.warn "${meta.id}: RSEM skipped: give STAR's transcriptome BAM in the 'transcriptome_bam' column to run it."
            }
        }
    }

    if (!run_star) {
        // reported above
    } else if (isSkipped("qc")) {
        log.info "Skipping all alignment QC (fingerprinting, RNA-SeQC, RustQC, QC JSON) as requested with --skip_tools."
    } else {
        QC_WF(
            ch_mkdup_bam,
            fasta_ch,
            fai_ch,
            fingerprinting_sites_ch,
            gencode_gtf_ch,
            rnaseqc_gtf_ch,
            ch_flagstat
        )
        ch_multiqc_files = ch_multiqc_files.mix(QC_WF.out.multiqc_files.map{ _meta, files -> files })
        ch_versions = ch_versions.mix(QC_WF.out.versions)

        //
        // Library strandedness from RSeQC infer_experiment (RustQC), as nf-core/rnaseq decides it.
        // Used by Kallisto (--run_kallisto auto) and RSEM; reported per sample.
        //
        ch_strand_info = QC_WF.out.infer_experiment
            .map { meta, report -> [ meta, inferStrandedness(report, params.stranded_threshold, params.unstranded_threshold) ] }
        ch_strandedness = ch_strand_info.map { meta, info -> [ meta.id, info.strandedness ] }
        ch_strand_info
            .filter { _meta, info -> info.strandedness == 'undetermined' }
            .subscribe { meta, info ->
                log.warn "${meta.id}: library strandedness undetermined (forward ${info.forward}, reverse ${info.reverse}): Kallisto 'auto' and RSEM run unstranded."
            }
        ch_strand_rows = ch_strand_info.map { meta, info -> strandednessRow(meta.id, info) }
        ch_strand_rows.collectFile(
            name: 'strandedness.tsv', storeDir: "${params.outdir}/strandedness", newLine: true, sort: true,
            seed: [ 'sample', 'forward', 'reverse', 'failed_to_determine', 'strandedness', 'featurecounts_columns' ].join('\t')
        )
        ch_strand_mqc = ch_strand_rows.collectFile(
            name: 'strandedness_mqc.tsv', newLine: true, sort: true,
            seed: [
                "# id: 'strandedness'",
                "# section_name: 'Library strandedness'",
                "# description: 'From RSeQC infer_experiment (RustQC) on the STAR alignment: shares of the reads with a known orientation. featurecounts_columns: the FPKM/TPM columns that fit the library.'",
                "# plot_type: 'table'",
                [ 'Sample', 'forward', 'reverse', 'failed_to_determine', 'strandedness', 'featurecounts_columns' ].join('\t')
            ].join('\n')
        )
        ch_multiqc_files = ch_multiqc_files.mix(ch_strand_mqc)
    }
    if (!(run_star && !isSkipped('qc') && !isSkipped('rustqc')) && params.run_kallisto.toString().tokenize(',')*.trim().contains('auto') && !isSkipped('kallisto')) {
        log.warn "Library strandedness is not detected (it needs STAR and RustQC): Kallisto 'auto' runs unstranded."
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


    if (isSkipped("arriba")) {
        log.info "Skipping Arriba as requested with --skip_tools."
    }
    else
    {
        // Arriba on its own STAR alignment (DKFZ-ODCF/nf-arriba).
        // --viral_contigs false (or an empty value) switches viral detection off
        def use_viral = params.viral_contigs instanceof CharSequence && params.viral_contigs.toString().trim()

        STAR_ARRIBA_WF(
            ch_fastq_reads,
            PREPARE_GENOME.out.star_arriba_index,
            arriba_gtf_ch,
            use_viral
        )
        ch_versions      = ch_versions.mix(STAR_ARRIBA_WF.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(STAR_ARRIBA_WF.out.multiqc_files.map{ _meta, files -> files })

        ARRIBA_WF(
            STAR_ARRIBA_WF.out.bam,
            PREPARE_GENOME.out.fasta_with_virus,
            arriba_gtf_ch,
            PREPARE_GENOME.out.arriba_blacklist,
            PREPARE_GENOME.out.arriba_known,
            PREPARE_GENOME.out.arriba_cytobands,
            PREPARE_GENOME.out.arriba_domains,
            use_viral
        )
        ch_versions = ch_versions.mix(ARRIBA_WF.out.versions)
    }

    if (!run_star) {
        // reported above
    } else if (!params.run_rsem) {
        log.info "RSEM is off by default: switch it on with --run_rsem (needs --adapters none)."
    } else if (isSkipped("rsem")){
        log.info "Skipping RSEM as requested with --skip_tools."
    } else if (adapterClippingOn()) {
        log.warn "RSEM is not run although --run_rsem is set: STAR clips 3' adapters " +
                 "(${params.clip3pAdapterSeq_R1 ? '--clip3pAdapterSeq_R1/_R2' : '--adapters ' + params.adapters}). " +
                 "Clipped bases are soft clipped in STAR's transcriptome BAM (e.g. CIGAR 149M1S), and RSEM " +
                 "rejects soft-clipped alignments ('RSEM currently does not support gapped alignments'). " +
                 "To run RSEM, switch adapter clipping off with --adapters none (and no --clip3pAdapterSeq_R1/_R2)."
    }
    else
    {
        // RSEM with the detected strandedness (unstranded when not detected or undetermined)
        ch_rsem_input = ch_transcript_bam
            .map { meta, bam -> [ meta.id, meta, bam ] }
            .join(ch_strandedness, remainder: true)
            // remainder: a detection without a transcriptome BAM is [ id, null, call ]
            .filter { row -> row[1] instanceof Map }
            .map { row ->
                def detected = row.size() > 3 ? row[3] : null
                [ row[1] + [ strandedness: detected in [ 'forward', 'reverse' ] ? detected : 'unstranded' ], row[2] ]
            }
        RSEM_WF(
            ch_rsem_input,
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
            ch_fastq_reads,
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
            ch_fastq_reads,
            gencode_exclude_ch,
            gencode_gtf_ch,
            kallisto_ch,
            ch_strandedness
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
            name:  'rnaseqprofiling_software_'  + 'mqc_'  + 'versions.yml',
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
