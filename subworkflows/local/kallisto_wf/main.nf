//
// RUN_KALLISTO
//
// Kallisto quantification as in DKFZ-ODCF/RNAseqWorkflow: one run per requested library type
// (--run_kallisto unstranded,forward,reverse -> kallisto_un / kallisto_fr / kallisto_rf) with
// 100 bootstraps, followed by TPM rescaling without chrX/Y/M and rRNA genes.
// Single-end samples are quantified only when --kallisto_fragment_length/_sd are given
// (the original skipped Kallisto for single-end data).
//

include { KALLISTO_INDEX   } from '../../../modules/nf-core/kallisto/index/main'
include { KALLISTO_QUANT   } from '../../../modules/nf-core/kallisto/quant/main'
include { KALLISTO_RESCALE } from '../../../modules/local/kallisto_rescale/main'

workflow KALLISTO_WF {
    take:
    reads               // channel: [ val(meta), reads ]
    strandedness        // channel: [ id, strandedness ] used for the 'auto' run
    transcript_fasta    // channel: [ val(meta), fasta ]  used to build the index if none is given
    gencode_exclude_ch  // channel: [ val(meta), gtf ]
    annotation_gtf      // channel: [ val(meta), gtf ]
    kallisto_index      // channel: [ val(meta), index ] (empty: build)

    main:

    versions = channel.empty()
    multiqc_files = channel.empty()

    if (!params.kallisto_index) {
        KALLISTO_INDEX (
            transcript_fasta
        )
        kallisto_index = KALLISTO_INDEX.out.index.collect()
    }

    def modes = params.run_kallisto ? params.run_kallisto.toString().tokenize(',')*.trim().unique() : []
    def has_fragment_length = params.kallisto_fragment_length && params.kallisto_fragment_length_sd

    ch_reads = reads.branch { meta, _reads ->
        single_end: meta.single_end
        paired_end: true
    }
    ch_reads.single_end
        .filter { _meta, _reads -> !has_fragment_length }
        .subscribe { meta, _reads ->
            log.warn "Kallisto skipped for single-end sample ${meta.id}: set --kallisto_fragment_length and --kallisto_fragment_length_sd to quantify it."
        }

    ch_kallisto_reads = ch_reads.paired_end
        .mix(ch_reads.single_end.filter { _meta, _reads -> has_fragment_length })

    // 'auto': the sample's (inferred or samplesheet) strandedness. Duplicates with an
    // explicitly requested mode are dropped.
    def explicit_modes = modes - [ 'auto' ]
    ch_auto_reads = channel.empty()
    if ('auto' in modes) {
        ch_auto_reads = ch_kallisto_reads
            .map { meta, fastqs -> [ meta.id, meta, fastqs ] }
            .join(strandedness)
            .filter { _id, _meta, _fastqs, mode -> !(mode in explicit_modes) }
            .map { _id, meta, fastqs, mode -> [ meta, fastqs, mode ] }
    }

    ch_kallisto_scatter = ch_kallisto_reads
        .flatMap { meta, fastqs -> explicit_modes.collect { mode -> [ meta, fastqs, mode ] } }
        .mix(ch_auto_reads)
        .map { meta, fastqs, mode ->
            [ meta + [ id: "${meta.id}_${mode}", sample_id: meta.id, strandedness: mode, kallisto_mode: mode ], fastqs ]
        }

    KALLISTO_QUANT(
        ch_kallisto_scatter,
        kallisto_index,
        [],
        [],
        params.kallisto_fragment_length ?: '',
        params.kallisto_fragment_length_sd ?: ''
    )
    versions      = versions.mix(KALLISTO_QUANT.out.versions)
    multiqc_files = multiqc_files.mix(KALLISTO_QUANT.out.log)

    KALLISTO_RESCALE(
        KALLISTO_QUANT.out.results,
        gencode_exclude_ch,
        annotation_gtf
    )
    versions = versions.mix(KALLISTO_RESCALE.out.versions)

    emit:
    versions
    multiqc_files
    results  = KALLISTO_QUANT.out.results     // channel: [ val(meta), dir ]
    rescaled = KALLISTO_RESCALE.out.rescaled  // channel: [ val(meta), tsv ]
}
