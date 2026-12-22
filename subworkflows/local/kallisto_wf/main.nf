//
// RUN_KALLISTO
//
// Kallisto quantification as in DKFZ-ODCF/RNAseqWorkflow: one run per requested library type
// (--run_kallisto unstranded,forward,reverse -> kallisto_un / kallisto_fr / kallisto_rf) with
// 100 bootstraps, followed by TPM rescaling without chrX/Y/M and rRNA genes.
// 'auto' (the default) runs once with the strandedness detected from the STAR alignment
// (RSeQC infer_experiment by RustQC), into the folder of that library type; it waits for the
// detection. Undetermined, or no detection (STAR, qc or rustqc skipped): unstranded.
// Single-end samples are quantified only when --kallisto_fragment_length/_sd are given
// (the original skipped Kallisto for single-end data).
//

include { KALLISTO_QUANT   } from '../../../modules/nf-core/kallisto/quant/main'
include { KALLISTO_RESCALE } from '../../../modules/local/kallisto_rescale/main'

workflow KALLISTO_WF {
    take:
    reads               // channel: [ val(meta), reads ]
    gencode_exclude_ch  // channel: [ val(meta), gtf ]
    annotation_gtf      // channel: [ val(meta), gtf ]
    kallisto_index      // channel: [ val(meta), index ]  given or built by PREPARE_GENOME
    strandedness        // channel: [ id, strandedness ]  detected library type (empty if not detected)

    main:

    versions = channel.empty()
    multiqc_files = channel.empty()

    def all_modes = params.run_kallisto ? params.run_kallisto.toString().tokenize(',')*.trim().unique() : []
    def modes = all_modes - [ 'auto' ]
    def run_auto = 'auto' in all_modes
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

    ch_kallisto_fixed = ch_kallisto_reads
        .flatMap { meta, fastqs ->
            modes.collect { mode ->
                [ meta + [ id: "${meta.id}_${mode}", sample_id: meta.id, strandedness: mode, kallisto_mode: mode ], fastqs ]
            }
        }

    // 'auto': the detected library type; skipped when the same type is also requested explicitly
    ch_kallisto_auto = run_auto
        ? ch_kallisto_reads
            .map { meta, fastqs -> [ meta.id, meta, fastqs ] }
            .join(strandedness, remainder: true)
            // remainder: a detection without reads is [ id, null, call ]; reads without one end in null
            .filter { row -> row[1] instanceof Map }
            .map { row ->
                def meta = row[1]
                def fastqs = row[2]
                def detected = row.size() > 3 ? row[3] : null
                def mode = detected in [ 'forward', 'reverse' ] ? detected : 'unstranded'
                [ meta + [ id: "${meta.id}_${mode}", sample_id: meta.id, strandedness: mode, kallisto_mode: mode ], fastqs ]
            }
            .filter { meta, _fastqs -> !(meta.kallisto_mode in modes) }
        : channel.empty()

    ch_kallisto_scatter = ch_kallisto_fixed.mix(ch_kallisto_auto)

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
