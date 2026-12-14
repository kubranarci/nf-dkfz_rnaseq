//
// RUN_FEATURECOUNTS
//
// Gene (mode 'gene') or DEXSeq exonic-part (mode 'exon') counting as in DKFZ-ODCF/RNAseqWorkflow:
// featureCounts runs once per strand setting (-s 0/1/2) and the three count files are handed,
// in exactly that order, to the DKFZ FPKM/TPM script, which writes the
// *_unstranded / *_stranded / *_reverse_stranded columns.
//

include { SUBREAD_FEATURECOUNTS  } from '../../../modules/nf-core/subread/featurecounts/main'
include { FKPM_CALCULATOR        } from '../../../modules/local/fkpm_calculator/main'
include { FKPM_CALCULATOR_DEXSEQ } from '../../../modules/local/fkpm_calculator_dexseq/main'

// featureCounts -s value -> strandedness string understood by the nf-core module
def strandModes() {
    return [ 0: 'unstranded', 1: 'forward', 2: 'reverse' ]
}

workflow FEATURECOUNTS_WF {
    take:
    mkdup_bam           // channel: [ val(meta), bam, bai ]
    gencode_gtf_ch      // channel: [ val(meta), gtf ]   gene models (lengths for FPKM/TPM)
    count_annotation    // channel: [ val(meta), gtf/gff ]   annotation counted against
    gencode_exclude_ch  // channel: [ val(meta), gtf ]   genes left out of the library size
    mode                // string : 'gene' or 'exon'

    main:

    versions = channel.empty()
    multiqc_files = channel.empty()

    // Scatter: one featureCounts job per strand setting. 'strandedness' must be the string the
    // module checks for ('forward'/'reverse'); integers silently fall back to -s 0.
    ch_featurecounts_scatter = mkdup_bam.flatMap { meta, bam, bai ->
        strandModes().collect { s, strandedness ->
            [ meta + [ id: "${meta.id}_s${s}", original_id: meta.id, strand_index: s, strandedness: strandedness ], bam, bai ]
        }
    }

    SUBREAD_FEATURECOUNTS(
        ch_featurecounts_scatter,
        count_annotation
    )
    versions = versions.mix(SUBREAD_FEATURECOUNTS.out.versions)
    multiqc_files = multiqc_files.mix(SUBREAD_FEATURECOUNTS.out.summary)

    // Gather: restore the sample meta and order the files s0, s1, s2. groupTuple keeps
    // the order in which the jobs finished, which is random, so sort explicitly.
    ch_gathered = SUBREAD_FEATURECOUNTS.out.counts
        .join(SUBREAD_FEATURECOUNTS.out.summary)
        .map { meta, counts, summary ->
            def sample_meta = meta + [ id: meta.original_id ]
            sample_meta.remove('original_id')
            sample_meta.remove('strand_index')
            sample_meta.remove('strandedness')
            [ groupKey(sample_meta, strandModes().size()), meta.strand_index, counts, summary ]
        }
        .groupTuple()
        .map { meta, indices, counts, summaries ->
            def order = (0..<indices.size()).toList().sort { i -> indices[i] }
            [ meta.target, order.collect { i -> counts[i] }, order.collect { i -> summaries[i] } ]
        }

    ch_counts    = ch_gathered.map { meta, counts, _summaries -> [ meta, counts ] }
    ch_summaries = ch_gathered.map { meta, _counts, summaries -> [ meta, summaries ] }

    if (mode == 'exon') {
        FKPM_CALCULATOR_DEXSEQ(
            ch_counts,
            ch_summaries,
            gencode_gtf_ch,
            gencode_exclude_ch
        )
        versions = versions.mix(FKPM_CALCULATOR_DEXSEQ.out.versions)
        fpkm_tpm = FKPM_CALCULATOR_DEXSEQ.out.fpkm_tpm
    } else {
        FKPM_CALCULATOR(
            ch_counts,
            ch_summaries,
            gencode_gtf_ch,
            gencode_exclude_ch
        )
        versions = versions.mix(FKPM_CALCULATOR.out.versions)
        fpkm_tpm = FKPM_CALCULATOR.out.fpkm_tpm
    }

    emit:
    versions
    multiqc_files
    fpkm_tpm      // channel: [ val(meta), tsv ]
}
