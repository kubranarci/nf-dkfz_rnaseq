//
// BAM_TO_FASTQ
//
// Samplesheet rows with a 'bam' instead of FASTQ files are converted back to FASTQ
// (samtools collate | samtools fastq) and then processed like any other sample, as
// DKFZ-ODCF/nf-arriba did for BAM input. Paired-/single-end is detected from the reads.
// Secondary and supplementary alignments are skipped by samtools fastq.
//

include { SAMTOOLS_COLLATEFASTQ } from '../../../modules/nf-core/samtools/collatefastq/main'
include { readLengthFromFastq   } from '../utils_nfcore_rnaseqprofiling_pipeline'

workflow BAM_TO_FASTQ {
    take:
    bams    // channel: [ val(meta), [ bam, ... ] ]  one BAM per samplesheet row of the sample

    main:

    ch_per_bam = bams.flatMap { meta, files ->
        files.withIndex().collect { bam, idx ->
            [ meta + [ id: "${meta.id}_bam${idx + 1}", sample_id: meta.id, bam_index: idx, n_bams: files.size(), single_end: false ], bam ]
        }
    }

    SAMTOOLS_COLLATEFASTQ(
        ch_per_bam,
        [ [], [], [] ],
        false
    )

    // reads flagged READ1/READ2 -> paired-end; otherwise everything is in *_other.fq.gz -> single-end
    ch_converted = SAMTOOLS_COLLATEFASTQ.out.fastq
        .join(SAMTOOLS_COLLATEFASTQ.out.fastq_other)
        .map { meta, paired, other ->
            def is_paired = readLengthFromFastq(paired[0]) > 0
            [ meta, !is_paired, is_paired ? paired : [ other ] ]
        }

    ch_reads = ch_converted
        .map { meta, single_end, fastqs ->
            def sample_meta = meta + [ id: meta.sample_id ]
            [ groupKey(sample_meta.findAll { k, _v -> !(k in ['sample_id', 'bam_index', 'n_bams', 'single_end']) }, meta.n_bams), meta.bam_index, single_end, fastqs ]
        }
        .groupTuple()
        .map { key, indices, single_ends, fastqs ->
            if (single_ends.unique().size() > 1) {
                error("BAM files of sample ${key.target.id} mix single-end and paired-end reads.")
            }
            def order = (0..<indices.size()).toList().sort { i -> indices[i] }
            [ key.target + [ single_end: single_ends[0] ], order.collect { i -> fastqs[i] }.flatten() ]
        }

    emit:
    reads = ch_reads   // channel: [ val(meta), [ fastq, ... ] ]  same layout as FASTQ samples
}
