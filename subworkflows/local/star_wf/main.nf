//
// RUN_STAR
//
// 2-pass STAR alignment as in DKFZ-ODCF/RNAseqWorkflow (rnaseq_processing.sh):
//   - coordinate sorted alignment          -> duplicate marked, indexed  : <id>_STAR.Aligned.sortedByCoord.out_markdup.bam
//   - chimeric alignments (SeparateSAMold) -> sorted, dup marked, indexed : <id>_STAR.Chimeric.out_sorted_markdup.bam
//   - Chimeric.out.junction, SJ.out.tab and STAR logs are kept
//   - md5 checksums for both BAM files, sambamba flagstat for the main BAM
// The unsorted BAM (Qualimap) and the transcriptome BAM (RSEM) are emitted but not published,
// like the original cleanup step removed the intermediate STAR outputs.
//

include { STAR_ALIGN                            } from '../../../modules/nf-core/star/align/main'
include { STAR_GENOMEGENERATE                   } from '../../../modules/nf-core/star/genomegenerate/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_CHIMERIC } from '../../../modules/nf-core/samtools/sort/main'
include { SAMBAMBA_MARKDUP                      } from '../../../modules/nf-core/sambamba/markdup/main'
include { SAMBAMBA_MARKDUP as SAMBAMBA_MARKDUP_CHIMERIC } from '../../../modules/nf-core/sambamba/markdup/main'
include { SAMBAMBA_FLAGSTAT                     } from '../../../modules/nf-core/sambamba/flagstat/main'
include { MD5SUM                                } from '../../../modules/nf-core/md5sum/main'
include { readLengthFromFastq                   } from '../utils_nfcore_dkfz_rnaseq_pipeline'

workflow STAR_WF {
    take:
    samplesheet     // channel: [ val(meta), reads ]
    star            // channel: [ val(meta), star_index ]
    fasta           // channel: [ val(meta), fasta ]
    gtf             // channel: [ val(meta), gtf ]

    main:

    versions = channel.empty()
    multiqc_files = channel.empty()

    // A STAR index is tied to the STAR version that built it (indices from iGenomes are
    // older than STAR 2.7.10): build one from --fasta/--gtf unless an index is given.
    if (!params.star || params.generate_star_index) {
        // --sjdbOverhang: given value, or (longest read - 1) sampled from the first reads of every sample
        if (params.sjdbOverhang) {
            ch_sjdb_overhang = channel.value(params.sjdbOverhang as int)
        } else {
            ch_sjdb_overhang = samplesheet
                .map { _meta, reads -> readLengthFromFastq([ reads ].flatten()[0]) }
                .max()
                .map { read_length ->
                    if (!read_length) {
                        log.warn "STAR index: could not determine the read length, using --sjdbOverhang 100."
                        return 100
                    }
                    def overhang = Math.max(read_length - 1, 1)
                    log.info "STAR index: --sjdbOverhang ${overhang} (longest sampled read: ${read_length} bp)"
                    overhang
                }
        }
        STAR_GENOMEGENERATE (
            fasta.combine(ch_sjdb_overhang).map { meta, fa, overhang -> [ meta + [ sjdb_overhang: overhang ], fa ] },
            gtf
        )
        star = STAR_GENOMEGENERATE.out.index.collect()
    }

    // The index already contains the annotation: no on-the-fly junction insertion,
    // as in the original (--sjdbGTFfile was only used when generating the index).
    STAR_ALIGN (
        samplesheet,
        star,
        gtf,
        true,
        params.seq_platform,
        params.seq_center
    )
    versions      = versions.mix(STAR_ALIGN.out.versions)
    multiqc_files = multiqc_files.mix(STAR_ALIGN.out.log_final)

    //
    // Main alignment: mark duplicates on the coordinate-sorted BAM
    //
    SAMBAMBA_MARKDUP(
        STAR_ALIGN.out.bam_sorted_aligned
    )
    versions = versions.mix(SAMBAMBA_MARKDUP.out.versions)
    ch_mdup_bam = SAMBAMBA_MARKDUP.out.bam.join(SAMBAMBA_MARKDUP.out.bai)

    SAMBAMBA_FLAGSTAT(
        SAMBAMBA_MARKDUP.out.bam
    )
    versions      = versions.mix(SAMBAMBA_FLAGSTAT.out.versions)
    multiqc_files = multiqc_files.mix(SAMBAMBA_FLAGSTAT.out.stats)

    //
    // Chimeric alignments: sort, mark duplicates, index (input of the integrated Arriba mode)
    //
    SAMTOOLS_SORT_CHIMERIC(
        STAR_ALIGN.out.sam,
        fasta,
        "bai"
    )

    SAMBAMBA_MARKDUP_CHIMERIC(
        SAMTOOLS_SORT_CHIMERIC.out.bam
    )
    versions = versions.mix(SAMBAMBA_MARKDUP_CHIMERIC.out.versions)
    ch_chimeric_mdup_bam = SAMBAMBA_MARKDUP_CHIMERIC.out.bam.join(SAMBAMBA_MARKDUP_CHIMERIC.out.bai)

    //
    // md5 checksums of the final BAM files
    //
    MD5SUM(
        SAMBAMBA_MARKDUP.out.bam
            .mix(SAMBAMBA_MARKDUP_CHIMERIC.out.bam),
        true
    )

    emit:
    versions
    multiqc_files
    ch_star_sorted_mkdup_bam = ch_mdup_bam                  // channel: [ val(meta), bam, bai ]
    ch_chimeric_mkdup_bam    = ch_chimeric_mdup_bam         // channel: [ val(meta), bam, bai ]
    ch_star_unsorted_bam     = STAR_ALIGN.out.bam_unsorted  // channel: [ val(meta), bam ]
    ch_star_transcripts      = STAR_ALIGN.out.bam_transcript // channel: [ val(meta), bam ]
    chimera_sam              = STAR_ALIGN.out.sam           // channel: [ val(meta), sam ]
    chimeric_junction        = STAR_ALIGN.out.chimeric_junction // channel: [ val(meta), junction ]
    flagstat                 = SAMBAMBA_FLAGSTAT.out.stats  // channel: [ val(meta), txt ]
    index                    = star                         // channel: [ val(meta), index ]
}
