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
// BAMs aligned with STAR that are given in the samplesheet (--bam_input aligned) skip the
// alignment: they are sorted and duplicate marked again like a new STAR alignment.
//

include { STAR_ALIGN                            } from '../../../modules/nf-core/star/align/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_CHIMERIC } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_ALIGNED  } from '../../../modules/nf-core/samtools/sort/main'
include { SAMBAMBA_MARKDUP                      } from '../../../modules/nf-core/sambamba/markdup/main'
include { SAMBAMBA_MARKDUP as SAMBAMBA_MARKDUP_CHIMERIC } from '../../../modules/nf-core/sambamba/markdup/main'
include { SAMBAMBA_FLAGSTAT                     } from '../../../modules/nf-core/sambamba/flagstat/main'
include { MD5SUM                                } from '../../../modules/nf-core/md5sum/main'

workflow STAR_WF {
    take:
    samplesheet     // channel: [ val(meta), reads ]
    aligned_bams    // channel: [ val(meta), bam ]  STAR BAMs from the samplesheet (no alignment)
    star            // channel: [ val(meta), star_index ]  given or built by PREPARE_GENOME
    fasta           // channel: [ val(meta), fasta ]
    gtf             // channel: [ val(meta), gtf ]

    main:

    versions = channel.empty()
    multiqc_files = channel.empty()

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
    SAMTOOLS_SORT_ALIGNED(
        aligned_bams,
        fasta,
        "bai"
    )

    SAMBAMBA_MARKDUP(
        STAR_ALIGN.out.bam_sorted_aligned.mix(SAMTOOLS_SORT_ALIGNED.out.bam)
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
