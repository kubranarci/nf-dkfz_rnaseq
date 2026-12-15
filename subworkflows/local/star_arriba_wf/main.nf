//
// STAR_ARRIBA_WF  (--arriba_mode standalone)
//
// Separate STAR alignment with the parameters recommended by Arriba, as in DKFZ-ODCF/nf-arriba:
// multimappers up to 50, chimeric alignments WithinBAM, optionally against genome + RefSeq viral
// genomes (viral detection). The main alignment cannot be reused because it keeps only
// unique alignments (--outFilterMultimapNmax 1).
//

include { STAR_ALIGN                           } from '../../../modules/nf-core/star/align/main'
include { STAR_GENOMEGENERATE                  } from '../../../modules/nf-core/star/genomegenerate/main'
include { FIND_CONCATENATE                     } from '../../../modules/nf-core/find/concatenate/main'
include { SAMTOOLS_VIEW                        } from '../../../modules/nf-core/samtools/view/main'

workflow STAR_ARRIBA_WF {
    take:
    reads             // channel: [ val(meta), reads ]
    star_arriba_index // channel: [ val(meta), index ] (empty: derive)
    main_star_index   // channel: [ val(meta), index ] index of the main alignment (reused without viral contigs)
    fasta             // channel: [ val(meta), fasta ]
    fasta_with_virus  // channel: [ val(meta), fasta ] (empty: derive)
    viral_fasta       // channel: [ val(meta), fasta ] RefSeq viral genomes
    gtf               // channel: [ val(meta), gtf ]
    use_viral         // boolean

    main:

    versions = channel.empty()
    multiqc_files = channel.empty()

    //
    // Reference: genome (+ viral genomes)
    //
    if (use_viral && !params.fasta_with_virus) {
        FIND_CONCATENATE(
            fasta.combine(viral_fasta).map { meta, genome_fa, _meta2, viral_fa -> [ meta, [ genome_fa, viral_fa ] ] }
        )
        fasta_with_virus = FIND_CONCATENATE.out.file_out.collect()
    } else if (!use_viral) {
        fasta_with_virus = fasta
    }

    //
    // STAR index
    //
    if (!params.star_arriba_index) {
        if (use_viral) {
            STAR_GENOMEGENERATE(
                fasta_with_virus,
                gtf
            )
            star_arriba_index = STAR_GENOMEGENERATE.out.index.collect()
        } else {
            star_arriba_index = main_star_index
        }
    }

    STAR_ALIGN (
        reads,
        star_arriba_index,
        gtf,
        true,
        params.seq_platform,
        params.seq_center
    )
    versions      = versions.mix(STAR_ALIGN.out.versions)
    multiqc_files = multiqc_files.mix(STAR_ALIGN.out.log_final)
    // '*d.out.bam' of the module may match more than the unsorted alignment: pick Aligned.out.bam
    ch_bam        = STAR_ALIGN.out.bam.map { meta, bams ->
        def all_bams = [ bams ].flatten()
        [ meta, all_bams.find { b -> b.name.endsWith('.Aligned.out.bam') } ?: all_bams[0] ]
    }

    //
    // Drop alignments to uninteresting viral contigs (e.g. PhiX / Coliphage spike-ins)
    //
    if (use_viral && params.ignore_viruses instanceof CharSequence && params.ignore_viruses.toString().trim()) {
        SAMTOOLS_VIEW(
            ch_bam.map { meta, bam -> [ meta, bam, [] ] },
            [ [], [], [] ],
            [],
            ""
        )
        ch_bam = SAMTOOLS_VIEW.out.bam
    }

    emit:
    versions
    multiqc_files
    bam              = ch_bam            // channel: [ val(meta), bam ] unsorted
    fasta_with_virus = fasta_with_virus  // channel: [ val(meta), fasta ] reference of the BAM
}
