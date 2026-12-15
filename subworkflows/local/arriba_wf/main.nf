//
// ARRIBA_WF
//
// Fusion calling with Arriba in one of two modes (--arriba_mode):
//
//   integrated  DKFZ-ODCF/RNAseqWorkflow: Arriba on the main STAR alignment
//               (-x and -c: the duplicate marked main and chimeric BAMs of STAR_WF). No extra alignment.
//   standalone  DKFZ-ODCF/nf-arriba: Arriba on its own STAR alignment (STAR_ARRIBA_WF),
//               optionally with viral genomes (virus expression + viral alignments).
//
// Both: known fusions (-k/-t), blacklist (-b), protein domains (-p), optional SOPHIA SVs (-d),
// fusion-supporting alignments and fusion plots (draw_fusions.R with alignments, cytobands,
// protein domains).
//

include { ARRIBA_ARRIBA            } from '../../../modules/local/arriba/arriba/main'
include { ARRIBA_VISUALISATION     } from '../../../modules/local/arriba/visualisation/main'
include { SAMTOOLS_SORT            } from '../../../modules/nf-core/samtools/sort/main'
include { ARRIBA_SOPHIA_SVS        } from '../../../modules/local/arriba/sophia_svs/main'
include { ARRIBA_QUANTIFY_VIRUS    } from '../../../modules/local/arriba/quantify_virus/main'
include { ARRIBA_VIRAL_ALIGNMENTS  } from '../../../modules/local/arriba/viral_alignments/main'
include { ARRIBA_FUSION_ALIGNMENTS } from '../../../modules/local/arriba/fusion_alignments/main'

workflow ARRIBA_WF {
    take:
    alignments          // channel: integrated: [ val(meta), bam, bai, chimeric_bam ]  standalone: [ val(meta), unsorted_bam ]
    fasta               // channel: [ val(meta), fasta ]  reference of the alignments
    gtf                 // channel: [ val(meta), gtf ]
    blacklist           // channel: path or []
    known_fusions       // channel: path or []
    cytobands           // channel: path or []
    protein_domains     // channel: path or []
    mode                // string : 'integrated' or 'standalone'
    use_viral           // boolean: viral contigs in the reference (standalone only)

    main:

    versions = channel.empty()
    multiqc_files = channel.empty()

    //
    // Alignments: [ meta, bam, bai, chimeric or [] ]
    //
    if (mode == 'standalone') {
        SAMTOOLS_SORT(
            alignments,
            fasta,
            'bai'
        )
        ch_alignments = SAMTOOLS_SORT.out.bam
            .join(SAMTOOLS_SORT.out.bai)
            .map { meta, bam, bai -> [ meta, bam, bai, [] ] }
    } else {
        ch_alignments = alignments
    }

    //
    // Optional SOPHIA structural variants (samplesheet column 'sophia_svs')
    //
    ARRIBA_SOPHIA_SVS(
        ch_alignments
            .filter { meta, _bam, _bai, _chim -> meta.sophia_svs }
            .map { meta, _bam, _bai, _chim -> [ meta, file(meta.sophia_svs, checkIfExists: true) ] }
    )

    ch_arriba_input = ch_alignments
        .map { meta, bam, bai, chim -> [ meta.id, meta, bam, bai, chim ] }
        .join(ARRIBA_SOPHIA_SVS.out.svs.map { meta, svs -> [ meta.id, svs ] }, remainder: true)
        .filter { _id, meta, _bam, _bai, _chim, _svs -> meta != null }
        .map { _id, meta, bam, bai, chim, svs -> [ meta, bam, bai, chim, svs ?: [] ] }

    ARRIBA_ARRIBA (
        ch_arriba_input,
        fasta,
        gtf,
        blacklist,
        known_fusions,
        protein_domains
    )
    versions = versions.mix(ARRIBA_ARRIBA.out.versions)

    ch_bam = ch_alignments.map { meta, bam, bai, _chim -> [ meta, bam, bai ] }

    //
    // Viral expression and alignments (nf-arriba)
    //
    if (mode == 'standalone' && use_viral) {
        ARRIBA_QUANTIFY_VIRUS(
            ch_bam,
            params.viral_contigs
        )
        versions = versions.mix(ARRIBA_QUANTIFY_VIRUS.out.versions)

        ARRIBA_VIRAL_ALIGNMENTS(
            ch_bam,
            params.viral_contigs
        )
        versions = versions.mix(ARRIBA_VIRAL_ALIGNMENTS.out.versions)
    }

    //
    // Fusion-supporting alignments and fusion plots, from the full alignment
    //
    ARRIBA_FUSION_ALIGNMENTS(
        ch_bam.join(ARRIBA_ARRIBA.out.fusions)
    )
    versions = versions.mix(ARRIBA_FUSION_ALIGNMENTS.out.versions)

    ARRIBA_VISUALISATION(
        ch_bam.join(ARRIBA_ARRIBA.out.fusions),
        gtf,
        protein_domains.map { f -> [ [ id: 'protein_domains' ], f ] },
        cytobands.map { f -> [ [ id: 'cytobands' ], f ] }
    )

    emit:
    versions
    multiqc_files
    fusions   = ARRIBA_ARRIBA.out.fusions        // channel: [ val(meta), tsv ]
    discarded = ARRIBA_ARRIBA.out.fusions_fail   // channel: [ val(meta), tsv ]
    plots     = ARRIBA_VISUALISATION.out.pdf     // channel: [ val(meta), pdf ]
}
