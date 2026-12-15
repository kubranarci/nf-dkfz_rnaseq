//
// PREPARE_GENOME
//
// Resolves every reference file the pipeline needs. Files given as parameters are used as they are;
// missing ones are derived from --fasta and --gtf, replacing the manual
// prepare_reference_data/prepare_gencode_annotation.sh step of DKFZ-ODCF/RNAseqWorkflow and the
// reference download of DKFZ-ODCF/nf-arriba (missing Arriba database files, viral genomes).
// Derived files are published to <outdir>/genome so they can be passed back in on later runs.
//

include { GUNZIP as GUNZIP_GTF    } from '../../../modules/nf-core/gunzip/main'
include { SAMTOOLS_FAIDX          } from '../../../modules/nf-core/samtools/faidx/main'
include { GFFREAD                 } from '../../../modules/nf-core/gffread/main'
include { GTF_EXCLUDE             } from '../../../modules/local/gtf_exclude/main'
include { GTF_COLLAPSE            } from '../../../modules/local/gtf_collapse/main'
include { DEXSEQ_ANNOTATION       } from '../../../modules/local/dexseq_annotation/main'
include { ARRIBA_REFERENCES       } from '../arriba_references/main'
include { isSkipped               } from '../utils_nfcore_dkfz_rnaseq_pipeline'

workflow PREPARE_GENOME {

    main:

    //
    // FASTA + index
    //
    if (!params.fasta) {
        error("Please provide a reference genome with --fasta or --genome.")
    }
    ch_fasta = channel.value(fileWithMeta(params.fasta))

    if (params.fai) {
        ch_fai = channel.value(fileWithMeta(params.fai))
    } else {
        SAMTOOLS_FAIDX(
            ch_fasta.map { meta, fasta -> [ meta, fasta, [] ] },
            false
        )
        ch_fai = SAMTOOLS_FAIDX.out.fai.collect()
    }

    //
    // GTF used for the STAR index / RSEM (params.gtf) and GENCODE annotation used for
    // counting and QC (params.gencode_gtf, defaults to params.gtf as in the original
    // workflow, where both were GENE_MODELS).
    //
    if (!params.gtf) {
        error("Please provide a gene annotation with --gtf or --genome.")
    }
    ch_gtf = channel.value(fileWithMeta(params.gtf))
    if (params.gtf.toString().endsWith('.gz')) {
        GUNZIP_GTF(ch_gtf)
        ch_gtf = GUNZIP_GTF.out.gunzip.collect()
    }
    ch_annotation_gtf = params.gencode_gtf ? channel.value(fileWithMeta(params.gencode_gtf)) : ch_gtf

    //
    // Gene models excluded from library size estimation (chrX, chrY, chrM and rRNA genes)
    //
    def star_runs    = !isSkipped('star')
    def need_exclude = (star_runs && (!isSkipped('featurecounts') || !isSkipped('dexseq'))) || !isSkipped('kallisto')
    ch_exclude_gtf = channel.empty()
    if (params.gencode_exclude) {
        ch_exclude_gtf = channel.value(fileWithMeta(params.gencode_exclude))
    } else if (need_exclude) {
        GTF_EXCLUDE(ch_annotation_gtf)
        ch_exclude_gtf = GTF_EXCLUDE.out.gtf.collect()
    }

    //
    // Flattened exonic parts for DEXSeq-style exon counting
    //
    ch_dexseq_gff = channel.empty()
    if (params.gencode_dexseq) {
        ch_dexseq_gff = channel.value(fileWithMeta(params.gencode_dexseq))
    } else if (star_runs && !isSkipped('dexseq')) {
        DEXSEQ_ANNOTATION(ch_annotation_gtf)
        ch_dexseq_gff = DEXSEQ_ANNOTATION.out.gff.collect()
    }

    //
    // Collapsed gene model for RNA-SeQC 2
    //
    ch_rnaseqc_gtf = channel.empty()
    if (params.rnaseqc_gtf) {
        ch_rnaseqc_gtf = channel.value(fileWithMeta(params.rnaseqc_gtf))
    } else if (star_runs && !isSkipped('qc') && !isSkipped('rnaseqc')) {
        GTF_COLLAPSE(ch_annotation_gtf)
        ch_rnaseqc_gtf = GTF_COLLAPSE.out.gtf.collect()
    }

    //
    // Transcript sequences (Salmon index)
    //
    ch_transcript_fasta = channel.empty()
    if (params.transcriptome) {
        ch_transcript_fasta = channel.value(fileWithMeta(params.transcriptome))
    } else if ((!isSkipped('salmon') && !params.salmon_index) || (!isSkipped('kallisto') && !params.kallisto_index)) {
        GFFREAD(
            ch_annotation_gtf,
            ch_fasta.map { _meta, fasta -> fasta }
        )
        ch_transcript_fasta = GFFREAD.out.gffread_fasta.collect()
    }

    //
    // Arriba database files (blacklist, known fusions, protein domains, cytobands) and, for the
    // standalone mode with viral contigs, the RefSeq viral genomes
    //
    ch_arriba_blacklist = channel.value([])
    ch_arriba_known     = channel.value([])
    ch_arriba_domains   = channel.value([])
    ch_arriba_cytobands = channel.value([])
    ch_viral_fasta      = channel.empty()
    if (!isSkipped('arriba')) {
        def arriba_viral = params.arriba_mode == 'standalone' && params.viral_contigs instanceof CharSequence && params.viral_contigs.toString().trim()
        ARRIBA_REFERENCES(
            arriba_viral && !params.fasta_with_virus
        )
        ch_arriba_blacklist = ARRIBA_REFERENCES.out.blacklist
        ch_arriba_known     = ARRIBA_REFERENCES.out.known_fusions
        ch_arriba_domains   = ARRIBA_REFERENCES.out.protein_domains
        ch_arriba_cytobands = ARRIBA_REFERENCES.out.cytobands
        ch_viral_fasta      = ARRIBA_REFERENCES.out.viral_fasta
    }

    emit:
    fasta            = ch_fasta             // channel: [ val(meta), fasta ]
    fai              = ch_fai               // channel: [ val(meta), fai ]
    gtf              = ch_gtf               // channel: [ val(meta), gtf ]   STAR index / RSEM
    annotation_gtf   = ch_annotation_gtf    // channel: [ val(meta), gtf ]   counting / QC
    exclude_gtf      = ch_exclude_gtf       // channel: [ val(meta), gtf ]
    dexseq_gff       = ch_dexseq_gff        // channel: [ val(meta), gff ]
    rnaseqc_gtf      = ch_rnaseqc_gtf       // channel: [ val(meta), gtf ]
    transcript_fasta = ch_transcript_fasta  // channel: [ val(meta), fasta ]
    arriba_blacklist = ch_arriba_blacklist  // channel: path or []
    arriba_known     = ch_arriba_known      // channel: path or []
    arriba_domains   = ch_arriba_domains    // channel: path or []
    arriba_cytobands = ch_arriba_cytobands  // channel: path or []
    viral_fasta      = ch_viral_fasta       // channel: [ val(meta), fasta ] RefSeq viral genomes
}

//
// [ [id: simple name], file ] for a reference file given as a parameter
//
def fileWithMeta(path_string) {
    def f = file(path_string, checkIfExists: true)
    return [ [ id: f.getSimpleName() ], f ]
}
