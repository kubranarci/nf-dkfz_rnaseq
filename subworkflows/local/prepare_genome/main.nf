//
// PREPARE_GENOME
//
// The single place where reference files and indices are resolved or built.
//
//   --references build (default)  files that the enabled tools need and that are not given are
//                                 built from --fasta/--gtf and published to <outdir>/genome and
//                                 <outdir>/indexes
//   --references given            nothing is built: the run stops with the list of missing
//                                 parameters (production runs never rebuild references silently)
//
// Every run writes <outdir>/genome/references.yaml with the paths of all references used, to be
// passed to later runs with -params-file (or copied into an institutional profile).
//
// Replaces the manual prepare_reference_data/prepare_gencode_annotation.sh step of
// DKFZ-ODCF/RNAseqWorkflow and the reference download of DKFZ-ODCF/nf-arriba.
//

include { GUNZIP as GUNZIP_GTF                 } from '../../../modules/nf-core/gunzip/main'
include { SAMTOOLS_FAIDX                       } from '../../../modules/nf-core/samtools/faidx/main'
include { GFFREAD                              } from '../../../modules/nf-core/gffread/main'
include { GTF_EXCLUDE                          } from '../../../modules/local/gtf_exclude/main'
include { GTF_COLLAPSE                         } from '../../../modules/local/gtf_collapse/main'
include { DEXSEQ_ANNOTATION                    } from '../../../modules/local/dexseq_annotation/main'
include { STAR_GENOMEGENERATE                  } from '../../../modules/nf-core/star/genomegenerate/main'
include { STAR_GENOMEGENERATE as STAR_GENOMEGENERATE_ARRIBA } from '../../../modules/nf-core/star/genomegenerate/main'
include { SALMON_INDEX                         } from '../../../modules/nf-core/salmon/index/main'
include { KALLISTO_INDEX                       } from '../../../modules/nf-core/kallisto/index/main'
include { RSEM_PREPAREREFERENCE                } from '../../../modules/nf-core/rsem/preparereference/main'
include { FIND_CONCATENATE                     } from '../../../modules/nf-core/find/concatenate/main'
include { ARRIBA_REFERENCES                    } from '../arriba_references/main'
include { isSkipped; readLengthFromFastq; rsemEnabled } from '../utils_nfcore_rnaseqprofiling_pipeline'

workflow PREPARE_GENOME {

    take:
    reads    // channel: [ val(meta), reads ]  only used to derive --sjdbOverhang (may be empty)

    main:

    if (!params.fasta) {
        error("Please provide a reference genome with --fasta or --genome.")
    }
    if (!params.gtf) {
        error("Please provide a gene annotation with --gtf or --genome.")
    }

    //
    // What the enabled tools need
    //
    def need             = referencesNeeded()
    def missing          = need.findAll { key -> !referenceGiven(key) }
    if (params.references == 'given' && missing) {
        error("--references given: these references are needed by the enabled tools but not given:\n" +
              missing.collect { key -> "  --${key}" }.join('\n') +
              "\nGive them, or switch the tools off with --skip_tools.")
    }
    if (missing) {
        log.info "References that will be built (published to ${params.outdir}/genome and ${params.outdir}/indexes, " +
                 "listed in ${params.outdir}/genome/references.yaml for later runs): ${missing.join(', ')}"
    }
    def ch_references = channel.empty()   // [ param name, path ] for references.yaml

    //
    // FASTA + index
    //
    ch_fasta = channel.value(fileWithMeta(params.fasta))
    ch_references = ch_references.mix(channel.of([ 'fasta', params.fasta ]))

    if (('fai' in missing)) {
        SAMTOOLS_FAIDX(
            ch_fasta.map { meta, fasta -> [ meta, fasta, [] ] },
            false
        )
        ch_fai = SAMTOOLS_FAIDX.out.fai.collect()
        ch_references = ch_references.mix(ch_fai.map { _meta, f -> [ 'fai', publishedPath('genome', f) ] })
    } else {
        ch_fai = params.fai ? channel.value(fileWithMeta(params.fai)) : channel.empty()
        ch_references = params.fai ? ch_references.mix(channel.of([ 'fai', params.fai ])) : ch_references
    }

    //
    // GTF used for the STAR index / RSEM (params.gtf) and GENCODE annotation used for
    // counting and QC (params.gencode_gtf, defaults to params.gtf as in the original
    // workflow, where both were GENE_MODELS).
    //
    ch_gtf = channel.value(fileWithMeta(params.gtf))
    if (params.gtf.toString().endsWith('.gz')) {
        GUNZIP_GTF(ch_gtf)
        ch_gtf = GUNZIP_GTF.out.gunzip.collect()
        ch_references = ch_references.mix(ch_gtf.map { _meta, f -> [ 'gtf', publishedPath('genome', f) ] })
    } else {
        ch_references = ch_references.mix(channel.of([ 'gtf', params.gtf ]))
    }
    ch_annotation_gtf = params.gencode_gtf ? channel.value(fileWithMeta(params.gencode_gtf)) : ch_gtf
    if (params.gencode_gtf) {
        ch_references = ch_references.mix(channel.of([ 'gencode_gtf', params.gencode_gtf ]))
    }

    //
    // Annotation derived files
    //
    ch_exclude_gtf = givenOrEmpty('gencode_exclude')
    if (('gencode_exclude' in missing)) {
        GTF_EXCLUDE(ch_annotation_gtf)
        ch_exclude_gtf = GTF_EXCLUDE.out.gtf.collect()
    }

    ch_dexseq_gff = givenOrEmpty('gencode_dexseq')
    if (('gencode_dexseq' in missing)) {
        DEXSEQ_ANNOTATION(ch_annotation_gtf)
        ch_dexseq_gff = DEXSEQ_ANNOTATION.out.gff.collect()
    }

    ch_rnaseqc_gtf = givenOrEmpty('rnaseqc_gtf')
    if (('rnaseqc_gtf' in missing)) {
        GTF_COLLAPSE(ch_annotation_gtf)
        ch_rnaseqc_gtf = GTF_COLLAPSE.out.gtf.collect()
    }

    ch_transcript_fasta = givenOrEmpty('transcriptome')
    if (('transcriptome' in missing)) {
        GFFREAD(
            ch_annotation_gtf,
            ch_fasta.map { _meta, fasta -> fasta }
        )
        ch_transcript_fasta = GFFREAD.out.gffread_fasta.collect()
    }

    ch_references = ch_references
        .mix(refEntry('gencode_exclude', ch_exclude_gtf, 'genome', need, missing))
        .mix(refEntry('gencode_dexseq', ch_dexseq_gff, 'genome', need, missing))
        .mix(refEntry('rnaseqc_gtf', ch_rnaseqc_gtf, 'genome', need, missing))
        .mix(refEntry('transcriptome', ch_transcript_fasta, 'genome', need, missing))

    //
    // STAR index of the main alignment
    // A STAR index is tied to the STAR version that built it (indices from iGenomes are
    // older than STAR 2.7.10): --generate_star_index rebuilds a given one.
    //
    ch_star_index = givenOrEmpty('star')
    if (('star' in missing)) {
        if (params.sjdbOverhang) {
            ch_sjdb_overhang = channel.value(params.sjdbOverhang as int)
        } else {
            // longest read - 1, sampled from the first reads of every sample
            ch_sjdb_overhang = reads
                .map { _meta, fastqs -> readLengthFromFastq([ fastqs ].flatten()[0]) }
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
        STAR_GENOMEGENERATE(
            ch_fasta.combine(ch_sjdb_overhang).map { meta, fa, overhang -> [ meta + [ sjdb_overhang: overhang ], fa ] },
            ch_gtf
        )
        ch_star_index = STAR_GENOMEGENERATE.out.index.collect()
        ch_references = ch_references.mix(
            ch_star_index.map { meta, idx -> [ 'star', publishedPath("indexes/star/${params.genome ?: meta.id}_${meta.sjdb_overhang}", idx) ] }
        )
    } else if ('star' in need) {
        ch_references = ch_references.mix(channel.of([ 'star', params.star ]))
    }

    //
    // Salmon, Kallisto, RSEM indices
    //
    ch_salmon_index = givenOrEmpty('salmon_index')
    if (('salmon_index' in missing)) {
        SALMON_INDEX(
            ch_fasta.map { _meta, f -> f },
            ch_transcript_fasta.map { _meta, f -> f }
        )
        ch_salmon_index = SALMON_INDEX.out.index.map { idx -> [ [ id: 'salmon' ], idx ] }.collect()
    }

    ch_kallisto_index = givenOrEmpty('kallisto_index')
    if (('kallisto_index' in missing)) {
        KALLISTO_INDEX(ch_transcript_fasta)
        ch_kallisto_index = KALLISTO_INDEX.out.index.collect()
    }

    ch_rsem_index = givenOrEmpty('rsem_index')
    if (('rsem_index' in missing)) {
        RSEM_PREPAREREFERENCE(
            ch_fasta.map { _meta, f -> f },
            ch_gtf.map { _meta, f -> f }
        )
        ch_rsem_index = RSEM_PREPAREREFERENCE.out.index.map { idx -> [ [ id: 'rsem' ], idx ] }.collect()
    }

    ch_references = ch_references
        .mix(refEntry('salmon_index', ch_salmon_index, 'indexes/salmon', need, missing))
        .mix(refEntry('kallisto_index', ch_kallisto_index, 'indexes/kallisto', need, missing))
        .mix(refEntry('rsem_index', ch_rsem_index, 'indexes/rsem', need, missing))

    //
    // Arriba: database files, genome + viral genomes, STAR index of the standalone alignment
    //
    def arriba_on        = 'arriba_blacklist' in need
    def arriba_viral     = arribaViral()
    ch_arriba_blacklist  = channel.value([])
    ch_arriba_known      = channel.value([])
    ch_arriba_domains    = channel.value([])
    ch_arriba_cytobands  = channel.value([])
    ch_fasta_with_virus  = arriba_viral ? givenOrEmpty('fasta_with_virus') : ch_fasta
    ch_star_arriba_index = givenOrEmpty('star_arriba_index')

    if (arriba_on) {
        ARRIBA_REFERENCES(
            ('fasta_with_virus' in missing)
        )
        ch_arriba_blacklist = ARRIBA_REFERENCES.out.blacklist
        ch_arriba_known     = ARRIBA_REFERENCES.out.known_fusions
        ch_arriba_domains   = ARRIBA_REFERENCES.out.protein_domains
        ch_arriba_cytobands = ARRIBA_REFERENCES.out.cytobands

        ch_references = ch_references
            .mix(refEntry('arriba_blacklist', ch_arriba_blacklist.map { f -> [ [:], f ] }, 'indexes/arriba', need, missing))
            .mix(refEntry('arriba_known_fusions', ch_arriba_known.map { f -> [ [:], f ] }, 'indexes/arriba', need, missing))
            .mix(refEntry('arriba_protein_domains', ch_arriba_domains.map { f -> [ [:], f ] }, 'indexes/arriba', need, missing))
            .mix(refEntry('arriba_cytobands', ch_arriba_cytobands.map { f -> [ [:], f ] }, 'indexes/arriba', need, missing))

        if (('fasta_with_virus' in missing)) {
            FIND_CONCATENATE(
                ch_fasta.combine(ARRIBA_REFERENCES.out.viral_fasta).map { meta, genome_fa, _meta2, viral_fa -> [ meta, [ genome_fa, viral_fa ] ] }
            )
            ch_fasta_with_virus = FIND_CONCATENATE.out.file_out.collect()
            ch_references = ch_references.mix(ch_fasta_with_virus.map { _meta, f -> [ 'fasta_with_virus', publishedPath('indexes/arriba', f) ] })
        } else if ('fasta_with_virus' in need) {
            ch_references = ch_references.mix(channel.of([ 'fasta_with_virus', params.fasta_with_virus ]))
        }

        if (('star_arriba_index' in missing)) {
            STAR_GENOMEGENERATE_ARRIBA(
                ch_fasta_with_virus.map { meta, fa -> [ meta + [ sjdb_overhang: params.sjdbOverhang ?: 100 ], fa ] },
                ch_gtf
            )
            ch_star_arriba_index = STAR_GENOMEGENERATE_ARRIBA.out.index.collect()
            ch_references = ch_references.mix(ch_star_arriba_index.map { _meta, idx -> [ 'star_arriba_index', publishedPath('indexes/star_arriba', idx) ] })
        } else if ('star_arriba_index' in need) {
            ch_references = ch_references.mix(channel.of([ 'star_arriba_index', params.star_arriba_index ]))
        }

        // without viral contigs the standalone alignment reuses the main STAR index
        if (params.arriba_mode == 'standalone' && !arriba_viral && !params.star_arriba_index) {
            ch_star_arriba_index = ch_star_index
        }
    }

    //
    // references.yaml: every reference used by this run, for -params-file
    //
    ch_references_yaml = ch_references
        .unique { entry -> entry[0] }
        .map { key, value -> "${key}: '${value}'" }
        .collectFile(
            name: 'references.yaml',
            storeDir: "${params.outdir}/genome",
            sort: true,
            newLine: true,
            seed: "# References of nf-rnaseqprofiling, written ${new Date().format('yyyy-MM-dd HH:mm')}.\n" +
                  "# Reuse with: -params-file references.yaml (add --references given to make sure nothing is rebuilt)."
        )

    emit:
    fasta             = ch_fasta              // channel: [ val(meta), fasta ]
    fai               = ch_fai                // channel: [ val(meta), fai ]
    gtf               = ch_gtf                // channel: [ val(meta), gtf ]   STAR index / RSEM
    annotation_gtf    = ch_annotation_gtf     // channel: [ val(meta), gtf ]   counting / QC
    exclude_gtf       = ch_exclude_gtf        // channel: [ val(meta), gtf ]
    dexseq_gff        = ch_dexseq_gff         // channel: [ val(meta), gff ]
    rnaseqc_gtf       = ch_rnaseqc_gtf        // channel: [ val(meta), gtf ]
    transcript_fasta  = ch_transcript_fasta   // channel: [ val(meta), fasta ]
    star_index        = ch_star_index         // channel: [ val(meta), dir ]
    salmon_index      = ch_salmon_index       // channel: [ val(meta), dir ]
    kallisto_index    = ch_kallisto_index     // channel: [ val(meta), index ]
    rsem_index        = ch_rsem_index         // channel: [ val(meta), dir ]
    arriba_blacklist  = ch_arriba_blacklist   // channel: path or []
    arriba_known      = ch_arriba_known       // channel: path or []
    arriba_domains    = ch_arriba_domains     // channel: path or []
    arriba_cytobands  = ch_arriba_cytobands   // channel: path or []
    fasta_with_virus  = ch_fasta_with_virus   // channel: [ val(meta), fasta ] reference of the standalone Arriba alignment
    star_arriba_index = ch_star_arriba_index  // channel: [ val(meta), dir ]
    references_yaml   = ch_references_yaml    // channel: path
}

//
// [ param, path ] entry of references.yaml: published path if built here, the parameter otherwise
//
def refEntry(String key, ch, String subdir, Collection need, Collection missing) {
    if (!(key in need)) {
        return channel.empty()
    }
    return ch.map { _meta, f -> [ key, (key in missing) ? publishedPath(subdir, f) : params[key] ] }
}

//
// Reference parameters the enabled tools need
//
def referencesNeeded() {
    def star     = !isSkipped('star')
    def needed   = [ 'fai' ]
    if (star) {
        needed << 'star'
        if (!isSkipped('featurecounts') || !isSkipped('dexseq')) { needed << 'gencode_exclude' }
        if (!isSkipped('dexseq'))                                 { needed << 'gencode_dexseq' }
        if (!isSkipped('qc') && !isSkipped('rnaseqc'))           { needed << 'rnaseqc_gtf' }
        if (rsemEnabled())                                        { needed << 'rsem_index' }
    }
    if (!isSkipped('kallisto')) { needed += [ 'gencode_exclude', 'kallisto_index' ] }
    if (!isSkipped('salmon'))   { needed += [ 'transcriptome', 'salmon_index' ] }
    if (!isSkipped('arriba') && (star || params.arriba_mode == 'standalone')) {
        needed += [ 'arriba_blacklist', 'arriba_known_fusions', 'arriba_protein_domains', 'arriba_cytobands' ]
        if (params.arriba_mode == 'standalone') {
            if (arribaViral()) {
                needed += [ 'fasta_with_virus', 'star_arriba_index' ]
            } else if (!star) {
                needed << 'star_arriba_index'
            }
        }
    }
    // indices built here from transcript sequences need them even if only the index is missing
    if (('kallisto_index' in needed && !params.kallisto_index) || ('salmon_index' in needed && !params.salmon_index)) {
        needed << 'transcriptome'
    }
    return needed.unique()
}

def referenceGiven(String key) {
    if (key == 'star') {
        return params.star && !params.generate_star_index
    }
    return params[key] as boolean
}

def arribaViral() {
    return params.arriba_mode == 'standalone' && params.viral_contigs instanceof CharSequence && params.viral_contigs.toString().trim()
}

def givenOrEmpty(String key) {
    return referenceGiven(key) ? channel.value(fileWithMeta(params[key])) : channel.empty()
}

//
// Where a built reference ends up (publishDir of the module, see conf/modules.config)
//
def publishedPath(String subdir, f) {
    return file(params.outdir).toAbsolutePath().resolve(subdir).resolve(f.name).toString()
}

//
// [ [id: simple name], file ] for a reference file given as a parameter
//
def fileWithMeta(path_string) {
    def f = file(path_string, checkIfExists: true)
    return [ [ id: f.getSimpleName() ], f ]
}
