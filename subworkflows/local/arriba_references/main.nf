//
// ARRIBA_REFERENCES
//
// Arriba database files (blacklist, known fusions, protein domains, cytobands) and, for the
// standalone mode with viral detection, the RefSeq viral genomes. Every file given as a
// parameter is used as is; only the missing ones are taken from the Arriba release
// (ARRIBA_DOWNLOAD, needs --genome GRCh38/GRCh37/GRCm38/GRCm39 and internet access).
//

include { ARRIBA_DOWNLOAD          } from '../../../modules/nf-core/arriba/download/main'
include { GUNZIP as GUNZIP_VIRAL   } from '../../../modules/nf-core/gunzip/main'

workflow ARRIBA_REFERENCES {
    take:
    need_viral_genome   // boolean: standalone mode with viral contigs and no --fasta_with_virus

    main:

    def given = [
        blacklist      : params.arriba_blacklist,
        known_fusions  : params.arriba_known_fusions,
        protein_domains: params.arriba_protein_domains,
        cytobands      : params.arriba_cytobands,
        viral          : params.refseq_viral_genome
    ]
    def missing = given.findAll { k, v -> !v && (k != 'viral' || need_viral_genome) }.keySet()

    ch_download = [:]
    if (missing) {
        if (!(params.genome in ['GRCh38', 'GRCh37', 'GRCm38', 'GRCm39'])) {
            error("Arriba reference files missing (${missing.join(', ')}): provide them with --arriba_* / --refseq_viral_genome, " +
                  "or set --genome to GRCh38, GRCh37, GRCm38 or GRCm39 to download them from the Arriba release.")
        }
        log.info "Arriba: downloading ${missing.join(', ')} for ${params.genome} from the Arriba release."
        ARRIBA_DOWNLOAD(params.genome)
        ch_download = [
            blacklist      : ARRIBA_DOWNLOAD.out.blacklist,
            known_fusions  : ARRIBA_DOWNLOAD.out.known_fusions,
            protein_domains: ARRIBA_DOWNLOAD.out.protein_domains,
            cytobands      : ARRIBA_DOWNLOAD.out.cytobands,
            viral          : ARRIBA_DOWNLOAD.out.viral_genome
        ]
    }

    ch_viral = channel.empty()
    if (need_viral_genome) {
        ch_viral_raw = resolveArribaFile('viral', given, missing, ch_download).map { f -> [ [ id: 'viral_genomes' ], f ] }
        if (given.viral && !given.viral.toString().endsWith('.gz')) {
            ch_viral = ch_viral_raw
        } else {
            GUNZIP_VIRAL(ch_viral_raw)
            ch_viral = GUNZIP_VIRAL.out.gunzip.collect()
        }
    }

    emit:
    blacklist       = resolveArribaFile('blacklist', given, missing, ch_download)       // channel: path or []
    known_fusions   = resolveArribaFile('known_fusions', given, missing, ch_download)    // channel: path or []
    protein_domains = resolveArribaFile('protein_domains', given, missing, ch_download)  // channel: path or []
    cytobands       = resolveArribaFile('cytobands', given, missing, ch_download)        // channel: path or []
    viral_fasta     = ch_viral                    // channel: [ val(meta), fasta ]
}

//
// Parameter file if given, downloaded file if it was missing, [] otherwise
//
def resolveArribaFile(String key, Map given, Collection missing, Map downloaded) {
    if (given[key]) {
        return channel.value(file(given[key], checkIfExists: true))
    }
    return key in missing ? downloaded[key].collect() : channel.value([])
}
