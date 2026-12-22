//
// Subworkflow with functionality specific to the nf-rnaseqprofiling pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        "",
        "",
        command
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Create channel from input file provided through params.input
    //
    channel
        .fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
        .map { meta, fastq_1, fastq_2, bam, transcriptome_bam ->
            def group_key = "${meta.sample}_${meta.status}_rep${meta.replica}"

            def new_meta = meta + [id: group_key]
            if (bam) {
                // BAM input: a STAR BAM is used as the alignment, any other BAM is re-aligned
                // (see RNASEQPROFILING); layout detected from the reads
                return [ group_key, new_meta + [ from_bam: true, single_end: null, transcriptome_bam: transcriptome_bam ?: null ], [ bam ] ]
            } else if (!fastq_2) {
                return [ group_key, new_meta + [ from_bam: false, single_end:true ], [ fastq_1 ] ]
            } else {
                return [ group_key, new_meta + [ from_bam: false, single_end:false ], [ fastq_1, fastq_2 ] ]
            }
        }
        .groupTuple(by: [0]) 
                .map { group_key, metas, fastqs ->
                    return [ group_key, metas, fastqs.flatten() ]
                }
                .map { grouped ->
                    validateInputSamplesheet(grouped)
                }
                .set { ch_samplesheet }

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {

        completionSummary(monochrome_logs)
    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs: https://nf-co.re/docs/usage/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    genomeExistsError()
}

//
// Validate channels from input samplesheet
//
def validateInputSamplesheet(grouped) {
    def (metas, fastqs) = grouped[1..2]

    // FASTQ and BAM input cannot be mixed within one sample
    if (metas.collect { meta -> meta.from_bam }.unique().size() > 1) {
        error("Please check input samplesheet -> Runs of a sample must all be FASTQ or all be BAM: ${metas[0].id}")
    }

    // Check that multiple runs of the same sample are of the same datatype i.e. single-end / paired-end
    def endedness_ok = metas.collect{ meta -> meta.single_end }.unique().size == 1
    if (!endedness_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be of the same datatype i.e. single-end or paired-end: ${metas[0].id}")
    }

    // One read group per samplesheet row (= lane/run), in the same order as the FASTQ files.
    // STAR assigns the n-th --outSAMattrRGline entry to the n-th file of --readFilesIn.
    // Follows DKFZ-ODCF/RNAseqWorkflow: ID per run+lane, SM per sample type and patient,
    // PU = flowcell/platform unit. LB comes from the samplesheet 'library' column, so lanes
    // of the same library are treated as one library by duplicate marking.
    def seen_ids = [:]
    def read_groups = metas.collect { meta ->
        def rg_id = [ meta.platform_unit, meta.lane ].findAll { v -> v }.join('.') ?: meta.id
        seen_ids[rg_id] = (seen_ids[rg_id] ?: 0) + 1
        if (seen_ids[rg_id] > 1) {
            rg_id = "${rg_id}.${seen_ids[rg_id]}"
        }
        [
            id: rg_id,
            library: meta.library,
            sample: "sample_${meta.status}_${meta.sample}",
            platform_unit: meta.platform_unit
        ]
    }

    def sample_meta = metas[0].findAll { k, _v -> !(k in ['lane', 'library', 'platform_unit']) }
    return [ sample_meta + [ read_groups: read_groups, lanes: metas.size() ], fastqs ]
}
//
// Header and first record of a BAM file: was it aligned with STAR (an @PG line with
// PN:STAR or ID:STAR), and are the reads paired (flag 0x1 of the first record; null if
// the BAM has no reads)? BGZF blocks are gzip members, read with GZIPInputStream.
//
def inspectBam(bam) {
    def input = new DataInputStream(new BufferedInputStream(new java.util.zip.GZIPInputStream(bam.newInputStream())))
    return input.withCloseable { stream ->
        if (new String(stream.readNBytes(4), 'ISO-8859-1') != 'BAM\u0001') {
            error("${bam.name} is not a BAM file")
        }
        def header = new String(stream.readNBytes(readIntLE(stream)), 'UTF-8')
        def n_ref = readIntLE(stream)
        (0..<n_ref).each { _i ->
            stream.skipNBytes(readIntLE(stream))   // reference name
            stream.skipNBytes(4)                   // reference length
        }
        def paired = null
        try {
            readIntLE(stream)                      // block_size
            stream.skipNBytes(14)                  // refID (4), pos (4), l_read_name (1), mapq (1), bin (2), n_cigar_op (2)
            def v = stream.readUnsignedShort()     // flag, little endian
            def flag = ((v & 0xff) << 8) | (v >> 8)
            paired = (flag & 0x1) != 0
        } catch (EOFException _e) {
            paired = null
        }
        def star = header.readLines().any { line ->
            line.startsWith('@PG') && line.tokenize('\t').any { field -> field in [ 'PN:STAR', 'ID:STAR' ] }
        }
        [ star: star, paired: paired ]
    }
}

def readIntLE(stream) {
    return Integer.reverseBytes(stream.readInt())
}

//
// Longest read among the first n reads of a (gzipped) FASTQ file
//
def readLengthFromFastq(fastq) {
    def n_reads = 1000
    if (fastq.exists() && fastq.size() == 0) {
        return 0
    }
    def input = fastq.newInputStream()
    if (fastq.name.endsWith('.gz')) {
        input = new java.util.zip.GZIPInputStream(input)
    }
    def lines = new BufferedReader(new InputStreamReader(input)).withCloseable { reader ->
        reader.lines().limit(4 * n_reads).toList()
    }
    def lengths = lines.withIndex().findAll { _line, idx -> idx % 4 == 1 }.collect { line, _idx -> line.trim().length() }
    return lengths ? lengths.max() : 0
}

//
// True if a tool was switched off with --skip_tools (comma separated, exact names)
//
def isSkipped(String tool) {
    def skipped = params.skip_tools ? params.skip_tools.toString().tokenize(',')*.trim() : []
    return skipped.contains(tool)
}

//
// STAR clips 3' adapters: custom sequences (--clip3pAdapterSeq_R1) or an --adapters preset other
// than 'none' (same rule as the STAR_ALIGN arguments in conf/modules.config)
//
def adapterClippingOn() {
    return params.clip3pAdapterSeq_R1 ? true : params.adapters != 'none'
}

//
// Library strandedness from an RSeQC infer_experiment.py report (here written by RustQC).
// Same rule as nf-core/rnaseq: of the reads whose orientation is known, a share >= stranded_threshold
// in one orientation is 'forward' (read 1 on the gene strand) or 'reverse' (TruSeq stranded); shares
// that differ by <= unstranded_threshold are 'unstranded'; anything else is 'undetermined'.
// Returns [ forward: share, reverse: share, failed: fraction not determined, strandedness: call ].
//
def inferStrandedness(report, stranded_threshold, unstranded_threshold) {
    def fwd = null
    def rev = null
    def failed = null
    report.text.readLines().each { line ->
        def m = line =~ /Fraction of reads explained by "([^"]+)":\s*([0-9.eE+-]+)/
        if (m.find()) {
            def value = m.group(2) as double
            if (m.group(1) in [ '1++,1--,2+-,2-+', '++,--' ]) { fwd = value }
            if (m.group(1) in [ '1+-,1-+,2++,2--', '+-,-+' ]) { rev = value }
        }
        def f = line =~ /Fraction of reads failed to determine:\s*([0-9.eE+-]+)/
        if (f.find()) { failed = f.group(1) as double }
    }
    def call = 'undetermined'
    def forward_share = null
    def reverse_share = null
    if (fwd != null && rev != null && (fwd + rev) > 0) {
        forward_share = fwd / (fwd + rev)
        reverse_share = rev / (fwd + rev)
        if (forward_share >= stranded_threshold) {
            call = 'forward'
        } else if (reverse_share >= stranded_threshold) {
            call = 'reverse'
        } else if (Math.abs(forward_share - reverse_share) <= unstranded_threshold) {
            call = 'unstranded'
        }
    }
    return [ forward: forward_share, reverse: reverse_share, failed: failed, strandedness: call ]
}

//
// One row of the strandedness report: sample, shares, call and the featureCounts FPKM/TPM columns
// that fit the library (TruSeq stranded = reverse = *_reverse_stranded).
//
def strandednessRow(id, info) {
    def columns = [ forward: 'stranded', reverse: 'reverse_stranded', unstranded: 'unstranded', undetermined: 'unstranded' ]
    def fields = [ id ]
    [ info.forward, info.reverse, info.failed ].each { value ->
        fields << (value == null ? 'NA' : String.format('%.4f', value as double))
    }
    fields << info.strandedness
    fields << "*_${columns[info.strandedness]}"
    return fields.join('\t')
}

//
// RSEM is off by default (--run_rsem). It cannot run while STAR clips adapters: clipped bases
// are soft clipped in STAR's transcriptome BAM (e.g. 149M1S) and RSEM rejects soft-clipped
// ("gapped") alignments.
//
def rsemEnabled() {
    return params.run_rsem && !isSkipped('rsem') && !adapterClippingOn()
}

//
// Get attribute from genome config file e.g. fasta
//
//
// iGenomes is not used at all when the user gives both local genome files, --fasta and --fai:
// that local genome is never combined with an iGenomes STAR index or annotation. A value that
// equals the iGenomes path was filled in by an earlier call in main.nf, not by the user.
//
def getGenomeAttribute(attribute) {
    def igenome = params.genomes && params.genome ? params.genomes[ params.genome ] : null
    def user_genome = [ 'fasta', 'fai' ].every { key -> params[key] && params[key] != igenome?.get(key) }
    if (user_genome) {
        return null
    }
    if (params.genomes && params.genome && params.genomes.containsKey(params.genome)) {
        if (params.genomes[ params.genome ].containsKey(attribute)) {
            return params.genomes[ params.genome ][ attribute ]
        }
    }
    return null
}

//
// Exit pipeline if incorrect --genome key provided
//
def genomeExistsError() {
    if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
        def error_string = "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
            "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" +
            "  Currently, the available genome keys are:\n" +
            "  ${params.genomes.keySet().join(", ")}\n" +
            "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        error(error_string)
    }
}
//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // TODO nf-core: Optionally add in-text citation tools to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "Tool (Foo et al. 2023)" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def citation_text = [
            "Tools used in the workflow included:",
            "FastQC (Andrews 2010),",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // TODO nf-core: Optionally add bibliographic entries to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "<li>Author (2023) Pub name, Journal, DOI</li>" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    // TODO nf-core: Only uncomment below if logic in toolCitationText/toolBibliographyText has been filled!
    // meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    // meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}