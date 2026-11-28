//
// Subworkflow with functionality specific to the tileylab/pgp pipeline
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
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { imNotification            } from '../../nf-core/utils_nfcore_pipeline'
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
    _monochrome_logs  // boolean: Do not use coloured log outputs (unused here; kept for the nf-core interface)
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    _input            //  string: Path to input samplesheet (unused here; params.input is read directly)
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
    // Keep this identical to validation.help.command in nextflow.config (which is what
    // nf-schema shows for --help); this copy is only used if plugin-level help is disabled.
    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/apptainer> --input samplesheet.csv --reference ref.fa --intervals intervals.list --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        "",
        "",
        command,
        null    // cli_typecast: nf-schema's default, which casts command-line values to their schema types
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

    // samplesheetToList returns [ meta, fastq_1, fastq_2, species, bam ] (non-meta columns
    // in schema order). The entry point decides which columns are required and used.
    //
    // One row is one sample: the schema rejects repeated sample ids (uniqueEntries).
    // Multi-lane / multi-run data is not merged by the pipeline -- combining those reads
    // beforehand is the user's responsibility.
    def step = getStep()
    if (step == 'polyploid') {
        // VCF-in: fastqs are not needed. Each ingroup row must carry a BAM for the mpileup
        // error model. Outgroup rows may leave it empty: outgroups are not genotyped, and
        // PGP drops them before the BAMs are indexed, so an outgroup BAM is never used.
        channel
            .fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
            .map { row ->
                def meta       = row[0]
                def bam        = row[-1]
                def is_ingroup = ((meta.outgroup ?: 0) as Integer) == 0
                if (is_ingroup && !bam) {
                    error("Sample '${meta.id}': a 'bam' column entry is required for ingroup samples with --step polyploid.")
                }
                return [ meta, bam ]
            }
            .set { ch_samplesheet }
    }
    else {
        // FASTQ front end (--step all/diploid): fastq_1 required; fastq_2 optional (single-end).
        channel
            .fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
            .map { row ->
                def (meta, fastq_1, fastq_2) = row
                if (!fastq_1) {
                    error("Sample '${meta.id}': a 'fastq_1' entry is required for --step ${step}.")
                }
                if (fastq_2) {
                    return [ meta + [ single_end:false ], [ fastq_1, fastq_2 ] ]
                }
                return [ meta + [ single_end:true ], [ fastq_1 ] ]
            }
            .set { ch_samplesheet }
    }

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
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    hook_url        //  string: hook URL for notifications
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.getVal(),
            )
        }

        completionSummary(monochrome_logs)
        if (hook_url) {
            imNotification(summary_params, hook_url)
        }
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
// Resolve the pipeline entry point (--step), reconciling the deprecated --no_polyploids alias.
// Returns one of: 'all', 'diploid', 'polyploid'.
//
def getStep() {
    def step = params.step ?: 'all'
    if (!(step in ['all', 'diploid', 'polyploid'])) {
        error("Unknown --step '${step}'. Valid values are: all, diploid, polyploid.")
    }
    if (params.no_polyploids) {
        if (step == 'polyploid') {
            error("Conflicting options: --no_polyploids (deprecated) cannot be combined with --step polyploid. Use --step diploid.")
        }
        // The deprecation notice is emitted once in validateInputParameters(); getStep()
        // stays quiet because it is called from several places per run.
        return 'diploid'
    }
    return step
}

//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    def step = getStep()

    // Emit the deprecated-alias notice exactly once (getStep() itself stays quiet since it
    // is called repeatedly). validateInputParameters() runs once per pipeline launch.
    if (params.no_polyploids) {
        log.warn("--no_polyploids is deprecated; use --step diploid instead.")
    }

    if (step in ['all', 'diploid']) {
        if (!params.reference) {
            error("--reference is required for --step ${step}.")
        }
        if (!params.intervals) {
            error("--intervals is required for --step ${step}.")
        }
        if (params.vcf) {
            log.warn("--vcf is ignored for --step ${step} (only used with --step polyploid).")
        }
        // Polyploid genotyping (--step all) runs on the candidate SNP set produced by the
        // VCFtools stage. Skipping that stage leaves nothing to genotype, and the run would
        // otherwise "succeed" silently with no EBG/updog output.
        if (step == 'all' && params.skip_vcftools) {
            error("--skip_vcftools cannot be combined with --step all: polyploid genotyping needs the candidate SNP set from the VCFtools stage. Use --step diploid with --skip_vcftools, or drop --skip_vcftools.")
        }
    }

    if (step == 'polyploid') {
        if (!params.vcf) {
            error("--vcf is required for --step polyploid.")
        }
        // mpileup needs the reference FASTA to derive EBG's per-locus error from the BAMs.
        if (!params.reference) {
            error("--reference is required for --step polyploid (used by samtools mpileup over the BAMs).")
        }
        if (params.intervals) {
            log.warn("--intervals is ignored for --step polyploid.")
        }

        // Fail fast on samplesheet-level problems before any task is scheduled.
        def rows = samplesheetToList(params.input, "${projectDir}/assets/schema_input.json")
        def metas = rows.collect { row -> row[0] }
        def ingroup = metas.findAll { meta -> ((meta.outgroup ?: 0) as Integer) == 0 }
        if (ingroup.isEmpty()) {
            error("No ingroup samples (outgroup = 0) found in --input; nothing to genotype.")
        }
        if (ingroup.any { meta -> (meta.ploidy as Integer) < 1 }) {
            error("All samples must have ploidy >= 1.")
        }
    }
}

//
// Render the MultiQC methods-description template
//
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

    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
