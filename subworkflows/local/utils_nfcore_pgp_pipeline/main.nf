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
// A DOI as an HTML link, for the reference lists below.
//
def doiLink(doi) {
    return "doi: <a href=\"https://doi.org/${doi}\">${doi}</a>"
}

//
// The tools cited in the MultiQC methods description. Each entry records whether this run
// used the tool, its in-text citation, and its references. The references match
// CITATIONS.md: keep the two in sync when a tool is added or removed.
// References use "and" rather than "&" because the text is inserted into HTML.
//
def pipelineToolReferences() {
    def step = getStep()
    def runsFrontEnd  = step in ['all', 'diploid']     // FASTQ -> BWA -> GATK -> hard filtering
    def runsPolyploid = step in ['all', 'polyploid']   // EBG + updog
    def runsVcftools  = runsFrontEnd && !params.skip_vcftools
    def runsPicard    = runsFrontEnd && !params.skip_markduplicates

    return [
        [
            used:       runsFrontEnd,
            citation:   'FastQC (Andrews 2010)',
            references: [
                'Andrews, S. (2010). FastQC: A Quality Control Tool for High Throughput Sequence Data. URL: <a href="https://www.bioinformatics.babraham.ac.uk/projects/fastqc/">https://www.bioinformatics.babraham.ac.uk/projects/fastqc/</a>',
            ],
        ],
        [
            used:       runsFrontEnd,
            citation:   'fastp (Chen et al. 2018; Chen 2023)',
            references: [
                "Chen, S., Zhou, Y., Chen, Y., and Gu, J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics, 34(17), i884-i890. ${doiLink('10.1093/bioinformatics/bty560')}",
                "Chen, S. (2023). Ultrafast one-pass FASTQ data preprocessing, quality control, and deduplication using fastp. iMeta, 2(2), e107. ${doiLink('10.1002/imt2.107')}",
            ],
        ],
        [
            used:       runsFrontEnd,
            citation:   'BBDuk (Bushnell 2014)',
            references: [
                'Bushnell, B. (2014). BBMap: A Fast, Accurate, Splice-Aware Aligner. Lawrence Berkeley National Laboratory, Report LBNL-7065E. URL: <a href="https://www.osti.gov/biblio/1241166">https://www.osti.gov/biblio/1241166</a>',
            ],
        ],
        [
            used:       runsFrontEnd,
            citation:   'BWA-MEM (Li and Durbin 2009; Li 2013)',
            references: [
                "Li, H., and Durbin, R. (2009). Fast and accurate short read alignment with Burrows-Wheeler transform. Bioinformatics, 25(14), 1754-1760. ${doiLink('10.1093/bioinformatics/btp324')}",
                'Li, H. (2013). Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997 [q-bio.GN]. URL: <a href="https://arxiv.org/abs/1303.3997">https://arxiv.org/abs/1303.3997</a>',
            ],
        ],
        [
            // Every entry point uses SAMtools: the front end to filter and index alignments,
            // and polyploid genotyping for the pileups behind EBG's per-locus error model.
            used:       true,
            citation:   'SAMtools (Li et al. 2009; Danecek et al. 2021)',
            references: [
                "Li, H., Handsaker, B., Wysoker, A., Fennell, T., Ruan, J., Homer, N., Marth, G., Abecasis, G., Durbin, R., and 1000 Genome Project Data Processing Subgroup. (2009). The Sequence Alignment/Map format and SAMtools. Bioinformatics, 25(16), 2078-2079. ${doiLink('10.1093/bioinformatics/btp352')}",
                "Danecek, P., Bonfield, J. K., Liddle, J., Marshall, J., Ohan, V., Pollard, M. O., Whitwham, A., Keane, T., McCarthy, S. A., Davies, R. M., and Li, H. (2021). Twelve years of SAMtools and BCFtools. GigaScience, 10(2), giab008. ${doiLink('10.1093/gigascience/giab008')}",
            ],
        ],
        [
            // bgzip and tabix compress and index the VCFtools products.
            used:       runsVcftools,
            citation:   'HTSlib (Bonfield et al. 2021)',
            references: [
                "Bonfield, J. K., Marshall, J., Danecek, P., Li, H., Ohan, V., Whitwham, A., Keane, T., and Davies, R. M. (2021). HTSlib: C library for reading/writing high-throughput sequencing data. GigaScience, 10(2), giab007. ${doiLink('10.1093/gigascience/giab007')}",
            ],
        ],
        [
            used:       runsPicard,
            citation:   'Picard (Broad Institute 2019)',
            references: [
                'Broad Institute. (2019). Picard Toolkit. Broad Institute, GitHub Repository. URL: <a href="https://broadinstitute.github.io/picard/">https://broadinstitute.github.io/picard/</a>',
            ],
        ],
        [
            used:       runsFrontEnd,
            citation:   'GATK (McKenna et al. 2010; Van der Auwera et al. 2013; Poplin et al. 2018)',
            references: [
                "McKenna, A., Hanna, M., Banks, E., Sivachenko, A., Cibulskis, K., Kernytsky, A., Garimella, K., Altshuler, D., Gabriel, S., Daly, M., and DePristo, M. A. (2010). The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data. Genome Research, 20(9), 1297-1303. ${doiLink('10.1101/gr.107524.110')}",
                "Van der Auwera, G. A., Carneiro, M. O., Hartl, C., Poplin, R., Del Angel, G., Levy-Moonshine, A., Jordan, T., Shakir, K., Roazen, D., Thibault, J., Banks, E., Garimella, K. V., Altshuler, D., Gabriel, S., and DePristo, M. A. (2013). From FastQ data to high-confidence variant calls: the Genome Analysis Toolkit best practices pipeline. Current Protocols in Bioinformatics, 43, 11.10.1-11.10.33. ${doiLink('10.1002/0471250953.bi1110s43')}",
                "Poplin, R., Ruano-Rubio, V., DePristo, M. A., Fennell, T. J., Carneiro, M. O., Van der Auwera, G. A., Kling, D. E., Gauthier, L. D., Levy-Moonshine, A., Roazen, D., Shakir, K., Thibault, J., Chandran, S., Whelan, C., Lek, M., Gabriel, S., Daly, M. J., Neale, B., MacArthur, D. G., and Banks, E. (2018). Scaling accurate genetic variant discovery to tens of thousands of samples. bioRxiv. ${doiLink('10.1101/201178')}",
            ],
        ],
        [
            used:       runsVcftools,
            citation:   'VCFtools (Danecek et al. 2011)',
            references: [
                "Danecek, P., Auton, A., Abecasis, G., Albers, C. A., Banks, E., DePristo, M. A., Handsaker, R. E., Lunter, G., Marth, G. T., Sherry, S. T., McVean, G., Durbin, R., and 1000 Genomes Project Analysis Group. (2011). The variant call format and VCFtools. Bioinformatics, 27(15), 2156-2158. ${doiLink('10.1093/bioinformatics/btr330')}",
            ],
        ],
        [
            used:       runsPolyploid,
            citation:   'EBG (Blischak et al. 2018)',
            references: [
                "Blischak, P. D., Kubatko, L. S., and Wolfe, A. D. (2018). SNP genotyping and parameter estimation in polyploids using low-coverage sequencing data. Bioinformatics, 34(3), 407-415. ${doiLink('10.1093/bioinformatics/btx587')}",
            ],
        ],
        [
            used:       runsPolyploid,
            citation:   'updog (Gerard et al. 2018; Gerard and Ferrão 2020)',
            references: [
                "Gerard, D., Ferrão, L. F. V., Garcia, A. A. F., and Stephens, M. (2018). Genotyping Polyploids from Messy Sequencing Data. Genetics, 210(3), 789-807. ${doiLink('10.1534/genetics.118.301468')}",
                "Gerard, D., and Ferrão, L. F. V. (2020). Priors for genotyping polyploids. Bioinformatics, 36(6), 1795-1800. ${doiLink('10.1093/bioinformatics/btz852')}",
            ],
        ],
        [
            used:       runsPolyploid,
            citation:   'R (R Core Team 2024)',
            references: [
                'R Core Team. (2024). R: A language and environment for statistical computing. R Foundation for Statistical Computing, Vienna, Austria. URL: <a href="https://www.R-project.org/">https://www.R-project.org/</a>',
            ],
        ],
        [
            used:       true,
            citation:   'MultiQC (Ewels et al. 2016)',
            references: [
                "Ewels, P., Magnusson, M., Lundin, S., and Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19), 3047-3048. ${doiLink('10.1093/bioinformatics/btw354')}",
            ],
        ],
    ]
}

//
// In-text citations for the tools this run used, as one sentence:
// "Tools used in the workflow included: A (...), B (...), and C (...)."
//
def toolCitationText() {
    def citations = pipelineToolReferences()
        .findAll { tool -> tool.used }
        .collect { tool -> tool.citation }

    def citationList = citations.size() > 1 ?
        citations[0..-2].join(', ') + ', and ' + citations[-1] :
        citations.join('')

    return "Tools used in the workflow included: ${citationList}."
}

//
// References for the tools this run used, one <li> per reference. The items are joined with
// spaces, not newlines: the result is inserted into the YAML block scalar of
// methods_description_template.yml, and an unindented new line would end that block.
//
def toolBibliographyText() {
    def references = pipelineToolReferences()
        .findAll { tool -> tool.used }
        .collectMany { tool -> tool.references }

    return references
        .collect { reference -> "<li>${reference}</li>" }
        .join(' ')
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

    // Tool references for the tools this run used (see pipelineToolReferences)
    meta["tool_citations"] = toolCitationText()
    meta["tool_bibliography"] = toolBibliographyText()

    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
