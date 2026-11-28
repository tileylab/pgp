/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_pgp_pipeline'
include { getStep                } from '../subworkflows/local/utils_nfcore_pgp_pipeline'

// Entry points
include { DIPLOID_GENOTYPING   } from '../subworkflows/local/diploid_genotyping/main'
include { POLYPLOID_GENOTYPING } from '../subworkflows/local/polyploid_genotyping/main'

// Helpers for the VCF-in (--step polyploid) path: validate the VCF, index the user BAMs, faidx the reference
include { GENOTYPE_VALIDATEVCF } from '../modules/local/genotype/validatevcf/main'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_VCFIN } from '../modules/nf-core/samtools/index/main'
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_VCFIN } from '../modules/nf-core/samtools/faidx/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PGP {

    take:
    ch_samplesheet // channel: samplesheet read in from --input

    main:

    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()

    def step = getStep()

    //
    // Entry 1 (diploid) and entry 2 (all): run the FASTQ front end.
    //
    if (step in ['all', 'diploid']) {
        DIPLOID_GENOTYPING ( ch_samplesheet )
        ch_versions      = ch_versions.mix(DIPLOID_GENOTYPING.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(DIPLOID_GENOTYPING.out.multiqc_files)

        // Entry 2: continue straight into polyploid genotyping (ploidy known).
        if (step == 'all') {
            POLYPLOID_GENOTYPING (
                DIPLOID_GENOTYPING.out.candidate,
                DIPLOID_GENOTYPING.out.ingroup_bams,
                DIPLOID_GENOTYPING.out.ingroup_bais,
                DIPLOID_GENOTYPING.out.reference,
                DIPLOID_GENOTYPING.out.fai,
                DIPLOID_GENOTYPING.out.ploidy_map,
                DIPLOID_GENOTYPING.out.ploidies
            )
        }
    }
    //
    // Entry 3 (polyploid): skip the front end; genotype a pre-existing multisample
    // biallelic VCF (--vcf) using per-sample BAMs supplied in the samplesheet.
    //
    else if (step == 'polyploid') {

        // Candidate VCF (value channel so it broadcasts across the per-ploidy groups)
        ch_candidate = channel.fromPath(params.vcf, checkIfExists: true)
            .map { vcf -> [ [id:'genotyping'], vcf ] }
            .first()

        // Ingroup samples (outgroup == 0); samplesheet rows are [ meta, bam ]
        ch_ingroup = ch_samplesheet.filter { meta, _bam -> ((meta.outgroup ?: 0) as Integer) == 0 }

        // Value channel (via .first()) so the ploidy map can feed both GENOTYPE_VALIDATEVCF
        // and POLYPLOID_GENOTYPING below rather than being drained by a single consumer.
        ch_ploidy_map = ch_ingroup
            .map { meta, _bam -> "${meta.id}\t${meta.ploidy}" }
            .collectFile(name: 'sample_ploidy.tsv', newLine: true)
            .first()
        ch_ploidies = ch_ingroup.map { meta, _bam -> (meta.ploidy as Integer) }.unique()

        // Fail fast if the VCF does not conform (AD present, biallelic SNPs, sample names
        // match the samplesheet). Gate the candidate on the check via a sentinel.
        GENOTYPE_VALIDATEVCF ( ch_candidate, ch_ploidy_map )
        ch_candidate = ch_candidate
            .combine(GENOTYPE_VALIDATEVCF.out.ok)
            .map { meta, vcf, _validated -> [ meta, vcf ] }
            .first()

        // Index the user BAMs for the mpileup error model
        SAMTOOLS_INDEX_VCFIN ( ch_ingroup )
        ch_versions = ch_versions.mix(SAMTOOLS_INDEX_VCFIN.out.versions_samtools.first())
        ch_ingroup_bb = SAMTOOLS_INDEX_VCFIN.out.bai
            .join(ch_ingroup, failOnMismatch: true)
            .map { meta, bai, bam -> [ meta, bam, bai ] }
        ch_ingroup_bams = ch_ingroup_bb.map { _meta, bam, _bai -> bam }.collect()
        ch_ingroup_bais = ch_ingroup_bb.map { _meta, _bam, bai -> bai }.collect()

        // Reference + faidx for samtools mpileup
        ch_reference = channel.fromPath(params.reference, checkIfExists: true)
            .map { reference -> tuple(reference.simpleName, reference) }
        SAMTOOLS_FAIDX_VCFIN ( ch_reference, false )
        ch_versions = ch_versions.mix(SAMTOOLS_FAIDX_VCFIN.out.versions_samtools.first())
        ch_fai = SAMTOOLS_FAIDX_VCFIN.out.fai.map { _meta, fai -> fai }

        POLYPLOID_GENOTYPING (
            ch_candidate,
            ch_ingroup_bams,
            ch_ingroup_bais,
            ch_reference.first(),
            ch_fai,
            ch_ploidy_map,
            ch_ploidies
        )
    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_versions_files = ch_versions.filter { version_entry -> version_entry instanceof Path }
    softwareVersionsToYAML(ch_versions_files.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:  'pgp_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }


    //
    // MODULE: MultiQC
    //
    ch_multiqc_config        = channel.fromPath(
        "$projectDir/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_custom_config = params.multiqc_config ?
        channel.fromPath(params.multiqc_config, checkIfExists: true) :
        channel.empty()
    ch_multiqc_logo          = params.multiqc_logo ?
        channel.fromPath(params.multiqc_logo, checkIfExists: true) :
        channel.empty()

    summary_params      = paramsSummaryMap(
        workflow, parameters_schema: "nextflow_schema.json")
    ch_workflow_summary = channel.value(paramsSummaryMultiqc(summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
        file(params.multiqc_methods_description, checkIfExists: true) :
        file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
    ch_methods_description                = channel.value(
        methodsDescriptionText(ch_multiqc_custom_methods_description))

    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true
        )
    )

    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        []
    )

    emit:multiqc_report = MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
