//
// Diploid genotyping front end.
//
// QC/trim (FastQC, fastp, BBDuk) -> BWA alignment -> read filtering -> GATK joint
// genotyping (HaplotypeCaller GVCF -> GenomicsDBImport -> GenotypeGVCFs) -> GATK
// best-practice + VCFtools iterative hard filtering -> candidate biallelic SNP VCF.
//
// Also derives the ingroup / ploidy-map / BAM channels that the polyploid back end
// (EBG + updog) consumes. Runs for --step all and --step diploid; the top-level
// workflow decides whether to then call POLYPLOID_GENOTYPING.
//

include { FASTQC                 } from '../../../modules/nf-core/fastqc/main'
include { BBMAP_BBDUK            } from '../../../modules/nf-core/bbmap/bbduk/main'
include { BWA_INDEX              } from '../../../modules/nf-core/bwa/index/main'
include { BWA_MEM                } from '../../../modules/nf-core/bwa/mem/main'
include { FASTP                  } from '../../../modules/local/fastp/main'

include { PICARD_MARKDUPLICATES  } from '../../../modules/nf-core/picard/markduplicates/main'

include { GATK4_CREATESEQUENCEDICTIONARY } from '../../../modules/nf-core/gatk4/createsequencedictionary/main'
include { GATK4_GENOMICSDBIMPORT } from '../../../modules/local/gatk4/genomicsdbimport/main'
include { GATK4_GENOTYPEGVCFS    } from '../../../modules/local/gatk4/genotypegvcfs/main'
include { GATK4_HAPLOTYPECALLER  } from '../../../modules/local/gatk4/haplotypecaller/main'
include { GATK4_SELECTVARIANTS as SELECT_ALL    } from '../../../modules/local/gatk4/selectvariants/main'
include { GATK4_SELECTVARIANTS as SELECT_PASS   } from '../../../modules/local/gatk4/selectvariants/main'
include { GATK4_SELECTVARIANTS as SELECT_BIPASS } from '../../../modules/local/gatk4/selectvariants/main'
include { GATK4_VARIANTFILTRATION } from '../../../modules/nf-core/gatk4/variantfiltration/main'

include { SAMTOOLS_FAIDX         } from '../../../modules/nf-core/samtools/faidx/main'
include { SAMTOOLS_INDEX         } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_PASSDUPS } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_VIEW          } from '../../../modules/nf-core/samtools/view/main'

// VCFtools iterative filtering — single-task processes chained with aliases
include { VCFTOOLS_RECODE as VCF_MINDP        } from '../../../modules/local/vcftools/recode/main'
include { VCFTOOLS_RECODE as VCF_SITE_1       } from '../../../modules/local/vcftools/recode/main'
include { VCFTOOLS_RECODE as VCF_SITE_2       } from '../../../modules/local/vcftools/recode/main'
include { VCFTOOLS_RECODE as VCF_SITE_3       } from '../../../modules/local/vcftools/recode/main'
include { VCFTOOLS_RECODE as VCF_FINAL        } from '../../../modules/local/vcftools/recode/main'
include { VCFTOOLS_RECODE as VCF_RMFILTERED   } from '../../../modules/local/vcftools/recode/main'
include { VCFTOOLS_RECODE as VCF_BIALLELIC    } from '../../../modules/local/vcftools/recode/main'
include { VCFTOOLS_RECODE as VCF_MAC          } from '../../../modules/local/vcftools/recode/main'
include { VCFTOOLS_RECODE as VCF_THIN         } from '../../../modules/local/vcftools/recode/main'
include { VCFTOOLS_RECODE as VCF_INGROUP      } from '../../../modules/local/vcftools/recode/main'
include { VCFTOOLS_MISSING_INDV as VCF_RMINDV_1 } from '../../../modules/local/vcftools/missingindv/main'
include { VCFTOOLS_MISSING_INDV as VCF_RMINDV_2 } from '../../../modules/local/vcftools/missingindv/main'
include { VCFTOOLS_MISSING_INDV as VCF_RMINDV_3 } from '../../../modules/local/vcftools/missingindv/main'
include { VCFTOOLS_DEPTH_OUTLIER              } from '../../../modules/local/vcftools/depthoutlier/main'
include { VCFTOOLS_SUMMARY                    } from '../../../modules/local/vcftools/summary/main'
include { BGZIP_TABIX } from '../../../modules/local/bgzip_tabix/main'

// Subworkflows added from nf-core
include { BAM_STATS_SAMTOOLS } from '../../nf-core/bam_stats_samtools/main'

workflow DIPLOID_GENOTYPING {

    take:
    ch_samplesheet // channel: samplesheet read in from --input

    main:

    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()
    //
    // MODULE: Run FastQC
    //
    FASTQC (
        ch_samplesheet
    )
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.map { _meta, fastqc_zip -> fastqc_zip }.collect())
    ch_versions = ch_versions.mix(FASTQC.out.versions.first())

    //
    // MODULE: Run fastp
    //
    adapter_fasta = []
    discard_trimmed_pass = false
    save_trimmed_fail = false
    save_merged = false

    FASTP (
        ch_samplesheet,
        adapter_fasta,
        discard_trimmed_pass,
        save_trimmed_fail,
        save_merged
    )
    ch_versions = ch_versions.mix(FASTP.out.versions_fastp.first())
    ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json.map { _meta, fastp_json -> fastp_json }.collect())

    //
    // MODULE: Run bbmap_bbduk
    //
    fastp_reads = FASTP.out.reads
    contamination_file = channel.fromPath("${projectDir}/assets/phix174_ill.ref.fa", checkIfExists: true)
    BBMAP_BBDUK (
        fastp_reads,
        contamination_file.first()
    )
    ch_versions = ch_versions.mix(BBMAP_BBDUK.out.versions.first())
    ch_multiqc_files = ch_multiqc_files.mix(BBMAP_BBDUK.out.log.map { _meta, bbduk_log -> bbduk_log }.collect())

    //
    // MODULE: Run bwa_index
    // Index the reference genome for bwa. First build a channel pairing the
    // reference name (simpleName) with the reference genome fasta.
    //
    ch_reference = channel.fromPath(params.reference)
        .map { reference -> tuple(reference.simpleName, reference) }

    BWA_INDEX (
       ch_reference
    )
    ch_versions = ch_versions.mix(BWA_INDEX.out.versions_bwa.first())

    //
    // MODULE: Run bwa_mem
    //
    bbduk_reads = BBMAP_BBDUK.out.reads
    indexed_reference = BWA_INDEX.out.index.first()
    sort_bam = true
    BWA_MEM(
        bbduk_reads,
        indexed_reference,
        ch_reference.first(),
        sort_bam
    )
    ch_versions = ch_versions.mix(BWA_MEM.out.versions.first())

    /*
        Report some statistics on the read mapping.
    */
    //
    // MODULE: Run samtools_index
    // Some downstream steps (e.g. filtering with samtools_view) require indexed BAMs.
    //
    bwa_bams = BWA_MEM.out.bam
    SAMTOOLS_INDEX (
        bwa_bams
    )
    ch_versions = ch_versions.mix(SAMTOOLS_INDEX.out.versions_samtools.first())

    // Pair each sample's BAM with its index: [ meta, bam, bai ]
    ch_bam_bai = SAMTOOLS_INDEX.out.bai.join(bwa_bams, failOnMismatch: true).map{meta, bai, bam -> [meta, bam, bai]}

    // Create an indexed reference (needed for SAMTOOLS_VIEW and downstream GATK)
    SAMTOOLS_FAIDX (
        ch_reference,
        false
    )
    reference_faidx = SAMTOOLS_FAIDX.out.fai.first()
    ch_versions = ch_versions.mix(SAMTOOLS_FAIDX.out.versions_samtools.first())
    ch_reference_fasta_fai = ch_reference.join(SAMTOOLS_FAIDX.out.fai, failOnMismatch: true).map { meta, fasta, fai -> [ meta, fasta, fai ] }
    ch_reference_fai = ch_reference.join(SAMTOOLS_FAIDX.out.fai, failOnMismatch: true).map { meta, _fasta, fai -> [ meta, fai ] }

    //
    // SUBWORKFLOW: bam_stats_samtools
    // Collects stats, flagstats, and idxstats in one go.
    //
    BAM_STATS_SAMTOOLS (
        ch_bam_bai,
        ch_reference.first()
    )
    ch_multiqc_files = ch_multiqc_files.mix(BAM_STATS_SAMTOOLS.out.stats.map { _meta, stats -> stats }.collect())
    ch_multiqc_files = ch_multiqc_files.mix(BAM_STATS_SAMTOOLS.out.flagstat.map { _meta, flagstat -> flagstat }.collect())
    ch_multiqc_files = ch_multiqc_files.mix(BAM_STATS_SAMTOOLS.out.idxstats.map { _meta, idxstats -> idxstats }.collect())

    /*
        Light read filtering prior to genotyping.
        GATK discards some junk by default (e.g. improperly paired reads) and bakes read
        quality into the genotype quality, but filtering here keeps things modular in case
        we later branch to different genotyping models, and clearing out junk eases the
        computation a little (which costs money on cloud services).
    */
    //
    // MODULE: Run samtools_view
    // Keep only properly paired, mapping-quality >= 20 reads.
    //
    SAMTOOLS_VIEW (
        ch_bam_bai,
        ch_reference_fasta_fai.first(),
        [],
        []
    )
    ch_q20reads = SAMTOOLS_VIEW.out.bam
    ch_versions = ch_versions.mix(SAMTOOLS_VIEW.out.versions_samtools.first())

    /*
        BEGIN: GATK genotyping
            Create the reference sequence dictionary
            Mark duplicates
            Genotype per individual with HaplotypeCaller in GVCF mode
            Create the GenomicsDB
            Joint genotyping
            Add annotations
        NOTE: We do not split on intervals since the microbial genomes are typically
        very small. Some of the modules were therefore moved to local and modified.
    */

    // Create the sequence dictionary from the reference genome
    GATK4_CREATESEQUENCEDICTIONARY (
        ch_reference
    )
    reference_dictionary = GATK4_CREATESEQUENCEDICTIONARY.out.dict.first()
    ch_versions = ch_versions.mix(GATK4_CREATESEQUENCEDICTIONARY.out.versions_gatk4.first())
    ch_reference_dict = ch_reference.join(GATK4_CREATESEQUENCEDICTIONARY.out.dict, failOnMismatch: true).map { meta, _fasta, dict -> [ meta, dict ] }

    if (params.skip_markduplicates) {
        log.info 'Skipping duplicate marking: --skip_markduplicates is enabled. SAMTOOLS_VIEW-filtered BAMs will be indexed and passed directly to HaplotypeCaller.'
        // Duplicate marking can be inappropriate for targeted/restriction-based libraries.
        SAMTOOLS_INDEX_PASSDUPS (
            ch_q20reads
        )
        ch_versions = ch_versions.mix(SAMTOOLS_INDEX_PASSDUPS.out.versions_samtools.first())
        ch_bam_bai_marked = SAMTOOLS_INDEX_PASSDUPS.out.bai.join(ch_q20reads, failOnMismatch: true).map{meta, bai, bam -> [meta, bam, bai]}
    } else {
        log.info 'Duplicate marking is enabled. Running PICARD_MARKDUPLICATES before HaplotypeCaller.'
        // Mark duplicates for standard random-sheared library prep.
        PICARD_MARKDUPLICATES (
            ch_q20reads,
            ch_reference.first(),
            reference_faidx    // already a single-value channel (.first() above)
        )
        ch_versions = ch_versions.mix(PICARD_MARKDUPLICATES.out.versions_picard.first())
        ch_bam_bai_marked = PICARD_MARKDUPLICATES.out.bam.join(PICARD_MARKDUPLICATES.out.bai, failOnMismatch: true).map{meta, bam, bai -> [meta, bam, bai]}
    }

    // Genotype at the individual level with GATK HaplotypeCaller
    GATK4_HAPLOTYPECALLER (
        ch_bam_bai_marked,
        ch_reference.first(),
        reference_faidx,
        reference_dictionary
    )
    ch_versions = ch_versions.mix(GATK4_HAPLOTYPECALLER.out.versions_gatk4.first())

    // Build the GenomicsDBImport input channel, following sarek:
    // https://github.com/nf-core/sarek/blob/5fe5cdff171e3baed603b3990cab7f7fd3fcb992/subworkflows/local/bam_variant_calling_haplotypecaller/main.nf#L11
    ch_intervals = channel.fromPath(params.intervals)

    gvcfs = GATK4_HAPLOTYPECALLER.out.vcf.join(GATK4_HAPLOTYPECALLER.out.tbi, failOnMismatch: true).map{
        meta, gvcf, tbi -> [ meta, gvcf, tbi, 0]
    }
    gendb_input = gvcfs.map{
       _meta, gvcf, tbi, interval -> [
        [id:'joint_genotyping'], gvcf, tbi, interval
       ]
    }.groupTuple(by:3)
    .map{
        meta_list, gvcf, tbi, interval -> [
            meta_list[0], gvcf, tbi, interval
        ]
    }

    // Create the GenomicsDB workspace for GATK4 joint genotyping
    GATK4_GENOMICSDBIMPORT (
        gendb_input,
        ch_intervals
    )
    ch_versions = ch_versions.mix(GATK4_GENOMICSDBIMPORT.out.versions_gatk4.first())
    genotype_input = GATK4_GENOMICSDBIMPORT.out.genomicsdb.map{ meta, genomicsdb -> [ meta, genomicsdb, [], [], [] ] }

    GATK4_GENOTYPEGVCFS (
       genotype_input,
       ch_reference.first(),
       reference_faidx,
       reference_dictionary
    )
    ch_versions = ch_versions.mix(GATK4_GENOTYPEGVCFS.out.versions_gatk4.first())
    multisample_vcf_tbi = GATK4_GENOTYPEGVCFS.out.vcf.join(GATK4_GENOTYPEGVCFS.out.tbi).map{
        meta, vcf, tbi -> [meta, vcf, tbi]
    }

    /*
        BEGIN: Filtering of the multisample VCF
        At this point the joint VCF is ready but has a lot of false positives and includes
        structural variants. It might be desirable to start from the unfiltered results,
        which are available as an output, but we still apply best-practices-like filtering
        based on GATK annotations followed by reasonable hard filtering with VCFtools. The
        nf-core GATK4_SELECTVARIANTS module was modified to drop an unnecessary intervals
        option; we trust that the desired intervals were handled upfront.
    */

    SELECT_ALL (
        multisample_vcf_tbi
    )
    ch_versions = ch_versions.mix(SELECT_ALL.out.versions_gatk4.first())
    selectall_vcf_tbi = SELECT_ALL.out.vcf.join(SELECT_ALL.out.tbi).map{
        meta, vcf, tbi -> [meta, vcf, tbi]
    }

    GATK4_VARIANTFILTRATION (
        selectall_vcf_tbi,
        ch_reference,
        ch_reference_fai,
        ch_reference_dict
    )
    ch_versions = ch_versions.mix(GATK4_VARIANTFILTRATION.out.versions_gatk4.first())
    annotated_vcf_tbi = GATK4_VARIANTFILTRATION.out.vcf.join(GATK4_VARIANTFILTRATION.out.tbi).map{
        meta, vcf, tbi -> [meta, vcf, tbi]
    }

    SELECT_PASS (
        annotated_vcf_tbi
    )
    ch_versions = ch_versions.mix(SELECT_PASS.out.versions_gatk4.first())
    pass_vcf_tbi = SELECT_PASS.out.vcf.join(SELECT_PASS.out.tbi).map{
        meta, vcf, tbi -> [meta, vcf, tbi]
    }

    // SELECT_BIPASS output (joint_genotyping.biallelic.gatkfilters.vcf.gz) is published for
    // users who want the GATK-filtered biallelic set; nothing downstream consumes it.
    SELECT_BIPASS (
        pass_vcf_tbi
    )
    ch_versions = ch_versions.mix(SELECT_BIPASS.out.versions_gatk4.first())

    /*
        Iterative VCFtools filtering of the joint VCF, decomposed into single-task
        processes chained with aliases (mirrors the SELECT_* pattern). Operates on
        the .snps.gatkfilters joint VCF (SELECT_PASS). Thresholds are tuned via the
        vcf_* params; outgroups are flagged in the samplesheet (outgroup column).
        Each stage's VCF is collected for the per-stage summary.
    */
    // Outgroup sample IDs (empty channel when no sample is flagged -> ingroup step is skipped)
    ch_outgroups = ch_samplesheet
        .filter { meta, _reads -> ((meta.outgroup ?: 0) as Integer) == 1 }
        .map    { meta, _reads -> meta.id }
        .collectFile(name: 'outgroups.txt', newLine: true)

    ch_stages = channel.empty()

    // Seed: mean-depth floor
    VCF_MINDP ( pass_vcf_tbi.map { meta, vcf, _tbi -> [ meta, vcf ] }, [] )
    ch_stages = ch_stages.mix(VCF_MINDP.out.vcf.map { meta, vcf -> [ meta, '01_min_meanDP', vcf ] })

    // Iterative site/individual missingness rounds
    VCF_SITE_1   ( VCF_MINDP.out.vcf, [] )
    ch_stages = ch_stages.mix(VCF_SITE_1.out.vcf.map { meta, vcf -> [ meta, '02_site_1', vcf ] })
    VCF_RMINDV_1 ( VCF_SITE_1.out.vcf )
    ch_stages = ch_stages.mix(VCF_RMINDV_1.out.vcf.map { meta, vcf -> [ meta, '03_indiv_1', vcf ] })

    VCF_SITE_2   ( VCF_RMINDV_1.out.vcf, [] )
    ch_stages = ch_stages.mix(VCF_SITE_2.out.vcf.map { meta, vcf -> [ meta, '04_site_2', vcf ] })
    VCF_RMINDV_2 ( VCF_SITE_2.out.vcf )
    ch_stages = ch_stages.mix(VCF_RMINDV_2.out.vcf.map { meta, vcf -> [ meta, '05_indiv_2', vcf ] })

    VCF_SITE_3   ( VCF_RMINDV_2.out.vcf, [] )
    ch_stages = ch_stages.mix(VCF_SITE_3.out.vcf.map { meta, vcf -> [ meta, '06_site_3', vcf ] })
    VCF_RMINDV_3 ( VCF_SITE_3.out.vcf )
    ch_stages = ch_stages.mix(VCF_RMINDV_3.out.vcf.map { meta, vcf -> [ meta, '07_indiv_3', vcf ] })

    // Depth-outlier cut
    VCFTOOLS_DEPTH_OUTLIER ( VCF_RMINDV_3.out.vcf )
    ch_stages = ch_stages.mix(VCFTOOLS_DEPTH_OUTLIER.out.vcf.map { meta, vcf -> [ meta, '08_max_meanDP', vcf ] })

    // Optional final site-missingness pass
    ch_pre_clean = VCFTOOLS_DEPTH_OUTLIER.out.vcf
    if (params.vcf_max_missing_final != null) {
        VCF_FINAL ( VCFTOOLS_DEPTH_OUTLIER.out.vcf, [] )
        ch_stages = ch_stages.mix(VCF_FINAL.out.vcf.map { meta, vcf -> [ meta, '09_final_max_missing', vcf ] })
        ch_pre_clean = VCF_FINAL.out.vcf
    }

    // Cleaned VCF + analysis-ready subsets
    VCF_RMFILTERED ( ch_pre_clean, [] )
    ch_stages = ch_stages.mix(VCF_RMFILTERED.out.vcf.map { meta, vcf -> [ meta, '10_filtered', vcf ] })

    VCF_BIALLELIC ( VCF_RMFILTERED.out.vcf, [] )
    ch_stages = ch_stages.mix(VCF_BIALLELIC.out.vcf.map { meta, vcf -> [ meta, '11_biallelic', vcf ] })
    VCF_MAC       ( VCF_BIALLELIC.out.vcf, [] )
    ch_stages = ch_stages.mix(VCF_MAC.out.vcf.map { meta, vcf -> [ meta, '12_biallelic_mac', vcf ] })
    VCF_THIN      ( VCF_MAC.out.vcf, [] )
    ch_stages = ch_stages.mix(VCF_THIN.out.vcf.map { meta, vcf -> [ meta, '13_biallelic_mac_thin', vcf ] })

    // Ingroup-only product: channel-driven, runs only when >= 1 outgroup is flagged
    ch_ingroup_in = VCF_RMFILTERED.out.vcf.combine(ch_outgroups)
    VCF_INGROUP (
        ch_ingroup_in.map { meta, vcf, _outgroups -> [ meta, vcf ] },
        ch_ingroup_in.map { _meta, _vcf, outgroups -> outgroups }
    )
    ch_stages = ch_stages.mix(VCF_INGROUP.out.vcf.map { meta, vcf -> [ meta, '14_ingroup', vcf ] })

    // Per-stage SNP/individual summary + MultiQC content (00_input = the raw joint VCF)
    ch_stages = ch_stages.mix(pass_vcf_tbi.map { meta, vcf, _tbi -> [ meta, '00_input', vcf ] })
    ch_summary = ch_stages
        .toSortedList { a, b -> a[1] <=> b[1] }
        .map { rows ->
            def meta   = rows[0][0]
            def labels = rows.collect { row -> row[1] }
            def vcfs   = rows.collect { row -> row[2] }
            tuple(meta, labels, vcfs)
        }
    VCFTOOLS_SUMMARY ( ch_summary )
    ch_multiqc_files = ch_multiqc_files.mix(VCFTOOLS_SUMMARY.out.mqc.flatten())

    // Compress + index the final products
    ch_products = VCF_RMFILTERED.out.vcf
        .mix(VCF_BIALLELIC.out.vcf, VCF_MAC.out.vcf, VCF_THIN.out.vcf, VCF_INGROUP.out.vcf)
        .groupTuple()
    BGZIP_TABIX ( ch_products )

    /*
        Derive the handoff channels for the polyploid back end (EBG + updog) on the
        candidate biallelic SNP set (ingroup, pre-MAC/thin). Samples are grouped by
        samplesheet ploidy. These are always computed; the top-level workflow decides
        whether to run POLYPLOID_GENOTYPING (--step all) or stop here (--step diploid).
    */
    // Candidate VCF: ingroup-biallelic when outgroups are flagged, else biallelic
    ch_candidate = VCF_INGROUP.out.vcf.concat(VCF_BIALLELIC.out.vcf).first()

    // Ingroup samples (outgroup == 0): ploidy map, distinct ploidies, BAMs
    ch_ingroup_sheet = ch_samplesheet.filter { meta, _reads -> ((meta.outgroup ?: 0) as Integer) == 0 }
    ch_ploidy_map = ch_ingroup_sheet
        .map { meta, _reads -> "${meta.id}\t${meta.ploidy}" }
        .collectFile(name: 'sample_ploidy.tsv', newLine: true)
    ch_ploidies = ch_ingroup_sheet.map { meta, _reads -> (meta.ploidy as Integer) }.unique()

    ch_ingroup_bb   = ch_bam_bai_marked.filter { meta, _bam, _bai -> ((meta.outgroup ?: 0) as Integer) == 0 }
    ch_ingroup_bams = ch_ingroup_bb.map { _meta, bam, _bai -> bam }.collect()
    ch_ingroup_bais = ch_ingroup_bb.map { _meta, _bam, bai -> bai }.collect()

    emit:
    candidate     = ch_candidate                        // channel: [ val(meta), path(vcf) ]
    ingroup_bams  = ch_ingroup_bams                     // channel: [ [bam, ...] ]
    ingroup_bais  = ch_ingroup_bais                     // channel: [ [bai, ...] ]
    reference     = ch_reference.first()                // channel: [ val(name), path(fasta) ]
    fai           = reference_faidx.map { _meta, fai -> fai } // channel: [ path(fai) ]
    ploidy_map    = ch_ploidy_map                       // channel: [ path(sample_ploidy.tsv) ]
    ploidies      = ch_ploidies                         // channel: val(ploidy)
    multiqc_files = ch_multiqc_files                    // channel: multiqc input files
    versions      = ch_versions                         // channel: [ path(versions.yml) ]
}
