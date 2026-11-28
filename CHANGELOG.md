# tileylab/pgp: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased]

Initial release of tileylab/pgp, created with the [nf-core](https://nf-co.re/) template (nf-core/tools 3.5.2). The pipeline genotypes Illumina reads against a reference with GATK, then genotypes the candidate SNPs under polyploid models with EBG and updog. See the [README](README.md) for usage.

### `Added`

- **Three entry points, selected with `--step`:**
  - `all` (default): the FASTQ front end, then polyploid genotyping.
  - `diploid`: the FASTQ front end only.
  - `polyploid`: polyploid genotyping of an existing multisample VCF.
  - Together, `diploid` and `polyploid` form a round trip for when ploidy is unknown: run `--step diploid`, estimate ploidy outside pgp, then run `--step polyploid` on the same candidate VCF and BAMs.
- **FASTQ front end** (`--step all` and `--step diploid`):
  - read QC with FastQC;
  - trimming with fastp, then PhiX removal with BBDuk (the PhiX reference ships in `assets/`);
  - mapping with BWA-MEM;
  - alignment filtering with samtools, keeping properly paired reads with mapping quality ≥ 20;
  - duplicate marking with Picard MarkDuplicates, which `--skip_markduplicates` skips;
  - alignment statistics from samtools stats, flagstat and idxstats.
- **GATK joint genotyping:** HaplotypeCaller in GVCF mode, GenomicsDBImport over `--intervals`, and GenotypeGVCFs. SNPs are selected and hard filtered with the GATK best-practice expressions, producing the `PASS` and biallelic `PASS` sets.
- **VCFtools iterative filtering:**
  - a mean-depth floor;
  - three alternating rounds of site- and individual-missingness filtering;
  - a high-depth outlier cut;
  - biallelic, minor-allele-count, thinned and ingroup-only subsets.
  - Thresholds are set with the `--vcf_*` parameters, and `--skip_vcftools` turns the stage off (with `--step diploid` only).
  - SNP and individual counts at each stage are reported in a summary table and in the MultiQC report.
- **Outgroups:** the samplesheet `outgroup` column marks samples that are kept through joint genotyping but left out of the ingroup-only candidate VCF and of polyploid genotyping.
- **Polyploid genotyping** (`--step all` and `--step polyploid`). Samples are grouped by their samplesheet `ploidy`, and each group is genotyped with:
  - EBG (`--ebg_model`, `--ebg_iters`), using a per-locus sequencing error rate estimated with `samtools mpileup` over the BAMs;
  - updog (`--updog_model`).
  - The two methods' calls are then compared per SNP and individual.
- **`--step polyploid` input checks:** the samplesheet takes a `bam` column, required for ingroup samples. Before genotyping, the pipeline checks the `--vcf` and stops, listing the offending sites, if:
  - per-genotype `AD` is missing;
  - any record is not a biallelic SNP;
  - a `CHROM:POS` site appears more than once;
  - a samplesheet sample is not a VCF column.
- **Samplesheet validation** with nf-schema: one row per sample, single- or paired-end FASTQ, and repeated sample ids rejected at startup. Templates: `assets/samplesheet.csv` (FASTQ) and `assets/samplesheet_polyploid.csv` (VCF-in).
- **Helper scripts:**
  - `bin/prepare_intervals.py`, to build the `--intervals` list;
  - `bin/fix_fastq_pair_headers.py`, to normalize SRA-style FASTQ headers before a run.
- **Profiles:**
  - `slurm`, with `--slurm_queue` to choose a partition;
  - `test`, which runs `--step diploid` on a bundled synthetic dataset.
- **Methods text:** the MultiQC report's Methods Description lists the tools the run used, with references.
- **Tests and CI:**
  - an nf-test suite covering the three entry points, input validation, flags typed on the command line, and local modules;
  - GitHub Actions workflows that run `nextflow lint` (CI) and the nf-test suite on Nextflow 25.10.0 and 26.10.7, with status badges in the README.

### `Dependencies`

Versions as reported in `pipeline_info/pgp_software_mqc_versions.yml`.

| Dependency | Version     |
| ---------- | ----------- |
| Nextflow   | ≥ 25.10.0   |
| nf-schema  | 2.7.2       |
| BBMap      | 39.18       |
| BWA        | 0.7.19      |
| EBG        | 0.4.0-alpha |
| fastp      | 1.0.1       |
| FastQC     | 0.12.1      |
| GATK4      | 4.6.2.0     |
| HTSlib     | 1.22.1      |
| MultiQC    | 1.32        |
| Picard     | 3.4.0       |
| Python     | 3.12        |
| R          | 4.4.2       |
| SAMtools   | 1.22.1      |
| updog      | 2.1.7       |
| VCFtools   | 0.1.16      |

### `Deprecated`

- `--no_polyploids`: an alias for `--step diploid`; use `--step diploid` instead.
