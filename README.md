# tileylab/pgp

[![CI](https://github.com/tileylab/pgp/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/tileylab/pgp/actions/workflows/ci.yml)
[![nf-test](https://github.com/tileylab/pgp/actions/workflows/nf-test.yml/badge.svg?branch=main)](https://github.com/tileylab/pgp/actions/workflows/nf-test.yml)
[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)

## Introduction

> [!WARNING]
> This project is not intended for use yet. I am migrating it over from a basic diploid genotype caller workflow and it will take time to iron out the issues.

**tileylab/pgp** is a reference-based genotyping pipeline with options for polyploids. Depending on the entry point (below), you provide a reference genome plus either a samplesheet of Illumina reads (single- or paired-end FASTQ) or a pre-existing multisample VCF with one BAM per sample. Reads are mapped to the reference with BWA and genotypes called with GATK. Some read quality statistics are reported along the way and basic hard filtering is performed at the end, but users need to check that filtering is sufficient and appropriate. The candidate hard-filtered SNPs can then be genotyped under polyploid models with [EBG](https://github.com/pblischak/polyploid-genotyping) and [updog](https://github.com/dcgerard/updog), using each sample's ploidy from the samplesheet, and the two methods are compared to find where they agree and disagree. See [docs/usage.md](docs/usage.md#polyploid-genotyping-ebg--updog).

### Entry points (`--step`)

The pipeline has three entry points, selected with `--step`:

| `--step`        | What runs                                                                                                   | You provide                                         | Main outputs                                                        |
| --------------- | ----------------------------------------------------------------------------------------------------------- | --------------------------------------------------- | ------------------------------------------------------------------- |
| `diploid`       | FASTQ front end: QC/trimming → BWA → GATK joint genotyping → hard filtering. Stops before polyploid genotyping. | FASTQ samplesheet, `--reference`, `--intervals`     | `fastqc/` through `select/`, and `vcftools/` (incl. the candidate SNP VCF) |
| `all` (default) | The `diploid` front end, then EBG + updog and their comparison.                                             | The same as `diploid`, with each sample's real `ploidy` | Everything from `diploid`, plus `genotyping/`                        |
| `polyploid`     | EBG + updog and their comparison only.                                                                      | BAM samplesheet, `--vcf`, `--reference`             | `genotyping/`                                                       |

1. **`--step diploid`** — run the FASTQ front end (mapping → GATK → hard filtering) and **stop before** polyploid genotyping. Use this when every sample really is diploid, or when ploidy is unknown and you want to estimate it externally from the diploid VCF.
2. **`--step all`** (default) — run the front end **and then** polyploid genotyping (EBG + updog). Use this when ploidy is already known and recorded in the samplesheet.
3. **`--step polyploid`** — **skip the front end** and genotype a pre-existing multisample biallelic VCF (`--vcf`) directly under the polyploid models. The samplesheet supplies each sample's `ploidy` and a `bam` (used for EBG's per-locus error model). This is the back half of the [round trip](#round-trip-estimate-ploidy-outside-pgp): run `--step diploid`, estimate ploidy externally, then come back with the same VCF and an updated samplesheet.

The VCF given to `--step polyploid` must conform to the standard multisample VCF the diploid front end produces. The pipeline checks it before genotyping and stops, listing the offending sites, if:

- `AD` (per-genotype allelic depths) is not declared in the header, or is missing from a record's `FORMAT`;
- any record is not a biallelic SNP (exactly one ALT allele; REF and ALT single bases);
- a `CHROM:POS` site appears more than once (for example after splitting multiallelic records with `bcftools norm -m-`);
- a samplesheet `sample` id is not a column in the VCF. (VCF samples that are not in the samplesheet are ignored, with a warning.)

The pipeline does not reformat VCFs: preparing a conforming VCF is up to the user.

(`--no_polyploids` is a deprecated alias for `--step diploid`.)

### Round trip: estimate ploidy outside pgp

When ploidy is unknown, run the diploid front end, estimate ploidy with your tool of choice, then come back for polyploid genotyping:

1. **Run `--step diploid`**, for example with `--outdir results_diploid`.
2. **Estimate ploidy** from `results_diploid/vcftools/joint_genotyping.ingroup.biallelic.vcf.gz` (or `joint_genotyping.biallelic.vcf.gz` when no sample is flagged as an outgroup). This is the same candidate SNP set that `--step all` genotypes.
3. **Write a polyploid samplesheet** with one row per sample: its estimated `ploidy`, and `bam` set to `results_diploid/picard/<sample>.bam` (or `results_diploid/samtools/<sample>.q20.bam` if you ran with `--skip_markduplicates`). These are the BAMs `--step all` uses for EBG's error model. Leave out samples that VCFtools removed for missing data (listed in `results_diploid/vcftools/reports/indiv_*.remove.txt`), because they are no longer columns in the VCF. Outgroup rows can be left out, or kept with an empty `bam`.
4. **Run `--step polyploid`** with that samplesheet, `--vcf` pointing at the VCF from step 2, and the same `--reference`.

This genotypes the same candidate SNPs from the same BAMs that `--step all` would use with the updated ploidies, with one difference: EBG's per-locus error is pooled only over the BAMs you list, whereas `--step all` also pools ingroup samples that missing-data filtering later removed.

### Some simplifying assumptions

1. One row per sample
   - Each sample is one row in the samplesheet: one FASTQ pair, or one FASTQ file for single-end data. The pipeline does not combine reads from multiple lanes, runs or libraries of the same individual; doing that beforehand is the user's responsibility. A sample id that appears on more than one row is rejected at startup.
2. Genotyping is not scattered across intervals
   - Intervals can be defined for large genomes; these would be specific known regions of the reference genome with some biological relevance, such as individual chromosomes. These intervals are used to _scatter-gather_ genotyping operations such that each chromosome is an independent compute job. One could define multiple intervals on a genome comprised of a single haploid chromosome, but the computational benefits diminish with many small intervals as opposed to a few large ones. Namely, this creates a lot of extra IO and extra work on recombining the resulting _vcfs_ into a single genome-wide _vcf_. Thus, genotyping is not scattered, in favor of not spinning up many trivial compute requests. `--intervals` is still required for `--step all` and `--step diploid`, because GATK GenomicsDBImport needs the list of contigs to import.

### An important note

Some filtering of the multisample vcf is done based on the GATK best practices. This might not always be a good idea, so the vcfs at various stages are provided. Some additional hard filtering can be done based on depth and missing data cutoffs provided in the config, but this is a bit subjective and may require data exploration and judgement calls if losing many samples or important samples. Thus, the goal of this pipeline is to get the computational load of genotyping done and dealing with all of the GATK steps in a containerized environment. Some additional bespoke software for polyploid genotyping have also been containerized to ease implementation barriers. Some care in the evaluation of results on a case-by-case basis is needed though.

Development of **tileylab/pgp** borrowed heavily from [sarek](https://github.com/nf-core/sarek) to learn how to finesse various nf-core modules. Many of the GATK modules were copied over to `modules/local` and modified for narrower purposes.

## Usage

### Requirements and Nextflow version compatibility

- **Nextflow 25.10.0 or later** (enforced by `manifest.nextflowVersion`), with Java 17 or later (tested with Java 21).
- **A container engine** (Docker, Singularity/Apptainer, Podman, ...) for `--step all` and `--step polyploid`. The `conda`/`mamba` profiles can run `--step diploid` only, because EBG and updog are distributed as containers.

Each stable Nextflow release line from the minimum up has been tested with the full test suite: all three entry points, input validation, and flags typed on the command line.

| Nextflow          | Status            | Tested releases           | Notes |
| ----------------- | ----------------- | ------------------------- | ----- |
| 25.04.x and older | **Not supported** | —                         | Nextflow stops at startup: `Plugin nf-schema@2.7.2 requires Nextflow version >=25.10.0`. |
| 25.10.x           | Supported         | 25.10.0, 25.10.4, 25.10.9 | Nextflow's legacy syntax parser is the default. |
| 26.04.x           | Supported         | 26.04.9                   | The strict syntax parser becomes the default; pgp passes it, so no opt-out is needed. |
| 26.10.x           | Supported         | 26.10.7                   | `nextflow lint` lists the process `when:` sections as deprecated; they still work and print nothing at run time. |
| Edge releases     | Not tested        | —                         | |

The nf-test workflow tests every change on 25.10.0 and 26.10.7.

- **Pin a version** for reproducibility: `NXF_VER=26.10.7 nextflow run tileylab/pgp ...` downloads and runs exactly that release.
- **Changing Nextflow versions mid-project can invalidate `-resume`.** Nextflow 25.10, 26.04 and 26.10 each changed how some task inputs are hashed, so affected steps re-run once after an upgrade.
- **For maintainers:** when a new stable Nextflow release comes out (April and October), update the newest version in the `NXF_VER` matrices of [`.github/workflows/nf-test.yml`](.github/workflows/nf-test.yml) (tests) and [`.github/workflows/ci.yml`](.github/workflows/ci.yml) (lint), and this table, once both workflows pass. When the minimum moves to 26.04, remove the 25.x compatibility settings in `nextflow.config` (`manifest.defaultBranch` and both `nextflow.enable.configProcessNamesValidation` lines), and consider nf-schema 3.x together with a re-sync of `subworkflows/nf-core/utils_nfschema_plugin` (keep its marked local change).

### Samplesheet

The pipeline takes a comma-separated samplesheet with **one row per sample**. Which columns are required depends on `--step`:

| Column     | Type    | Description |
| ---------- | ------- | ----------- |
| `sample`   | string  | Sample identifier: unique (one row per sample), no spaces. Becomes `meta.id` in the workflow. For `--step polyploid` it must match the sample's column name in the `--vcf`. **Required.** |
| `fastq_1`  | path    | Gzipped FASTQ for read 1 (`.fastq.gz` or `.fq.gz`). **Required for `--step all`/`diploid`**; not used by `--step polyploid`. |
| `fastq_2`  | path    | Gzipped FASTQ for read 2. Leave empty for single-end data. |
| `species`  | string  | Species, population, or other grouping label. No spaces. Optional. |
| `ploidy`   | integer | Sample ploidy (positive integer, ≥ 1). Groups ingroup samples for EBG/updog. **Required.** |
| `outgroup` | integer | `0` for ingroup, `1` for outgroup. Outgroups are dropped from the ingroup-only VCFtools product and are not genotyped by EBG/updog. Defaults to `0` if omitted. |
| `bam`      | path    | Coordinate-sorted BAM aligned to the same `--reference`; the pipeline indexes it. **Required for ingroup rows with `--step polyploid`** (it feeds EBG's error model); outgroup rows may leave it empty. Ignored by `--step all`/`diploid`. |

Combining reads from multiple lanes, runs or libraries of one individual is the user's responsibility: a `sample` id that appears on more than one row is rejected at startup.

FASTQ front end (`--step all`/`diploid`); for single-end data leave `fastq_2` empty:

```csv
sample,fastq_1,fastq_2,species,ploidy,outgroup
SRR19908723,data/SRR19908723.R1.fastq.gz,data/SRR19908723.R2.fastq.gz,Vdarrowii,2,0
SRR19908722,data/SRR19908722.R1.fastq.gz,data/SRR19908722.R2.fastq.gz,Vdarrowii,2,0
SRR19908705,data/SRR19908705.R1.fastq.gz,data/SRR19908705.R2.fastq.gz,Vdarrowii,2,1
```

VCF-in (`--step polyploid`), written here for the [round trip](#round-trip-estimate-ploidy-outside-pgp) after a diploid run into `results_diploid/` (the outgroup keeps its row with an empty `bam`):

```csv
sample,species,ploidy,outgroup,bam
SRR19908723,Vdarrowii,4,0,results_diploid/picard/SRR19908723.bam
SRR19908722,Vdarrowii,4,0,results_diploid/picard/SRR19908722.bam
SRR19908705,Vdarrowii,2,1,
```

Relative paths are resolved against the directory you launch Nextflow from; otherwise use absolute paths. Templates: [`assets/samplesheet.csv`](assets/samplesheet.csv) (FASTQ) and [`assets/samplesheet_polyploid.csv`](assets/samplesheet_polyploid.csv) (VCF-in). Validation rules are in [`assets/schema_input.json`](assets/schema_input.json).

### Required inputs

| Flag          | Description                                                                                                                                                      |
| ------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--input`     | Path to the samplesheet described above. Always required.                                                                                                        |
| `--outdir`    | Output directory. Always required.                                                                                                                               |
| `--step`      | Entry point: `all` (default), `diploid`, or `polyploid`. See [Entry points](#entry-points---step).                                                              |
| `--reference` | FASTA reference genome (`.fa`, `.fasta`, optionally `.gz`). Required for all steps (BWA/GATK for `all`/`diploid`; `samtools mpileup` over the BAMs for `polyploid`). |
| `--intervals` | GATK-style intervals list passed to `GenomicsDBImport`. **Required for `--step all`/`diploid`** (not used by `polyploid`). Prepare with `bin/prepare_intervals.py`. |
| `--vcf`       | Pre-existing multisample biallelic VCF (with per-genotype `AD`) to genotype. **Required for `--step polyploid`** (ignored otherwise).                             |

The PhiX contamination reference used by `BBMAP_BBDUK` ships with the pipeline at `assets/phix174_ill.ref.fa` — there is no command-line flag for it.

### Example invocations

Default: FASTQ front end, then polyploid genotyping (`--step all`), with Docker:

```bash
nextflow run tileylab/pgp \
    --input pgp_data/samplesheet.csv \
    --outdir pgp_result \
    --reference pgp_data/ref/ref.fa \
    --intervals pgp_data/ref/intervals.list \
    -profile docker
```

The same with Singularity on Slurm:

```bash
nextflow run tileylab/pgp \
    --input pgp_data/samplesheet.csv \
    --outdir pgp_result \
    --reference pgp_data/ref/ref.fa \
    --intervals pgp_data/ref/intervals.list \
    --slurm_queue compute \
    -profile slurm,singularity
```

Diploid only (`--step diploid`), the first half of the [round trip](#round-trip-estimate-ploidy-outside-pgp):

```bash
nextflow run tileylab/pgp \
    --step diploid \
    --input pgp_data/samplesheet.csv \
    --outdir results_diploid \
    --reference pgp_data/ref/ref.fa \
    --intervals pgp_data/ref/intervals.list \
    -profile docker
```

VCF-in polyploid genotyping (`--step polyploid`), the second half, using the diploid run's candidate VCF:

```bash
nextflow run tileylab/pgp \
    --step polyploid \
    --input pgp_data/polyploid_samplesheet.csv \
    --vcf results_diploid/vcftools/joint_genotyping.ingroup.biallelic.vcf.gz \
    --reference pgp_data/ref/ref.fa \
    --outdir results_polyploid \
    -profile docker
```

### Available profiles

Multiple profiles can be combined (e.g. `-profile slurm,singularity`):

- **Containers / package managers:** `docker`, `singularity`, `apptainer`, `podman`, `shifter`, `charliecloud`, `wave`, `conda`, `mamba` (EBG and updog are container-only, so `conda`/`mamba` can run `--step diploid` only)
- **Executors:** `slurm` (use `--slurm_queue <partition>` to pin a partition; otherwise the cluster default is used)
- **Architecture:** `arm64`, `emulate_amd64`, `gpu`
- **Testing:** `test` (runs `--step diploid` on the bundled synthetic dataset under `tests/data/`)

### Notable pre-configured behavior

A few things are baked into `conf/modules.config` rather than exposed as flags:

- Only properly paired reads with mapping quality ≥ 20 are retained for genotyping (`samtools view -b -q 20 -f 2 -F 4`).
- Per-process CPU and memory overrides live in `conf/modules.config` (kept here so module `main.nf` files stay lint-clean).
- `HaplotypeCaller` runs in `GVCF` mode. Switch to `BP_RESOLUTION` there if you need per-site genotype information (e.g. to distinguish invariant from data-deficient).

### Hard filtering strategy

Variant filtering runs in two stages after joint genotyping, both configured through `ext.args` in [`conf/modules.config`](conf/modules.config):

1. **GATK best-practice hard filters** — `GATK4_VARIANTFILTRATION` flags SNPs failing standard thresholds (`FS > 60`, `MQ < 40`, `ReadPosRankSum < -8`, `MQRankSum < -12.5`, `QD < 2`, `SOR > 3`) and `SELECT_PASS` keeps the `PASS` sites (`*.snps.gatkfilters.vcf.gz`).
2. **VCFtools iterative filtering** — a chain of single-task processes applies a mean-depth floor, three alternating rounds of site-missingness (`--max-missing`) and individual-missingness removal, a high-depth outlier cut, then biallelic / MAC / thin / ingroup subsets. Per-stage SNP and individual counts are reported in `results/vcftools/reports/vcftools_filtering_summary.tsv` and the MultiQC report.

The VCFtools thresholds are exposed as `--vcf_*` parameters (e.g. `--vcf_mac`, `--vcf_site_missing`); the GATK expressions and any other flag are changed by overriding the relevant process `ext.args` in `conf/modules.config` or a `-c` config. See [`docs/usage.md`](docs/usage.md#hard-filtering-strategy) for the full strategy and worked `ext.args` examples.

## Credits

tileylab/pgp was originally written by George P. Tiley.

## Contributions and Support

To report a problem or contribute, please open an [issue](https://github.com/tileylab/pgp/issues) or a pull request on GitHub.

## Citations

tileylab/pgp has no publication of its own yet. If you use it, please cite this repository and the version you ran, together with the tools your run used. References for every tool in the pipeline are in [`CITATIONS.md`](CITATIONS.md), and the "Methods Description" section of each run's MultiQC report lists the tools that run used, with references.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
