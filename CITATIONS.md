# tileylab/pgp: Citations

tileylab/pgp has no publication of its own yet. If you use it, please cite the repository (<https://github.com/tileylab/pgp>) and the version you ran, together with the tools below that your run used. The "Methods Description" section of each run's MultiQC report lists the tools that run used, with references.

## [nf-core](https://pubmed.ncbi.nlm.nih.gov/32055031/)

> Ewels PA, Peltzer A, Fillinger S, Patel H, Alneberg J, Wilm A, Garcia MU, Di Tommaso P, Nahnsen S. The nf-core framework for community-curated bioinformatics pipelines. Nat Biotechnol. 2020 Mar;38(3):276-278. doi: 10.1038/s41587-020-0439-x. PubMed PMID: 32055031.

## [Nextflow](https://pubmed.ncbi.nlm.nih.gov/28398311/)

> Di Tommaso P, Chatzou M, Floden EW, Barja PP, Palumbo E, Notredame C. Nextflow enables reproducible computational workflows. Nat Biotechnol. 2017 Apr 11;35(4):316-319. doi: 10.1038/nbt.3820. PubMed PMID: 28398311.

## Pipeline tools

Grouped by the stage of the pipeline that uses them. The read preprocessing, mapping and variant calling tools run with `--step all` and `--step diploid`; the polyploid genotyping tools run with `--step all` and `--step polyploid`.

### Read QC and preprocessing

- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/): read quality reports.

  > Andrews, S. (2010). FastQC: A Quality Control Tool for High Throughput Sequence Data [Online].

- [fastp](https://pubmed.ncbi.nlm.nih.gov/30423086/): adapter and quality trimming.

  > Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics. 2018 Sep 1;34(17):i884-i890. doi: 10.1093/bioinformatics/bty560. PubMed PMID: 30423086; PubMed Central PMCID: PMC6129281.

  > Chen S. Ultrafast one-pass FASTQ data preprocessing, quality control, and deduplication using fastp. iMeta. 2023 May;2(2):e107. doi: 10.1002/imt2.107. PubMed PMID: 38868435; PubMed Central PMCID: PMC10989850.

- [BBDuk (BBTools)](https://jgi.doe.gov/data-and-tools/software-tools/bbtools/): removal of PhiX reads after trimming.

  > Bushnell B. BBMap: A Fast, Accurate, Splice-Aware Aligner. Lawrence Berkeley National Laboratory; 2014. Report No.: LBNL-7065E. Available from: https://www.osti.gov/biblio/1241166.

### Mapping and alignment processing

- [BWA](https://pubmed.ncbi.nlm.nih.gov/19451168/): read mapping with BWA-MEM.

  > Li H, Durbin R. Fast and accurate short read alignment with Burrows-Wheeler transform. Bioinformatics. 2009 Jul 15;25(14):1754-60. doi: 10.1093/bioinformatics/btp324. PubMed PMID: 19451168; PubMed Central PMCID: PMC2705234.

  > Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997 [q-bio.GN]. 2013.

- [SAMtools](https://pubmed.ncbi.nlm.nih.gov/33590861/): filtering, sorting, indexing and statistics of alignments, and the pileups behind EBG's per-locus error model.

  > Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer N, Marth G, Abecasis G, Durbin R; 1000 Genome Project Data Processing Subgroup. The Sequence Alignment/Map format and SAMtools. Bioinformatics. 2009 Aug 15;25(16):2078-9. doi: 10.1093/bioinformatics/btp352. PubMed PMID: 19505943; PubMed Central PMCID: PMC2723002.

  > Danecek P, Bonfield JK, Liddle J, Marshall J, Ohan V, Pollard MO, Whitwham A, Keane T, McCarthy SA, Davies RM, Li H. Twelve years of SAMtools and BCFtools. GigaScience. 2021 Feb 16;10(2):giab008. doi: 10.1093/gigascience/giab008. PubMed PMID: 33590861; PubMed Central PMCID: PMC7931819.

- [HTSlib](https://pubmed.ncbi.nlm.nih.gov/33594436/): `bgzip` compression and `tabix` indexing of the VCFtools products (skipped with `--skip_vcftools`).

  > Bonfield JK, Marshall J, Danecek P, Li H, Ohan V, Whitwham A, Keane T, Davies RM. HTSlib: C library for reading/writing high-throughput sequencing data. GigaScience. 2021 Feb 16;10(2):giab007. doi: 10.1093/gigascience/giab007. PubMed PMID: 33594436; PubMed Central PMCID: PMC7931820.

- [Picard](https://broadinstitute.github.io/picard/): duplicate marking with MarkDuplicates (skipped with `--skip_markduplicates`).

  > Broad Institute. Picard Toolkit. 2019. Broad Institute, GitHub Repository. https://broadinstitute.github.io/picard/.

### Variant calling and filtering

- [GATK](https://pubmed.ncbi.nlm.nih.gov/20644199/): HaplotypeCaller, GenomicsDBImport and GenotypeGVCFs joint genotyping, SelectVariants, and best-practice hard filtering with VariantFiltration.

  > McKenna A, Hanna M, Banks E, Sivachenko A, Cibulskis K, Kernytsky A, Garimella K, Altshuler D, Gabriel S, Daly M, DePristo MA. The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data. Genome Res. 2010 Sep;20(9):1297-303. doi: 10.1101/gr.107524.110. PubMed PMID: 20644199; PubMed Central PMCID: PMC2928508.

  > Poplin R, Ruano-Rubio V, DePristo MA, Fennell TJ, Carneiro MO, Van der Auwera GA, Kling DE, Gauthier LD, Levy-Moonshine A, Roazen D, Shakir K, Thibault J, Chandran S, Whelan C, Lek M, Gabriel S, Daly MJ, Neale B, MacArthur DG, Banks E. Scaling accurate genetic variant discovery to tens of thousands of samples. bioRxiv. 2017. doi: 10.1101/201178.

  > Van der Auwera GA, Carneiro MO, Hartl C, Poplin R, Del Angel G, Levy-Moonshine A, Jordan T, Shakir K, Roazen D, Thibault J, Banks E, Garimella KV, Altshuler D, Gabriel S, DePristo MA. From FastQ data to high confidence variant calls: the Genome Analysis Toolkit best practices pipeline. Curr Protoc Bioinformatics. 2013;43:11.10.1-11.10.33. doi: 10.1002/0471250953.bi1110s43. PubMed PMID: 25431634; PubMed Central PMCID: PMC4243306.

- [VCFtools](https://pubmed.ncbi.nlm.nih.gov/21653522/): iterative depth and missing-data filtering, and the biallelic, MAC, thinned and ingroup subsets (skipped with `--skip_vcftools`).

  > Danecek P, Auton A, Abecasis G, Albers CA, Banks E, DePristo MA, Handsaker RE, Lunter G, Marth GT, Sherry ST, McVean G, Durbin R; 1000 Genomes Project Analysis Group. The variant call format and VCFtools. Bioinformatics. 2011 Aug 1;27(15):2156-8. doi: 10.1093/bioinformatics/btr330. PubMed PMID: 21653522; PubMed Central PMCID: PMC3137218.

### Polyploid genotyping

- [EBG](https://github.com/pblischak/polyploid-genotyping): polyploid genotyping with per-locus sequencing error.

  > Blischak PD, Kubatko LS, Wolfe AD. SNP genotyping and parameter estimation in polyploids using low-coverage sequencing data. Bioinformatics. 2018 Feb 1;34(3):407-415. doi: 10.1093/bioinformatics/btx587. PubMed PMID: 29028881.

- [updog](https://github.com/dcgerard/updog): polyploid genotyping. The second reference describes the prior models chosen with `--updog_model`, including the default `norm`.

  > Gerard D, Ferrão LFV, Garcia AAF, Stephens M. Genotyping Polyploids from Messy Sequencing Data. Genetics. 2018 Nov;210(3):789-807. doi: 10.1534/genetics.118.301468. PubMed PMID: 30185430; PubMed Central PMCID: PMC6218231.

  > Gerard D, Ferrão LFV. Priors for genotyping polyploids. Bioinformatics. 2020 Mar 1;36(6):1795-1800. doi: 10.1093/bioinformatics/btz852. PubMed PMID: 32176767.

- [R](https://www.R-project.org/): runs updog.

  > R Core Team (2024). R: A language and environment for statistical computing. R Foundation for Statistical Computing, Vienna, Austria. https://www.R-project.org/.

### Reporting

- [MultiQC](https://pubmed.ncbi.nlm.nih.gov/27312411/): the run report.

  > Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics. 2016 Oct 1;32(19):3047-8. doi: 10.1093/bioinformatics/btw354. Epub 2016 Jun 16. PubMed PMID: 27312411; PubMed Central PMCID: PMC5039924.

## Software packaging/containerisation tools

- [Anaconda](https://anaconda.com)

  > Anaconda Software Distribution. Computer software. Vers. 2-2.4.0. Anaconda, Nov. 2016. Web.

- [Bioconda](https://pubmed.ncbi.nlm.nih.gov/29967506/)

  > Grüning B, Dale R, Sjödin A, Chapman BA, Rowe J, Tomkins-Tinch CH, Valieris R, Köster J; Bioconda Team. Bioconda: sustainable and comprehensive software distribution for the life sciences. Nat Methods. 2018 Jul;15(7):475-476. doi: 10.1038/s41592-018-0046-7. PubMed PMID: 29967506.

- [BioContainers](https://pubmed.ncbi.nlm.nih.gov/28379341/)

  > da Veiga Leprevost F, Grüning B, Aflitos SA, Röst HL, Uszkoreit J, Barsnes H, Vaudel M, Moreno P, Gatto L, Weber J, Bai M, Jimenez RC, Sachsenberg T, Pfeuffer J, Alvarez RV, Griss J, Nesvizhskii AI, Perez-Riverol Y. BioContainers: an open-source and community-driven framework for software standardization. Bioinformatics. 2017 Aug 15;33(16):2580-2582. doi: 10.1093/bioinformatics/btx192. PubMed PMID: 28379341; PubMed Central PMCID: PMC5870671.

- [Docker](https://dl.acm.org/doi/10.5555/2600239.2600241)

  > Merkel, D. (2014). Docker: lightweight linux containers for consistent development and deployment. Linux Journal, 2014(239), 2. doi: 10.5555/2600239.2600241.

- [Singularity](https://pubmed.ncbi.nlm.nih.gov/28494014/)

  > Kurtzer GM, Sochat V, Bauer MW. Singularity: Scientific containers for mobility of compute. PLoS One. 2017 May 11;12(5):e0177459. doi: 10.1371/journal.pone.0177459. eCollection 2017. PubMed PMID: 28494014; PubMed Central PMCID: PMC5426675.
