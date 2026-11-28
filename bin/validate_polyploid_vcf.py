#!/usr/bin/env python3
"""Pre-flight validation of a user-supplied VCF for --step polyploid.

The polyploid back end (EBG + updog) consumes a multisample, biallelic-SNP VCF that
carries a per-genotype ``AD`` field, with sample columns named to match the samplesheet
``sample`` ids. This script fails fast with an actionable message when a supplied VCF
does not conform; it does NOT reformat the VCF (that is the user's responsibility).

Checks:
  1. a ``#CHROM`` header line is present;
  2. ``AD`` is declared in a ``##FORMAT`` line and present in every record's FORMAT;
  3. every record is a biallelic SNP (one ALT allele; REF and ALT both single bases);
  4. every site (CHROM:POS) appears only once -- repeated sites, e.g. from multiallelic
     records split with ``bcftools norm -m-``, would crash updog (duplicate row names)
     and collide in the EBG/updog comparison;
  5. every samplesheet sample (from the ploidy map) is a column in the VCF header
     (a samplesheet sample missing from the VCF would otherwise be silently dropped).
VCF samples absent from the ploidy map are reported as a warning (intentionally dropped).

Usage: validate_polyploid_vcf.py --vcf <file.vcf[.gz]> --ploidy-map <sample\\tploidy file>
"""

import argparse
import gzip
import sys
from collections import Counter, defaultdict

_BASES = {"A", "C", "G", "T", "a", "c", "g", "t"}


def open_maybe_gz(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def load_ploidy_samples(path):
    samples = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            samples.append(line.split("\t")[0])
    return samples


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, help="Candidate VCF (.vcf or .vcf.gz)")
    parser.add_argument("--ploidy-map", required=True, help="sample<TAB>ploidy file")
    parser.add_argument("--max-report", type=int, default=10, help="Max offending loci to list per problem")
    args = parser.parse_args(argv)

    errors = []
    ad_declared = False
    vcf_samples = None
    n_records = 0
    seen_sites = set()

    # Record-level problems: an exact count of every occurrence, plus the first few
    # examples (up to --max-report) to show in the error message.
    problem_counts = Counter()
    problem_examples = defaultdict(list)

    def note_problem(kind, example):
        problem_counts[kind] += 1
        if len(problem_examples[kind]) < args.max_report:
            problem_examples[kind].append(example)

    with open_maybe_gz(args.vcf) as handle:
        for line in handle:
            if line.startswith("##"):
                if line.startswith("##FORMAT=<ID=AD,") or line.startswith("##FORMAT=<ID=AD>"):
                    ad_declared = True
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                vcf_samples = fields[9:]
                continue
            if vcf_samples is None:
                errors.append("no '#CHROM' header line found before the first record")
                break

            n_records += 1
            if len(fields) < 10:
                chrom = fields[0] if fields else "?"
                pos = fields[1] if len(fields) > 1 else "?"
                note_problem("malformed", f"{chrom}:{pos}")
                continue

            chrom, pos, ref, alt, fmt = fields[0], fields[1], fields[3], fields[4], fields[8]

            # Biallelic SNP: a single ALT allele, REF and ALT both single bases.
            if ("," in alt) or (ref not in _BASES) or (alt not in _BASES):
                note_problem("not_biallelic", f"{chrom}:{pos} (REF={ref} ALT={alt})")

            if "AD" not in fmt.split(":"):
                note_problem("no_ad", f"{chrom}:{pos}")

            site = (chrom, pos)
            if site in seen_sites:
                note_problem("duplicate_site", f"{chrom}:{pos}")
            seen_sites.add(site)

    if vcf_samples is None and not errors:
        errors.append("no '#CHROM' header line found; is this a VCF?")

    if vcf_samples is not None and n_records == 0:
        errors.append("the VCF has no variant records")

    if not ad_declared:
        errors.append("no '##FORMAT=<ID=AD,...>' declaration found; the VCF must carry per-genotype AD read counts")

    def examples(kind):
        return ", ".join(problem_examples[kind])

    if problem_counts["malformed"]:
        errors.append(
            f"{problem_counts['malformed']} malformed record(s) with fewer than 10 tab-separated "
            f"columns, e.g. {examples('malformed')}"
        )

    if problem_counts["no_ad"]:
        errors.append(
            f"{problem_counts['no_ad']} record(s) have no AD in their FORMAT, e.g. {examples('no_ad')}"
        )

    if problem_counts["not_biallelic"]:
        errors.append(
            f"{problem_counts['not_biallelic']} record(s) are not biallelic SNPs, e.g. "
            f"{examples('not_biallelic')}. Restrict the VCF to biallelic SNPs first "
            "(e.g. `bcftools view -m2 -M2 -v snps`)."
        )

    if problem_counts["duplicate_site"]:
        errors.append(
            f"{problem_counts['duplicate_site']} record(s) repeat a CHROM:POS that already "
            f"appeared, e.g. {examples('duplicate_site')}. Each site must appear once; repeated "
            "sites usually come from splitting multiallelic records (`bcftools norm -m-`). "
            "Filter the unsplit VCF with `bcftools view -m2 -M2 -v snps` instead."
        )

    # Sample-name concordance: every samplesheet sample must be a VCF column.
    if vcf_samples is not None:
        sheet_samples = load_ploidy_samples(args.ploidy_map)
        vcf_sample_set = set(vcf_samples)
        sheet_sample_set = set(sheet_samples)
        missing = [s for s in sheet_samples if s not in vcf_sample_set]
        if missing:
            errors.append(
                f"{len(missing)} samplesheet sample(s) not found as columns in the VCF: "
                + ", ".join(missing[: args.max_report])
                + " (sample ids must match the VCF '#CHROM' columns)"
            )
        extra = [s for s in vcf_samples if s not in sheet_sample_set]
        if extra:
            sys.stderr.write(
                f"[validate_polyploid_vcf] WARNING: {len(extra)} VCF sample(s) not in the "
                "samplesheet will be ignored: " + ", ".join(extra[: args.max_report]) + "\n"
            )

    if errors:
        sys.stderr.write("[validate_polyploid_vcf] VCF validation failed:\n")
        for error in errors:
            sys.stderr.write(f"  - {error}\n")
        return 1

    sys.stderr.write(
        f"[validate_polyploid_vcf] OK: {len(vcf_samples)} samples x {n_records} biallelic SNP records\n"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
