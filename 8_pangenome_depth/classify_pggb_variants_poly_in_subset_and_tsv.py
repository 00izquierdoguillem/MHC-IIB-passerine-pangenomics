#!/usr/bin/env python3
"""
Usage:
    python3 classify_pggb_variants_poly_in_subset_only.py input.vcf[.gz] output.tsv

Writes only sites polymorphic among called alleles in the samples in the input VCF.

There are no outgroups for HMRG or house finch, so we can't polarize.
"""

import sys
import gzip

SV_MIN = 50
WRITE_GENOTYPES = False  # True = add each sample's genotype to each TSV row
GROUPS = ["AW", "AC", "AI"]  # Preferred subgroups, listed first in the summary


def open_file(path):
    """Open a plain or gzipped text VCF."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def hap_name(sample):
    # AW_365326#1#contig123 -> AW_365326#1
    # Multiple contig columns belonging to the same haplotype count once.
    return "#".join(sample.split("#")[:2])


def group_name(sample):
    # AW_365326#1#contig123 -> AW
    return sample.split("_")[0]


def shorten(seq):
    """Shorten long alleles so the TSV stays manageable."""
    if len(seq) <= 50:
        return seq
    return seq[:10] + "...[" + str(len(seq)) + "bp]"


def classify(ref, alts):
    """Return (type, subtype, size_bp), based on REF and sequence ALT lengths."""
    lengths = [len(allele) for allele in alts]

    # All ALT alleles have the same length as REF: substitution.
    if all(length == len(ref) for length in lengths):
        if len(ref) == 1:
            if len(alts) == 1:
                return "SNP", "SNP", 1
            return "SNP", "SNP_Complex", 1
        return "MNP", "SNP_Complex", len(ref)

    # Insertion/deletion: compare each ALT length with REF length.
    changes = [length - len(ref) for length in lengths]
    size = max(abs(change) for change in changes)
    has_ins = any(change > 0 for change in changes)
    has_del = any(change < 0 for change in changes)

    if size >= SV_MIN:
        if has_ins and not has_del:
            return "SV", "SVINS", size
        if has_del and not has_ins:
            return "SV", "SVDEL", size
        return "SV", "SV_Complex", size

    if has_ins and not has_del:
        return "INDEL", "INS", size
    if has_del and not has_ins:
        return "INDEL", "DEL", size
    return "INDEL", "INDEL_Complex", size


def get_gt(sample_field, format_keys):
    """Extract the GT value from one VCF sample field."""
    if "GT" not in format_keys:
        return "."

    gt_index = format_keys.index("GT")
    values = sample_field.split(":")

    if gt_index >= len(values):
        return "."

    return values[gt_index]


def main():
    if len(sys.argv) != 3:
        print(
            "Usage: python3 classify_pggb_variants_poly_in_subset_only.py "
            "input.vcf[.gz] output.tsv",
            file=sys.stderr,
        )
        sys.exit(1)

    vcf_path = sys.argv[1]
    out_path = sys.argv[2]

    samples = []
    sample_groups = []
    haps_in_group = {}
    make_group_summary = False

    tally = {}
    group_counts = {}
    group_only = {}

    found_sample_header = False

    with open_file(vcf_path) as infile, open(out_path, "w") as outfile:
        for line in infile:
            if line.startswith("##"):
                continue

            if line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")
                samples = cols[9:]
                found_sample_header = True

                raw_groups = [group_name(sample) for sample in samples]
                matching_groups = set(raw_groups).intersection(GROUPS)

                # Use AW/AC/AI-style groups if any are present.
                # Otherwise, combine all samples into one group.
                if GROUPS and matching_groups:
                    sample_groups = raw_groups
                else:
                    sample_groups = ["group"] * len(samples)

                for sample, grp in zip(samples, sample_groups):
                    haps_in_group.setdefault(grp, set()).add(hap_name(sample))

                header = [
                    "chrom", "bedStart", "bedEnd", "type", "subtype", "size_bp",
                    "ref", "alt", "aa", "polarized", "base_allele_len",
                    "alt_len_max", "alt_len_min", "alt_lens", "allele_count",
                    "AN", "AC_nonref", "MISS", "n_haps_called",
                    "n_haps_with_alt", "alt_hap_freq",
                ]

                if WRITE_GENOTYPES:
                    header += samples

                outfile.write("\t".join(header) + "\n")
                make_group_summary = bool(samples)
                continue

            if line.startswith("#"):
                continue

            if not found_sample_header:
                continue

            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue

            chrom = cols[0]
            pos = int(cols[1])
            ref = cols[3]
            all_alts = cols[4].split(",")

            # Classify sequence ALT alleles; skip missing, spanning-deletion,
            # and symbolic ALT alleles.
            alts = [
                allele for allele in all_alts
                if allele != "."
                and allele != "*"
                and not allele.startswith("<")
            ]

            if not alts:
                continue

            vtype, subtype, size = classify(ref, alts)

            format_keys = cols[8].split(":") if len(cols) > 8 else []
            sample_fields = cols[9:]

            an = 0
            ac = 0
            missing = 0
            haps_called = set()
            haps_with_alt = set()
            groups_with_alt = set()
            observed_alleles = set()
            genotypes = []

            for sample, grp, sample_field in zip(
                samples, sample_groups, sample_fields
            ):
                gt = get_gt(sample_field, format_keys)
                genotypes.append(gt)
                hap = hap_name(sample)

                # Treat phased and unphased genotypes alike for allele counts.
                for allele in gt.replace("|", "/").split("/"):
                    if allele == ".":
                        missing += 1
                        continue

                    an += 1
                    observed_alleles.add(allele)
                    haps_called.add(hap)

                    if allele != "0":
                        ac += 1
                        haps_with_alt.add(hap)
                        groups_with_alt.add(grp)

            # Polymorphic means at least two distinct called allele indexes
            # occur among the samples in this VCF.
            is_polymorphic = len(observed_alleles) > 1

            if is_polymorphic:
                key = (vtype, subtype)
                tally[key] = tally.get(key, 0) + 1

                for grp in groups_with_alt:
                    group_counts[(grp, vtype)] = (
                        group_counts.get((grp, vtype), 0) + 1
                    )

                    if subtype in ("SVINS", "SVDEL"):
                        group_counts[(grp, subtype)] = (
                            group_counts.get((grp, subtype), 0) + 1
                        )

                    if len(groups_with_alt) == 1:
                        group_only[(grp, vtype)] = (
                            group_only.get((grp, vtype), 0) + 1
                        )

            # Skip invariant sites so the TSV contains only the sites counted
            # in the polymorphic-site summaries above.
            if not is_polymorphic:
                continue

            if haps_called:
                alt_freq = "%.4f" % (
                    len(haps_with_alt) / len(haps_called)
                )
            else:
                alt_freq = "NA"

            alt_lengths = [len(allele) for allele in alts]
            row = [
                chrom,
                pos - 1,
                pos - 1 + len(ref),
                vtype,
                subtype,
                size,
                shorten(ref),
                ",".join(shorten(allele) for allele in alts),
                ".",
                "False",
                len(ref),
                max(alt_lengths),
                min(alt_lengths),
                ",".join(str(length) for length in alt_lengths),
                len(alts) + 1,
                an,
                ac,
                missing,
                len(haps_called),
                len(haps_with_alt),
                alt_freq,
            ]

            if WRITE_GENOTYPES:
                row += genotypes

            outfile.write("\t".join(str(value) for value in row) + "\n")

    if not found_sample_header:
        print("Error: no #CHROM header line found in the VCF.", file=sys.stderr)
        sys.exit(1)

    print(vcf_path + " -> " + out_path, file=sys.stderr)
    print("Polymorphic sites by type and subtype:", file=sys.stderr)

    for (vtype, subtype), count in sorted(tally.items()):
        print(f"  {vtype}\t{subtype}\t{count}", file=sys.stderr)

    if make_group_summary:
        group_order = []

        for grp in GROUPS:
            if grp in haps_in_group and grp not in group_order:
                group_order.append(grp)

        for grp in sorted(haps_in_group):
            if grp not in group_order:
                group_order.append(grp)

        if out_path.endswith(".tsv"):
            summary_path = out_path[:-4] + ".group_summary.tsv"
        else:
            summary_path = out_path + ".group_summary.tsv"

        count_types = ["SNP", "MNP", "INDEL", "SV", "SVINS", "SVDEL"]
        only_types = ["SNP", "INDEL", "SV"]

        summary_header = (
            ["group", "haplotypes"]
            + count_types
            + [variant_type + "_only" for variant_type in only_types]
        )

        with open(summary_path, "w") as summary:
            summary.write("\t".join(summary_header) + "\n")

            for grp in group_order:
                row = [grp, len(haps_in_group[grp])]

                for variant_type in count_types:
                    row.append(group_counts.get((grp, variant_type), 0))

                for variant_type in only_types:
                    row.append(group_only.get((grp, variant_type), 0))

                summary.write("\t".join(str(value) for value in row) + "\n")

        print(
            "\nSummary by group -> " + summary_path,
            file=sys.stderr,
        )
        print("\t".join(summary_header), file=sys.stderr)

        for grp in group_order:
            row = [grp, len(haps_in_group[grp])]

            for variant_type in count_types:
                row.append(group_counts.get((grp, variant_type), 0))

            for variant_type in only_types:
                row.append(group_only.get((grp, variant_type), 0))

            print("\t".join(str(value) for value in row), file=sys.stderr)


if __name__ == "__main__":
    main()
