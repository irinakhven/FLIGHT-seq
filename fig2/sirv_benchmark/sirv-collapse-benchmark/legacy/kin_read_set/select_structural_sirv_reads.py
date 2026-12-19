#!/usr/bin/env python3
"""Select high-confidence conventional and long-SIRV reads from candidate BAM."""

import argparse
from collections import Counter

import pysam


def parse_types(gtf_path):
    tx_to_gene = {}
    with open(gtf_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "transcript":
                continue
            attrs = {}
            for item in fields[8].split(";"):
                item = item.strip()
                if not item:
                    continue
                key, _, value = item.partition(" ")
                attrs[key] = value.strip().strip('"')
            gene = attrs.get("gene_id", "")
            tx = attrs.get("transcript_id", "")
            if tx and gene:
                tx_to_gene[tx] = gene
    return tx_to_gene


def sirv_kind(gene):
    if gene in {f"SIRV{i}" for i in range(1, 8)}:
        return "SIRV_isoform"
    if gene.startswith("ERCC-"):
        return "ERCC"
    return "long_SIRV"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bam", required=True)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--names", required=True)
    parser.add_argument("--assignments", required=True)
    args = parser.parse_args()

    tx_to_gene = parse_types(args.gtf)
    counts = Counter()
    names = []
    with pysam.AlignmentFile(args.bam, "rb", check_sq=False) as bam, open(
        args.assignments, "w"
    ) as assignment_handle:
        assignment_handle.write(
            "read_id\ttarget\tgene\ttype\tidentity\taligned_query\ttarget_length\ttarget_coverage\n"
        )
        ref_lengths = dict(zip(bam.references, bam.lengths))
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            target = bam.get_reference_name(read.reference_id)
            gene = tx_to_gene.get(target, target)
            kind = sirv_kind(gene)
            if kind == "ERCC":
                continue
            aligned_query = read.query_alignment_length or 0
            deletion_bases = sum(
                length for op, length in (read.cigartuples or []) if op == 2
            )
            columns = aligned_query + deletion_bases
            nm = read.get_tag("NM") if read.has_tag("NM") else columns
            identity = max(0.0, 1.0 - nm / columns) if columns else 0.0
            target_length = ref_lengths[target]
            target_coverage = read.reference_length / target_length
            if aligned_query < min(300, 0.80 * target_length) or identity < 0.95:
                continue
            names.append(read.query_name)
            counts[kind] += 1
            assignment_handle.write(
                f"{read.query_name}\t{target}\t{gene}\t{kind}\t{identity:.6f}\t"
                f"{aligned_query}\t{target_length}\t{target_coverage:.6f}\n"
            )

    with open(args.names, "w") as names_handle:
        names_handle.writelines(name + "\n" for name in names)
    print(f"selected={len(names)}")
    for kind in sorted(counts):
        print(f"{kind}={counts[kind]}")


if __name__ == "__main__":
    main()
