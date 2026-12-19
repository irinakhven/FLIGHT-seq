#!/usr/bin/env python3
"""SIRV read sets for one sample, from a transcript-level alignment.

Selection rule is copied verbatim from sirv_benchmark/select_structural_sirv_reads.py
(the BD144_kin read set): best (primary) SIRV transcript hit, ERCC excluded,
aligned query >= min(300, 0.8 * target length) and identity >= 0.95.

Unlike the original, an assignment row is written for EVERY primary non-ERCC
read with a `selected` column, so the same file serves both READ_SET=structural
and READ_SET=all and the length-artifact analysis can use either.
"""

import argparse
from collections import Counter

import pysam


def parse_tx_to_gene(gtf_path):
    tx_to_gene = {}
    with open(gtf_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] not in ("transcript", "exon"):
                continue
            attrs = {}
            for item in f[8].split(";"):
                item = item.strip()
                if item:
                    k, _, v = item.partition(" ")
                    attrs[k] = v.strip().strip('"')
            if attrs.get("transcript_id") and attrs.get("gene_id"):
                tx_to_gene[attrs["transcript_id"]] = attrs["gene_id"]
    return tx_to_gene


def sirv_kind(gene):
    if gene in {f"SIRV{i}" for i in range(1, 8)}:
        return "SIRV_isoform"
    if gene.startswith("ERCC-"):
        return "ERCC"
    return "long_SIRV"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True, help="reads aligned to SIRV transcript FASTA")
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--assignments", required=True)
    ap.add_argument("--structural-names", required=True)
    ap.add_argument("--all-names", required=True)
    a = ap.parse_args()

    tx_to_gene = parse_tx_to_gene(a.gtf)
    counts = Counter()
    sel, every = [], []
    with pysam.AlignmentFile(a.bam, "rb", check_sq=False) as bam, open(a.assignments, "w") as out:
        out.write("read_id\ttarget\tgene\ttype\tidentity\taligned_query\ttarget_length\ttarget_coverage\tselected\n")
        ref_len = dict(zip(bam.references, bam.lengths))
        for r in bam.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            target = bam.get_reference_name(r.reference_id)
            gene = tx_to_gene.get(target, target)
            kind = sirv_kind(gene)
            if kind == "ERCC":
                counts["ERCC_excluded"] += 1
                continue
            aq = r.query_alignment_length or 0
            dels = sum(n for op, n in (r.cigartuples or []) if op == 2)
            cols = aq + dels
            nm = r.get_tag("NM") if r.has_tag("NM") else cols
            ident = max(0.0, 1.0 - nm / cols) if cols else 0.0
            tlen = ref_len[target]
            tcov = r.reference_length / tlen
            ok = not (aq < min(300, 0.80 * tlen) or ident < 0.95)
            every.append(r.query_name)
            counts[f"{kind}_all"] += 1
            if ok:
                sel.append(r.query_name)
                counts[f"{kind}_structural"] += 1
            out.write(f"{r.query_name}\t{target}\t{gene}\t{kind}\t{ident:.6f}\t{aq}\t{tlen}\t{tcov:.6f}\t{int(ok)}\n")
    with open(a.structural_names, "w") as fh:
        fh.writelines(n + "\n" for n in sel)
    with open(a.all_names, "w") as fh:
        fh.writelines(n + "\n" for n in every)
    print(f"all={len(every)}\tstructural={len(sel)}")
    for k in sorted(counts):
        print(f"{k}\t{counts[k]}")


if __name__ == "__main__":
    main()
