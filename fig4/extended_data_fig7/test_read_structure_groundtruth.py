#!/usr/bin/env python3
"""Synthetic ground truth for isoform_read_structure.py.

GALT  (+)  A vs B with a unique alternative first exon, real B reads      -> alt TSS (unique reads)
GTRN  (+)  A vs C, C starts inside A's exon 2; reads = A + 5'-truncated A -> truncation-like
GPIL  (+)  as GTRN but C is really transcribed (5' ends pile at C's TSS)  -> alt TSS (pile-up)
GINT  (-)  A vs B differing by a skipped internal exon                    -> internal difference
GXBP  (+)  unspliced vs 26-nt 'intron' (reads carry a 26-bp deletion)     -> internal difference, both seen
"""
import os
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import isoform_read_structure as rs  # noqa: E402

rng = np.random.default_rng(3)
GENES = {
    "GALT": ("+", {"A": [(1000, 1200), (2000, 2100), (3000, 3100), (4000, 4500)],
                   "B": [(1500, 1600), (2000, 2100), (3000, 3100), (4000, 4500)]}),
    "GTRN": ("+", {"A": [(11000, 11200), (12000, 12300), (13000, 13100), (14000, 14500)],
                   "C": [(12150, 12300), (13000, 13100), (14000, 14500)]}),
    "GPIL": ("+", {"A": [(21000, 21200), (22000, 22300), (23000, 23100), (24000, 24500)],
                   "C": [(22150, 22300), (23000, 23100), (24000, 24500)]}),
    "GINT": ("-", {"A": [(31000, 31500), (32000, 32100), (33000, 33100), (34000, 34200)],
                   "B": [(31000, 31500), (33000, 33100), (34000, 34200)]}),
    "GXBP": ("+", {"A": [(41000, 42000)], "B": [(41000, 41500), (41526, 42000)]}),
}


def gtf(path):
    with open(path, "w") as fh:
        for gi, (g, (strand, txs)) in enumerate(GENES.items()):
            for k, (t, ex) in enumerate(txs.items()):
                tid = f"ENST{gi}{k:05d}.1"
                a = (f'gene_id "ENSG{gi}.1"; transcript_id "{tid}"; gene_name "{g}"; '
                     f'transcript_name "{g}-{t}"; transcript_type "protein_coding";')
                fh.write(f"chr1\tS\ttranscript\t{ex[0][0] + 1}\t{ex[-1][1]}\t.\t{strand}\t.\t{a} tag \"basic\";\n")
                for s, e in ex:
                    fh.write(f"chr1\tS\texon\t{s + 1}\t{e}\t.\t{strand}\t.\t{a}\n")


def tid(g, t):
    gi = list(GENES).index(g)
    return f"ENST{gi}{list(GENES[g][1]).index(t):05d}"


def cigar_for(exons, start_cut=None):
    """exons -> (ref_start, cigartuples); optionally 5'-truncate (plus strand) at genomic pos."""
    ex = [list(e) for e in exons]
    if start_cut is not None:
        ex = [e for e in ex if e[1] > start_cut]
        ex[0][0] = max(ex[0][0], start_cut)
    cig = []
    for i, (s, e) in enumerate(ex):
        if i:
            cig.append((3, s - ex[i - 1][1]))
        cig.append((0, e - s))
    return ex[0][0], cig


def reads_for(name, n):
    strand, txs = GENES[name]
    out = []
    if name == "GALT":
        for _ in range(n):
            out.append(cigar_for(txs["A" if rng.random() < .6 else "B"]))
    elif name == "GTRN":
        for _ in range(n):
            ex = txs["A"]
            if rng.random() < .5:
                out.append(cigar_for(ex))
            else:                       # 5'-truncated A: random start anywhere in the body
                cut = int(rng.choice([rng.integers(11000, 11200), rng.integers(12000, 12300),
                                      rng.integers(13000, 13100), rng.integers(14000, 14400)]))
                out.append(cigar_for(ex, cut))
    elif name == "GPIL":
        for _ in range(n):
            r = rng.random()
            if r < .4:
                out.append(cigar_for(txs["A"]))
            elif r < .8:                # real C transcripts, 5' ends within +-15 bp of its TSS
                out.append(cigar_for(txs["A"], 22150 + int(rng.integers(-5, 15))))
            else:
                out.append(cigar_for(txs["A"], int(rng.integers(12000 + 10000, 24400))))
    elif name == "GINT":
        for _ in range(n):
            out.append(cigar_for(txs["A" if rng.random() < .5 else "B"]))
    elif name == "GXBP":
        for _ in range(n):
            if rng.random() < .5:
                out.append((41000, [(0, 1000)]))
            else:
                out.append((41000, [(0, 500), (2, 26), (0, 474)]))
    return strand, out


def bams(root):
    import pysam
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100000}]}
    os.makedirs(os.path.join(root, "aligned_merged"), exist_ok=True)
    for s in ("BD45", "BD46"):
        p = os.path.join(root, "aligned_merged", f"{s}.sorted.bam")
        recs = []
        for g in GENES:
            strand, rr = reads_for(g, 300)
            for k, (st, cig) in enumerate(rr):
                recs.append((st, cig, strand, f"{s}_{g}_{k}"))
        recs.sort(key=lambda r: r[0])
        with pysam.AlignmentFile(p, "wb", header=hdr) as bf:
            for st, cig, strand, qn in recs:
                a = pysam.AlignedSegment(bf.header)
                a.query_name = qn
                a.reference_id = 0
                a.reference_start = st
                a.cigartuples = cig
                ql = sum(l for o, l in cig if o in (0, 1))
                a.query_sequence = "A" * ql
                a.query_qualities = pysam.qualitystring_to_array("I" * ql)
                a.mapping_quality = 60
                a.flag = 16 if strand == "-" else 0
                bf.write(a)
        pysam.index(p)


def main():
    d = tempfile.mkdtemp(prefix="readstruct_test_")
    gtf(os.path.join(d, "mini.gtf"))
    bams(d)
    cfg = dict(rs.CONFIG)
    cfg.update(GTF=os.path.join(d, "mini.gtf"), BAM_ROOT=d, SAMPLES=["BD45", "BD46", "BD99"],
               OUT_DIR=os.path.join(d, "out"),
               PAIRS={"GALT": (tid("GALT", "A"), tid("GALT", "B")),
                      "GTRN": (tid("GTRN", "A"), tid("GTRN", "C")),
                      "GPIL": (tid("GPIL", "A"), tid("GPIL", "C")),
                      "GINT": (tid("GINT", "A"), tid("GINT", "B")),
                      "GXBP": (tid("GXBP", "A"), tid("GXBP", "B"))})
    rs.run(cfg)
    S = pd.read_csv(os.path.join(cfg["OUT_DIR"], "pair_summary.tsv"), sep="\t").set_index("gene")
    fails = []

    def check(c, m):
        print(("PASS " if c else "FAIL ") + m)
        if not c:
            fails.append(m)
    v = S.verdict.to_dict()
    check(v["GALT"].startswith("alt TSS supported") and "unique" in v["GALT"], f"GALT: {v['GALT']}")
    check(S.loc["GALT", "B_5p_relation_to_A"] == "unique_first_exon", "GALT relation unique_first_exon")
    check(v["GTRN"].startswith("truncation-like"), f"GTRN: {v['GTRN']}")
    check(S.loc["GTRN", "B_5p_relation_to_A"] == "TSS_inside_A_exon", "GTRN relation TSS_inside_A_exon")
    check(v["GPIL"].startswith("alt TSS supported") and "pile-up" in v["GPIL"], f"GPIL: {v['GPIL']}")
    check(v["GINT"].startswith("internal"), f"GINT: {v['GINT']}")
    check(S.loc["GINT", "reads_A_only"] > 200 and S.loc["GINT", "reads_B_only"] > 200,
          "GINT minus-strand reads classified")
    check(v["GXBP"].startswith("internal") and S.loc["GXBP", "reads_B_only"] > 200
          and S.loc["GXBP", "reads_A_only"] > 200, "GXBP 26-nt deletion read as the spliced form")
    check(os.path.exists(os.path.join(cfg["OUT_DIR"], "GALT.json")), "JSON written")
    print(S[["reads_A_only", "reads_B_only", "reads_both", "reads_neither", "B_TSS_enrichment",
             "B_frac_5p_in_TSS_window"]].round(2).to_string())
    print(f"\noutputs in {cfg['OUT_DIR']}")
    if fails:
        sys.exit(f"{len(fails)} check(s) failed")
    print("all checks passed")


if __name__ == "__main__":
    main()
