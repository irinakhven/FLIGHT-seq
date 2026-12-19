#!/usr/bin/env python3
"""
test_read_ambiguity_groundtruth.py
==================================
Synthetic ground truth for read_ambiguity_scan.py: a tiny GENCODE-like GTF, a
flightcollapse-like GTF + models.tsv, and a BAM whose reads have hand-derived
expected compatibility sets. Runs the full driver (catalogue -> scan -> outputs)
on one contig and checks every read via the per-read table.

    python test_read_ambiguity_groundtruth.py
"""
import copy
import gzip
import os
import shutil
import sys
import tempfile
from pathlib import Path

import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import read_ambiguity_scan as ras  # noqa: E402

CONTIG, CLEN = "chrT", 200_000


def gtf_line(tid, gid, strand, s0, e, extra=""):
    # s0 is 0-based start, e is end -> GTF 1-based inclusive
    return (f"{CONTIG}\tTEST\texon\t{s0 + 1}\t{e}\t.\t{strand}\t.\t"
            f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gid}n"; {extra}\n')


GENCODE = {  # tid: (gene, strand, exons)
    "T1": ("G1.1", "+", [(1000, 1200), (2000, 2100), (3000, 3500)]),
    "T2": ("G1.1", "+", [(1000, 1200), (3000, 3500)]),
    "T3": ("G1.1", "+", [(800, 1200), (2000, 2100), (3000, 3200)]),
    "T6": ("G2.1", "+", [(10000, 10100), (11000, 11100), (12000, 12100)]),
    "T7": ("G2.1", "+", [(10000, 10100), (11000, 11100), (13000, 13100)]),
    "T8": ("G2.1", "+", [(10000, 10100), (12000, 12100), (13000, 13100)]),
    "T9": ("G3.1", "-", [(20000, 20500), (21000, 21200)]),
}
FC = {
    "F1": ("G1.2", "+", [(1010, 1200), (2000, 2100), (3000, 3490)], "FSM"),        # redundant
    "F2": ("G1.2", "+", [(1000, 1200), (2000, 2100), (3000, 3800)], "end3_novel"),
    "F3": ("G1.2", "+", [(1000, 1200), (1500, 1600), (3000, 3500)], "NIC"),
    "F4": ("GN.1", "+", [(5000, 6000)], "monoexon_intergenic"),
}


def write_inputs(d):
    with open(d / "gencode.gtf", "w") as fh:
        fh.write("##test\n")
        for tid, (g, st, ex) in GENCODE.items():
            for s, e in ex:
                fh.write(gtf_line(tid, g, st, s, e, 'transcript_type "protein_coding";'))
    with open(d / "fc.gtf", "w") as fh:
        for tid, (g, st, ex, _) in FC.items():
            for s, e in ex:
                fh.write(gtf_line(tid, g, st, s, e))
    with open(d / "fc.models.tsv", "w") as fh:
        fh.write("model_id\tcategory\n")
        for tid, (_, _, _, c) in FC.items():
            fh.write(f"{tid}\t{c}\n")


def blocks_to_cigar(blocks, clip_l=0, clip_r=0, dels=()):
    cig = []
    if clip_l:
        cig.append((4, clip_l))
    for i, (s, e) in enumerate(blocks):
        if i:
            cig.append((3, s - blocks[i - 1][1]))
        cig.append((0, e - s))
    if clip_r:
        cig.append((4, clip_r))
    return cig


# name: (blocks, reverse, flags-extra, NM, clip_l, clip_r)
READS = {
    "r1_fsm_exact":     ([(1000, 1200), (2000, 2100), (3000, 3500)], False),
    "r2_ism":           ([(2050, 2100), (3000, 3480)], False),
    "r3_fsm_snapped":   ([(1000, 1203), (2000, 2100), (3000, 3500)], False),
    "r4_novel_junc":    ([(1000, 1200), (2500, 2600), (3000, 3500)], False),
    "r5_novel_comb":    ([(10000, 10100), (11000, 11100), (12000, 12100), (13000, 13100)], False),
    "r6_mono_in_exon":  ([(3100, 3490)], False),
    "r7_mono_model":    ([(5100, 5900)], False),
    "r8_mono_nomatch":  ([(50000, 50500)], False),
    "r9_overhang":      ([(1000, 1200), (2000, 2100), (3000, 4200)], False),
    "r10_minus_fsm":    ([(20020, 20500), (21000, 21200)], True),
    "r14_antisense":    ([(20020, 20500), (21000, 21200)], False),
    "r15_polyA_clip":   ([(1000, 1200), (2000, 2100), (3000, 3500)], False, 0, 0, 40),
}
GATED = {
    "g1_identity":  ([(1000, 1200), (2000, 2100), (3000, 3500)], False, 200, 0, 0),
    "g2_coverage":  ([(3000, 3400)], False, 0, 300, 0),
}

EXPECT = {  # name: (category, n_l1, n_l1_gencode, n_l1_3p, n_fsm, n_fsm_gencode, n_fsm_ends, n_chains, n_snapped)
    "r1_fsm_exact":    ("FSM_gencode", 2, 1, 1, 2, 1, 1, 1, 0),
    "r2_ism":          ("ISM", 2, 1, 1, 0, 0, 0, 1, 0),
    "r3_fsm_snapped":  ("FSM_gencode", 2, 1, 1, 2, 1, 1, 1, 1),
    "r4_novel_junc":   ("novel_junction", 0, 0, 0, 0, 0, 0, 0, 0),
    "r5_novel_comb":   ("novel_combination", 0, 0, 0, 0, 0, 0, 0, 0),
    "r6_mono_in_exon": ("mono_in_exon", 4, 2, 3, 0, 0, 0, 3, 0),
    "r7_mono_model":   ("mono_model", 1, 0, 0, 1, 0, 0, 1, 0),
    "r8_mono_nomatch": ("mono_nomatch", 0, 0, 0, 0, 0, 0, 0, 0),
    "r9_overhang":     ("chain_overhang", 0, 0, 0, 0, 0, 0, 0, 0),
    "r10_minus_fsm":   ("FSM_gencode", 1, 1, 1, 1, 1, 1, 1, 0),
    "r14_antisense":   ("novel_junction", 0, 0, 0, 0, 0, 0, 0, 0),
    "r15_polyA_clip":  ("FSM_gencode", 2, 1, 1, 2, 1, 1, 1, 0),
}


def write_bam(d):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"},
           "SQ": [{"SN": CONTIG, "LN": CLEN}, {"SN": "chrM", "LN": 16569}]}
    recs = []
    for name, spec in list(READS.items()) + list(GATED.items()):
        blocks, rev = spec[0], spec[1]
        nm = spec[2] if len(spec) > 2 else 0
        cl = spec[3] if len(spec) > 3 else 0
        cr = spec[4] if len(spec) > 4 else 0
        recs.append((name, blocks, rev, nm, cl, cr, 0))
    recs.append(("s1_secondary", [(1000, 1200)], False, 0, 0, 0, 256))
    recs.append(("s2_supplementary", [(1000, 1200)], False, 0, 0, 0, 2048))
    recs.sort(key=lambda r: r[1][0][0])
    p = d / "test.unsorted.bam"
    with pysam.AlignmentFile(str(p), "wb", header=hdr) as out:
        for name, blocks, rev, nm, cl, cr, flag in recs:
            a = pysam.AlignedSegment()
            a.query_name = name
            qlen = sum(e - s for s, e in blocks) + cl + cr
            a.query_sequence = "A" * qlen
            a.flag = flag | (16 if rev else 0)
            a.reference_id = 0
            a.reference_start = blocks[0][0]
            a.mapping_quality = 60
            a.cigartuples = blocks_to_cigar(blocks, cl, cr)
            a.set_tag("NM", nm)
            out.write(a)
    pysam.sort("-o", str(d / "test.bam"), str(p))
    pysam.index(str(d / "test.bam"))
    return d / "test.bam"


def main():
    d = Path(tempfile.mkdtemp(prefix="ras_test_"))
    try:
        write_inputs(d)
        bam = write_bam(d)
        cfg = copy.deepcopy(ras.CONFIG)
        cfg.update({
            "samples": [{"sample": "TEST", "group": "test", "bam": str(bam),
                         "fc_gtf": str(d / "fc.gtf"),
                         "fc_models": str(d / "fc.models.tsv")}],
            "samples_to_run": None,
            "gencode_gtf": str(d / "gencode.gtf"),
            "contigs": [CONTIG],
            "outdir": str(d / "out"), "cache_dir": str(d / "cache"),
            "workers": 2, "chunk_bp": 20_000,   # several chunks, reads span chunk edges
            "write_per_read": True,
        })
        ras.CONFIG.clear()
        ras.CONFIG.update(cfg)
        ras.main()

        out = d / "out" / "TEST"
        rows = {}
        with gzip.open(out / "TEST.per_read.tsv.gz", "rt") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(hdr, line.rstrip("\n").split("\t")))
                rows[r["read_id"]] = r
        fails = 0
        for name, exp in EXPECT.items():
            r = rows.get(name)
            if r is None:
                print(f"FAIL {name}: missing from output")
                fails += 1
                continue
            got = (r["category"], int(r["n_l1"]), int(r["n_l1_gencode"]), int(r["n_l1_3p"]),
                   int(r["n_fsm"]), int(r["n_fsm_gencode"]), int(r["n_fsm_ends"]),
                   int(r["n_chains"]), int(r["n_snapped"]))
            ok = got == exp
            fails += (not ok)
            print(f"{'ok  ' if ok else 'FAIL'} {name:18s} got {got}" + ("" if ok else f"  expected {exp}"))
        extra = set(rows) - set(EXPECT)
        if extra:
            print(f"FAIL unexpected reads in output: {sorted(extra)}")
            fails += 1

        acc = dict(l.rstrip("\n").split("\t") for l in open(out / "TEST.accounting.tsv"))
        exp_acc = {"admitted": "12", "gate_identity": "1", "gate_coverage": "1",
                   "secondary": "1", "supplementary": "1", "primary": "14"}
        for k, v in exp_acc.items():
            ok = acc.get(k) == v
            fails += (not ok)
            print(f"{'ok  ' if ok else 'FAIL'} accounting {k} = {acc.get(k)} (expected {v})")

        cs = dict(l.rstrip("\n").split("\t") for l in open(out / "TEST.catalogue_summary.tsv"))
        for k, v in {"gencode": "7", "fc_input": "4", "fc_kept": "3", "fc_redundant": "1",
                     "fc_redundant|FSM": "1"}.items():
            ok = cs.get(k) == v
            fails += (not ok)
            print(f"{'ok  ' if ok else 'FAIL'} catalogue {k} = {cs.get(k)} (expected {v})")

        # model support: T1 unique reads = r10? no (T9). unique L1 reads: r7->F4, r10->T9
        ms = {}
        with gzip.open(out / "TEST.model_support.tsv.gz", "rt") as fh:
            h = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(h, line.rstrip("\n").split("\t")))
                ms[r["model_id"]] = r
        checks = {("fc|F4", "n_unique"): "1", ("T9", "n_unique"): "1",
                  ("T1", "n_compat"): "5", ("T1", "n_unique_fsm_ends"): "3",
                  ("fc|F2", "n_compat"): "5", ("T1", "share"): "2.2500"}
        for (m, col), v in checks.items():
            got = ms.get(m, {}).get(col)
            ok = got == v
            fails += (not ok)
            print(f"{'ok  ' if ok else 'FAIL'} model_support {m}.{col} = {got} (expected {v})")

        cube_n = 0
        with gzip.open(out / "TEST.read_cube.tsv.gz", "rt") as fh:
            fh.readline()
            for line in fh:
                cube_n += int(line.rstrip("\n").split("\t")[-1])
        ok = cube_n == 12
        fails += (not ok)
        print(f"{'ok  ' if ok else 'FAIL'} cube total = {cube_n} (expected 12)")

        # unstranded mode: antisense read now matches T9 on the minus strand
        cfg2 = copy.deepcopy(cfg)
        cfg2.update({"strand_mode": "unstranded", "outdir": str(d / "out_u")})
        ras.CONFIG.clear()
        ras.CONFIG.update(cfg2)
        ras.main()
        with gzip.open(d / "out_u" / "TEST" / "TEST.per_read.tsv.gz", "rt") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            ur = {l.split("\t")[0]: dict(zip(hdr, l.rstrip("\n").split("\t"))) for l in fh}
        ok = ur["r14_antisense"]["category"] == "FSM_gencode"
        fails += (not ok)
        print(f"{'ok  ' if ok else 'FAIL'} unstranded r14 -> {ur['r14_antisense']['category']}")

        print(f"\n{'ALL PASSED' if fails == 0 else f'{fails} FAILURE(S)'}")
        return 1 if fails else 0
    finally:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
