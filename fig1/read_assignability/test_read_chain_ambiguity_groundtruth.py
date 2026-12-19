#!/usr/bin/env python3
"""
test_read_chain_ambiguity_groundtruth.py
========================================
Ground truth for read_chain_ambiguity_scan.py. Reuses the synthetic catalogue
and BAM builder of test_read_ambiguity_groundtruth.py (two extra mono reads),
runs the full chain driver and checks every read via the per-read tables.

    python test_read_chain_ambiguity_groundtruth.py
"""
import copy
import gzip
import os
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_read_ambiguity_groundtruth as base  # noqa: E402
import read_ambiguity_scan as ras  # noqa: E402
import read_chain_ambiguity_scan as rcs  # noqa: E402

base.READS["m1_intronic"] = ([(1300, 1400)], False)
base.READS["m2_internal_exon"] = ([(2010, 2090)], False)

# spliced: (strict, junctions, n_exact_gc, n_exact_joint, n_sub_gc, n_sub_joint,
#           n_subchains_gc, n_subchains_joint, exact_source)
EXP_S = {
    "r1_fsm_exact":   ("strict", "known", "2", "3", "2", "3", "1", "1", "both"),
    "r2_ism":         ("strict", "known", "0", "0", "2", "3", "1", "1", "none"),
    "r3_fsm_snapped": ("snapped", "known", "2", "3", "2", "3", "1", "1", "both"),
    "r4_novel_junc":  ("strict", "novel", "0", "0", "0", "0", "0", "0", "none"),
    "r5_novel_comb":  ("strict", "known", "0", "0", "0", "0", "0", "0", "none"),
    "r9_overhang":    ("strict", "known", "2", "3", "2", "3", "1", "1", "both"),
    "r10_minus_fsm":  ("strict", "known", "1", "1", "1", "1", "1", "1", "gencode"),
    "r14_antisense":  ("strict", "novel", "0", "0", "0", "0", "0", "0", "none"),
    "r15_polyA_clip": ("strict", "known", "2", "3", "2", "3", "1", "1", "both"),
}
# (read_len, disc5) for spliced reads
EXP_LEN = {
    "r1_fsm_exact": ("500-1k", "0"), "r2_ism": ("500-1k", "100-250"),
    "r3_fsm_snapped": ("500-1k", "0"), "r4_novel_junc": ("500-1k", "na"),
    "r5_novel_comb": ("<500", "na"), "r9_overhang": ("1.5-2k", "0"),
    "r10_minus_fsm": ("500-1k", "na"), "r14_antisense": ("500-1k", "na"),
    "r15_polyA_clip": ("500-1k", "0"),
}
# mono: (location, in_mono, in_3p, in_other, models_gc, models_joint, exons_gc,
#        exons_joint, 3p_gc, 3p_joint, mono_models_joint, n_genes)
EXP_M = {
    "r6_mono_in_exon":  ("in_exon", "0", "1", "0", "2", "4", "1", "2", "2", "3", "0", "1"),
    "r7_mono_model":    ("in_exon", "1", "0", "0", "0", "1", "0", "1", "0", "0", "1", "1"),
    "r8_mono_nomatch":  ("intergenic", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0"),
    "m1_intronic":      ("intronic", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0"),
    "m2_internal_exon": ("in_exon", "0", "0", "1", "2", "3", "1", "1", "0", "0", "0", "1"),
}


def scheme_unit_tests():
    """The isoform A / isoform B scheme: A = E1 E2 E3 E4, B = E1(alt TSS) E3 E4.
    Plus D, identical to A upstream of E3 but different downstream (3p_only case).
    Checked on + strand and mirrored onto - strand."""
    fails = 0
    cfg = copy.deepcopy(ras.CONFIG)

    def mk(strand, recs):
        if strand == "-":
            recs = [(t, [(2000 - e, 2000 - s) for s, e in reversed(ex)]) for t, ex in recs]
        g = [(t, strand, "G1.1", "G1", "protein_coding", ex) for t, ex in recs]
        cat, _ = ras.build_contig_catalogue(g, [], {}, cfg)
        return cat

    A = [(100, 300), (400, 700), (800, 1000), (1100, 1500)]
    B = [(150, 300), (800, 1000), (1100, 1500)]
    D = [(100, 300), (400, 700), (800, 900), (950, 1200)]
    cases = [  # name, read blocks (+ strand coords), models, expected disc5 distance
        ("grey E3-E4 read (10x-like)", [(850, 1000), (1100, 1500)], [("A", A), ("B", B)], 50),
        ("E2-E3-E4 read", [(500, 700), (800, 1000), (1100, 1500)], [("A", A), ("B", B)], "unique"),
        ("differs only 3' of read", [(250, 300), (400, 650)], [("A", A), ("D", D)], None),
    ]
    for strand in "+-":
        for name, blocks, models, exp in cases:
            cat = mk(strand, models)
            if strand == "-":
                blocks = [(2000 - e, 2000 - s) for s, e in reversed(blocks)]
            introns = [(blocks[i][1], blocks[i + 1][0]) for i in range(len(blocks) - 1)]
            S, E = blocks[0][0], blocks[-1][1]
            r = rcs.classify_chain(introns, (strand,), cat, cfg)
            if exp == "unique":
                got = len(r["sub"])
                ok = got == 1
            else:
                mp_ = [(m,) + r["sub_pos"][m] for m in r["sub"]]
                got = rcs.disc5_distance(mp_, S, E, len(introns), cat) if len(mp_) >= 2 else "n<2"
                ok = got == exp
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} scheme {strand} {name:28s} -> {got}"
                  + ("" if ok else f" (expected {exp})"))
    return fails


def read_table(p):
    with gzip.open(p, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        return {l.split("\t")[0]: dict(zip(hdr, l.rstrip("\n").split("\t"))) for l in fh}


def main():
    d = Path(tempfile.mkdtemp(prefix="rcs_test_"))
    try:
        base.write_inputs(d)
        bam = base.write_bam(d)
        cfg = copy.deepcopy(ras.CONFIG)
        cfg.update({
            "samples": [{"sample": "TEST", "group": "test", "bam": str(bam),
                         "fc_gtf": str(d / "fc.gtf"), "fc_models": str(d / "fc.models.tsv")}],
            "samples_to_run": None, "gencode_gtf": str(d / "gencode.gtf"),
            "contigs": [base.CONTIG], "pilot_contigs": None, "outdir": str(d / "out"),
            "cache_dir": str(d / "cache"), "workers": 2, "chunk_bp": 20_000,
        })
        ras.CONFIG.clear()
        ras.CONFIG.update(cfg)
        rcs.CONFIG.update({"samples_to_run": None, "pilot_contigs": None,
                           "outdir": str(d / "out_chain"), "workers": 2,
                           "write_per_read": True})
        rcs.main()
        out = d / "out_chain" / "TEST"
        fails = scheme_unit_tests()
        s = read_table(out / "TEST.chain_per_read.tsv.gz")
        for name, exp in EXP_S.items():
            r = s.get(name)
            got = tuple(r[c] for c in rcs.SPLICED_COLS[:9]) if r else None
            ok = got == exp
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name:18s} {got}" + ("" if ok else f"  expected {exp}"))
        for name, exp in EXP_LEN.items():
            got = (s[name]["read_len"], s[name]["disc5"])
            ok = got == exp
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name:18s} len/disc5 {got}"
                  + ("" if ok else f"  expected {exp}"))
        m = read_table(out / "TEST.mono_per_read.tsv.gz")
        for name, exp in EXP_M.items():
            r = m.get(name)
            got = tuple(r[c] for c in rcs.MONO_COLS[:12]) if r else None
            ok = got == exp
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name:18s} {got}" + ("" if ok else f"  expected {exp}"))
        extra = (set(s) | set(m)) - set(EXP_S) - set(EXP_M)
        if extra:
            print(f"FAIL unexpected reads: {sorted(extra)}")
            fails += 1
        acc = dict(l.rstrip("\n").split("\t") for l in open(out / "TEST.chain_accounting.tsv"))
        for k, v in {"admitted": "14", "spliced": "9", "mono": "5",
                     "gate_identity": "1", "gate_coverage": "1"}.items():
            ok = acc.get(k) == v
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} accounting {k} = {acc.get(k)} (expected {v})")
        for cube, n in (("chain_cube", 9), ("mono_cube", 5)):
            with gzip.open(out / f"TEST.{cube}.tsv.gz", "rt") as fh:
                fh.readline()
                tot = sum(int(l.rstrip("\n").split("\t")[-1]) for l in fh)
            ok = tot == n
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {cube} total = {tot} (expected {n})")
        print(f"\n{'ALL PASSED' if fails == 0 else f'{fails} FAILURE(S)'}")
        return 1 if fails else 0
    finally:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
