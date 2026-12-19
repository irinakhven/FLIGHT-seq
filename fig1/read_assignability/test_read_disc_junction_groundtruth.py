#!/usr/bin/env python3
"""
test_read_disc_junction_groundtruth.py
======================================
Ground truth for read_disc_junction_scan.py on the synthetic catalogue/BAM of
test_read_ambiguity_groundtruth.py, plus unit tests for the global-vs-local
distinction.

    python test_read_disc_junction_groundtruth.py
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
import read_disc_junction_scan as rds  # noqa: E402

base.READS["m1_intronic"] = ([(1300, 1400)], False)
base.READS["m2_internal_exon"] = ([(2010, 2090)], False)

# per view: (gclass, n_disc, local, pairres, n_consistent, outside)
# per view: (gclass, n_disc, local, altsplice, pairres, n_consistent, outside)
G1_R1_GC = ("2", "2", "1", "1", "100", "1", "0")
G1_R1_J = ("3-4", "2", "1", "1", "50-75", "1", "0")
NOG = ("no_gene", "0", "0", "0", "na", "0", "0")
EXP = {  # name: (novel, gencode view, joint view)
    "r1_fsm_exact":   ("0", G1_R1_GC, G1_R1_J),
    "r2_ism":         ("0", ("2", "1", "1", "1", "100", "1", "0"), ("3-4", "1", "1", "1", "50-75", "1", "0")),
    "r3_fsm_snapped": ("0", G1_R1_GC, G1_R1_J),
    "r4_novel_junc":  ("1", NOG, NOG),
    "r5_novel_comb":  ("0", ("3-4", "3-4", "1", "1", "100", "0", "0"), ("3-4", "3-4", "1", "1", "100", "0", "0")),
    "r9_overhang":    ("0", G1_R1_GC, G1_R1_J),
    "r10_minus_fsm":  ("0", ("1", "0", "0", "0", "na", "1", "0"), ("1", "0", "0", "0", "na", "1", "0")),
    "r14_antisense":  ("1", NOG, NOG),
    "r15_polyA_clip": ("0", G1_R1_GC, G1_R1_J),
}


def unit_tests():
    fails = 0
    cfg = copy.deepcopy(ras.CONFIG)
    # A uses J1=(200,300) and J2=(400,500); B starts after J1 and uses only J2.
    A = [(100, 200), (300, 400), (500, 600)]
    B = [(350, 400), (500, 600)]
    recs = [("A", "+", "G.1", "G", "pc", A), ("B", "+", "G.1", "G", "pc", B)]
    cat, _ = ras.build_contig_catalogue(recs, [], {}, cfg)
    gd = rds.GeneIndex(cat).get("G", "gencode")
    cases = [
        ("J1+J2: global disc, not local", ((200, 300), (400, 500)), (1, 0, 1.0, 1)),
        ("J2 only: shared by both", ((400, 500),), (0, 0, 0.0, 2)),
    ]
    for name, K, exp in cases:
        r = rds.evaluate_view(gd, K)
        got = (r["n_disc"], r["local"], r["pairres"], r["n_consistent"])
        ok = got == exp
        fails += not ok
        print(f"{'ok  ' if ok else 'FAIL'} unit {name:32s} {got}" + ("" if ok else f" expected {exp}"))
    # add C = A without the middle exon (skips it): J3=(200,500) -> J1 now LOCAL
    C = [(100, 200), (500, 600)]
    cat, _ = ras.build_contig_catalogue(recs + [("C", "+", "G.1", "G", "pc", C)], [], {}, cfg)
    gd = rds.GeneIndex(cat).get("G", "gencode")
    r = rds.evaluate_view(gd, ((200, 300),))
    got = (r["n_disc"], r["local"], round(r["pairres"], 3), r["n_consistent"])
    exp = (1, 1, 0.667, 1)
    ok = got == exp
    fails += not ok
    print(f"{'ok  ' if ok else 'FAIL'} unit {'J1 with a skipping sister':32s} {got}"
          + ("" if ok else f" expected {exp}"))
    # D = A with the first intron retained: J1 is local (D spans it, does not use it)
    # but has no competing junction -> altsplice 0
    D = [(100, 400), (500, 600)]
    cat, _ = ras.build_contig_catalogue(recs[:1] + [("D", "+", "G.1", "G", "pc", D)], [], {}, cfg)
    gd = rds.GeneIndex(cat).get("G", "gencode")
    r = rds.evaluate_view(gd, ((200, 300),))
    got = (r["n_disc"], r["local"], r["altsplice"])
    ok = got == (1, 1, 0)
    fails += not ok
    print(f"{'ok  ' if ok else 'FAIL'} unit {'retained-intron sister only':32s} {got}"
          + ("" if ok else " expected (1, 1, 0)"))
    # with the skipping sister C, J1 has a competitor (200,500) -> altsplice 1
    cat, _ = ras.build_contig_catalogue(recs[:1] + [("C", "+", "G.1", "G", "pc", C)], [], {}, cfg)
    gd = rds.GeneIndex(cat).get("G", "gencode")
    r = rds.evaluate_view(gd, ((200, 300),))
    ok = r["altsplice"] == 1
    fails += not ok
    print(f"{'ok  ' if ok else 'FAIL'} unit {'skipping sister -> altsplice':32s} {r['altsplice']}")
    return fails


def main():
    fails = unit_tests()
    d = Path(tempfile.mkdtemp(prefix="rds_test_"))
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
        rds.CONFIG.update({"samples_to_run": None, "pilot_contigs": None,
                           "outdir": str(d / "out_disc"), "workers": 2, "write_per_read": True})
        rds.main()
        out = d / "out_disc" / "TEST"
        with gzip.open(out / "TEST.disc_per_read.tsv.gz", "rt") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            rows = {l.split("\t")[0]: dict(zip(hdr, l.rstrip("\n").split("\t"))) for l in fh}
        for name, (nov, egc, ej) in EXP.items():
            r = rows.get(name)
            got = None if r is None else (
                r["novel"], tuple(r[f"{c}_gencode"] for c in rds.VIEW_COLS),
                tuple(r[f"{c}_joint"] for c in rds.VIEW_COLS))
            exp = (nov, egc, ej)
            ok = got == exp
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name:16s} {got}" + ("" if ok else f"\n     expected {exp}"))
        extra = set(rows) - set(EXP)
        if extra:
            print(f"FAIL unexpected reads: {sorted(extra)}")
            fails += 1
        acc = dict(l.rstrip("\n").split("\t") for l in open(out / "TEST.disc_accounting.tsv"))
        for k, v in {"admitted": "14", "spliced": "9", "mono": "5"}.items():
            ok = acc.get(k) == v
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} accounting {k} = {acc.get(k)} (expected {v})")
        print(f"\n{'ALL PASSED' if fails == 0 else f'{fails} FAILURE(S)'}")
        return 1 if fails else 0
    finally:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
