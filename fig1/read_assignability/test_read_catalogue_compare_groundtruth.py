#!/usr/bin/env python3
"""
test_read_catalogue_compare_groundtruth.py
==========================================
Ground truth for read_catalogue_compare_scan.py on the synthetic catalogue/BAM of
test_read_ambiguity_groundtruth.py (plus reads that exercise the flightcollapse
rescue and multi-chain truncation):

1. hand-derived expectations per read and view;
2. cross-check: every view must give exactly what read_chain_ambiguity_scan's
   classifier gives on a catalogue built from that view's models alone
   (GENCODE-only, flightcollapse-only, GENCODE + all flightcollapse).

    python test_read_catalogue_compare_groundtruth.py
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
import read_catalogue_compare_scan as rcc  # noqa: E402

base.READS["m1_intronic"] = ([(1300, 1400)], False)
base.READS["x1_nic_rescue"] = ([(1100, 1200), (1500, 1600), (3000, 3300)], False)
base.READS["x2_two_chains"] = ([(10050, 10100), (11000, 11050)], False)

# spliced: junc/exact/chains for gencode, fc, hybrid, then exact_src, rescue_cat
EXP_S = {
    "r1_fsm_exact":  ("known", "2", "1", "known", "2", "1", "known", "4", "1", "both", "na"),
    "r2_ism":        ("known", "0", "1", "known", "0", "1", "known", "0", "1", "none", "na"),
    "r4_novel_junc": ("novel", "0", "0", "novel", "0", "0", "novel", "0", "0", "none", "na"),
    "r5_novel_comb": ("known", "0", "0", "novel", "0", "0", "known", "0", "0", "none", "na"),
    "r10_minus_fsm": ("known", "1", "1", "novel", "0", "0", "known", "1", "1", "gencode", "na"),
    "x1_nic_rescue": ("novel", "0", "0", "known", "1", "1", "known", "1", "1", "fc", "NIC"),
    "x2_two_chains": ("known", "0", "2", "novel", "0", "0", "known", "0", "2", "none", "na"),
}
# mono: loc/exons for gencode, fc, hybrid
EXP_M = {
    "r6_mono_in_exon": ("3p_exon", "1", "3p_exon", "3", "3p_exon", "3"),
    "r7_mono_model":   ("intergenic", "0", "mono_model", "1", "mono_model", "1"),
    "r8_mono_nomatch": ("intergenic", "0", "intergenic", "0", "intergenic", "0"),
    "m1_intronic":     ("intronic", "0", "intronic", "0", "intronic", "0"),
}


def read_table(p):
    with gzip.open(p, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        return {l.split("\t")[0]: dict(zip(hdr, l.rstrip("\n").split("\t"))) for l in fh}


def cross_check(d, s_rows):
    """Each view == the chain classifier on that view's models alone."""
    cfg = copy.deepcopy(ras.CONFIG)
    cfg["merge_end_tol"] = -1          # keep every flightcollapse model (hybrid = all)
    g = ras.parse_gtf(d / "gencode.gtf", [base.CONTIG])[base.CONTIG]
    f = ras.parse_gtf(d / "fc.gtf", [base.CONTIG])[base.CONTIG]
    refs = {"gencode": ras.build_contig_catalogue(g, [], {}, cfg)[0],
            "fc": ras.build_contig_catalogue(f, [], {}, cfg)[0],
            "hybrid": ras.build_contig_catalogue(g, f, {}, cfg)[0]}
    fails = 0
    for name, spec in base.READS.items():
        blocks, rev = spec[0], spec[1]
        if len(blocks) < 2 or name not in s_rows:
            continue
        introns = [(blocks[i][1], blocks[i + 1][0]) for i in range(len(blocks) - 1)]
        for v, cat in refs.items():
            r = rcs.classify_chain(introns, ("-",) if rev else ("+",), cat, cfg)
            exp = ("known" if r["known"] else "novel", ras.cbin(len(r["exact"])),
                   ras.cbin(len({cat["introns"][m] for m in r["sub"]})))
            got = tuple(s_rows[name][f"{c}_{v}"] for c in ("junc", "exact", "chains"))
            ok = got == exp
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} cross {name:16s} {v:8s} {got}"
                  + ("" if ok else f" expected {exp}"))
    return fails


def main():
    d = Path(tempfile.mkdtemp(prefix="rcc_test_"))
    try:
        base.write_inputs(d)
        bam = base.write_bam(d)
        cfg = copy.deepcopy(ras.CONFIG)
        cfg.update({
            "samples": [{"sample": "TEST", "group": "test", "bam": str(bam), "fc_gtf": None}],
            "samples_to_run": None, "gencode_gtf": str(d / "gencode.gtf"),
            "contigs": [base.CONTIG], "pilot_contigs": None, "outdir": str(d / "out"),
            "cache_dir": str(d / "cache"), "workers": 2, "chunk_bp": 20_000,
        })
        ras.CONFIG.clear()
        ras.CONFIG.update(cfg)
        rcc.CONFIG.update({"fc_gtf": str(d / "fc.gtf"), "fc_models": str(d / "fc.models.tsv"),
                           "samples_to_run": None, "pilot_contigs": None,
                           "outdir": str(d / "out_cc"), "workers": 2, "write_per_read": True})
        rcc.main()
        out = d / "out_cc" / "TEST"
        fails = 0
        s = read_table(out / "TEST.catcmp_chain_per_read.tsv.gz")
        for name, exp in EXP_S.items():
            r = s.get(name)
            got = tuple(r[c] for c in rcc.SPLICED_COLS[2:]) if r else None
            ok = got == exp
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name:16s} {got}" + ("" if ok else f"  expected {exp}"))
        m = read_table(out / "TEST.catcmp_mono_per_read.tsv.gz")
        for name, exp in EXP_M.items():
            r = m.get(name)
            got = tuple(r[c] for c in rcc.MONO_COLS[1:]) if r else None
            ok = got == exp
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name:16s} {got}" + ("" if ok else f"  expected {exp}"))
        fails += cross_check(d, s)
        acc = dict(l.rstrip("\n").split("\t") for l in open(out / "TEST.catcmp_accounting.tsv"))
        n_sp = sum(1 for v in base.READS.values() if len(v[0]) > 1)
        n_mo = sum(1 for v in base.READS.values() if len(v[0]) == 1)
        for k, v in {"admitted": str(n_sp + n_mo), "spliced": str(n_sp), "mono": str(n_mo),
                     "gate_identity": "1", "gate_coverage": "1"}.items():
            ok = acc.get(k) == v
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} accounting {k} = {acc.get(k)} (expected {v})")
        summ = (d / "out_cc" / "catalogue_summary.tsv").read_text()
        ok = "fc\tmodels\t4" in summ and "gencode\tmodels\t7" in summ and "hybrid\tmodels\t11" in summ
        fails += not ok
        print(f"{'ok  ' if ok else 'FAIL'} catalogue summary model counts")
        # native mode with the same flightcollapse GTF must reproduce the pooled cubes
        rcc.CONFIG.update({"fc_source": "native", "native_outdir": str(d / "out_native"),
                           "native_fc": {"TEST": (str(d / "fc.gtf"), str(d / "fc.models.tsv"))}})
        rcc.main()
        rcc.CONFIG["fc_source"] = "pooled"
        for f in ("TEST.catcmp_chain_cube.tsv.gz", "TEST.catcmp_mono_cube.tsv.gz"):
            with gzip.open(out / f, "rt") as x, gzip.open(d / "out_native" / "TEST" / f, "rt") as y:
                ok = x.read() == y.read()
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} native mode reproduces {f}")
        print(f"\n{'ALL PASSED' if fails == 0 else f'{fails} FAILURE(S)'}")
        return 1 if fails else 0
    finally:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
