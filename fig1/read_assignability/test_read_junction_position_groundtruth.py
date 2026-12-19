#!/usr/bin/env python3
"""
test_read_junction_position_groundtruth.py
==========================================
Ground truth for read_junction_position_scan.py on the synthetic catalogue/BAM of
test_read_ambiguity_groundtruth.py, plus a synthetic genome (splice motifs on both
strands) and a short-read junction BED.

    python test_read_junction_position_groundtruth.py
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
import test_read_ambiguity_groundtruth as base  # noqa: E402
import read_ambiguity_scan as ras  # noqa: E402
import read_catalogue_compare_scan as rcc  # noqa: E402
import read_junction_position_scan as rjp  # noqa: E402

base.READS["x1_nic_rescue"] = ([(1100, 1200), (1500, 1600), (3000, 3300)], False)

# per junction: (idx5, idx3, dist5, flank5, flank3, st_gencode, st_hybrid, sr, motif, intron, dist_site)
EXP_J = {
    ("r1_fsm_exact", "j1"): ("1", "2", "100-300", ">100", "31-100", "known", "known", "yes", "GT-AG", "500-5k", "na"),
    ("r1_fsm_exact", "j2"): ("2", "1", "300-1k", "31-100", ">100", "known", "known", "no", "other", "500-5k", "na"),
    ("r4_novel_junc", "j1"): ("1", "2", "100-300", ">100", "31-100", "novel_one_site", "novel", "no", "other", "500-5k", ">100"),
    ("r4_novel_junc", "j2"): ("2", "1", "300-1k", "31-100", ">100", "novel_one_site", "novel", "no", "other", "80-500", ">100"),
    ("r10_minus_fsm", "j1"): ("1", "1", "100-300", ">100", ">100", "known", "known", "no", "GT-AG", "500-5k", "na"),
    ("x1_nic_rescue", "j1"): ("1", "2", "100-300", "31-100", "31-100", "novel_one_site", "known", "no", "other", "80-500", ">100"),
    ("x1_nic_rescue", "j2"): ("2", "1", "100-300", "31-100", ">100", "novel_one_site", "known", "no", "other", "500-5k", ">100"),
    ("r5_novel_comb", "j2"): ("2", "2", "100-300", "31-100", "31-100", "known", "known", "no", "other", "500-5k", "na"),
}
# per read: (n_junc, nov_gencode, nov_hybrid, nov_gencode_nosr, nov_5p_most, nov_terminal)
EXP_R = {
    "r1_fsm_exact": ("2", "0", "0", "0", "0", "0"),
    "r4_novel_junc": ("2", "2", "2", "2+", "1", "1"),
    "x1_nic_rescue": ("2", "2", "0", "2+", "1", "1"),
    "r5_novel_comb": ("3-5", "0", "0", "0", "0", "0"),
    "r10_minus_fsm": ("1", "0", "0", "0", "0", "0"),
}


def write_genome(d):
    seq = bytearray(b"A" * base.CLEN)
    seq[1200:1202] = b"GT"          # + strand GT-AG at intron (1200, 2000)
    seq[1998:2000] = b"AG"
    seq[20500:20502] = b"CT"        # - strand intron (20500, 21000): rc -> GT-AG
    seq[20998:21000] = b"AC"
    p = d / "genome.fa"
    with open(p, "w") as fh:
        fh.write(f">{base.CONTIG}\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60].decode() + "\n")
    pysam.faidx(str(p))
    return p


def write_sr_bed(d):
    p = d / "sr.bed12"
    with open(p, "w") as fh:          # intron (1200, 2000) on +, 1-bp anchors
        fh.write(f"{base.CONTIG}\t1199\t2001\tJ1\t0\t+\t1199\t2001\t0\t2\t1,1\t0,801\n")
    return p


def unit_error_positions():
    hdr = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "c", "LN": 1000}]})
    a = pysam.AlignedSegment(hdr)
    a.query_name, a.reference_id, a.reference_start = "e", 0, 100
    a.cigartuples = [(0, 10), (2, 2), (0, 10), (1, 5), (0, 10)]
    a.query_sequence = "A" * 35
    a.set_tag("MD", "5A4^TT3C16")
    got = rjp.error_positions(a)
    exp = [105, 110, 115, 122]
    ok = got == exp
    print(f"{'ok  ' if ok else 'FAIL'} error_positions {got}" + ("" if ok else f" expected {exp}"))
    return 0 if ok else 1


def main():
    d = Path(tempfile.mkdtemp(prefix="rjp_test_"))
    try:
        base.write_inputs(d)
        bam = base.write_bam(d)
        fa, bed = write_genome(d), write_sr_bed(d)
        cfg = copy.deepcopy(ras.CONFIG)
        cfg.update({
            "samples": [{"sample": "TEST", "group": "test", "bam": str(bam), "fc_gtf": None}],
            "samples_to_run": None, "gencode_gtf": str(d / "gencode.gtf"),
            "contigs": [base.CONTIG], "pilot_contigs": None, "outdir": str(d / "out"),
            "cache_dir": str(d / "cache"), "workers": 2, "chunk_bp": 20_000,
        })
        ras.CONFIG.clear()
        ras.CONFIG.update(cfg)
        rcc.CONFIG.update({"fc_gtf": str(d / "fc.gtf"), "fc_models": str(d / "fc.models.tsv")})
        rjp.CONFIG.update({"sr_junction_bed": str(bed), "genome_fasta": str(fa),
                           "outdir": str(d / "out_jp"), "workers": 2, "samples_to_run": None,
                           "pilot_contigs": None, "write_per_read": True})
        rjp.main()
        out = d / "out_jp" / "TEST"
        fails = unit_error_positions()
        rows = {}
        with gzip.open(out / "TEST.jpos_per_read.tsv.gz", "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                rows[(f[0], f[1])] = f[2:]
        for (name, j), exp in EXP_J.items():
            r = rows.get((name, j))
            got = tuple(r[2:13]) if r else None
            ok = got == exp
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name:15s} {j} {got}" + ("" if ok else f"\n      expected {exp}"))
        for name, exp in EXP_R.items():
            r = rows.get((name, "read"))
            got = tuple(r[2:]) if r else None
            ok = got == exp
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name:15s} read {got}" + ("" if ok else f" expected {exp}"))
        acc = dict(l.rstrip("\n").split("\t") for l in open(out / "TEST.jpos_accounting.tsv"))
        n_sp = sum(1 for v in base.READS.values() if len(v[0]) > 1)
        n_j = sum(len(v[0]) - 1 for v in base.READS.values())
        for k, v in {"spliced": str(n_sp), "junctions": str(n_j)}.items():
            ok = acc.get(k) == v
            fails += not ok
            print(f"{'ok  ' if ok else 'FAIL'} accounting {k} = {acc.get(k)} (expected {v})")
        with gzip.open(out / "TEST.jpos_junction_cube.tsv.gz", "rt") as fh:
            fh.readline()
            tot = sum(int(l.rstrip("\n").split("\t")[-1]) for l in fh)
        ok = tot == n_j
        fails += not ok
        print(f"{'ok  ' if ok else 'FAIL'} junction cube total {tot} (expected {n_j})")
        print(f"\n{'ALL PASSED' if fails == 0 else f'{fails} FAILURE(S)'}")
        return 1 if fails else 0
    finally:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
