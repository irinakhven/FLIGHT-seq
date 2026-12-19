#!/usr/bin/env python3
"""Keep the read pairs of a Trekker tag library that carry the spatial-barcode linker in read 2.

The Trekker pipeline (fastq_parser.py, validate_up) accepts a read 2 only when the linker
TCTTCAGCGTTCCCGAGA sits at bases 9 to 26 (0-based 8:26, one mismatch allowed). In these libraries
part of the tag reads carry the same structure further into the read, behind an extra copy of the
adapter. This script
  1. keeps pairs whose linker is in place, unchanged ("in_place");
  2. with --rescue-shifted, cuts the leading bases off read 2 of pairs whose linker lies further in,
     so that the linker lands at 8:26 ("shifted_trimmed");
  3. drops every other pair (cDNA, adapter products, no linker).
Read 1 is never changed. Output is gzip (through pigz).

Usage:
  01_prepare_tag_reads.py --r1 R1.fastq.gz --r2 R2.fastq.gz --out-prefix out/BD113_run1 [--rescue-shifted]
"""
import argparse
import json
import subprocess
from collections import Counter

LINKER = "TCTTCAGCGTTCCCGAGA"
ADAPTER = "ACACGACGCTCTTCCGATCT"
L = len(LINKER)
EXPECTED = 8
MIN_LEN = 32


def one_mismatch_variants(seq):
    out = {seq}
    for i in range(len(seq)):
        for b in "ACGTN":
            out.add(seq[:i] + b + seq[i + 1:])
    return out


VARIANTS = one_mismatch_variants(LINKER)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r1", required=True)
    ap.add_argument("--r2", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--rescue-shifted", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()

    in1 = subprocess.Popen(["pigz", "-dc", a.r1], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    in2 = subprocess.Popen(["pigz", "-dc", a.r2], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    f1 = open(a.out_prefix + "_tag_R1.fastq.gz", "wb")
    f2 = open(a.out_prefix + "_tag_R2.fastq.gz", "wb")
    out1 = subprocess.Popen(["pigz", "-p", str(a.threads), "-c"], stdin=subprocess.PIPE, stdout=f1, text=True, bufsize=1 << 20)
    out2 = subprocess.Popen(["pigz", "-p", str(a.threads), "-c"], stdin=subprocess.PIPE, stdout=f2, text=True, bufsize=1 << 20)

    n = Counter()
    shifts = Counter()
    r1, r2 = in1.stdout, in2.stdout
    w1, w2 = out1.stdin.write, out2.stdin.write
    while True:
        h1 = r1.readline()
        if not h1:
            break
        s1 = r1.readline(); p1 = r1.readline(); q1 = r1.readline()
        h2 = r2.readline(); s2 = r2.readline(); p2 = r2.readline(); q2 = r2.readline()
        n["pairs_in"] += 1
        seq = s2.rstrip("\n")
        if seq[EXPECTED:EXPECTED + L] in VARIANTS:
            if len(seq) >= MIN_LEN:
                n["in_place"] += 1
                w1(h1); w1(s1); w1(p1); w1(q1)
                w2(h2); w2(s2); w2(p2); w2(q2)
            else:
                n["too_short"] += 1
            continue
        pos = seq.find(LINKER)
        if pos < 0:
            # one mismatch allowed at the one frequent shifted place (behind a 20-nt adapter copy)
            if seq[EXPECTED + 20:EXPECTED + 20 + L] in VARIANTS:
                pos = EXPECTED + 20
            else:
                n["no_linker"] += 1
                continue
        if pos < EXPECTED:
            n["linker_too_early"] += 1
            continue
        cut = pos - EXPECTED
        shifts[cut] += 1
        if seq[:len(ADAPTER)] == ADAPTER:
            n["shifted_with_exact_adapter_prefix"] += 1
        if not a.rescue_shifted:
            n["shifted_dropped"] += 1
            continue
        if len(seq) - cut < MIN_LEN:
            n["too_short"] += 1
            continue
        n["shifted_trimmed"] += 1
        qual = q2.rstrip("\n")
        w1(h1); w1(s1); w1(p1); w1(q1)
        w2(h2); w2(seq[cut:] + "\n"); w2(p2); w2(qual[cut:] + "\n")

    for p in (out1, out2):
        p.stdin.close()
        p.wait()
    f1.close(); f2.close()
    n["pairs_out"] = n["in_place"] + n["shifted_trimmed"]
    report = {"r1": a.r1, "r2": a.r2, "rescue_shifted": a.rescue_shifted, "counts": dict(n),
              "shift_in_bases": {str(k): v for k, v in sorted(shifts.items(), key=lambda kv: -kv[1])[:15]}}
    with open(a.out_prefix + "_tag_report.json", "w") as fh:
        json.dump(report, fh, indent=1)
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
