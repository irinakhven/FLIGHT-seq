#!/usr/bin/env python3
"""Write one fold's reduced annotations: every input GTF minus the fold's hidden
transcripts (transcript and exon rows, matched on transcript_id). Gene rows are
kept, so a gene whose remaining transcripts span less than before keeps its
original coordinates -- callers only use gene rows as containers.

  make_holdout_refs.py --folds holdout_folds.tsv --fold f1 --out-dir DIR GTF [GTF ...]

Each output keeps its input's basename. Fails if any hidden id is absent from
an input, so a silent ID mismatch can never produce an unchanged annotation.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

TID = re.compile(r'transcript_id "([^"]+)"')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folds", required=True)
    ap.add_argument("--fold", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("gtfs", nargs="+")
    a = ap.parse_args()
    hidden = {r["transcript_id"] for r in csv.DictReader(open(a.folds), delimiter="\t") if r["fold"] == a.fold}
    if not hidden:
        sys.exit(f"fold {a.fold}: no hidden transcripts in {a.folds}")
    out_dir = Path(a.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "hidden_transcripts.txt").write_text("\n".join(sorted(hidden)) + "\n")
    for src in a.gtfs:
        seen, kept_tx, dropped = set(), set(), 0
        dst = out_dir / Path(src).name
        with open(src) as fin, open(dst, "w") as fout:
            for line in fin:
                m = TID.search(line)
                f = line.split("\t")
                if m and len(f) == 9 and f[2] in ("transcript", "exon", "CDS", "UTR", "five_prime_utr",
                                                  "three_prime_utr", "start_codon", "stop_codon"):
                    tid = m.group(1)
                    if tid in hidden:
                        seen.add(tid)
                        dropped += 1
                        continue
                    if f[2] == "transcript":
                        kept_tx.add(tid)
                fout.write(line)
        missing = hidden - seen
        if missing:
            sys.exit(f"{src}: hidden ids not found: {', '.join(sorted(missing))}")
        print(f"[{a.fold}] {Path(src).name}: removed {len(seen)} transcripts ({dropped} rows), "
              f"{len(kept_tx)} transcript rows kept -> {dst}")


if __name__ == "__main__":
    main()
