#!/usr/bin/env python3
"""Filter a normalized GTF by n_reads without orphaning transcript rows/exons."""

import argparse
import re


COUNT_RE = re.compile(r'n_reads "(-?\d+)"')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument("--min-reads", type=int, required=True)
    args = parser.parse_args()

    retained = set()
    total = 0
    with open(args.input) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "transcript":
                continue
            tid = re.search(r'transcript_id "([^"]+)"', fields[8]).group(1)
            match = COUNT_RE.search(fields[8])
            count = int(match.group(1)) if match else -1
            total += 1
            # Unknown support survives: its presence is known, its support is not.
            if count < 0 or count >= args.min_reads:
                retained.add(tid)

    with open(args.input) as src, open(args.output, "w") as out:
        out.write(f"##filter min_reads={args.min_reads}; unknown_support_retained=true\n")
        for line in src:
            if line.startswith("#"):
                continue
            match = re.search(r'transcript_id "([^"]+)"', line)
            if match and match.group(1) in retained:
                out.write(line)


    print(f"retained {len(retained)}/{total} models at n_reads >= {args.min_reads}")


if __name__ == "__main__":
    main()
