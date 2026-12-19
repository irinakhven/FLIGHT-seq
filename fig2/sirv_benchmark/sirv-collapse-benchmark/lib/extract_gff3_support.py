#!/usr/bin/env python3
"""Extract transcript support_count from a GFF3 into a normalizer side table."""

import argparse


def attrs(text):
    return dict(item.split("=", 1) for item in text.split(";") if "=" in item)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input")
    parser.add_argument("output")
    args = parser.parse_args()

    rows = []
    with open(args.input) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2].lower() not in {"transcript", "mrna"}:
                continue
            at = attrs(fields[8])
            tid = at.get("transcript_id") or at.get("ID", "").removeprefix("transcript:")
            if tid and "support_count" in at:
                rows.append((tid, at["support_count"]))

    with open(args.output, "w") as out:
        out.write("transcript_id\tn_reads\n")
        for tid, count in rows:
            out.write(f"{tid}\t{count}\n")

    print(f"extracted {len(rows)} transcript counts")


if __name__ == "__main__":
    main()
