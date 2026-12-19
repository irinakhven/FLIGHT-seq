#!/usr/bin/env python3
"""Give single-transcript long-SIRV loci distinct gene and transcript IDs."""

from __future__ import annotations

import argparse
import re


GENE_ID = re.compile(r'gene_id "([^"]+)";')
TRANSCRIPT_ID = re.compile(r'transcript_id "([^"]+)";')


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    changed = 0
    with open(args.input) as source, open(args.output, "w") as sink:
        for line in source:
            if line.startswith("#"):
                sink.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                sink.write(line)
                continue
            gene_match = GENE_ID.search(fields[8])
            tx_match = TRANSCRIPT_ID.search(fields[8])
            gene_id = gene_match.group(1) if gene_match else None
            transcript_id = tx_match.group(1) if tx_match else None
            if gene_id and gene_id == transcript_id:
                replacement = f'{gene_id}_gene'
                fields[8] = GENE_ID.sub(f'gene_id "{replacement}";', fields[8], count=1)
                changed += 1
            elif fields[2] == "gene" and gene_id and fields[0] == gene_id:
                replacement = f'{gene_id}_gene'
                fields[8] = GENE_ID.sub(f'gene_id "{replacement}";', fields[8], count=1)
                changed += 1
            sink.write("\t".join(fields) + "\n")
    print(f"changed gene_id on {changed} GTF rows")


if __name__ == "__main__":
    main()
