#!/usr/bin/env python3
"""Add name attributes required by Pigeon without changing GTF coordinates."""

import argparse
import re


def attr_value(attributes, key):
    match = re.search(rf'(?:^|;\s*){re.escape(key)}\s+"([^"]+)"', attributes)
    return match.group(1) if match else None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input")
    parser.add_argument("output")
    args = parser.parse_args()

    with open(args.input) as source, open(args.output, "w") as target:
        for line in source:
            if line.startswith("#"):
                target.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                target.write(line)
                continue
            attrs = fields[8].rstrip()
            if not attrs.endswith(";"):
                attrs += ";"
            gene_id = attr_value(attrs, "gene_id")
            tx_id = attr_value(attrs, "transcript_id")
            if gene_id and not attr_value(attrs, "gene_name"):
                attrs += f' gene_name "{gene_id}";'
            if tx_id and not attr_value(attrs, "transcript_name"):
                attrs += f' transcript_name "{tx_id}";'
            fields[8] = attrs
            target.write("\t".join(fields) + "\n")


if __name__ == "__main__":
    main()
