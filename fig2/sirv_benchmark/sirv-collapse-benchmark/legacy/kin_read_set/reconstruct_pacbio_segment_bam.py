#!/usr/bin/env python3
"""Reconstruct minimal unaligned SEGMENT records from selected alignment records.

The raw S-read name contains all interval identifiers used by Lima:
movie/hole/ccs/queryStart_queryEnd. Sequence and quality are copied exactly.
"""

import argparse
import re

import pysam


NAME_RE = re.compile(r"^(.+)/(\d+)/ccs/(\d+)_(\d+)$")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--raw-header", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()

    with pysam.AlignmentFile(args.raw_header, "rb", check_sq=False) as raw:
        header = raw.header.to_dict()
    rg_id = header["RG"][0]["ID"]

    written = 0
    seen = set()
    with pysam.AlignmentFile(args.input, "rb", check_sq=False) as source, \
            pysam.AlignmentFile(args.output, "wb", header=header) as target:
        for record in source.fetch(until_eof=True):
            if record.is_unmapped or record.is_secondary or record.is_supplementary:
                continue
            if record.query_name in seen:
                continue
            match = NAME_RE.match(record.query_name)
            if not match:
                raise ValueError(f"unexpected segmented-read name: {record.query_name}")
            _, hole, query_start, query_end = match.groups()
            rebuilt = pysam.AlignedSegment(target.header)
            rebuilt.query_name = record.query_name
            # Restore sequencing orientation before clearing the alignment flag.
            # For reverse-strand SAM records, pysam's query_sequence is stored in
            # alignment orientation; get_forward_* returns the original read.
            rebuilt.query_sequence = record.get_forward_sequence()
            rebuilt.query_qualities = record.get_forward_qualities()
            rebuilt.flag = 4
            rebuilt.reference_id = -1
            rebuilt.reference_start = -1
            rebuilt.mapping_quality = 0
            rebuilt.cigar = None
            rebuilt.next_reference_id = -1
            rebuilt.next_reference_start = -1
            rebuilt.template_length = 0
            rebuilt.set_tag("RG", rg_id)
            rebuilt.set_tag("zm", int(hole))
            rebuilt.set_tag("qs", int(query_start))
            rebuilt.set_tag("qe", int(query_end))
            rebuilt.set_tag("np", 1)
            rebuilt.set_tag("rq", 1.0)
            target.write(rebuilt)
            seen.add(record.query_name)
            written += 1
            if args.limit and written >= args.limit:
                break
    print(f"written={written}")


if __name__ == "__main__":
    main()
