#!/usr/bin/env python3
"""
Fix GTF/GFF where transcript coordinates don't span their child exons.
Sets transcript.start = min(exon.start) and transcript.end = max(exon.end).
Preserves original record order and all attributes.
"""
import sys
from collections import defaultdict

def get_tid(attrs):
    for field in attrs.split(";"):
        field = field.strip()
        if field.startswith("transcript_id"):
            return field.split('"')[1]
    return None

infile, outfile = sys.argv[1], sys.argv[2]

# Pass 1: collect exon spans per transcript
exon_bounds = defaultdict(lambda: [float("inf"), -1])  # [min_start, max_end]
records = []

with open(infile) as fh:
    for line in fh:
        if line.startswith("#") or not line.strip():
            records.append(("comment", line))
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            records.append(("comment", line))
            continue
        feat, start, end, attrs = f[2], int(f[3]), int(f[4]), f[8]
        tid = get_tid(attrs)
        records.append(("rec", f, tid))
        if feat == "exon" and tid:
            if start < exon_bounds[tid][0]:
                exon_bounds[tid][0] = start
            if end > exon_bounds[tid][1]:
                exon_bounds[tid][1] = end

# Pass 2: rewrite transcript lines with corrected bounds
fixed = 0
with open(outfile, "w") as out:
    for r in records:
        if r[0] == "comment":
            out.write(r[1])
            continue
        _, f, tid = r
        if f[2] == "transcript" and tid in exon_bounds:
            new_start, new_end = exon_bounds[tid]
            old_start, old_end = int(f[3]), int(f[4])
            if new_start != old_start or new_end != old_end:
                fixed += 1
                f[3], f[4] = str(new_start), str(new_end)
        out.write("\t".join(f) + "\n")

print(f"Fixed {fixed} transcript records", file=sys.stderr)
