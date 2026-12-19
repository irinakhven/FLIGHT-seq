#!/usr/bin/env python3
"""Cells per junction chain, measured from the BAM the same way for every caller.

    python lib/cells.py chains  --bam X.bam --out work/cells/X --contigs "chr1 chr2 ..."
    python lib/cells.py cells   --out work/cells/X --umi barcode_umi.tsv
    python lib/cells.py report  --out work/cells/X

WHY THIS IS NOT READ OFF THE CALLERS

Each caller means something different by its own support number: isoseq counts
FLNC reads assigned during collapse, IsoQuant counts reads its own assignment
gave the model, bambu counts read classes from a statistical model, FLAMES does
not report support at all. A threshold applied to those is a threshold on six
different quantities. The cell count here is computed from the alignment, per
junction chain, identically for all of them -- so "at least N cells" means one
thing across the whole table even though "at least N reads" does not.

WHY PER CHAIN AND NOT PER MODEL

A model is a chain plus two ends, and the 5' end of a 3'-anchored library is a
percentile over a degraded read pile. Attributing a read to one of two models
that differ only in where their 5' end was drawn would measure the attribution
rule, not the data. Chains are what the reads actually witness. Two models
sharing a chain therefore share a cell count, and that is stated in the figure
rather than hidden.

Mono-exonic reads have no chain, so they are keyed by (contig, strand, 3' end)
at single-base resolution -- NOT bucketed. Bucketing to the 100 bp matching
tolerance would put two ends 1 bp apart in different buckets whenever they
straddle a boundary, which is an artifact of the bucket edges. The fuzzy match
to models happens later, where the tolerance belongs.

THE JOIN

These BAMs carry no CB tag, so cell identity comes from the barcode/UMI table
by read name. The tables are 16-19 GB and the BAMs ~50M reads, so neither side
is held as text: read names are hashed to 64 bits and joined as sorted numpy
arrays. Collision probability at these sizes is ~1e-3 for a single pair and is
reported, not assumed away -- `report` prints the join rate, which is the
number that actually tells you whether the join worked.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import re
import subprocess
import sys
import time

import numpy as np

CIG = re.compile(rb"(\d+)([MIDNSHP=X])")


def log(*a):
    print(f"[cells {time.strftime('%H:%M:%S')}]", *a, file=sys.stderr, flush=True)


def h64(name: bytes) -> int:
    """64-bit read-name hash. blake2b because it is in the stdlib, fast, and
    has no seed surprises across Python builds -- the two passes must agree."""
    return int.from_bytes(hashlib.blake2b(name, digest_size=8).digest(), "little")


# --------------------------------------------------------------- pass 1
def cmd_chains(a):
    """Stream the BAM: every read -> (read-name hash, chain id)."""
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    regions = a.contigs.split() if a.contigs else []
    # -F 0x904 drops unmapped, secondary and supplementary alignments. A
    # supplementary alignment is a piece of one read; counting its partial
    # chain as a chain of its own would invent structures no read witnessed.
    cmd = ["samtools", "view", "-F", "0x904", "-@", str(a.threads), a.bam] + regions
    log("reading", a.bam, f"({len(regions) or 'all'} contigs)")

    chain_id: dict[bytes, int] = {}
    chain_rows: list[bytes] = []
    names = np.empty(1 << 20, dtype=np.uint64)
    cids = np.empty(1 << 20, dtype=np.int32)
    n = 0
    nreads = 0

    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, bufsize=1 << 22)
    for line in p.stdout:
        f = line.split(b"\t", 10)
        if len(f) < 10:
            continue
        flag = int(f[1])
        rname, pos, cigar = f[2], int(f[3]), f[5]
        strand = b"-" if (flag & 16) else b"+"
        # walk the CIGAR once: reference position advances on M/D/N/=/X
        ref = pos
        introns = []
        last_end = pos
        for m in CIG.finditer(cigar):
            ln, op = int(m.group(1)), m.group(2)
            if op == b"N":
                introns.append((ref, ref + ln))
                ref += ln
            elif op in (b"M", b"D", b"=", b"X"):
                ref += ln
        last_end = ref
        if introns:
            key = rname + b":" + strand + b":" + b",".join(
                b"%d-%d" % (d, e) for d, e in introns)
        else:
            end3 = last_end if strand == b"+" else pos
            key = rname + b":" + strand + b":mono:" + b"%d" % end3
        cid = chain_id.get(key)
        if cid is None:
            cid = len(chain_rows)
            chain_id[key] = cid
            chain_rows.append(key)
        if n == names.size:
            names = np.resize(names, n * 2)
            cids = np.resize(cids, n * 2)
        names[n] = h64(f[0])
        cids[n] = cid
        n += 1
        nreads += 1
        if nreads % 10_000_000 == 0:
            log(f"  {nreads:,} reads, {len(chain_rows):,} chains")
    p.stdout.close()
    if p.wait() != 0:
        sys.exit("samtools view failed")

    names = names[:n]
    cids = cids[:n]
    log(f"{nreads:,} alignments, {len(chain_rows):,} distinct chains")

    # reads per chain, straight off the ids
    reads_per = np.bincount(cids, minlength=len(chain_rows)).astype(np.int64)

    order = np.argsort(names, kind="stable")
    np.savez(a.out + ".reads.npz", name=names[order], chain=cids[order])
    with gzip.open(a.out + ".chains.tsv.gz", "wt") as fh:
        fh.write("chain_id\tcontig\tstrand\tkind\tkey\tn_reads\n")
        for i, k in enumerate(chain_rows):
            s = k.decode()
            contig, strand, rest = s.split(":", 2)
            kind = "mono" if rest.startswith("mono:") else "spliced"
            fh.write(f"{i}\t{contig}\t{strand}\t{kind}\t{rest}\t{reads_per[i]}\n")
    log("wrote", a.out + ".reads.npz", "and", a.out + ".chains.tsv.gz")
    return 0


# --------------------------------------------------------------- pass 2
def _open(p):
    return gzip.open(p, "rb") if p.endswith(".gz") else open(p, "rb")


def cmd_cells(a):
    """Join the barcode/UMI table onto the read hashes, emit (chain, cell)."""
    z = np.load(a.out + ".reads.npz")
    rname, rchain = z["name"], z["chain"]
    log(f"{rname.size:,} read rows from pass 1")

    # column positions are looked up from the header: these tables have ~23
    # columns and the order is not a contract
    fh = _open(a.umi)
    hdr = fh.readline().rstrip(b"\n").split(b"\t")
    try:
        c_read = hdr.index(b"read_name")
        c_cell = hdr.index(b"cell_barcode")
    except ValueError:
        sys.exit(f"{a.umi}: need read_name and cell_barcode columns, got {hdr[:6]}")
    log(f"{a.umi}: read_name=col{c_read + 1} cell_barcode=col{c_cell + 1}")

    # The membership test is BATCHED. These tables have ~2x10^8 rows, and a
    # per-row np.searchsorted costs ~1.5 us of scalar dispatch -- five hours a
    # sample, all of it in numpy's argument handling rather than in the search.
    # Batched, the same work is minutes.
    CHUNK = 1 << 21
    cell_id: dict[bytes, int] = {}
    buf_h: list[int] = []
    buf_c: list[int] = []
    keep_h: list[np.ndarray] = []
    keep_c: list[np.ndarray] = []
    nh = 0
    nrow = 0
    want = max(c_read, c_cell) + 1

    def flush():
        nonlocal nh, buf_h, buf_c
        if not buf_h:
            return
        bh = np.fromiter(buf_h, dtype=np.uint64, count=len(buf_h))
        bc = np.fromiter(buf_c, dtype=np.int32, count=len(buf_c))
        i = np.searchsorted(rname, bh)
        i_clamped = np.minimum(i, rname.size - 1)
        ok = (i < rname.size) & (rname[i_clamped] == bh)
        if ok.any():
            keep_h.append(bh[ok])
            keep_c.append(bc[ok])
            nh += int(ok.sum())
        buf_h = []
        buf_c = []

    for line in fh:
        f = line.split(b"\t", want)
        if len(f) < want:
            continue
        nrow += 1
        # rstrip the FIELD, not the line. split(maxsplit=N) leaves the trailing
        # newline attached whenever the field we want happens to be the last
        # column -- which hashed "rA1\n" against the BAM's "rA1" and joined
        # exactly zero reads, silently, in the first synthetic test. Stripping
        # the whole line instead would cost a copy of all 200M rows.
        b = f[c_cell].rstrip(b"\r\n")
        cid = cell_id.get(b)
        if cid is None:
            cid = len(cell_id)
            cell_id[b] = cid
        buf_h.append(h64(f[c_read].rstrip(b"\r\n")))
        buf_c.append(cid)
        if len(buf_h) >= CHUNK:
            flush()
            if nrow % 20_000_000 < CHUNK:
                log(f"  {nrow:,} table rows, {nh:,} matched")
    flush()
    fh.close()
    hits_h = np.concatenate(keep_h) if keep_h else np.empty(0, dtype=np.uint64)
    hits_c = np.concatenate(keep_c) if keep_c else np.empty(0, dtype=np.int32)
    del keep_h, keep_c
    # barcodes seen only on reads that are not in this BAM are not cells of this
    # experiment; count the ones that survived the join
    log(f"{nrow:,} table rows; {nh:,} matched a read in the BAM; "
        f"{len(cell_id):,} barcodes in the table")

    # every matched read hash may appear at several positions in rname (the BAM
    # can carry one read name once, but the TABLE can list it more than once --
    # same read, several segment calls). Expand against every occurrence.
    lo = np.searchsorted(rname, hits_h, side="left")
    hi = np.searchsorted(rname, hits_h, side="right")
    counts = (hi - lo).astype(np.int64)
    total = int(counts.sum())
    log(f"expanding to {total:,} (chain, cell) pairs")
    # Ragged gather without a Python loop: repeat each range start by its
    # length, then add a within-range offset built from the exclusive prefix
    # sum. A per-hit loop here is 5x10^7 iterations and dominates everything
    # else in this script.
    starts = np.repeat(lo.astype(np.int64), counts)
    excl = np.cumsum(counts) - counts
    offs = np.arange(total, dtype=np.int64) - np.repeat(excl, counts)
    positions = starts + offs
    out_chain = rchain[positions]
    out_cell = np.repeat(hits_c, counts)

    # DISTINCT BAM reads that found a cell -- not matched table rows. A read
    # name can appear several times in the table (several segment calls of the
    # same read), and counting rows gave a join rate of 128%, which is the kind
    # of number that makes a reader stop trusting the whole page.
    reads_joined = int(np.unique(positions).size)

    # distinct (chain, cell): pack into one int64 so the unique is one pass
    packed = (out_chain.astype(np.int64) << np.int64(32)) | out_cell.astype(np.int64)
    packed = np.unique(packed)
    log(f"{packed.size:,} distinct (chain, cell) pairs")
    # cells of THIS experiment: barcodes that actually carry a read in this BAM,
    # not every barcode the segmentation table ever emitted
    cells_used = int(np.unique(packed & np.int64(0xFFFFFFFF)).size)
    log(f"{cells_used:,} barcodes carry at least one read here "
        f"(table listed {len(cell_id):,})")
    np.savez(a.out + ".chaincells.npz", packed=packed,
             n_cells=np.int64(cells_used),
             n_cells_in_table=np.int64(len(cell_id)),
             n_reads_matched=np.int64(reads_joined), n_table_rows=np.int64(nrow),
             n_read_rows=np.int64(rname.size))
    with gzip.open(a.out + ".barcodes.tsv.gz", "wt") as bf:
        for b, i in sorted(cell_id.items(), key=lambda kv: kv[1]):
            bf.write(f"{i}\t{b.decode()}\n")
    log("wrote", a.out + ".chaincells.npz")
    return 0


# --------------------------------------------------------------- report
def cmd_report(a):
    z = np.load(a.out + ".chaincells.npz")
    packed = z["packed"]
    chains = (packed >> np.int64(32)).astype(np.int64)
    n_read_rows = int(z["n_read_rows"])
    matched = int(z["n_reads_matched"])
    rate = 100.0 * matched / max(n_read_rows, 1)

    uniq, counts = np.unique(chains, return_counts=True)
    print(f"reads in BAM          : {n_read_rows:,}")
    print(f"reads joined to a cell: {matched:,}  ({rate:.1f}%)")
    print(f"distinct barcodes     : {int(z['n_cells']):,}")
    print(f"chains with >=1 cell  : {uniq.size:,}")
    print()
    print(f"{'cells >=':>10} {'chains':>12}")
    for t in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000):
        print(f"{t:>10} {int((counts >= t).sum()):>12,}")
    # The table is pre-dedup and the BAM is post-dedup, so every read in the BAM
    # should have been segmented: anything much below 100% needs explaining
    # before these numbers are used. A cell threshold applied to a 60% join
    # silently filters on "was this read segmented", not on cells.
    if rate < 90:
        print(f"\nWARNING: only {rate:.1f}% of reads found a cell. The barcode table is"
              "\npre-dedup and this BAM is post-dedup, so near-100% is what a working"
              "\njoin looks like. Either the table does not cover this BAM or the read"
              "\nname spellings differ. Do not use these numbers until that is"
              "\nexplained.", file=sys.stderr)
    # the counts table is what later stages read
    with gzip.open(a.out + ".chaincount.tsv.gz", "wt") as fh:
        fh.write("chain_id\tn_cells\n")
        for c, n in zip(uniq, counts):
            fh.write(f"{c}\t{n}\n")
    return 0


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("chains")
    p.add_argument("--bam", required=True)
    p.add_argument("--out", required=True, help="path prefix for the outputs")
    p.add_argument("--contigs", default="")
    p.add_argument("--threads", type=int, default=4)
    p.set_defaults(fn=cmd_chains)

    p = sub.add_parser("cells")
    p.add_argument("--out", required=True)
    p.add_argument("--umi", required=True)
    p.set_defaults(fn=cmd_cells)

    p = sub.add_parser("report")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_report)

    a = ap.parse_args()
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
