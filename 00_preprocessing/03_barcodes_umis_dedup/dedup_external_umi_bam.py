#!/usr/bin/env python3
"""
dedup_external_umi_bam.py

Conservative post-alignment PCR deduplication for FLIGHT-seq when cell barcode
and UMI are stored in an external read-name-keyed TSV rather than BAM tags.

The script deliberately creates TWO BAMs from the SAME selected founder-read set:

  1) <prefix>.aligned.bam
       terminal soft clips preserved -> flightcollapse input

  2) <prefix>.aligned.trimmed.bam
       same reads, but terminal S CIGAR operations and their query bases removed
       -> isoseq collapse input if you want to reproduce the softclip-trimmed path

Important: this is a conservative post-alignment proxy for PacBio groupdedup,
not a replacement for its sequence-consensus step. Reads are deduplicated only
when they have the same exact cell barcode + exact UMI and a compatible aligned
structure (same contig/strand/intron chain and binned genomic ends).

For BD144 this script can reuse flightcollapse's compact *.fcidx.none.npz UMI
index, avoiding an 85M-row Python dict.
"""

from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import argparse
import hashlib
import os
import shutil
import struct
import subprocess
import sys
from collections import Counter
from pathlib import Path
from typing import Iterable, List, Sequence, Tuple

import pysam

try:
    from flightcollapse.molecules import (
        MoleculeIndex,
        NO_CELL,
        NO_UMI,
        decode_umi,
    )
except ImportError as exc:
    raise SystemExit(
        "This script reuses flightcollapse's compact barcode/UMI index.\n"
        "Run it in the environment where flightcollapse 0.1.15 is installed, e.g.\n"
        "  pip install -e /path/to/flightcollapse\n"
    ) from exc


# pysam CIGAR operation codes
CMATCH = 0
CINS = 1
CDEL = 2
CREF_SKIP = 3
CSOFT = 4
CHARD = 5
CEQUAL = 7
CDIFF = 8


def run(cmd: Sequence[str]) -> None:
    print("[cmd]", " ".join(map(str, cmd)), flush=True)
    subprocess.run(list(map(str, cmd)), check=True)


def alignment_stats(read: pysam.AlignedSegment) -> Tuple[float, float, int, int, int]:
    """Match flightcollapse 0.1.15's admission statistics.

    Returns coverage, identity, 5' clip, 3' clip, aligned_query_bases.
    Clips are soft+hard clips in TRANSCRIPT orientation.
    """
    q_total = read.infer_read_length() or read.query_length or 0
    aligned = 0
    columns = 0
    cig = read.cigartuples or []
    for op, ln in cig:
        if op in (CMATCH, CEQUAL, CDIFF, CINS):
            aligned += ln
            columns += ln
        elif op == CDEL:
            columns += ln

    cov = aligned / q_total if q_total else 0.0
    try:
        nm = read.get_tag("NM")
    except KeyError:
        nm = 0
    ident = 1.0 - (nm / columns) if columns else 0.0

    def terminal_clip(ops: Iterable[Tuple[int, int]]) -> int:
        n = 0
        for op, ln in ops:
            if op in (CSOFT, CHARD):
                n += ln
            else:
                break
        return n

    left = terminal_clip(cig)
    right = terminal_clip(reversed(cig))
    clip5, clip3 = (right, left) if read.is_reverse else (left, right)
    return cov, ident, clip5, clip3, aligned


def intron_chain(
    read: pysam.AlignedSegment,
    min_intron: int = 20,
    max_intron: int = 500_000,
) -> Tuple[Tuple[int, int], ...]:
    """Return N operations as 0-based half-open genomic introns."""
    ref = read.reference_start
    out: List[Tuple[int, int]] = []
    for op, ln in read.cigartuples or []:
        if op in (CMATCH, CDEL, CEQUAL, CDIFF):
            ref += ln
        elif op == CREF_SKIP:
            if min_intron <= ln <= max_intron:
                out.append((ref, ref + ln))
            ref += ln
    return tuple(out)


def qbin(x: int, width: int) -> int:
    if width <= 1:
        return int(x)
    # nearest bin rather than floor bin
    return int((x + width // 2) // width)


def family_hash(
    cell_id: int,
    umi_code: int,
    read: pysam.AlignedSegment,
    end_bin: int,
    min_intron: int,
    max_intron: int,
) -> str:
    """128-bit stable key for an exact-UMI aligned founder family.

    Structural constraints prevent a coincidental reuse of the same 8-bp UMI in
    the same cell from collapsing molecules at different loci/isoforms.
    """
    # transcript-orientation ends
    if read.is_reverse:
        end5 = read.reference_end
        end3 = read.reference_start
    else:
        end5 = read.reference_start
        end3 = read.reference_end

    chain = intron_chain(read, min_intron=min_intron, max_intron=max_intron)
    h = hashlib.blake2b(digest_size=16)
    h.update(struct.pack("<IQiBqqI", int(cell_id), int(umi_code), int(read.reference_id),
                         int(read.is_reverse), qbin(end5, end_bin), qbin(end3, end_bin),
                         len(chain)))
    for donor, acceptor in chain:
        h.update(struct.pack("<qq", int(donor), int(acceptor)))
    return h.hexdigest()


def scan_candidates(args, mol: MoleculeIndex, candidate_path: Path) -> Counter:
    """Scan the original untrimmed BAM and write sortable candidate records."""
    stats = Counter()
    bam = pysam.AlignmentFile(args.bam, "rb")

    buf_reads = []
    buf_names = []

    with open(candidate_path, "w", buffering=1024 * 1024) as out:
        def flush() -> None:
            if not buf_reads:
                return
            cids, umis = mol.lookup(buf_names)
            for r, cid, umi in zip(buf_reads, cids, umis):
                if int(cid) == int(NO_CELL) or int(umi) == int(NO_UMI):
                    stats["missing_barcode_umi"] += 1
                    continue

                cov, ident, clip5, _clip3, aligned = alignment_stats(r)
                if not args.no_gates:
                    if cov < args.min_aln_coverage:
                        stats["reject_low_coverage"] += 1
                        continue
                    if ident < args.min_aln_identity:
                        stats["reject_low_identity"] += 1
                        continue
                    if args.max_5p_softclip is not None and clip5 > args.max_5p_softclip:
                        stats["reject_long_5p_softclip"] += 1
                        continue

                key = family_hash(
                    int(cid), int(umi), r,
                    end_bin=args.end_bin,
                    min_intron=args.min_intron,
                    max_intron=args.max_intron,
                )
                qlen = r.infer_read_length() or r.query_length or 0
                ident_ppm = int(round(ident * 1_000_000))

                # sort priority after family key:
                #   identity DESC, aligned query length DESC, MAPQ DESC,
                #   full query length DESC, 5' clip ASC, qname ASC
                out.write(
                    f"{key}\t{ident_ppm}\t{aligned}\t{r.mapping_quality}\t"
                    f"{qlen}\t{clip5}\t{r.query_name}\n"
                )
                stats["candidate_reads"] += 1

            buf_reads.clear()
            buf_names.clear()

        for r in bam.fetch(until_eof=True):
            if r.is_unmapped:
                stats["unmapped"] += 1
                continue
            stats["mapped_records"] += 1
            if r.is_secondary:
                stats["secondary"] += 1
                continue
            if r.is_supplementary:
                stats["supplementary"] += 1
                continue
            stats["primary_mapped"] += 1

            buf_reads.append(r)
            buf_names.append(r.query_name)
            if len(buf_reads) >= args.lookup_batch:
                flush()

        flush()
    bam.close()
    return stats


def choose_representatives(sorted_path: Path, names_path: Path, famhist_path: Path) -> Tuple[int, int]:
    """Take the top-ranked read from each family and write selected qnames."""
    n_families = 0
    n_candidates = 0
    fam_sizes = Counter()

    prev_key = None
    current_n = 0
    with open(sorted_path) as src, open(names_path, "w") as names:
        for line in src:
            n_candidates += 1
            key, *_rest, qname = line.rstrip("\n").split("\t")
            if key != prev_key:
                if prev_key is not None:
                    fam_sizes[min(current_n, 100)] += 1
                prev_key = key
                current_n = 1
                n_families += 1
                names.write(qname + "\n")
            else:
                current_n += 1
        if prev_key is not None:
            fam_sizes[min(current_n, 100)] += 1

    with open(famhist_path, "w") as fh:
        fh.write("reads_per_family\tn_families\n")
        for k in sorted(fam_sizes):
            label = "100+" if k == 100 else str(k)
            fh.write(f"{label}\t{fam_sizes[k]}\n")

    return n_candidates, n_families


def trim_terminal_softclips(read: pysam.AlignedSegment) -> pysam.AlignedSegment:
    """Remove terminal S ops and their bases/qualities; preserve hard clips.

    Genomic alignment coordinates and NM/MD/AS remain valid because the aligned
    portion is untouched.
    """
    cig = list(read.cigartuples or [])
    if not cig or read.query_sequence is None:
        return read

    left_soft = 0
    right_soft = 0

    # soft clip after optional leading hard clips
    i = 0
    while i < len(cig) and cig[i][0] == CHARD:
        i += 1
    if i < len(cig) and cig[i][0] == CSOFT:
        left_soft = cig[i][1]
        del cig[i]

    # soft clip before optional trailing hard clips
    j = len(cig) - 1
    while j >= 0 and cig[j][0] == CHARD:
        j -= 1
    if j >= 0 and cig[j][0] == CSOFT:
        right_soft = cig[j][1]
        del cig[j]

    if left_soft == 0 and right_soft == 0:
        return read

    seq = read.query_sequence
    quals = read.query_qualities
    stop = len(seq) - right_soft if right_soft else len(seq)
    new_seq = seq[left_soft:stop]
    new_quals = None if quals is None else quals[left_soft:stop]

    read.cigartuples = cig
    read.query_sequence = new_seq
    if new_quals is not None:
        read.query_qualities = new_quals
    return read


def write_final_bams(args, mol: MoleculeIndex, selected_raw: Path, out_aligned: Path, out_trimmed: Path) -> Counter:
    """Add CB/UB tags and write the paired untrimmed/trimmed BAMs."""
    stats = Counter()
    src = pysam.AlignmentFile(selected_raw, "rb")
    out1 = pysam.AlignmentFile(out_aligned, "wb", template=src)
    out2 = pysam.AlignmentFile(out_trimmed, "wb", template=src)

    reads = []
    names = []

    def flush() -> None:
        if not reads:
            return
        cids, umis = mol.lookup(names)
        for r, cid, umi in zip(reads, cids, umis):
            if int(cid) == int(NO_CELL) or int(umi) == int(NO_UMI):
                # Should be impossible because selection required a hit.
                stats["unexpected_missing_umi"] += 1
                continue
            cb = mol.barcodes[int(cid)]
            u = decode_umi(int(umi))
            if u is None:
                # Your UMIs are ACGT 8-mers, so this should not happen.
                u = str(int(umi))

            # Standard tags plus PacBio's current raw-tag aliases.
            r.set_tag("CB", cb, value_type="Z")
            r.set_tag("UB", u, value_type="Z")
            r.set_tag("XC", cb, value_type="Z")
            r.set_tag("XM", u, value_type="Z")
            out1.write(r)

            trim_terminal_softclips(r)
            out2.write(r)
            stats["written"] += 1

        reads.clear()
        names.clear()

    for r in src.fetch(until_eof=True):
        reads.append(r)
        names.append(r.query_name)
        if len(reads) >= args.lookup_batch:
            flush()
    flush()

    src.close()
    out1.close()
    out2.close()
    return stats


def parse_args():
    p = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Deduplicate an aligned FLIGHT-seq BAM using an external cell-barcode/UMI TSV.",
    )
    p.add_argument("--bam", required=True, help="UNTRIMMED aligned BAM (soft clips still present)")
    p.add_argument("--umi-tsv", required=True, help="read_name-keyed barcode/UMI TSV")
    p.add_argument("--prefix", required=True, help=f"output prefix, e.g. {_FLIGHTSEQ_DATA}/.../BD144_kin.dedup")
    p.add_argument("--tmpdir", default=None, help="temporary directory; put this on a large local disk")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--sort-memory", default="4G", help="GNU sort memory, e.g. 4G or 25%%")
    p.add_argument("--lookup-batch", type=int, default=20_000)

    # Match flightcollapse 0.1.15 read admission by default.
    p.add_argument("--no-gates", action="store_true", help="deduplicate all primary mapped TSV-matched reads")
    p.add_argument("--min-aln-coverage", type=float, default=0.90)
    p.add_argument("--min-aln-identity", type=float, default=0.95)
    p.add_argument("--max-5p-softclip", type=int, default=200)

    # Conservative founder-family structure.
    p.add_argument("--end-bin", type=int, default=10,
                   help="bin transcript 5'/3' genomic ends; 10 bp ~ +/-5 bp tolerance")
    p.add_argument("--min-intron", type=int, default=20)
    p.add_argument("--max-intron", type=int, default=500_000)

    p.add_argument("--keep-temp", action="store_true")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    bam = Path(args.bam)
    tsv = Path(args.umi_tsv)
    prefix = Path(args.prefix)

    if not bam.exists():
        raise SystemExit(f"BAM not found: {bam}")
    if not tsv.exists():
        raise SystemExit(f"TSV not found: {tsv}")
    if shutil.which("samtools") is None:
        raise SystemExit("samtools is required and was not found in PATH")
    if shutil.which("sort") is None:
        raise SystemExit("GNU sort is required and was not found in PATH")

    prefix.parent.mkdir(parents=True, exist_ok=True)
    tmpdir = Path(args.tmpdir) if args.tmpdir else Path(str(prefix) + ".tmp")
    tmpdir.mkdir(parents=True, exist_ok=True)

    candidate = tmpdir / "candidates.tsv"
    sorted_candidate = tmpdir / "candidates.sorted.tsv"
    selected_names = Path(str(prefix) + ".selected_read_names.txt")
    famhist = Path(str(prefix) + ".family_size_hist.tsv")
    selected_raw = tmpdir / "selected.raw.bam"

    out_aligned = Path(str(prefix) + ".aligned.bam")
    out_trimmed = Path(str(prefix) + ".aligned.trimmed.bam")
    qc_path = Path(str(prefix) + ".qc.tsv")

    print("[umi] opening/building compact flightcollapse index", flush=True)
    mol = MoleculeIndex.open_or_build(str(tsv), normalise="none", verbose=True)

    print("[1/5] scanning untrimmed BAM", flush=True)
    scan_stats = scan_candidates(args, mol, candidate)
    print("[scan]", dict(scan_stats), flush=True)

    print("[2/5] external sort by founder family + representative quality", flush=True)
    env = os.environ.copy()
    env["LC_ALL"] = "C"
    cmd = [
        "sort", "-T", str(tmpdir), "-S", args.sort_memory,
        f"--parallel={args.threads}", "-t", "\t",
        "-k1,1",          # family
        "-k2,2nr",        # identity desc
        "-k3,3nr",        # aligned query bases desc
        "-k4,4nr",        # MAPQ desc
        "-k5,5nr",        # query length desc
        "-k6,6n",         # 5' clip asc
        "-k7,7",          # deterministic qname tie-break
        str(candidate),
        "-o", str(sorted_candidate),
    ]
    print("[cmd]", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, env=env)

    print("[3/5] selecting one representative per exact-UMI structural family", flush=True)
    n_candidates, n_families = choose_representatives(sorted_candidate, selected_names, famhist)
    print(f"[dedup] {n_candidates:,} admitted reads -> {n_families:,} founder families "
          f"({n_candidates - n_families:,} PCR duplicates removed)", flush=True)

    print("[4/5] extracting exactly the same selected qnames from the original BAM", flush=True)
    # 0x4 unmapped + 0x100 secondary + 0x800 supplementary = 2308
    run([
        "samtools", "view", "-@", str(args.threads),
        "-N", str(selected_names), "-F", "2308",
        "-b", "-o", str(selected_raw), str(bam),
    ])

    print("[5/5] writing paired tagged BAMs: softclips preserved + trimmed", flush=True)
    write_stats = write_final_bams(args, mol, selected_raw, out_aligned, out_trimmed)

    # Original input is expected to be coordinate sorted; filtering preserves order.
    run(["samtools", "index", "-@", str(args.threads), str(out_aligned)])
    run(["samtools", "index", "-@", str(args.threads), str(out_trimmed)])

    with open(qc_path, "w") as q:
        q.write("metric\tvalue\n")
        for k in sorted(scan_stats):
            q.write(f"{k}\t{scan_stats[k]}\n")
        q.write(f"dedup_candidate_reads\t{n_candidates}\n")
        q.write(f"dedup_founder_families\t{n_families}\n")
        q.write(f"dedup_duplicates_removed\t{n_candidates - n_families}\n")
        q.write(f"dedup_retained_fraction\t{n_families / n_candidates if n_candidates else 0:.8f}\n")
        for k in sorted(write_stats):
            q.write(f"output_{k}\t{write_stats[k]}\n")
        q.write(f"end_bin_bp\t{args.end_bin}\n")
        q.write(f"gates_enabled\t{int(not args.no_gates)}\n")
        q.write(f"min_aln_coverage\t{args.min_aln_coverage}\n")
        q.write(f"min_aln_identity\t{args.min_aln_identity}\n")
        q.write(f"max_5p_softclip\t{args.max_5p_softclip}\n")

    if not args.keep_temp:
        shutil.rmtree(tmpdir, ignore_errors=True)

    print("\nDONE")
    print("  flightcollapse input :", out_aligned)
    print("  isoseq-collapse input:", out_trimmed)
    print("  selected read names  :", selected_names)
    print("  family-size histogram:", famhist)
    print("  QC                    :", qc_path)


if __name__ == "__main__":
    main()
