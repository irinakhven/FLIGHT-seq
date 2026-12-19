#!/usr/bin/env python3
"""
UMI-Corrected Isoform x Cell Matrix Builder -- TWO-PASS assignment.

Pass 1 is strict splice matching: exact snapped intron-chain matches (FSM) and
the separate mono-exon track. Pass 2 sends only reads left unassigned by pass 1
to the historical best-match scorer from isoform_matrix_builder_gencode.py.
Five-prime truncated/suffix matching is deliberately OFF by default because a
suffix is compatible with a transcript but is not an exact splice-chain match;
it can be enabled explicitly with --allow-ism.

The same engine accepts either a plain GENCODE GTF or a merged
GENCODE+FlightCollapse GTF carrying a ``source`` attribute. In the latter case
it also writes source-by-method read statistics and UMI-corrected molecule
percentages.

The GENCODE counterpart of isoform_matrix_builder_chainmatch.py, standing in the
same relation to isoform_matrix_builder_gencode.py as chainmatch does to
bestmatch: same reference, same inputs, same output filenames, a different
assigner.

WHY
---
The GENCODE best-match builder scores a read against a transcript by summing
overlap over every feature of that transcript -- the transcript row AND each exon
row -- and takes the transcript with the most overlapping features. The read's own
junctions never enter the decision. Against a de-novo model set that biased mass
onto long novel models. Against GENCODE it biases mass onto whichever transcript
of a locus has the most exons, which is usually a long principal isoform: the
matrix then says "this cell expresses the 30-exon isoform" for every read in the
gene, including reads whose splice structure says otherwise. The bias is quieter
than in the de-novo case -- the winner is a plausible transcript -- and therefore
easier to believe.

WHAT THIS DOES INSTEAD
----------------------
1. Parse each GENCODE transcript's intron chain from the GTF in TRANSCRIPT
   orientation, so a 5'-truncated read is always a *suffix* of the chain it came
   from.
2. Parse each read's intron chain from its CIGAR ``N`` operations.
3. Snap read junctions onto the annotation: each donor and each acceptor
   independently, to the nearest annotated site within ``--fuzzy``. With GENCODE
   the catalogue IS the annotation, which is the case flightcollapse's snapping
   step was designed for.
4. Match the snapped chain:
     exact  -> the read has this transcript's splice structure       (FSM)
     suffix -> optional only with --allow-ism                        (ISM)
   Mono-exonic reads run in a SEPARATE track and can only match mono-exonic
   transcripts. The empty chain is never a suffix of a spliced chain.
5. A read matching nothing in pass 1 is offered to the historical best-match
   scorer in pass 2. Reads that still have no overlapping candidate remain
   unassigned and are classified in the report.
6. UMI collapse and output filenames are unchanged, so this is a drop-in swap for
   isoform_matrix_builder_gencode.py.

WHAT IS GENCODE-SPECIFIC HERE
-----------------------------
* No classification file. Every model is a reference transcript; the metadata
  that the de-novo builders read out of a SQANTI/pigeon table is read out of the
  GTF's own attributes instead, and the metadata file keeps the same first ten
  columns the GENCODE best-match builder wrote.
* Ties are far more common than against a de-novo set: transcripts that share a
  CDS but differ in their UTR ends share an intron chain exactly, and a
  5'-truncated read is a suffix of every longer transcript at the locus. Ties are
  broken by 3' distance, then 5' distance, then GENCODE's own notion of the
  representative model -- MANE_Select > Ensembl_canonical > basic > the rest,
  then transcript support level, then annotation level, then transcript_id. The
  number of reads that had a tie is reported, so the size of that assumption
  stays visible. ``--support`` (a two-column id/count table) still overrides the
  tag ranking when you have per-transcript counts to prefer.
* Optional catalogue filters (``--transcript-types``, ``--tags``, ``--chroms``,
  ``--primary-chroms``, ``--exclude-par-y``). All OFF by default, so the default
  model set is the whole GTF, matching what the GENCODE best-match builder used.
* Contig naming between a GENCODE GTF (``chr1``) and a BAM (``1``) is checked and
  reconciled rather than silently producing an empty matrix.

WHAT IT STILL CANNOT DO
-----------------------
It matches structures, it does not model them. No EM, no probabilistic allocation
of an ambiguous read across compatible transcripts. Against GENCODE that
limitation bites harder than against a de-novo set, because the reference
deliberately contains near-duplicate transcripts. Read the ``ambiguous_tie`` line
of the assignment report before trusting isoform-level differences between two
transcripts of the same gene.

USAGE
-----
    python3 isoform_matrix_builder_gencode.py \\
        BD67_strict_barcodes.tsv \\
        BD67.dedup.aligned.bam \\
        gencode.v49.chr_patch_hapl_scaff.annotation.gtf \\
        -o out/matrix_gencode -t 8

The three positional arguments and the output filenames are identical to
isoform_matrix_builder_gencode.py.
"""

from __future__ import annotations

import argparse
import gc
import hashlib
import multiprocessing
import os
import sys
import time
from collections import defaultdict, Counter
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.io import mmwrite

try:
    import pysam
    PYSAM_AVAILABLE = True
except ImportError:
    PYSAM_AVAILABLE = False

# CIGAR opcodes
BAM_CMATCH, BAM_CINS, BAM_CDEL, BAM_CREF_SKIP = 0, 1, 2, 3
BAM_CSOFT_CLIP, BAM_CHARD_CLIP, BAM_CPAD, BAM_CEQUAL, BAM_CDIFF = 4, 5, 6, 7, 8

Junction = Tuple[int, int]
Chain = Tuple[Junction, ...]

PRIMARY_CHROMS = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y", "M"]]


# ===================================================================== config
@dataclass
class Params:
    """Everything that changes the answer, in one place."""
    mode: str = "flightcollapse"          # flightcollapse | collapse

    # junctions
    fuzzy: int = 5                        # snap tolerance, bp, per site
    min_intron_len: int = 20
    max_intron_len: int = 500_000

    # structural matching
    allow_ism: bool = False               # exact chain by default; CLI opt-in
    max_3p_diff: Optional[int] = None     # hard cap; None = tie-break only
    max_5p_diff: Optional[int] = None
    ignore_strand: bool = False           # retry the opposite orientation

    # mono-exonic track
    mono_enabled: bool = True
    mono_max_3p_diff: int = 100
    mono_min_overlap_frac: float = 0.5

    # alignment gates
    drop_secondary: bool = True
    drop_supplementary: bool = True
    min_mapq: int = 0
    min_aln_coverage: float = 0.0         # 0 = off; 0.90 matches an untrimmed BAM
    min_aln_identity: float = 0.0         # 0 = off; 0.95 is the usual gate

    # On a MERGED catalogue several models can share the read's chain and differ
    # only in their ends. The de-novo models' ends were fitted to these very
    # reads, so a plain nearest-3'-end tie-break hands them the read almost by
    # construction. prefer_source keeps the read on that source unless a rival's
    # 3' end is better by more than tie_3p_slack bp.
    prefer_source: Optional[str] = None
    tie_3p_slack: int = 0

    # Absolute catalogue priority WITHIN an evidence tier.  If the preferred
    # source has at least one candidate, candidates from all other sources are
    # ignored before the ordinary end/support tie-break is applied.  This does
    # not let a catch-all bestmatch candidate outrank an exact splice-chain
    # candidate from another source: the evidence hierarchy is preserved.
    source_priority: Optional[str] = None

    # graded recovery of reads the strict rule leaves unmatched. Empty = none.
    # Order below is the order they are tried; see TIERS.
    fallback_tiers: Tuple[str, ...] = ()

    # classify every unmatched read even when no tier can recover it, so the
    # report says WHAT the unassigned reads are. Costs a few minutes.
    diagnose: bool = True

    def finalize(self) -> "Params":
        """Apply the mode's defaults for anything not set explicitly."""
        if self.mode == "collapse":
            if self.max_3p_diff is None:
                self.max_3p_diff = 100
        order = {t: k for k, t in enumerate(TIERS)}
        self.fallback_tiers = tuple(sorted(set(self.fallback_tiers),
                                           key=lambda t: order[t]))
        return self

    @property
    def needs_unmatched_pass(self) -> bool:
        return self.diagnose or bool(self.fallback_tiers)


# Recovery tiers, most confident first. A read is offered to each enabled tier in
# this order and taken by the first that claims it.
#
#   3p_trunc      the read's chain is a PREFIX of a transcript's -- the read is
#                 3'-truncated. Refused by the strict rule because under oligo-dT
#                 the 3' end is the anchor, so a 3'-truncated molecule should not
#                 exist; in practice soft-clipping, chimeras and RT artefacts make
#                 them anyway. Structurally unambiguous: every junction the read
#                 has, the transcript has, contiguously and in order.
#   internal      the chain is an INFIX -- truncated at both ends. Same evidence,
#                 less of it.
#   mono_in_exon  a mono-exonic read contained in one exon of a SPLICED
#                 transcript. The strict rule sends mono reads only to mono
#                 transcripts, which against a de-novo set stops single-exon stubs
#                 absorbing full-length mass, but against GENCODE strands every
#                 unspliced read in a multi-exon gene. Note this cannot distinguish
#                 a mature short read from pre-mRNA or internal priming.
#   nic           every junction the read has is annotated, but no transcript has
#                 that COMBINATION -- pigeon's novel_in_catalog. Assigned to the
#                 transcript sharing the most junctions. This is real novel
#                 splicing; recovering it moves that signal onto a reference model
#                 and it stops being visible as novel.
#   nnc           at least one junction is not annotated -- pigeon's
#                 novel_not_in_catalog. Same assignment, weaker still.
#   exonic        best EXONIC overlap, each transcript counted once. No
#                 structural requirement at all, but a read lying in an intron
#                 has no exonic overlap and is still refused.
#   bestmatch     the scoring of isoform_matrix_builder_gencode.py, reproduced
#                 exactly: overlap of the read's SPAN against the transcript row
#                 AND every exon row, ranked by number of overlapping features
#                 first and total overlap second, strand ignored, ties to the
#                 lexicographically largest transcript_id. Because the transcript
#                 row spans introns, this assigns intronic and pre-mRNA reads too;
#                 because features are counted, the transcript with the most exons
#                 at a locus wins. It is the last tier for a reason -- see the
#                 note in write_outputs and the README.
TIERS = ("3p_trunc", "internal", "mono_in_exon", "nic", "nnc", "exonic", "bestmatch")
TIERS_AUTO = ("3p_trunc", "internal", "mono_in_exon")
# tiers that claim a read on overlap alone, tried after every structural tier
CATCHALL_TIERS = ("exonic", "bestmatch")
TIERS_ALL = ("3p_trunc", "internal", "mono_in_exon", "nic", "nnc", "exonic")
# every tier, bestmatch last: maximum reads assigned, each by the best evidence
# available for it. A read only reaches bestmatch when nothing structural could
# place it, so chain matching always has first refusal.
TIERS_MAX = TIERS

# chain positions are packed into the junction index as row * PACK + position
PACK = 4096
# a read crossing more bins than this is not a transcript, it is a misalignment
MAX_BM_BINS = 400


@dataclass
class Filters:
    """Which GENCODE transcripts enter the catalogue. All empty = keep everything."""
    transcript_types: Optional[Set[str]] = None
    exclude_transcript_types: Optional[Set[str]] = None
    gene_types: Optional[Set[str]] = None
    tags: Optional[Set[str]] = None           # keep if the transcript has ANY of these
    chroms: Optional[Set[str]] = None
    exclude_par_y: bool = False

    def active(self) -> bool:
        return any([self.transcript_types, self.exclude_transcript_types,
                    self.gene_types, self.tags, self.chroms, self.exclude_par_y])


# ============================================================== GTF attributes
def parse_gencode_attributes(s: str) -> Tuple[Dict[str, str], List[str]]:
    """GENCODE attributes -> (single-valued dict, list of ``tag`` values).

    ``tag`` legitimately repeats on one line (``tag "basic"; tag "MANE_Select";``)
    so it cannot live in the same dict as the single-valued keys -- collapsing it
    to the last occurrence is what loses MANE_Select behind ``basic``.
    """
    out: Dict[str, str] = {}
    tags: List[str] = []
    for attr in s.split(";"):
        attr = attr.strip()
        if not attr or " " not in attr:
            continue
        i = attr.find(" ")
        key = attr[:i].strip()
        val = attr[i + 1:].strip().strip('"')
        if key == "tag":
            tags.append(val)
        else:
            out[key] = val
    return out, tags


def tsl_rank(raw: str) -> int:
    """transcript_support_level -> 1..5, 6 for NA/absent. Lower is better."""
    if not raw:
        return 6
    head = raw.split()[0].strip().strip('"')
    if head.isdigit():
        v = int(head)
        return v if 1 <= v <= 5 else 6
    return 6


def tag_rank(tags: Sequence[str]) -> int:
    """GENCODE's own notion of the representative transcript. Lower is better."""
    t = set(tags)
    if "MANE_Select" in t:
        return 0
    if "Ensembl_canonical" in t:
        return 1
    if "basic" in t:
        return 2
    return 3


def exons_to_chain(exons: Sequence[Tuple[int, int]], strand: str) -> Chain:
    """Ascending exons -> intron chain in TRANSCRIPT orientation.

    Transcript orientation is what makes ``is_suffix`` mean "5'-truncated" on both
    strands, which is the whole reason the chain is stored this way.
    """
    if len(exons) < 2:
        return ()
    ch = tuple((exons[i][1], exons[i + 1][0]) for i in range(len(exons) - 1))
    return ch[::-1] if strand == "-" else ch


# ================================================================ model index
class GencodeIndex:
    """The GENCODE transcript set, indexed for structural lookup.

    Per ``(contig, strand)``:
      exact[chain]     -> transcript rows with exactly that intron chain
      suffix[chain]    -> transcript rows of which that chain is a PROPER suffix
      mono             -> mono-exonic transcripts, sorted by start
      sites[d]/[a]     -> sorted donor / acceptor arrays, for snapping
    """

    def __init__(self, params: Params, filters: Optional[Filters] = None):
        self.p = params
        self.f = filters or Filters()

        # per-transcript parallel arrays
        self.model_ids: List[str] = []
        self.idx_of: Dict[str, int] = {}
        self.contig: List[str] = []
        self.strand: List[str] = []
        self.exons: List[List[Tuple[int, int]]] = []
        self.chain: List[Chain] = []
        self.tss: List[int] = []
        self.tts: List[int] = []
        self.support: List[float] = []
        self.prio: List[int] = []          # tag_rank
        self.tsl: List[int] = []           # tsl_rank
        self.level: List[int] = []         # GENCODE annotation level, 1..3
        self.src: List[str] = []           # catalogue source, for merged GTFs

        # metadata carried straight from the GTF
        self.meta: Dict[str, Dict[str, str]] = {}

        self.exact: Dict[Tuple[str, str], Dict[Chain, List[int]]] = defaultdict(dict)
        self.suffix: Dict[Tuple[str, str], Dict[Chain, List[int]]] = defaultdict(dict)
        # (starts, ends, row, longest model) sorted by start -- see _overlapping
        self.mono: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, int]] = {}
        self.spans: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, int]] = {}
        self.sites: Dict[Tuple[str, str, str], np.ndarray] = {}

        # built only when unmatched reads have to be classified or recovered
        # jmap: junction -> packed (transcript row, position in that chain).
        # Anchoring on one junction turns prefix/infix/shared-junction search into
        # a dict hit plus a slice compare, instead of indexing every contiguous
        # subsequence of every chain (which for GENCODE is ~10 M keys).
        self.jmap: Dict[Tuple[str, str], Dict[Junction, np.ndarray]] = {}
        self.exon_idx: Dict[Tuple[str, str],
                            Tuple[np.ndarray, np.ndarray, np.ndarray, int]] = {}
        # (contig, bin) -> transcript rows whose span touches that bin. Strand is
        # deliberately absent: the bestmatch tier reproduces a scorer that never
        # looked at it.
        self.bm_bins: Dict[Tuple[str, int], np.ndarray] = {}
        self.bm_bin_size = 10000

        self.n_filtered = 0

    # -------------------------------------------------------------- loading
    def _keep(self, chrom: str, tx: str, a: Dict[str, str], tags: List[str]) -> bool:
        f = self.f
        if f.chroms and chrom not in f.chroms:
            return False
        if f.exclude_par_y and tx.endswith("_PAR_Y"):
            return False
        tt = a.get("transcript_type", "")
        gt = a.get("gene_type", "")
        if f.transcript_types and tt not in f.transcript_types:
            return False
        if f.exclude_transcript_types and tt in f.exclude_transcript_types:
            return False
        if f.gene_types and gt not in f.gene_types:
            return False
        if f.tags and not (set(tags) & f.tags):
            return False
        return True

    def load_gtf(self, path: str, strip_version: bool = False,
                 verbose: bool = True) -> None:
        """Read a GENCODE annotation GTF.

        Only ``exon`` rows are structural; the ``transcript`` row is read purely
        for metadata and for the attributes (tags, TSL, level) that break ties.
        Both are needed, so the file is walked once and both are collected.
        """
        t0 = time.time()
        if verbose:
            print(f"\n=== READING GENCODE GTF ===\n{path}")
            if self.f.active():
                print("    catalogue filters ACTIVE -- the model set is not the "
                      "whole annotation")

        by_tx: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
        where: Dict[str, Tuple[str, str]] = {}
        attrs: Dict[str, Tuple[Dict[str, str], List[str]]] = {}
        dropped: Dict[str, bool] = {}
        n_exon = n_tx = n_gene = n_bad = 0

        with open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9:
                    continue
                ftype = f[2]
                if ftype not in ("exon", "transcript", "gene"):
                    continue
                if ftype == "gene":
                    n_gene += 1
                    continue

                a, tags = parse_gencode_attributes(f[8])
                tx = a.get("transcript_id", "")
                if not tx:
                    continue
                if strip_version:
                    tx = tx.split(".")[0]

                if tx in dropped:
                    if dropped[tx]:
                        continue
                else:
                    keep = self._keep(f[0], tx, a, tags)
                    dropped[tx] = not keep
                    if not keep:
                        self.n_filtered += 1
                        continue

                start, end = int(f[3]) - 1, int(f[4])   # 1-based incl -> 0-based half-open
                if start >= end:
                    n_bad += 1
                    continue

                if ftype == "transcript":
                    n_tx += 1
                    attrs[tx] = (a, tags)
                    where.setdefault(tx, (f[0], f[6]))
                else:
                    n_exon += 1
                    by_tx[tx].append((start, end))
                    where.setdefault(tx, (f[0], f[6]))
                    attrs.setdefault(tx, (a, tags))

                if verbose and (n_exon + n_tx) % 2_000_000 == 0:
                    print(f"    {n_exon + n_tx:,} feature lines...")

        for tx, ex in by_tx.items():
            ex.sort()
            contig, strand = where[tx]
            if strand not in "+-":
                strand = "+"
            a, tags = attrs.get(tx, ({}, []))
            i = len(self.model_ids)
            self.model_ids.append(tx)
            self.idx_of[tx] = i
            self.contig.append(contig)
            self.strand.append(strand)
            self.exons.append(ex)
            self.chain.append(exons_to_chain(ex, strand))
            self.tss.append(ex[0][0] if strand == "+" else ex[-1][1])
            self.tts.append(ex[-1][1] if strand == "+" else ex[0][0])
            self.support.append(0.0)
            self.prio.append(tag_rank(tags))
            self.tsl.append(tsl_rank(a.get("transcript_support_level", "")))
            lv = a.get("level", "3")
            self.level.append(int(lv) if lv.isdigit() else 3)
            self.src.append(a.get("source", "gencode"))
            self.meta[tx] = {
                "transcript_name": a.get("transcript_name", tx),
                "associated_gene": a.get("gene_name", a.get("gene_id", "")),
                "gene_id": a.get("gene_id", ""),
                "transcript_type": a.get("transcript_type", ""),
                "gene_type": a.get("gene_type", ""),
                "mane_select": "1" if "MANE_Select" in tags else "0",
                "ensembl_canonical": "1" if "Ensembl_canonical" in tags else "0",
                "basic": "1" if "basic" in tags else "0",
                # carried through for a MERGED catalogue (build_merged_catalogue.py
                # writes these); absent in a plain GENCODE GTF, where they default
                # to gencode/reference so the columns mean the same thing either way
                "source": a.get("source", "gencode"),
                "structural_category": a.get("structural_category", "reference"),
                "novelty_class": a.get("novelty_class", "reference"),
                "subcategory": a.get("subcategory", ""),
                "associated_transcript": a.get("associated_transcript", ""),
            }

        if verbose:
            n_mono = sum(1 for c in self.chain if not c)
            n_mane = sum(1 for p in self.prio if p == 0)
            print(f"    {len(self.model_ids):,} transcripts "
                  f"({n_mono:,} mono-exonic, {len(self.model_ids) - n_mono:,} spliced) "
                  f"from {n_gene:,} gene rows")
            print(f"    {n_mane:,} MANE_Select · "
                  f"{sum(1 for p in self.prio if p <= 1):,} MANE or canonical · "
                  f"{sum(1 for p in self.prio if p <= 2):,} basic or better")
            if self.n_filtered:
                print(f"    {self.n_filtered:,} transcripts removed by catalogue filters")
            if n_bad:
                print(f"    WARNING: {n_bad:,} rows with start >= end were skipped")
            print(f"    {time.time() - t0:.0f}s")

        if not self.model_ids:
            raise SystemExit("ERROR: no transcripts loaded from the GTF "
                             "(check the file and any --transcript-types/--tags filters)")

    def load_support(self, path: Optional[str], verbose: bool = True) -> None:
        """Optional per-transcript counts. Used ONLY to break ties, ahead of tags."""
        if not path or not os.path.exists(path):
            return
        sep = "\t"
        with open(path) as fh:
            for line in fh:
                if not line.startswith("#"):
                    sep = "\t" if "\t" in line else ","
                    break
        df = pd.read_csv(path, sep=sep, comment="#")
        ids = df.iloc[:, 0].astype(str)
        vals = pd.to_numeric(df.iloc[:, 1], errors="coerce").fillna(0.0)
        hit = 0
        for k, v in zip(ids, vals):
            j = self.idx_of.get(k)
            if j is None:                       # tolerate version mismatch
                j = self.idx_of.get(k.split(".")[0])
            if j is not None:
                self.support[j] = float(v)
                hit += 1
        if verbose:
            print(f"    support loaded for {hit:,}/{len(self.model_ids):,} transcripts "
                  f"from {os.path.basename(path)}")

    def build(self, verbose: bool = True) -> None:
        t0 = time.time()
        if verbose:
            print("Building structural indices...")
        mono_by_key: Dict[Tuple[str, str], List[Tuple[int, int, int]]] = defaultdict(list)
        span_by_key: Dict[Tuple[str, str], List[Tuple[int, int, int]]] = defaultdict(list)
        donors: Dict[Tuple[str, str], set] = defaultdict(set)
        acceptors: Dict[Tuple[str, str], set] = defaultdict(set)

        for i, ch in enumerate(self.chain):
            key = (self.contig[i], self.strand[i])
            span_by_key[key].append((self.exons[i][0][0], self.exons[i][-1][1], i))
            if not ch:
                if self.p.mono_enabled:
                    mono_by_key[key].append((self.exons[i][0][0], self.exons[i][-1][1], i))
                continue
            self.exact[key].setdefault(ch, []).append(i)
            for d, a in ch:
                donors[key].add(d)
                acceptors[key].add(a)
            if self.p.allow_ism:
                # every PROPER suffix: a read that is 5'-truncated relative to this
                # transcript has one of these as its own full chain
                for k in range(1, len(ch)):
                    self.suffix[key].setdefault(ch[-k:], []).append(i)

        def _pack(rows):
            rows.sort()
            return (np.array([r[0] for r in rows], np.int64),
                    np.array([r[1] for r in rows], np.int64),
                    np.array([r[2] for r in rows], np.int64),
                    max((r[1] - r[0] for r in rows), default=0))

        for key, rows in mono_by_key.items():
            self.mono[key] = _pack(rows)
        for key, rows in span_by_key.items():
            self.spans[key] = _pack(rows)
        for key, s in donors.items():
            self.sites[(key[0], key[1], "d")] = np.array(sorted(s), np.int64)
        for key, s in acceptors.items():
            self.sites[(key[0], key[1], "a")] = np.array(sorted(s), np.int64)

        if verbose:
            n_exact = sum(len(v) for v in self.exact.values())
            n_shared = sum(1 for v in self.exact.values() for c in v.values() if len(c) > 1)
            n_suffix = sum(len(v) for v in self.suffix.values())
            n_mono = sum(len(v[0]) for v in self.mono.values())
            print(f"    {n_exact:,} distinct chains · {n_suffix:,} suffix keys · "
                  f"{n_mono:,} mono-exonic · {time.time() - t0:.0f}s")
            if n_shared:
                print(f"    {n_shared:,} chains are shared by 2+ transcripts "
                      f"(UTR-only variants) -- these resolve on the tie-break, "
                      f"not on structure")

        if self.p.needs_unmatched_pass:
            self._build_unmatched_indices(verbose)

    def _build_unmatched_indices(self, verbose: bool = True) -> None:
        """Junction and exon indices, for classifying and recovering no-match reads."""
        t0 = time.time()
        jtmp: Dict[Tuple[str, str], Dict[Junction, List[int]]] = defaultdict(
            lambda: defaultdict(list))
        exons_by_key: Dict[Tuple[str, str], List[Tuple[int, int, int]]] = defaultdict(list)

        for i, ch in enumerate(self.chain):
            key = (self.contig[i], self.strand[i])
            for s, e in self.exons[i]:
                exons_by_key[key].append((s, e, i))
            if not ch or len(ch) >= PACK:
                continue
            d = jtmp[key]
            for pos, j in enumerate(ch):
                d[j].append(i * PACK + pos)

        for key, d in jtmp.items():
            self.jmap[key] = {j: np.array(v, np.int64) for j, v in d.items()}
        for key, rows in exons_by_key.items():
            rows.sort()
            self.exon_idx[key] = (
                np.array([r[0] for r in rows], np.int64),
                np.array([r[1] for r in rows], np.int64),
                np.array([r[2] for r in rows], np.int64),
                max((r[1] - r[0] for r in rows), default=0))

        if verbose:
            n_j = sum(len(v) for v in self.jmap.values())
            n_e = sum(len(v[0]) for v in self.exon_idx.values())
            print(f"    {n_j:,} distinct junctions · {n_e:,} exons indexed for "
                  f"unmatched-read classification · {time.time() - t0:.0f}s")

        if "bestmatch" in self.p.fallback_tiers:
            self._build_bestmatch_bins(verbose)

    def _build_bestmatch_bins(self, verbose: bool = True) -> None:
        """Positional bins, as isoform_matrix_builder_gencode.py built them.

        A span index would need its left bound set by the longest transcript on the
        contig, which on a locus like a 2.4 Mb gene means scanning hundreds of
        transcripts for every read. Binning is what the original did and it is what
        keeps this tier's candidate lookup O(1).
        """
        t0 = time.time()
        bs = self.bm_bin_size
        tmp: Dict[Tuple[str, int], List[int]] = defaultdict(list)
        for i in range(len(self.model_ids)):
            s, e = self.exons[i][0][0], self.exons[i][-1][1]
            c = self.contig[i]
            for b in range(s // bs, (e - 1) // bs + 1):
                tmp[(c, b)].append(i)
        self.bm_bins = {k: np.array(v, np.int32) for k, v in tmp.items()}
        if verbose:
            tot = sum(len(v) for v in self.bm_bins.values())
            print(f"    {len(self.bm_bins):,} bins of {bs:,} bp holding {tot:,} "
                  f"transcript placements for the bestmatch tier "
                  f"· {time.time() - t0:.0f}s")

    # ------------------------------------------------- overlap candidates
    @staticmethod
    def _overlapping(index, start: int, end: int):
        """Transcript rows whose span overlaps ``[start, end)``, without a full scan.

        Rows are sorted by START, so ``searchsorted`` bounds the right-hand side
        exactly. The left-hand side is bounded by the longest transcript on this
        contig: nothing starting before ``start - max_len`` can still reach
        ``start``. Without that bound this is O(transcripts) per read, which on
        GENCODE means a quarter of a million comparisons per read.
        """
        starts, ends, idx, max_len = index
        hi = int(np.searchsorted(starts, end, side="left"))
        lo = int(np.searchsorted(starts, start - max_len, side="left"))
        for k in range(lo, hi):
            if int(ends[k]) > start:
                yield k, int(starts[k]), int(ends[k]), int(idx[k])

    # ------------------------------------------------------------- snapping
    def snap(self, contig: str, strand: str, pos: int, which: str) -> int:
        """Nearest annotated site within ``fuzzy``, else the position itself."""
        tol = self.p.fuzzy
        if tol <= 0:
            return pos
        arr = self.sites.get((contig, strand, which))
        if arr is None or arr.size == 0:
            return pos
        i = int(np.searchsorted(arr, pos))
        best, bd = pos, tol + 1
        for j in (i - 1, i):
            if 0 <= j < arr.size:
                d = abs(int(arr[j]) - pos)
                if d <= tol and d < bd:
                    best, bd = int(arr[j]), d
        return best

    def snap_chain(self, contig: str, strand: str, chain: Sequence[Junction]) -> Chain:
        return tuple((self.snap(contig, strand, d, "d"),
                      self.snap(contig, strand, a, "a")) for d, a in chain)

    # ------------------------------------------------------- tie-breaking
    def tie_key(self, i: int, r5: int, r3: int):
        """Deterministic ordering over equally-structured candidates.

        3' first: under oligo-dT the 3' end is the anchored, physically meaningful
        one. Then 5'. Then --support if it was given (0 for everything otherwise,
        so it drops out). Then GENCODE's own ranking of the locus's representative
        transcript, then transcript support level, then annotation level, then id
        so the answer never depends on the order of lines in the GTF.
        """
        return (abs(self.tts[i] - r3), abs(self.tss[i] - r5), -self.support[i],
                self.prio[i], self.tsl[i], self.level[i], self.model_ids[i])


# ================================================================ read parsing
def introns_of(read, min_len: int, max_len: int) -> List[Junction]:
    """``N`` operations as 0-based half-open ``(donor, acceptor)``, genomic order."""
    out = []
    ref = read.reference_start
    for op, ln in read.cigartuples or ():
        if op in (BAM_CMATCH, BAM_CDEL, BAM_CEQUAL, BAM_CDIFF):
            ref += ln
        elif op == BAM_CREF_SKIP:
            if min_len <= ln <= max_len:
                out.append((ref, ref + ln))
            ref += ln
    return out


def coverage_identity(read) -> Tuple[float, float]:
    q_total = read.infer_read_length() or read.query_length or 0
    aligned = columns = 0
    for op, ln in read.cigartuples or ():
        if op in (BAM_CMATCH, BAM_CEQUAL, BAM_CDIFF, BAM_CINS):
            aligned += ln
            columns += ln
        elif op == BAM_CDEL:
            columns += ln
    cov = aligned / q_total if q_total else 0.0
    try:
        nm = read.get_tag("NM")
    except KeyError:
        nm = 0
    ident = 1.0 - (nm / columns) if columns else 0.0
    return cov, ident


def exon_blocks(read) -> List[Tuple[int, int]]:
    blocks = []
    ref = read.reference_start
    s = e = ref
    for op, ln in read.cigartuples or ():
        if op in (BAM_CMATCH, BAM_CDEL, BAM_CEQUAL, BAM_CDIFF):
            e = ref + ln
            ref += ln
        elif op == BAM_CREF_SKIP:
            if e > s:
                blocks.append((s, e))
            ref += ln
            s = e = ref
    if e > s:
        blocks.append((s, e))
    return blocks


# ============================================================ barcode index
class BarcodeIndex:
    """Read name -> (cell code, UMI code), as sorted numpy arrays.

    A python dict of 55 M read names costs ~15 GB and cannot be shared with worker
    processes. Three numpy arrays cost ~1.1 GB and fork shares them copy-on-write,
    which is what makes the per-contig parallelism below possible at all.

    Read names and UMIs are held as 64-bit hashes, not strings. With 55 M names the
    chance of any collision is ~1e-4; a collision would mis-assign one read. The
    hash is pandas' (fixed-seed, deterministic across processes), so a re-run gives
    the same answer.
    """

    def __init__(self):
        self.name_hash = np.empty(0, np.uint64)
        self.cell_code = np.empty(0, np.int32)
        self.umi_hash = np.empty(0, np.uint64)
        self.cells: List[str] = []
        self.hash_mode = "pandas"

    @staticmethod
    def _hash(values) -> np.ndarray:
        return pd.util.hash_array(np.asarray(values, dtype=object))

    def hash_names(self, values) -> np.ndarray:
        """Hash BAM query names with the algorithm used by the loaded index."""
        if self.hash_mode == "blake2b":
            return np.fromiter(
                (int.from_bytes(hashlib.blake2b(str(v).encode("ascii", "ignore"),
                                                digest_size=8).digest(), "little")
                 for v in values),
                dtype=np.uint64, count=len(values))
        return self._hash(values)

    def build(self, path: str, col_read="read_name", col_cell="cell_barcode",
              col_umi="umi", chunk=2_000_000, cache: Optional[str] = None,
              verbose: bool = True) -> "BarcodeIndex":
        if cache and os.path.exists(cache):
            if verbose:
                print(f"\n=== BARCODE/UMI INDEX (cached) ===\n{cache}")
            z = np.load(cache, allow_pickle=True)
            keys = set(z.files)
            if {"name_hash", "cell_code", "umi_hash", "cells"} <= keys:
                self.name_hash = z["name_hash"]
                self.cell_code = z["cell_code"]
                self.umi_hash = z["umi_hash"]
                self.cells = list(z["cells"])
                self.hash_mode = "pandas"
            elif {"read_hash", "cell_id", "umi_code", "barcodes"} <= keys:
                # Native flightcollapse >=0.6 MoleculeIndex.  Its UMI codes are
                # already exact identity keys, so they can be used directly by
                # this builder's (cell, isoform, UMI) collapse.
                mode = str(z["normalise"][0]) if "normalise" in keys else "none"
                if mode != "none":
                    raise ValueError(
                        f"{cache} uses read-name normalisation {mode!r}; this "
                        "pooled builder currently requires 'none'.")
                self.name_hash = z["read_hash"]
                self.cell_code = z["cell_id"]
                self.umi_hash = z["umi_code"]
                self.cells = list(z["barcodes"])
                self.hash_mode = "blake2b"
            else:
                raise ValueError(
                    f"Unrecognised barcode index schema in {cache}: {sorted(keys)}")
            if verbose:
                print(f"    {self.name_hash.size:,} reads · {len(self.cells):,} cells "
                      f"· hash={self.hash_mode}")
            return self

        if verbose:
            print(f"\n=== BARCODE/UMI INDEX ===\n{path}")
        t0 = time.time()
        names, cells, umis = [], [], []
        cell_codes: Dict[str, int] = {}
        total = 0
        for k, df in enumerate(pd.read_csv(path, sep="\t", chunksize=chunk,
                                           usecols=lambda c: c in
                                           (col_read, col_cell, col_umi),
                                           dtype=str)):
            missing = [c for c in (col_read, col_cell, col_umi) if c not in df.columns]
            if missing:
                raise ValueError(
                    f"{path} is missing {missing}. Columns present: {list(df.columns)}. "
                    "Pass --col-read/--col-cell/--col-umi to map them.")
            names.append(self._hash(df[col_read].values))
            umis.append(self._hash(df[col_umi].values))
            codes = np.empty(len(df), np.int32)
            for i, c in enumerate(df[col_cell].values):
                j = cell_codes.get(c)
                if j is None:
                    j = len(cell_codes)
                    cell_codes[c] = j
                codes[i] = j
            cells.append(codes)
            total += len(df)
            if verbose and k % 5 == 0:
                el = time.time() - t0
                print(f"    {total:,} rows ({total / max(el, 1):,.0f}/s)")

        self.name_hash = np.concatenate(names)
        self.umi_hash = np.concatenate(umis)
        self.cell_code = np.concatenate(cells)
        self.cells = [None] * len(cell_codes)
        for c, j in cell_codes.items():
            self.cells[j] = c

        order = np.argsort(self.name_hash, kind="stable")
        self.name_hash = self.name_hash[order]
        self.umi_hash = self.umi_hash[order]
        self.cell_code = self.cell_code[order]

        if verbose:
            print(f"    {total:,} reads · {len(self.cells):,} cells · "
                  f"{time.time() - t0:.0f}s")
        if cache:
            np.savez(cache, name_hash=self.name_hash, cell_code=self.cell_code,
                     umi_hash=self.umi_hash, cells=np.array(self.cells, dtype=object))
            if verbose:
                print(f"    cached -> {cache}")
        return self

    def lookup(self, name_hashes: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """-> (found mask, cell codes, umi hashes)."""
        i = np.searchsorted(self.name_hash, name_hashes)
        i_clip = np.clip(i, 0, self.name_hash.size - 1)
        found = (i < self.name_hash.size) & (self.name_hash[i_clip] == name_hashes)
        return found, self.cell_code[i_clip], self.umi_hash[i_clip]


# ================================================================ assignment
# pass-1 outcomes
STRICT_REASONS = ["fsm_exact", "ism_suffix", "monoexon"]
# recovered by a tier (one per TIERS entry)
FB_REASONS = [f"fb_{t}" for t in TIERS]
# not recovered -- what the read is, which the strict rule could only call no_match
NM_REASONS = ["nm_3p_trunc", "nm_internal", "nm_mono_in_exon", "nm_nic", "nm_nnc",
              "nm_mono_intronic", "nm_intergenic", "nm_other", "no_match"]
ASSIGNED_REASONS = STRICT_REASONS + FB_REASONS


def assign_spliced(mi: GencodeIndex, contig: str, strand: str, chain: Chain,
                   r5: int, r3: int, p: Params) -> Tuple[Optional[int], str, bool]:
    """-> (transcript row or None, reason, was_ambiguous)."""
    key = (contig, strand)
    cands = mi.exact.get(key, {}).get(chain)
    reason = "fsm_exact"
    if not cands and p.allow_ism:
        cands = mi.suffix.get(key, {}).get(chain)
        reason = "ism_suffix"
    if not cands:
        return None, "no_match", False

    if p.max_3p_diff is not None:
        cands = [i for i in cands if abs(mi.tts[i] - r3) <= p.max_3p_diff]
        if not cands:
            return None, "no_match", False
    if p.max_5p_diff is not None:
        cands = [i for i in cands if abs(mi.tss[i] - r5) <= p.max_5p_diff]
        if not cands:
            return None, "no_match", False

    # Record ambiguity before source filtering: a priority decision is still an
    # ambiguous observation and must remain visible in the audit report.
    amb = (2 if len({mi.src[i] for i in cands}) > 1 else 1) if len(cands) > 1 else 0
    if p.source_priority:
        preferred = [i for i in cands if mi.src[i] == p.source_priority]
        if preferred:
            cands = preferred
    if len(cands) == 1:
        return cands[0], reason, amb
    best = min(cands, key=lambda i: mi.tie_key(i, r5, r3))
    # 0 = decided outright, 1 = tie within one source, 2 = tie ACROSS sources.
    # Splitting these is what turns a large ambiguous_tie into a readable number:
    # on a merged catalogue most ties are "same chain, different ends" between
    # the reference and a de-novo model, which is a comparison, not a coin flip.
    if amb == 2 and p.prefer_source and not p.source_priority:
        pref = [i for i in cands if mi.src[i] == p.prefer_source]
        if pref:
            bp = min(pref, key=lambda i: mi.tie_key(i, r5, r3))
            if (abs(mi.tts[bp] - r3) <= abs(mi.tts[best] - r3) + p.tie_3p_slack):
                return bp, reason, amb
    return best, reason, amb


def assign_mono(mi: GencodeIndex, contig: str, strand: str,
                start: int, end: int, r5: int, r3: int,
                p: Params) -> Tuple[Optional[int], str, bool]:
    """Mono-exonic reads match mono-exonic transcripts ONLY.

    A spliced transcript is never a candidate here. The empty chain is vacuously a
    suffix of every chain, and letting it match is precisely what allowed
    single-exon stubs to absorb full-length spliced read mass in isoseq collapse.
    Against GENCODE the same rule keeps intronic and unspliced reads off the
    principal isoform of the gene they happen to sit inside.
    """
    if not p.mono_enabled:
        return None, "no_match", False
    m = mi.mono.get((contig, strand))
    if m is None:
        return None, "no_match", False
    rl = max(end - start, 1)
    cands = []
    for _k, s, e, i in mi._overlapping(m, start, end):
        ov = min(e, end) - max(s, start)
        if ov <= 0 or ov / rl < p.mono_min_overlap_frac:
            continue
        if abs(mi.tts[i] - r3) > p.mono_max_3p_diff:
            continue
        cands.append(((abs(mi.tts[i] - r3), -ov) + mi.tie_key(i, r5, r3)[2:], i))
    if not cands:
        return None, "no_match", False
    amb = (2 if len({mi.src[i] for _, i in cands}) > 1 else 1) if len(cands) > 1 else 0
    if p.source_priority:
        preferred = [v for v in cands if mi.src[v[1]] == p.source_priority]
        if preferred:
            cands = preferred
    cands.sort()
    return cands[0][1], "monoexon", amb


def assign_bestmatch(mi: GencodeIndex, contig: str, start: int, end: int,
                     p: Params) -> Tuple[Optional[int], int]:
    """isoform_matrix_builder_gencode.py's scorer, reproduced exactly.

    For every transcript with a feature in the read's bins, count the features --
    the transcript row plus each exon row -- that overlap the read's SPAN, and sum
    that overlap. Rank by feature count, then total overlap, then the largest
    transcript_id. Strand is not consulted.

    Two consequences are inherited deliberately, so that a matrix built with this
    tier is comparable to the old GENCODE matrices rather than nearly so:

      * the transcript row spans introns, so a read lying entirely inside an
        intron still scores and is still assigned;
      * a transcript with more exons accumulates more overlapping features, so at
        a locus the longest annotated isoform wins on feature count regardless of
        what the read's own structure says.
    """
    bs = mi.bm_bin_size
    b0, b1 = start // bs, (end - 1) // bs
    if b1 - b0 > MAX_BM_BINS:
        # A read spanning more than MAX_BM_BINS * bin_size cannot correspond to any
        # transcript (the longest in GENCODE is ~2.4 Mb) -- it is a chimera or a
        # misalignment. Union-ing every bin it crosses would stall the worker for
        # one junk read, so it is refused here rather than scored.
        return None, False
    if b0 == b1:
        a = mi.bm_bins.get((contig, b0))
        if a is None:
            return None, False
        rows = a
    else:
        parts = [a for a in (mi.bm_bins.get((contig, b))
                             for b in range(b0, b1 + 1)) if a is not None]
        if not parts:
            return None, False
        # np.unique rather than a python set: a long read crosses many bins and a
        # bin holds every transcript touching it, so the union is the hot path
        rows = np.unique(np.concatenate(parts)) if len(parts) > 1 else parts[0]

    best_key = None
    best = None
    preferred_key = None
    preferred = None
    n = 0
    sources: Set[str] = set()
    exons, ids = mi.exons, mi.model_ids
    for i in rows.tolist():
        ex = exons[i]
        s, e = ex[0][0], ex[-1][1]
        ov = min(e, end) - max(s, start)
        if ov <= 0:
            continue
        count, total = 1, ov               # the transcript feature row
        for a, b2 in ex:
            o = min(b2, end) - max(a, start)
            if o > 0:
                count += 1
                total += o
        n += 1
        sources.add(mi.src[i])
        k = (count, total, ids[i])
        if best_key is None or k > best_key:
            best_key, best = k, i
        if p.source_priority and mi.src[i] == p.source_priority:
            if preferred_key is None or k > preferred_key:
                preferred_key, preferred = k, i
    chosen = preferred if preferred is not None else best
    amb = (2 if len(sources) > 1 else 1) if n > 1 else 0
    return chosen, amb


def resolve_unmatched(mi: GencodeIndex, contig: str, strand: str, chain: Chain,
                      blocks: Sequence[Tuple[int, int]], start: int, end: int,
                      r5: int, r3: int,
                      p: Params) -> Tuple[Optional[int], str, bool]:
    """Classify a read the strict rule rejected, and recover it if a tier allows.

    -> (transcript row or None, reason, was_ambiguous)

    The classification is done whether or not any tier is enabled, so the read
    accounting distinguishes a read that is 3'-truncated from one carrying a
    junction GENCODE has never seen. Those are the same ``no_match`` line under
    the strict rule and they are not the same finding: the first is an artefact
    of the library, the second is the biology the reference is missing.

    Reasons are ``fb_<tier>`` when a tier claimed the read and ``nm_<class>``
    when nothing did.
    """
    key = (contig, strand)
    tiers = p.fallback_tiers

    # ---- what the read IS, and whether a structural tier can place it --------
    # The class is decided first and independently of which tiers are on, so a
    # strict run reports the same classification a tiered one does.
    label = "other"
    structural: Optional[Tuple[str, int, bool]] = None   # (tier, row, ambiguous)

    if chain:
        jm = mi.jmap.get(key, {})

        # contiguous placement: anchor on the read's first junction and verify the
        # whole chain sits inside one transcript's chain at that offset
        prefix_c: List[int] = []
        infix_c: List[int] = []
        for v in jm.get(chain[0], ()):
            row, off = divmod(int(v), PACK)
            T = mi.chain[row]
            if off + len(chain) <= len(T) and T[off:off + len(chain)] == chain:
                # exact and suffix were already tried and failed
                (prefix_c if off == 0 else infix_c).append(row)

        if prefix_c or infix_c:
            label, cands = (("3p_trunc", prefix_c) if prefix_c
                            else ("internal", infix_c))
            if label in tiers:
                structural = (label, min(cands, key=lambda i: mi.tie_key(i, r5, r3)),
                              len(cands) > 1)
        else:
            # no contiguous placement: novel combination, or a novel junction
            label = "nnc" if any(j not in jm for j in chain) else "nic"
            if label in tiers:
                # score candidates from up to three anchor junctions -- enough to
                # reach every transcript at the locus without walking a junction
                # shared by hundreds of them for every read
                seen: Set[int] = set()
                for a in {0, len(chain) // 2, len(chain) - 1}:
                    for v in jm.get(chain[a], ()):
                        seen.add(int(v) // PACK)
                cset = set(chain)
                best, best_key, n = None, None, 0
                for row in seen:
                    shared = sum(1 for j in mi.chain[row] if j in cset)
                    if not shared:
                        continue
                    k = (-shared,) + mi.tie_key(row, r5, r3)
                    if best_key is None or k < best_key:
                        best, best_key = row, k
                    n += 1
                if best is not None:
                    structural = (label, best, n > 1)
    else:
        rl = max(end - start, 1)
        in_exon: List[Tuple[int, int]] = []       # (transcript row, overlap)
        ex = mi.exon_idx.get(key)
        if ex is not None:
            for _k, s, e, i in mi._overlapping(ex, start, end):
                if mi.chain[i] == ():
                    continue                      # mono transcripts already tried
                ov = min(e, end) - max(s, start)
                if ov > 0 and ov / rl >= p.mono_min_overlap_frac:
                    in_exon.append((i, ov))
        if in_exon:
            label = "mono_in_exon"
            if label in tiers:
                structural = (label,
                              min(in_exon, key=lambda t: (abs(mi.tts[t[0]] - r3), -t[1])
                                  + mi.tie_key(t[0], r5, r3)[2:])[0],
                              len(in_exon) > 1)
        else:
            sp = mi.spans.get(key)
            within = sp is not None and any(True for _ in mi._overlapping(sp, start, end))
            label = "mono_intronic" if within else "nm_intergenic_marker"
            if label == "nm_intergenic_marker":
                label = "intergenic"

    if structural is not None:
        tier, row, amb = structural
        return row, f"fb_{tier}", amb

    # ---- catch-alls, tried in order, whatever the class ---------------------
    if "exonic" in tiers:
        iso = assign_fallback(mi, contig, strand, blocks)
        if iso is not None:
            return iso, "fb_exonic", True
    if "bestmatch" in tiers:
        iso, amb = assign_bestmatch(mi, contig, start, end, p)
        if iso is not None:
            return iso, "fb_bestmatch", amb

    return None, f"nm_{label}", False


def assign_fallback(mi: GencodeIndex, contig: str, strand: str,
                    blocks: Sequence[Tuple[int, int]]) -> Optional[int]:
    """Best EXONIC overlap, used only when --fallback-overlap is on.

    Exonic overlap, not span overlap, and each transcript counted once -- so even
    this escape hatch does not reproduce the many-exons-wins bias of the
    best-match builder. It exists to measure what the strict rule leaves behind.
    """
    index = mi.spans.get((contig, strand))
    if index is None:
        return None
    start, end = blocks[0][0], blocks[-1][1]
    best, best_key = None, None
    for _k, _s, _e, i in mi._overlapping(index, start, end):
        ov = _exonic_overlap(blocks, mi.exons[i])
        if ov <= 0:
            continue
        # exonic overlap, then GENCODE's ranking, then id -- never "number of
        # features", which is the term that made the longest transcript win
        k = (-ov, -mi.support[i], mi.prio[i], mi.tsl[i], mi.model_ids[i])
        if best_key is None or k < best_key:
            best, best_key = i, k
    return best


def _exonic_overlap(a: Sequence[Tuple[int, int]], b: Sequence[Tuple[int, int]]) -> int:
    i = j = tot = 0
    while i < len(a) and j < len(b):
        tot += max(0, min(a[i][1], b[j][1]) - max(a[i][0], b[j][0]))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return tot


# ============================================================= worker (per contig)
# Held as a module global so ``fork`` shares the GENCODE index copy-on-write. On
# GENCODE the index is several GB of python objects; pickling it once per worker
# through Pool(initargs=...) costs more than the scan itself. _init_worker is only
# used when the fork start method is unavailable.
_G: Dict[str, object] = {}


def _init_worker(mi, bc, params, bam_path, ctg_map):
    _G["mi"], _G["bc"], _G["p"] = mi, bc, params
    _G["bam"], _G["ctg_map"] = bam_path, ctg_map


def _init_worker_forked():
    if "mi" not in _G:
        raise RuntimeError("worker started without an inherited index")


def process_contig(contig: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray,
                                         Dict[str, int], Dict[Tuple[int, str], int]]:
    """Scan one contig, assign, UMI-collapse.

    -> (cell rows, transcript rows, counts, stats, per-transcript reason counts)

    Per-contig UMI collapse is exact: the molecule key is ``(cell, isoform, UMI)``
    and a transcript lives on exactly one contig, so no molecule can straddle two
    workers.
    """
    mi: GencodeIndex = _G["mi"]        # type: ignore
    bc: BarcodeIndex = _G["bc"]        # type: ignore
    p: Params = _G["p"]                # type: ignore
    ctg_map: Dict[str, str] = _G["ctg_map"]   # type: ignore
    stats = Counter()
    iso_reason = Counter()
    molecules = set()
    BATCH = 200_000

    bam_contig = ctg_map.get(contig, contig)
    bam = pysam.AlignmentFile(_G["bam"], "rb")   # type: ignore
    if bam_contig not in set(bam.references):
        bam.close()
        return (np.empty(0, np.int32), np.empty(0, np.int32),
                np.empty(0, np.int32), dict(stats), {})

    names: List[str] = []
    pend: List[tuple] = []

    def flush():
        if not names:
            return
        hashes = bc.hash_names(names)
        found, cellc, umih = bc.lookup(hashes)
        for k, rec in enumerate(pend):
            if not found[k]:
                stats["no_barcode"] += 1
                continue
            iso, reason, amb = rec
            stats[reason] += 1
            if amb:
                stats["ambiguous_tie"] += 1
                if amb == 2:
                    stats["tie_cross_source"] += 1
                    if p.source_priority:
                        stats["source_priority_decision"] += 1
            if iso is None:
                continue
            iso_reason[(iso, reason)] += 1
            molecules.add((int(cellc[k]), iso, int(umih[k])))
        names.clear()
        pend.clear()

    for r in bam.fetch(bam_contig):
        if r.is_unmapped:
            continue
        if (p.drop_secondary and r.is_secondary) or \
           (p.drop_supplementary and r.is_supplementary):
            stats["unmapped_or_secondary"] += 1
            continue
        if r.mapping_quality < p.min_mapq:
            stats["gate_rejected"] += 1
            continue
        if p.min_aln_coverage > 0 or p.min_aln_identity > 0:
            cov, ident = coverage_identity(r)
            if cov < p.min_aln_coverage or ident < p.min_aln_identity:
                stats["gate_rejected"] += 1
                continue
        stats["admitted"] += 1

        aln_strand = "-" if r.is_reverse else "+"
        raw = introns_of(r, p.min_intron_len, p.max_intron_len)
        blocks = exon_blocks(r)
        if not blocks:
            continue
        start, end = blocks[0][0], blocks[-1][1]

        tries = [aln_strand]
        if p.ignore_strand:
            tries.append("-" if aln_strand == "+" else "+")

        iso, reason, amb = None, "no_match", False
        chain: Chain = ()          # always the chain under the ALIGNED strand
        for strand in tries:
            r5, r3 = (start, end) if strand == "+" else (end, start)
            if raw:
                ch = mi.snap_chain(contig, strand, raw)
                ch = ch[::-1] if strand == "-" else ch     # transcript orientation
                if strand == aln_strand:
                    chain = ch
                iso, reason, amb = assign_spliced(mi, contig, strand, ch, r5, r3, p)
            else:
                iso, reason, amb = assign_mono(mi, contig, strand, start, end, r5, r3, p)
            if iso is not None:
                if strand != aln_strand:
                    stats["antisense_rescued"] += 1
                break

        # Nothing matched under the strict rule. Say what the read IS -- 3'-truncated
        # is not the same finding as a junction GENCODE has never seen -- and hand it
        # to whichever recovery tiers are enabled.
        if iso is None and p.needs_unmatched_pass:
            r5, r3 = (start, end) if aln_strand == "+" else (end, start)
            iso, reason, amb = resolve_unmatched(
                mi, contig, aln_strand, chain, blocks, start, end, r5, r3, p)

        names.append(r.query_name)
        pend.append((iso, reason, amb))
        if len(names) >= BATCH:
            flush()
    flush()
    bam.close()

    if not molecules:
        return (np.empty(0, np.int32), np.empty(0, np.int32),
                np.empty(0, np.int32), dict(stats), dict(iso_reason))
    pair = Counter((c, i) for c, i, _u in molecules)
    ci = np.fromiter((k[0] for k in pair), np.int32, len(pair))
    ii = np.fromiter((k[1] for k in pair), np.int32, len(pair))
    nn = np.fromiter(pair.values(), np.int32, len(pair))
    stats["molecules"] = len(molecules)
    return ci, ii, nn, dict(stats), dict(iso_reason)


# ================================================================ contig naming
def reconcile_contigs(gtf_contigs: Sequence[str],
                      bam_contigs: Sequence[str]) -> Tuple[List[str], Dict[str, str]]:
    """-> (GTF contigs that reach the BAM, GTF name -> BAM name).

    A GENCODE GTF says ``chr1``/``chrM``; an Ensembl-style BAM says ``1``/``MT``.
    Left unchecked the mismatch produces a perfectly valid empty matrix, which is
    the least useful way for this to fail.
    """
    bam_set = set(bam_contigs)
    mapping: Dict[str, str] = {}
    keep: List[str] = []
    for c in sorted(set(gtf_contigs)):
        for cand in (c,
                     c[3:] if c.startswith("chr") else f"chr{c}",
                     "MT" if c == "chrM" else ("chrM" if c == "MT" else None)):
            if cand and cand in bam_set:
                mapping[c] = cand
                keep.append(c)
                break
    return keep, mapping


# ======================================================================= output
def write_outputs(prefix: str, mi: GencodeIndex, bc: BarcodeIndex,
                  ci: np.ndarray, ii: np.ndarray, nn: np.ndarray,
                  stats: Counter, iso_reason: Counter, params: Params,
                  filters: Filters, elapsed: float,
                  cell_universe: Optional[str] = None) -> None:
    print("\n=== BUILDING MATRIX ===")
    cells: List[str]
    if cell_universe:
        with open(cell_universe) as fh:
            cells = [line.rstrip("\n") for line in fh if line.strip()]
        if len(cells) != len(set(cells)):
            raise ValueError(f"duplicate cell IDs in --cell-universe {cell_universe}")
        code_of = {cell: code for code, cell in enumerate(bc.cells)}
        missing = [cell for cell in cells if cell not in code_of]
        if missing:
            raise ValueError(
                f"{len(missing):,} cells from --cell-universe are absent from the "
                f"barcode index; examples: {missing[:3]}")
        used_cell = np.fromiter((code_of[cell] for cell in cells), np.int32,
                                count=len(cells))
        allowed = np.zeros(len(bc.cells), dtype=bool)
        allowed[used_cell] = True
        keep = allowed[ci]
        dropped = int((~keep).sum())
        if dropped:
            print(f"Restricting to fixed cell universe: dropped {dropped:,} "
                  "non-zero cell/isoform entries outside it")
        ci, ii, nn = ci[keep], ii[keep], nn[keep]
        if ci.size == 0:
            raise ValueError("no assignments remain inside --cell-universe")
        print(f"Fixed cell universe: {len(cells):,} cells from {cell_universe}")
    else:
        used_cell = np.unique(ci)
        cells = [bc.cells[int(v)] for v in used_cell]

    used_iso = np.unique(ii)
    iso_row = np.full(len(mi.model_ids), -1, dtype=np.int32)
    iso_row[used_iso] = np.arange(used_iso.size, dtype=np.int32)
    cell_col = np.full(len(bc.cells), -1, dtype=np.int32)
    cell_col[used_cell] = np.arange(used_cell.size, dtype=np.int32)
    rows = iso_row[ii]
    cols = cell_col[ci]
    M = coo_matrix((nn, (rows, cols)),
                   shape=(used_iso.size, used_cell.size), dtype=np.int32).tocsr()

    isoforms = [mi.model_ids[int(v)] for v in used_iso]
    print(f"Matrix dimensions: {M.shape[0]:,} isoforms × {M.shape[1]:,} cells")
    print(f"Total UMI-corrected counts: {M.sum():,}")
    print(f"Non-zero entries: {M.nnz:,}")
    dens = M.nnz / (M.shape[0] * M.shape[1]) if M.shape[0] and M.shape[1] else 0
    print(f"Sparsity: {(1 - dens) * 100:.1f}%")

    mmwrite(f"{prefix}_umi_corrected_isoform_matrix.mtx", M)
    with open(f"{prefix}_isoforms.txt", "w") as fh:
        fh.write("\n".join(isoforms) + "\n")
    with open(f"{prefix}_cells.txt", "w") as fh:
        fh.write("\n".join(cells) + "\n")

    # Metadata: the first ten columns are exactly what isoform_matrix_builder_gencode.py
    # wrote, so anything already reading those keeps working. The rest is what this
    # assigner knows and that one did not -- which tag decided a tie, and how each
    # transcript's reads actually matched.
    with open(f"{prefix}_isoform_metadata.txt", "w") as fh:
        fh.write("transcript_id\ttranscript_name\tassociated_gene\tgene_id\t"
                 "transcript_type\tgene_type\tchrom\tstrand\tlength\texons\t"
                 "mane_select\tensembl_canonical\tbasic\ttsl\tlevel\t"
                 "reads_fsm\treads_ism\treads_mono\treads_recovered\t"
                 "source\tstructural_category\tnovelty_class\tsubcategory\t"
                 "associated_transcript\n")
        for k, iso in enumerate(isoforms):
            j = int(used_iso[k])
            m = mi.meta.get(iso, {})
            fh.write(f"{iso}\t{m.get('transcript_name', '')}\t"
                     f"{m.get('associated_gene', '')}\t{m.get('gene_id', '')}\t"
                     f"{m.get('transcript_type', '')}\t{m.get('gene_type', '')}\t"
                     f"{mi.contig[j]}\t{mi.strand[j]}\t"
                     f"{sum(e - s for s, e in mi.exons[j])}\t{len(mi.exons[j])}\t"
                     f"{m.get('mane_select', '0')}\t{m.get('ensembl_canonical', '0')}\t"
                     f"{m.get('basic', '0')}\t"
                     f"{mi.tsl[j] if mi.tsl[j] <= 5 else 'NA'}\t{mi.level[j]}\t"
                     f"{iso_reason.get((j, 'fsm_exact'), 0)}\t"
                     f"{iso_reason.get((j, 'ism_suffix'), 0)}\t"
                     f"{iso_reason.get((j, 'monoexon'), 0)}\t"
                     f"{sum(iso_reason.get((j, r), 0) for r in FB_REASONS)}\t"
                     f"{m.get('source', 'gencode')}\t"
                     f"{m.get('structural_category', 'reference')}\t"
                     f"{m.get('novelty_class', 'reference')}\t"
                     f"{m.get('subcategory', '')}\t"
                     f"{m.get('associated_transcript', '')}\n")

    # Per-transcript reason breakdown. A tier's counts are only trustworthy if you
    # can subtract them, so every reason gets its own column: a transcript whose
    # mass is mostly fb_bestmatch is holding reads that structurally belong
    # elsewhere, and downstream can filter on that instead of guessing.
    with open(f"{prefix}_isoform_reason_counts.tsv", "w") as fh:
        cols = STRICT_REASONS + FB_REASONS
        fh.write("transcript_id\t" + "\t".join(cols) + "\ttotal\n")
        for k, iso in enumerate(isoforms):
            j = int(used_iso[k])
            vals = [iso_reason.get((j, c), 0) for c in cols]
            fh.write(f"{iso}\t" + "\t".join(map(str, vals)) + f"\t{sum(vals)}\n")

    # On a MERGED catalogue the first thing worth knowing is how reads and matrix
    # mass split between the reference and de-novo models.  Read counts are kept
    # by assignment method; matrix mass is after cell/isoform/UMI collapse.
    srcs = [mi.meta.get(iso, {}).get("source", "gencode") for iso in isoforms]
    source_report = None
    catalogue_sources = sorted(set(mi.src))
    if len(catalogue_sources) > 1:
        mass = np.asarray(M.sum(axis=1)).ravel()
        total = int(mass.sum())
        source_rows = []
        total_assigned_reads = sum(stats.get(k, 0) for k in ASSIGNED_REASONS)
        print("\n=== MATRIX MASS BY CATALOGUE SOURCE ===")
        for s in catalogue_sources:
            idx = [i for i, v in enumerate(srcs) if v == s]
            model_rows = [i for i, v in enumerate(mi.src) if v == s]
            strict_reads = sum(iso_reason.get((i, reason), 0)
                               for i in model_rows for reason in STRICT_REASONS)
            best_reads = sum(iso_reason.get((i, "fb_bestmatch"), 0)
                             for i in model_rows)
            other_reads = sum(iso_reason.get((i, reason), 0)
                              for i in model_rows
                              for reason in FB_REASONS if reason != "fb_bestmatch")
            assigned_reads = strict_reads + best_reads + other_reads
            molecules = int(mass[idx].sum()) if idx else 0
            genes = {mi.meta.get(isoforms[i], {}).get("associated_gene", "")
                     for i in idx}
            genes.discard("")
            source_rows.append({
                "source": s,
                "splice_match_reads": strict_reads,
                "best_match_reads": best_reads,
                "other_recovery_reads": other_reads,
                "assigned_reads": assigned_reads,
                "pct_of_assigned_reads": (100 * assigned_reads / total_assigned_reads
                                           if total_assigned_reads else 0),
                "umi_corrected_molecules": molecules,
                "pct_of_molecules": 100 * molecules / total if total else 0,
                "expressed_isoforms": len(idx),
                "expressed_genes": len(genes),
            })
            print(f"  {s:<18}{len(idx):>9,} isoforms  {molecules:>12,} "
                  f"counts ({100 * molecules / total if total else 0:5.1f}%)")
        source_report = pd.DataFrame(source_rows)
        source_report.to_csv(f"{prefix}_source_assignment_report.tsv",
                             sep="\t", index=False)

    # the assignment report -- the thing the best-match builder could not tell you
    admitted = stats.get("admitted", 0)
    with_bc = admitted - stats.get("no_barcode", 0)
    assigned = sum(stats.get(k, 0) for k in ASSIGNED_REASONS)
    unassigned = sum(stats.get(k, 0) for k in NM_REASONS)
    stats = Counter(stats)
    stats["assigned"] = assigned
    stats["unassigned"] = unassigned
    stats["splice_match"] = sum(stats.get(k, 0) for k in STRICT_REASONS)
    stats["best_match"] = stats.get("fb_bestmatch", 0)

    keys = (["admitted", "no_barcode", "assigned", "splice_match", "best_match"]
            + STRICT_REASONS + FB_REASONS
            + ["unassigned"] + NM_REASONS
            + ["ambiguous_tie", "tie_cross_source", "source_priority_decision",
               "antisense_rescued", "gate_rejected",
               "unmapped_or_secondary", "molecules"])
    section = ({"splice_match": "pass_1", "best_match": "pass_2"} |
               {k: "pass_1" for k in STRICT_REASONS} |
               {k: "recovered" for k in FB_REASONS} |
               {"fb_bestmatch": "pass_2"} |
               {k: "unassigned" for k in NM_REASONS})
    report = pd.DataFrame([
        {"metric": k, "section": section.get(k, ""), "reads": stats.get(k, 0),
         "pct_of_admitted": 100 * stats.get(k, 0) / admitted if admitted else 0,
         "pct_of_reads_with_barcode": (100 * stats.get(k, 0) / with_bc
                                        if with_bc else 0),
         "pct_of_assigned": (100 * stats.get(k, 0) / assigned
                              if assigned else 0)}
        for k in keys])
    report.to_csv(f"{prefix}_assignment_report.tsv", sep="\t", index=False)

    # what fraction of the matrix mass sits on MANE / canonical transcripts -- the
    # reference analogue of the FSM-vs-NNC split that started this
    mass = np.asarray(M.sum(axis=1)).ravel()
    prio_rows = np.array([mi.prio[int(v)] for v in used_iso])
    total_mass = mass.sum() or 1
    mane_mass = mass[prio_rows == 0].sum()
    canon_mass = mass[prio_rows <= 1].sum()
    basic_mass = mass[prio_rows <= 2].sum()

    with open(f"{prefix}_umi_correction_summary.txt", "w") as fh:
        fh.write("UMI-Corrected Isoform × Cell Count Matrix Summary "
                 "(GENCODE reference)\n")
        fh.write("=" * 66 + "\n\n")
        fh.write(f"Reference: GENCODE GTF\n")
        fh.write(f"Method: TWO-PASS exact splice-chain then best-match "
                 f"(mode={params.mode})\n")
        fh.write(f"Matrix dimensions: {M.shape[0]:,} isoforms × {M.shape[1]:,} cells\n")
        fh.write(f"Total molecule counts: {M.sum():,}\n")
        fh.write(f"Non-zero entries: {M.nnz:,}\n")
        fh.write(f"Sparsity: {(1 - dens) * 100:.1f}%\n")
        fh.write(f"Transcripts in catalogue: {len(mi.model_ids):,}"
                 + (f" ({mi.n_filtered:,} removed by filters)\n"
                    if mi.n_filtered else "\n"))
        fh.write("\nAssignment rule:\n")
        fh.write(f"- junctions snapped to the GENCODE catalogue within {params.fuzzy} bp\n")
        fh.write("- pass 1: exact intron chain match (FSM); mono-exon reads are "
                 "handled only by the mono-exon track\n")
        fh.write(f"- optional 5'-truncated suffix matching enabled: "
                 f"{params.allow_ism}\n")
        fh.write("- pass 2: historical best-match scorer, only for reads still "
                 "unassigned after pass 1\n")
        fh.write("- mono-exonic reads match mono-exonic transcripts ONLY\n")
        fh.write(f"- max_3p_diff={params.max_3p_diff}  max_5p_diff={params.max_5p_diff}\n")
        fh.write("- ties broken by 3' end, 5' end, --support, then "
                 "MANE_Select > Ensembl_canonical > basic > rest, TSL, level, id\n")
        if params.source_priority:
            fh.write(f"- source priority within each evidence tier: "
                     f"{params.source_priority}; other sources are considered only "
                     "when that tier has no preferred-source candidate\n")
            fh.write("- evidence tiers remain ordered: an exact splice-chain match "
                     "from another source outranks preferred-source bestmatch\n")
        fh.write(f"- recovery tiers enabled: "
                 f"{', '.join(params.fallback_tiers) if params.fallback_tiers else 'NONE'}"
                 f" (of {', '.join(TIERS)})\n")
        if filters.active():
            fh.write(f"- catalogue filters: {filters}\n")
        fh.write("\nMatrix mass by GENCODE rank:\n")
        fh.write(f"- MANE_Select: {mane_mass:,} ({100 * mane_mass / total_mass:.1f}%)\n")
        fh.write(f"- MANE or Ensembl_canonical: {canon_mass:,} "
                 f"({100 * canon_mass / total_mass:.1f}%)\n")
        fh.write(f"- basic or better: {basic_mass:,} "
                 f"({100 * basic_mass / total_mass:.1f}%)\n")
        fh.write("\nRead accounting:\n")
        for _, r in report.iterrows():
            fh.write(f"- {r.metric}: {int(r.reads):,}\n")
        if source_report is not None:
            fh.write("\nAssignment and matrix mass by catalogue source:\n")
            for _, r in source_report.iterrows():
                fh.write(f"- {r.source}: {int(r.assigned_reads):,} reads "
                         f"({r.pct_of_assigned_reads:.1f}% of assigned), "
                         f"{int(r.umi_corrected_molecules):,} molecules "
                         f"({r.pct_of_molecules:.1f}% of molecules), "
                         f"{int(r.expressed_isoforms):,} expressed isoforms, "
                         f"{int(r.expressed_genes):,} expressed genes\n")
        if with_bc:
            fh.write(f"\nAssignment rate: {100 * assigned / with_bc:.1f}% "
                     f"of reads with barcode\n")
        if unassigned:
            fh.write("\nWhat the unassigned reads are (nm_* above):\n")
            fh.write("- nm_3p_trunc / nm_internal: the read's chain sits inside a "
                     "transcript's, truncated at the 3' end or at both. Library "
                     "artefact; recoverable with --fallback-tiers 3p_trunc internal\n")
            fh.write("- nm_nic: every junction is annotated, the combination is not. "
                     "Novel splicing the reference does not contain\n")
            fh.write("- nm_nnc: at least one junction is not annotated. Novel "
                     "junction, or a misalignment\n")
            fh.write("- nm_mono_in_exon: mono-exonic read inside an exon of a "
                     "spliced transcript; recoverable with --fallback-tiers mono_in_exon\n")
            fh.write("- nm_mono_intronic: mono-exonic read inside a gene but not in "
                     "any exon -- pre-mRNA, retained intron, or internal priming\n")
            fh.write("- nm_intergenic: no transcript overlaps this read at all\n")
        if "bestmatch" in params.fallback_tiers:
            fh.write("\nWARNING -- the bestmatch tier was enabled.\n")
            fh.write("Reads on the fb_bestmatch line were placed by span overlap "
                     "against the transcript row and every exon row, exactly as\n"
                     "isoform_matrix_builder_gencode.py did it. That scorer ranks "
                     "on NUMBER OF OVERLAPPING FEATURES first, so at a locus the\n"
                     "transcript with the most exons wins whatever the read's own "
                     "splice structure says; and because the transcript row spans\n"
                     "introns, intronic and pre-mRNA reads are assigned too. These "
                     "counts are not structural evidence for the transcript they\n"
                     "landed on. Per-transcript totals are in "
                     "_isoform_reason_counts.tsv -- subtract the fb_bestmatch "
                     "column before\nreading an isoform-level result.\n")
        fh.write(f"\nTime: {elapsed / 60:.1f} min\n")

    print("\n=== READ ACCOUNTING ===")
    print(report.to_string(index=False, float_format=lambda x: f"{x:6.2f}"))
    print(f"\nMatrix mass on MANE_Select: {100 * mane_mass / total_mass:.1f}%  "
          f"· MANE or canonical: {100 * canon_mass / total_mass:.1f}%  "
          f"· basic or better: {100 * basic_mass / total_mass:.1f}%")
    print(f"\nWritten: {prefix}_*")


# ========================================================================= main
def main() -> int:
    ap = argparse.ArgumentParser(
        description="Isoform × cell matrix by two-pass exact splice-chain then "
                    "best-match assignment",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("barcode_umi_file", help="TSV from the UMI finder")
    ap.add_argument("bam_file", help="BAM with genomic alignments (indexed)")
    ap.add_argument("gencode_gtf", help="GENCODE reference GTF")
    ap.add_argument("-o", "--output-prefix",
                    default="chainmatch_isoform_matrix_gencode")
    ap.add_argument("-t", "--threads", type=int, default=8,
                    help="worker PROCESSES, one contig each (default 8)")
    ap.add_argument("--isolate-contigs", action="store_true",
                    help="run each contig in a fresh worker process, even with "
                         "--threads 1; this releases large per-contig molecule "
                         "sets back to the OS between contigs")
    ap.add_argument("--mode", choices=["flightcollapse", "collapse"],
                    default="flightcollapse")
    ap.add_argument("--fuzzy", type=int, default=5)
    ap.add_argument("--min-intron-len", type=int, default=20)
    ap.add_argument("--max-intron-len", type=int, default=500_000)
    ap.add_argument("--allow-ism", action="store_true",
                    help="also accept 5'-truncated suffix-chain matches in pass 1; "
                         "off by default so pass 1 is exact")
    ap.add_argument("--max-3p-diff", type=int, default=None)
    ap.add_argument("--max-5p-diff", type=int, default=None)
    ap.add_argument("--mono-max-3p-diff", type=int, default=100)
    ap.add_argument("--mono-min-overlap", type=float, default=0.5)
    ap.add_argument("--no-monoexon", action="store_true")
    ap.add_argument("--ignore-strand", action="store_true",
                    help="if the read matches nothing on its aligned strand, retry "
                         "the opposite orientation (for BAMs that are not "
                         "strand-oriented)")
    ap.add_argument("--min-mapq", type=int, default=0)
    ap.add_argument("--min-aln-coverage", type=float, default=0.0)
    ap.add_argument("--min-aln-identity", type=float, default=0.0)
    ap.add_argument("--fallback-tiers", nargs="+", default=["bestmatch"], metavar="TIER",
                    help="recover reads the strict rule leaves unmatched, in "
                         "decreasing order of confidence: " + " ".join(TIERS) +
                         ". 'auto' = " + " ".join(TIERS_AUTO) + " (the tiers whose "
                         "evidence is structural rather than approximate). 'all' = "
                         + " ".join(TIERS_ALL) + ". 'max' = every tier including "
                         "bestmatch, which assigns the most reads possible: chain "
                         "matching still has first refusal on every read, and "
                         "bestmatch only sees what nothing structural could place. "
                         "Default: bestmatch only (the requested two-pass mode). "
                         "Each tier is reported on its own line and gets its own "
                         "column in _isoform_reason_counts.tsv, so what moved and "
                         "where stays visible. 'none' disables all recovery "
                         "tiers and produces a strict pass-1-only matrix.")
    ap.add_argument("--prefer-source-on-tie", default=None, metavar="SOURCE",
                    help="on a MERGED catalogue, when several models share the "
                         "read's intron chain and come from different catalogues, "
                         "keep the read on this source (e.g. 'gencode') unless a "
                         "rival's 3' end is closer by more than --tie-3p-slack bp. "
                         "The de-novo models' ends were fitted to these reads, so "
                         "without this the nearest-3'-end rule prefers them by "
                         "construction rather than by evidence.")
    ap.add_argument("--tie-3p-slack", type=int, default=0,
                    help="how much better a rival's 3' end must be, in bp, to take "
                         "the read away from --prefer-source-on-tie (default 0)")
    ap.add_argument("--source-priority", default=None, metavar="SOURCE",
                    help="absolute source priority within every assignment tier on "
                         "a merged catalogue (for example 'flightcollapse'). If "
                         "that source has a candidate in the current tier, only "
                         "its candidates are ranked; other sources are used only "
                         "when it has none. Exact splice-chain matching still "
                         "precedes bestmatch, regardless of source.")
    ap.add_argument("--bestmatch-bin-size", type=int, default=10000,
                    help="bin size for the bestmatch tier's positional lookup, in "
                         "bp (default 10000, as isoform_matrix_builder_gencode.py)")
    ap.add_argument("--no-diagnose", action="store_true",
                    help="do not classify unmatched reads (slightly faster, but the "
                         "report can then only say 'no_match')")
    ap.add_argument("--fallback-overlap", action="store_true",
                    help="deprecated alias for --fallback-tiers exonic")
    ap.add_argument("--support", default=None,
                    help="two-column transcript_id/count table; overrides the tag "
                         "ranking when breaking ties")

    g = ap.add_argument_group("GENCODE catalogue filters (all off by default)")
    g.add_argument("--transcript-types", nargs="+", default=None,
                   help="keep only these transcript_type values, "
                        "e.g. protein_coding lncRNA")
    g.add_argument("--exclude-transcript-types", nargs="+", default=None,
                   help="drop these transcript_type values, "
                        "e.g. retained_intron nonsense_mediated_decay")
    g.add_argument("--gene-types", nargs="+", default=None)
    g.add_argument("--tags", nargs="+", default=None,
                   help="keep only transcripts carrying at least one of these GENCODE "
                        "tags, e.g. basic")
    g.add_argument("--chroms", nargs="+", default=None)
    g.add_argument("--primary-chroms", action="store_true",
                   help="shorthand for --chroms chr1..chr22 chrX chrY chrM")
    g.add_argument("--exclude-par-y", action="store_true",
                   help="drop the chrY PAR copies (transcript ids ending _PAR_Y)")
    g.add_argument("--strip-version", action="store_true",
                   help="use ENST00000456328 rather than ENST00000456328.2 as the "
                        "isoform id")

    ap.add_argument("--contigs", nargs="+", default=None)
    ap.add_argument("--col-read", default="read_name")
    ap.add_argument("--col-cell", default="cell_barcode")
    ap.add_argument("--col-umi", default="umi")
    ap.add_argument("--umi-index", default=None,
                    help="cache path for the barcode index (.npz); defaults to "
                         "<barcode_umi_file>.chainidx.npz")
    ap.add_argument("--cell-universe", default=None,
                    help="optional one-cell-ID-per-line file fixing matrix columns "
                         "and their order; cells with zero assigned molecules are "
                         "retained and assignments outside the list are dropped")
    args = ap.parse_args()

    if not PYSAM_AVAILABLE:
        print("ERROR: pysam is required.\n  pip install pysam --break-system-packages",
              file=sys.stderr)
        return 1

    tiers: List[str] = []
    for t in args.fallback_tiers:
        if t == "auto":
            tiers += list(TIERS_AUTO)
        elif t == "all":
            tiers += list(TIERS_ALL)
        elif t == "max":
            tiers += list(TIERS_MAX)
        elif t == "none":
            # Explicit strict mode. Keeping this sentinel in saved command
            # lines makes pass-1-only runs unambiguous and reproducible.
            continue
        elif t in TIERS:
            tiers.append(t)
        else:
            print(f"ERROR: unknown fallback tier '{t}'. One of: "
                  f"{' '.join(TIERS)} auto all max none", file=sys.stderr)
            return 1
    if args.fallback_overlap and "exonic" not in tiers:
        tiers.append("exonic")

    p = Params(mode=args.mode, fuzzy=args.fuzzy,
               min_intron_len=args.min_intron_len, max_intron_len=args.max_intron_len,
               allow_ism=args.allow_ism,
               max_3p_diff=args.max_3p_diff, max_5p_diff=args.max_5p_diff,
               ignore_strand=args.ignore_strand,
               mono_enabled=not args.no_monoexon,
               mono_max_3p_diff=args.mono_max_3p_diff,
               mono_min_overlap_frac=args.mono_min_overlap,
               min_mapq=args.min_mapq, min_aln_coverage=args.min_aln_coverage,
               min_aln_identity=args.min_aln_identity,
               fallback_tiers=tuple(tiers),
               prefer_source=args.prefer_source_on_tie,
               tie_3p_slack=args.tie_3p_slack,
               source_priority=args.source_priority,
               diagnose=not args.no_diagnose).finalize()

    if p.source_priority and p.prefer_source:
        print("WARNING: --source-priority supersedes --prefer-source-on-tie",
              file=sys.stderr)

    chroms = set(args.chroms) if args.chroms else None
    if args.primary_chroms:
        chroms = (chroms or set()) | set(PRIMARY_CHROMS)
    filt = Filters(
        transcript_types=set(args.transcript_types) if args.transcript_types else None,
        exclude_transcript_types=(set(args.exclude_transcript_types)
                                  if args.exclude_transcript_types else None),
        gene_types=set(args.gene_types) if args.gene_types else None,
        tags=set(args.tags) if args.tags else None,
        chroms=chroms, exclude_par_y=args.exclude_par_y)

    print("\nISOFORM × CELL MATRIX -- TWO-PASS SPLICE-MATCH THEN BEST-MATCH")
    print("=" * 70)
    print(f"mode={p.mode}  fuzzy={p.fuzzy}  ism={p.allow_ism}  "
          f"max_3p_diff={p.max_3p_diff}  monoexon={p.mono_enabled}")
    if p.prefer_source:
        print(f"tie preference: {p.prefer_source} (3' slack {p.tie_3p_slack} bp)")
    if p.source_priority:
        print(f"source priority within each evidence tier: {p.source_priority}")
    print(f"recovery tiers: "
          f"{' '.join(p.fallback_tiers) if p.fallback_tiers else 'NONE (strict)'}")
    t0 = time.time()

    mi = GencodeIndex(p, filt)
    mi.bm_bin_size = args.bestmatch_bin_size
    mi.load_gtf(args.gencode_gtf, strip_version=args.strip_version)
    if p.source_priority and p.source_priority not in set(mi.src):
        print(f"ERROR: --source-priority {p.source_priority!r} is absent from "
              f"the catalogue; available sources: {sorted(set(mi.src))}",
              file=sys.stderr)
        return 2
    mi.load_support(args.support)
    mi.build()

    bc = BarcodeIndex().build(
        args.barcode_umi_file, col_read=args.col_read, col_cell=args.col_cell,
        col_umi=args.col_umi,
        cache=args.umi_index or f"{args.barcode_umi_file}.chainidx.npz")

    bam = pysam.AlignmentFile(args.bam_file, "rb")
    bam_refs = list(bam.references)
    bam.close()
    contigs, ctg_map = reconcile_contigs(mi.contig, bam_refs)
    if not contigs:
        print(f"\nERROR: no contig of the GTF is present in the BAM.\n"
              f"  GTF: {sorted(set(mi.contig))[:5]} ...\n"
              f"  BAM: {bam_refs[:5]} ...\n"
              "  The GTF and the BAM were built against different assemblies or "
              "naming conventions.", file=sys.stderr)
        return 1
    renamed = sum(1 for k, v in ctg_map.items() if k != v)
    if renamed:
        print(f"\nNOTE: {renamed} GTF contig names were mapped onto the BAM's "
              f"naming (e.g. {[f'{k}->{v}' for k, v in ctg_map.items() if k != v][:3]})")
    if args.contigs:
        contigs = [c for c in contigs if c in set(args.contigs)]

    isolation = "; fresh worker per contig" if args.isolate_contigs else ""
    print(f"\n=== SCANNING {len(contigs)} CONTIGS "
          f"({args.threads} processes{isolation}) ===")

    # fork shares the index copy-on-write; anything else has to pickle it per worker
    try:
        ctx = multiprocessing.get_context("fork")
        forked = True
    except ValueError:                                  # pragma: no cover
        ctx = multiprocessing.get_context()
        forked = False

    parts: List[Tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    stats: Counter = Counter()
    iso_reason: Counter = Counter()

    def collect(res):
        ci_, ii_, nn_, st, ir = res
        parts.append((ci_, ii_, nn_))
        stats.update(st)
        iso_reason.update(ir)

    use_pool = args.threads > 1 or args.isolate_contigs
    if use_pool:
        _init_worker(mi, bc, p, args.bam_file, ctg_map)     # for the fork to inherit
        # Move the index out of the GC's reach before forking. Without this the
        # collector walks it inside every worker, writing to the header of each
        # object it visits, and copy-on-write un-shares the pages it just saved --
        # 16 workers each materialising their own copy of a GENCODE-sized index.
        gc.collect()
        gc.freeze()
        # With one long-lived process, CPython can retain the enormous hash-set
        # arenas allocated for one chromosome and then add the next chromosome's
        # set on top.  Recycling the worker after every contig returns those
        # arenas to the OS while the read-only catalogue/index remain COW-shared
        # from the parent.
        max_tasks = 1 if args.isolate_contigs else None
        if forked:
            pool = ctx.Pool(args.threads, initializer=_init_worker_forked,
                            maxtasksperchild=max_tasks)
        else:                                               # pragma: no cover
            pool = ctx.Pool(args.threads, initializer=_init_worker,
                            initargs=(mi, bc, p, args.bam_file, ctg_map),
                            maxtasksperchild=max_tasks)
        with pool:
            iterator = (pool.imap(process_contig, contigs) if args.threads == 1
                        else pool.imap_unordered(process_contig, contigs))
            for k, res in enumerate(iterator):
                collect(res)
                label = f" {contigs[k]}" if args.threads == 1 else ""
                print(f"    [{k + 1}/{len(contigs)}]{label}: "
                      f"admitted {stats.get('admitted', 0):,}  "
                      f"molecules {stats.get('molecules', 0):,}", flush=True)
    else:
        _init_worker(mi, bc, p, args.bam_file, ctg_map)
        for k, c in enumerate(contigs):
            print(f"    [{k + 1}/{len(contigs)}] starting {c}", flush=True)
            collect(process_contig(c))
            print(f"    [{k + 1}/{len(contigs)}] {c}: admitted "
                  f"{stats.get('admitted', 0):,}", flush=True)

    ci = np.concatenate([x[0] for x in parts]) if parts else np.empty(0, np.int32)
    ii = np.concatenate([x[1] for x in parts]) if parts else np.empty(0, np.int32)
    nn = np.concatenate([x[2] for x in parts]) if parts else np.empty(0, np.int32)
    if ci.size == 0:
        print("\nERROR: nothing was assigned. Check the read-name join "
              "(flightcollapse diagnose-umi) and that the GTF matches the BAM's "
              "assembly.", file=sys.stderr)
        return 1

    write_outputs(args.output_prefix, mi, bc, ci, ii, nn, stats, iso_reason,
                  p, filt, time.time() - t0, args.cell_universe)
    return 0


if __name__ == "__main__":
    sys.exit(main())
