#!/usr/bin/env python3
"""
Build a MERGED isoform catalogue: GENCODE + a de-novo caller's models, with the
de-novo models that merely restate a GENCODE transcript removed and everything
they add kept.

WHY A MERGED CATALOGUE RATHER THAN A CASCADE
--------------------------------------------
Running two catalogues in priority order makes the answer depend on the order.
Merging them first makes it depend on the models. After the merge there is one
annotation, one chain-match pass, and a read goes to whichever model has its
intron chain -- no stage, no precedence, nothing to explain away.

The merge is where the judgement lives, and it is one rule:

    a de-novo model is REDUNDANT if some GENCODE transcript has the same intron
    chain AND both ends within tolerance.

Redundant models are dropped and the GENCODE transcript represents them. That is
the whole of "removing the exact FSM duplicates". Everything else the caller
found is kept, and specifically:

  * same chain, DIFFERENT ends  -> KEPT. An alternative 3' or 5' end on a known
    splice structure is a finding, not a duplicate; dropping those would throw
    away exactly what the 3'-end work is about.
  * novel chain (NIC / NNC)     -> KEPT.
  * intron retention            -> KEPT.
  * mono-exonic models          -> KEPT unless a mono-exonic GENCODE transcript
    has both ends within tolerance. (--exclude-categories drops them wholesale
    if you would rather they were not in the matrix at all.)

JUNCTION CANONICALISATION
-------------------------
Before the comparison, every de-novo donor and acceptor is snapped to the
nearest GENCODE site within --fuzzy, and the model is REWRITTEN at the snapped
coordinates. Without this a model whose junction sits 2 bp from the annotated
one is neither a duplicate nor a novelty -- it is the same splice site entered
twice, and the merged annotation would carry both, splitting reads between them
for no reason. Snapping is only ever applied to a junction that has a GENCODE
site within tolerance, so genuinely novel junctions keep their own coordinates.

OUTPUT
------
A GTF that the ordinary chain-match builder consumes unchanged:

    isoform_matrix_builder_gencode.py barcodes.tsv reads.bam merged.gtf

Every transcript carries ``source`` and ``structural_category`` attributes, plus
``gene_name`` (taken from the de-novo classification so a de-novo model and the
GENCODE transcript of the same gene share a symbol), and GENCODE's own tags so
MANE/canonical tie-breaking still works.

USAGE
-----
    python3 build_merged_catalogue.py \\
        data/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf \\
        BD67_v0118.gtf --db-name flightcollapse \\
        --db-classification BD67_v0118.fc_classification.txt \\
        -o merged_BD67_flightcollapse
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from collections import defaultdict, Counter
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd

Junction = Tuple[int, int]
Chain = Tuple[Junction, ...]

GC = "gencode"

# ---------------------------------------------------------------- vocabularies
# The two callers do NOT use the same classification labels, and forcing one
# onto the other loses information both ways. flightcollapse says FSM / NIC /
# NNC / IR / end3_* / monoexon_*; pigeon (SQANTI3) says full-splice_match /
# incomplete-splice_match / novel_in_catalog / novel_not_in_catalog / fusion /
# antisense / genic / intergenic. Each model therefore keeps its caller's own
# label verbatim in `structural_category`, and gets a NORMALISED `novelty_class`
# alongside it so the two arms can be compared without pretending they agree.
NOVELTY_BY_CATEGORY = {
    # flightcollapse
    "FSM": "reference_match",
    "end3_annotated": "alt_ends", "end3_novel": "alt_ends",
    "end3_unresolved": "alt_ends", "end5_alt": "alt_ends",
    "end5_extended": "alt_ends",
    "NIC": "novel_in_catalog", "NNC": "novel_not_in_catalog",
    "IR": "intron_retention", "READTHROUGH": "other_locus",
    "monoexon_3UTR": "mono_fragment", "monoexon_internal": "mono_fragment",
    "monoexon_intergenic": "mono_fragment",
    # pigeon / SQANTI3
    "full-splice_match": "reference_match",
    "incomplete-splice_match": "incomplete",
    "novel_in_catalog": "novel_in_catalog",
    "novel_not_in_catalog": "novel_not_in_catalog",
    "fusion": "other_locus", "antisense": "other_locus",
    "genic": "other_locus", "genic_intron": "other_locus",
    "intergenic": "other_locus", "moreJunctions": "other_locus",
}
NOVELTY_CLASSES = ("reference_match", "alt_ends", "incomplete", "novel_in_catalog",
                   "novel_not_in_catalog", "intron_retention", "mono_fragment",
                   "other_locus", "unclassified")


def novelty_of(category: str, n_exons: int) -> str:
    """Normalised novelty class. Mono-exonic models are called from the STRUCTURE
    rather than the label: SQANTI keeps mono-exon in `subcategory`, flightcollapse
    in the category itself, and the model's own exon count settles it for both."""
    if n_exons <= 1:
        return "mono_fragment"
    return NOVELTY_BY_CATEGORY.get((category or "").strip(), "unclassified")


# ------------------------------------------------------------------ GTF utils
def parse_attributes(s: str) -> Tuple[Dict[str, str], List[str]]:
    out: Dict[str, str] = {}
    tags: List[str] = []
    for attr in s.split(";"):
        attr = attr.strip()
        if not attr or " " not in attr:
            continue
        i = attr.find(" ")
        k, v = attr[:i].strip(), attr[i + 1:].strip().strip('"')
        if k == "tag":
            tags.append(v)
        else:
            out[k] = v
    return out, tags


def exons_to_chain(exons: Sequence[Tuple[int, int]], strand: str) -> Chain:
    if len(exons) < 2:
        return ()
    ch = tuple((exons[i][1], exons[i + 1][0]) for i in range(len(exons) - 1))
    return ch[::-1] if strand == "-" else ch


class Catalogue:
    """Transcripts read out of one GTF, keyed by transcript id."""

    def __init__(self, name: str):
        self.name = name
        self.exons: Dict[str, List[Tuple[int, int]]] = {}
        self.where: Dict[str, Tuple[str, str]] = {}
        self.attrs: Dict[str, Dict[str, str]] = {}
        self.tags: Dict[str, List[str]] = {}
        self.gtf_lines: Dict[str, List[List[str]]] = defaultdict(list)

    def load(self, path: str, keep_lines: bool = False, verbose: bool = True) -> None:
        t0 = time.time()
        if verbose:
            print(f"\nReading {self.name}: {path}")
        n = 0
        with open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9:
                    continue
                ft = f[2]
                if ft not in ("exon", "transcript"):
                    continue
                a, tg = parse_attributes(f[8])
                tx = a.get("transcript_id", "")
                if not tx:
                    continue
                n += 1
                if ft == "exon":
                    self.exons.setdefault(tx, []).append((int(f[3]) - 1, int(f[4])))
                self.where.setdefault(tx, (f[0], f[6] if f[6] in "+-" else "+"))
                if tx not in self.attrs or ft == "transcript":
                    self.attrs[tx] = a
                    self.tags[tx] = tg
                if keep_lines:
                    self.gtf_lines[tx].append(f)
                if verbose and n % 2_000_000 == 0:
                    print(f"   {n:,} feature lines...")
        for tx in self.exons:
            self.exons[tx].sort()
        if verbose:
            n_mono = sum(1 for e in self.exons.values() if len(e) == 1)
            print(f"   {len(self.exons):,} transcripts "
                  f"({n_mono:,} mono-exonic) in {time.time() - t0:.0f}s")

    def chain(self, tx: str) -> Chain:
        return exons_to_chain(self.exons[tx], self.where[tx][1])

    def ends(self, tx: str) -> Tuple[int, int]:
        """(TSS, TTS) in transcript orientation."""
        ex, strand = self.exons[tx], self.where[tx][1]
        return ((ex[0][0], ex[-1][1]) if strand == "+" else (ex[-1][1], ex[0][0]))


# ---------------------------------------------------------------- site snapping
class SiteCatalogue:
    """GENCODE's donor and acceptor positions, per (contig, strand)."""

    def __init__(self, cat: Catalogue):
        d: Dict[Tuple[str, str], set] = defaultdict(set)
        a: Dict[Tuple[str, str], set] = defaultdict(set)
        for tx, ex in cat.exons.items():
            if len(ex) < 2:
                continue
            key = cat.where[tx]
            for i in range(len(ex) - 1):
                d[key].add(ex[i][1])
                a[key].add(ex[i + 1][0])
        self.donors = {k: np.array(sorted(v), np.int64) for k, v in d.items()}
        self.acceptors = {k: np.array(sorted(v), np.int64) for k, v in a.items()}

    def snap(self, key: Tuple[str, str], pos: int, which: str, tol: int) -> int:
        if tol <= 0:
            return pos
        arr = (self.donors if which == "d" else self.acceptors).get(key)
        if arr is None or arr.size == 0:
            return pos
        i = int(np.searchsorted(arr, pos))
        best, bd = pos, tol + 1
        for j in (i - 1, i):
            if 0 <= j < arr.size:
                dd = abs(int(arr[j]) - pos)
                if dd <= tol and dd < bd:
                    best, bd = int(arr[j]), dd
        return best


# ===================================================================== merging
def main() -> int:
    ap = argparse.ArgumentParser(
        description="Merge GENCODE with a de-novo catalogue, dropping only the "
                    "de-novo models that restate a GENCODE transcript",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("gencode_gtf")
    ap.add_argument("db_gtf")
    ap.add_argument("--db-name", default="denovo",
                    help="label written into the source attribute")
    ap.add_argument("--db-classification", default=None,
                    help="SQANTI/pigeon-shaped table; supplies the GENE SYMBOL "
                         "that lets a de-novo model share a gene with GENCODE, and "
                         "the structural_category recorded in the output")
    ap.add_argument("-o", "--output-prefix", required=True)
    ap.add_argument("--fuzzy", type=int, default=5,
                    help="snap de-novo junctions onto GENCODE sites within this "
                         "many bp before comparing (default 5, as the matrix "
                         "builder uses for reads)")
    ap.add_argument("--end-tol", type=int, default=50,
                    help="a de-novo model is a duplicate only if BOTH ends are "
                         "within this many bp of the GENCODE transcript sharing "
                         "its chain (default 50). Raise it to merge more "
                         "aggressively; set 0 to require exact ends")
    ap.add_argument("--tss-tol", type=int, default=None,
                    help="override --end-tol for the 5' end")
    ap.add_argument("--tts-tol", type=int, default=None,
                    help="override --end-tol for the 3' end")
    ap.add_argument("--db-support", default=None,
                    help="flnc_count.txt (or any two-column id/count table) for the "
                         "de-novo models, used with --min-support")
    ap.add_argument("--min-support", type=int, default=0,
                    help="drop de-novo models with fewer than this many supporting "
                         "reads. Essential for an UNCOLLAPSED model set: pigeon's "
                         "donotcollapse catalogue is ~1.5M models, roughly one per "
                         "distinct read structure, and without a support floor the "
                         "matrix becomes a read catalogue rather than an isoform "
                         "one. Requires --db-support.")
    ap.add_argument("--exclude-novelty", nargs="+", default=[], metavar="CLASS",
                    help="drop de-novo models by NORMALISED novelty class, which "
                         "works the same for both callers: " +
                         " ".join(NOVELTY_CLASSES) + ". 'incomplete mono_fragment "
                         "other_locus' removes 5'-truncated fragments, mono-exonic "
                         "fragments and fusion/antisense/genic/intergenic models.")
    ap.add_argument("--exclude-categories", nargs="+", default=[],
                    metavar="CATEGORY",
                    help="drop de-novo models whose structural_category matches "
                         "before merging; a trailing '*' is a prefix match, so "
                         "'monoexon*' removes the fragment models")
    ap.add_argument("--keep-redundant", action="store_true",
                    help="do not drop anything; only annotate. For measuring what "
                         "the merge would have removed")
    args = ap.parse_args()

    tss_tol = args.tss_tol if args.tss_tol is not None else args.end_tol
    tts_tol = args.tts_tol if args.tts_tol is not None else args.end_tol
    db = args.db_name

    print("=" * 72)
    print(f"MERGED CATALOGUE: GENCODE + {db}")
    print("=" * 72)
    print(f"fuzzy={args.fuzzy}  tss_tol={tss_tol}  tts_tol={tts_tol}")

    gc = Catalogue("GENCODE")
    gc.load(args.gencode_gtf)
    dbc = Catalogue(db)
    dbc.load(args.db_gtf)

    # ---- de-novo classification: gene symbol + structural category ----------
    meta: Dict[str, Dict[str, str]] = {}
    if args.db_classification and os.path.exists(args.db_classification):
        print(f"\nReading {db} classification: {args.db_classification}")
        head = pd.read_csv(args.db_classification, sep="\t", nrows=1)
        # SQANTI/Pigeon and FlightCollapse 0.5.x use different column names.
        idc = next((c for c in ("isoform", "model_id", "transcript_id")
                    if c in head.columns), head.columns[0])
        aliases = {
            "associated_gene": ("associated_gene", "gene_name", "gene_id"),
            "structural_category": ("structural_category", "category"),
            "subcategory": ("subcategory",),
            "associated_transcript": ("associated_transcript",
                                      "parent_transcript"),
        }
        source_cols = {
            target: next((c for c in candidates if c in head.columns), None)
            for target, candidates in aliases.items()
        }
        usecols = [idc] + list(dict.fromkeys(
            c for c in source_cols.values() if c is not None))
        mapped = {k: v for k, v in source_cols.items() if v is not None}
        print(f"   id column '{idc}', mapped columns {mapped}")
        for chunk in pd.read_csv(args.db_classification, sep="\t",
                                 usecols=usecols, dtype=str, chunksize=200_000):
            for _, row in chunk.iterrows():
                meta[str(row[idc])] = {
                    target: ("" if source is None or pd.isna(row[source])
                             else str(row[source]))
                    for target, source in source_cols.items()
                }
        named = sum(1 for v in meta.values()
                    if v.get("associated_gene", "").strip().lower()
                    not in ("", "novel", "na", "nan"))
        print(f"   {len(meta):,} rows ({named:,} carry a gene symbol)")
    else:
        print(f"\nWARNING: no {db} classification. De-novo models will keep their "
              f"GTF gene ids as symbols and will NOT group with GENCODE "
              f"transcripts downstream.")

    # ---- optional support floor ---------------------------------------------
    support: Dict[str, float] = {}
    if args.db_support and os.path.exists(args.db_support):
        print(f"\nReading {db} support: {args.db_support}")
        sep = "\t"
        with open(args.db_support) as fh:
            for line in fh:
                if not line.startswith("#"):
                    sep = "\t" if "\t" in line else ","
                    break
        sup = pd.read_csv(args.db_support, sep=sep, comment="#")
        ids = sup.iloc[:, 0].astype(str)
        val = pd.to_numeric(sup.iloc[:, 1], errors="coerce").fillna(0.0)
        support = dict(zip(ids, val))
        print(f"   {len(support):,} models with a count")
    elif args.min_support > 0:
        print(f"\nWARNING: --min-support {args.min_support} given without "
              f"--db-support; no support filter applied")

    # ---- optional pre-filter by category / novelty / support -----------------
    excluded_by_cat: Set[str] = set()
    if args.exclude_categories:
        exact = {p for p in args.exclude_categories if not p.endswith("*")}
        pref = tuple(p[:-1] for p in args.exclude_categories if p.endswith("*"))
        for tx, d in meta.items():
            c = (d.get("structural_category") or
                 dbc.attrs.get(tx, {}).get("category") or "").strip()
            if c in exact or (pref and c.startswith(pref)):
                excluded_by_cat.add(tx)
        print(f"\n--exclude-categories {' '.join(args.exclude_categories)} "
              f"-> {len(excluded_by_cat):,} models excluded before merging")

    if args.exclude_novelty:
        want = set(args.exclude_novelty)
        bad = want - set(NOVELTY_CLASSES)
        if bad:
            sys.exit(f"ERROR: unknown novelty class(es) {sorted(bad)}. "
                     f"One of: {' '.join(NOVELTY_CLASSES)}")
        n0 = len(excluded_by_cat)
        for tx, ex in dbc.exons.items():
            cat = (meta.get(tx, {}).get("structural_category") or
                   dbc.attrs.get(tx, {}).get("category") or "").strip()
            if novelty_of(cat, len(ex)) in want:
                excluded_by_cat.add(tx)
        print(f"--exclude-novelty {' '.join(args.exclude_novelty)} "
              f"-> {len(excluded_by_cat) - n0:,} further models excluded")

    if support and args.min_support > 0:
        n0 = len(excluded_by_cat)
        for tx in dbc.exons:
            if support.get(tx, 0.0) < args.min_support:
                excluded_by_cat.add(tx)
        print(f"--min-support {args.min_support} "
              f"-> {len(excluded_by_cat) - n0:,} further models excluded")

    # ---- index GENCODE by chain, and its mono-exonic transcripts by span ----
    print("\nIndexing GENCODE by intron chain...")
    by_chain: Dict[Tuple[str, str, Chain], List[str]] = defaultdict(list)
    mono_by_key: Dict[Tuple[str, str], List[Tuple[int, int, str]]] = defaultdict(list)
    for tx, ex in gc.exons.items():
        key = gc.where[tx]
        ch = gc.chain(tx)
        if ch:
            by_chain[(key[0], key[1], ch)].append(tx)
        else:
            mono_by_key[key].append((ex[0][0], ex[-1][1], tx))
    for k in mono_by_key:
        mono_by_key[k].sort()
    mono_arrays = {k: (np.array([r[0] for r in v], np.int64),
                       np.array([r[1] for r in v], np.int64),
                       [r[2] for r in v])
                   for k, v in mono_by_key.items()}
    print(f"   {len(by_chain):,} distinct GENCODE chains, "
          f"{sum(len(v[2]) for v in mono_arrays.values()):,} mono-exonic transcripts")

    sites = SiteCatalogue(gc)

    # ---- walk the de-novo models -------------------------------------------
    print(f"\nMerging {len(dbc.exons):,} {db} models...")
    t0 = time.time()
    verdict: Dict[str, str] = {}
    end_dist: Dict[str, Tuple[int, int]] = {}    # tx -> (3' dist, 5' dist)
    snapped_exons: Dict[str, List[Tuple[int, int]]] = {}
    n_snapped_junctions = 0
    kept_chain_seen: Set[Tuple[str, str, Chain, int, int]] = set()

    for n, (tx, ex) in enumerate(dbc.exons.items(), 1):
        if tx in excluded_by_cat:
            verdict[tx] = "excluded_by_category"
            continue
        key = dbc.where[tx]
        strand = key[1]

        # canonicalise junctions onto GENCODE's sites
        new_ex = list(ex)
        if len(ex) > 1 and args.fuzzy > 0:
            for i in range(len(ex) - 1):
                d = sites.snap(key, ex[i][1], "d", args.fuzzy)
                a = sites.snap(key, ex[i + 1][0], "a", args.fuzzy)
                if d != ex[i][1]:
                    n_snapped_junctions += 1
                if a != ex[i + 1][0]:
                    n_snapped_junctions += 1
                new_ex[i] = (new_ex[i][0], d)
                new_ex[i + 1] = (a, new_ex[i + 1][1])
            # snapping can invert a very short exon; if so keep the original
            if any(b <= a for a, b in new_ex):
                new_ex = list(ex)
        snapped_exons[tx] = new_ex

        ch = exons_to_chain(new_ex, strand)
        tss, tts = ((new_ex[0][0], new_ex[-1][1]) if strand == "+"
                    else (new_ex[-1][1], new_ex[0][0]))

        redundant = False
        if ch:
            # the closest same-chain GENCODE transcript, and how far its ends are.
            # Recording the distance -- not just the verdict -- is what lets the
            # tolerance be chosen from the data instead of guessed: see the
            # histogram in the report.
            best_d = None
            for g in by_chain.get((key[0], strand, ch), ()):
                g_tss, g_tts = gc.ends(g)
                d5, d3 = abs(g_tss - tss), abs(g_tts - tts)
                if best_d is None or (d3, d5) < best_d:
                    best_d = (d3, d5)
                if d5 <= tss_tol and d3 <= tts_tol:
                    redundant = True
                    break
            if best_d is not None:
                end_dist[tx] = best_d
            verdict[tx] = "redundant_with_gencode" if redundant else (
                "novel_chain" if (key[0], strand, ch) not in by_chain
                else "alternative_ends")
        else:
            arr = mono_arrays.get(key)
            if arr is not None:
                s, e = new_ex[0][0], new_ex[-1][1]
                lo = int(np.searchsorted(arr[0], s - 1_000_000))
                hi = int(np.searchsorted(arr[0], e + 1))
                for j in range(lo, hi):
                    g_s, g_e = int(arr[0][j]), int(arr[1][j])
                    g_tss, g_tts = ((g_s, g_e) if strand == "+" else (g_e, g_s))
                    if abs(g_tss - tss) <= tss_tol and abs(g_tts - tts) <= tts_tol:
                        redundant = True
                        break
            verdict[tx] = "redundant_with_gencode" if redundant else "novel_monoexon"

        # a de-novo model identical to one already kept is also a duplicate
        if not redundant:
            sig = (key[0], strand, ch, tss, tts)
            if sig in kept_chain_seen:
                verdict[tx] = "redundant_within_denovo"
            else:
                kept_chain_seen.add(sig)

        if n % 200_000 == 0:
            print(f"   {n:,} models... ({time.time() - t0:.0f}s)")

    counts = Counter(verdict.values())
    dropped = {"redundant_with_gencode", "redundant_within_denovo",
               "excluded_by_category"}
    kept_db = [tx for tx, v in verdict.items()
               if args.keep_redundant or v not in dropped]

    print(f"\n{db} models, by verdict:")
    for k, v in counts.most_common():
        print(f"   {k:<28}{v:>10,}")
    print(f"   {'-' * 38}")
    print(f"   {'kept':<28}{len(kept_db):>10,}")
    print(f"   junctions snapped onto GENCODE sites: {n_snapped_junctions:,}")

    # ---- write the merged GTF ----------------------------------------------
    out_gtf = f"{args.output_prefix}.gtf"
    print(f"\nWriting {out_gtf}")
    n_lines = 0
    id_clash = set(gc.exons) & set(kept_db)
    if id_clash:
        print(f"   WARNING: {len(id_clash):,} transcript ids exist in BOTH "
              f"catalogues; the de-novo copies are renamed with a '{db}:' prefix")

    def fmt(attrs: Dict[str, str], tags: Sequence[str]) -> str:
        s = "".join(f'{k} "{v}"; ' for k, v in attrs.items() if v != "")
        return s + "".join(f'tag "{t}"; ' for t in tags)

    with open(out_gtf, "w") as fh:
        fh.write(f"##description: merged catalogue, GENCODE + {db}\n")
        fh.write(f"##gencode: {args.gencode_gtf}\n")
        fh.write(f"##denovo: {args.db_gtf}\n")
        fh.write(f"##merge: fuzzy={args.fuzzy} tss_tol={tss_tol} tts_tol={tts_tol}\n")

        for tx, ex in gc.exons.items():
            c, strand = gc.where[tx]
            a = gc.attrs.get(tx, {})
            at = {"gene_id": a.get("gene_id", ""), "transcript_id": tx,
                  "gene_name": a.get("gene_name", a.get("gene_id", "")),
                  "gene_type": a.get("gene_type", ""),
                  "transcript_type": a.get("transcript_type", ""),
                  "transcript_name": a.get("transcript_name", tx),
                  "level": a.get("level", ""),
                  "transcript_support_level": a.get("transcript_support_level", ""),
                  "source": GC, "structural_category": "reference",
                  "novelty_class": "reference"}
            s = fmt(at, gc.tags.get(tx, []))
            fh.write(f"{c}\tmerged\ttranscript\t{ex[0][0]+1}\t{ex[-1][1]}\t.\t"
                     f"{strand}\t.\t{s}\n")
            for a0, b0 in ex:
                fh.write(f"{c}\tmerged\texon\t{a0+1}\t{b0}\t.\t{strand}\t.\t{s}\n")
            n_lines += 1 + len(ex)

        for tx in kept_db:
            ex = snapped_exons[tx]
            c, strand = dbc.where[tx]
            a = dbc.attrs.get(tx, {})
            m = meta.get(tx, {})
            gene = (m.get("associated_gene") or a.get("gene_name") or
                    a.get("gene_id") or "").strip()
            if not gene or gene.lower() in ("novel", "na", "nan"):
                gene = a.get("gene_name", "") or a.get("gene_id", "") or tx
            out_id = f"{db}:{tx}" if tx in id_clash else tx
            at = {"gene_id": a.get("gene_id", gene), "transcript_id": out_id,
                  "gene_name": gene, "transcript_name": out_id,
                  "source": db,
                  "structural_category": (m.get("structural_category") or
                                          a.get("category") or verdict[tx]),
                  "subcategory": m.get("subcategory", ""),
                  "associated_transcript": m.get("associated_transcript", ""),
                  "novelty_class": novelty_of(
                      (m.get("structural_category") or a.get("category") or
                       "").strip(), len(ex)),
                  "merge_verdict": verdict[tx]}
            s = fmt(at, [])
            fh.write(f"{c}\tmerged\ttranscript\t{ex[0][0]+1}\t{ex[-1][1]}\t.\t"
                     f"{strand}\t.\t{s}\n")
            for a0, b0 in ex:
                fh.write(f"{c}\tmerged\texon\t{a0+1}\t{b0}\t.\t{strand}\t.\t{s}\n")
            n_lines += 1 + len(ex)

    print(f"   {len(gc.exons) + len(kept_db):,} transcripts "
          f"({len(gc.exons):,} GENCODE + {len(kept_db):,} {db}), "
          f"{n_lines:,} feature rows")

    # ---- per-model verdict table and a report -------------------------------
    vt = f"{args.output_prefix}_merge_verdicts.tsv"
    with open(vt, "w") as fh:
        fh.write("transcript_id\tverdict\tstructural_category\tnovelty_class\t"
                 "associated_gene\tsupport\tdist_3p_to_gencode\t"
                 "dist_5p_to_gencode\n")
        for tx, v in verdict.items():
            m = meta.get(tx, {})
            d3, d5 = end_dist.get(tx, ("", ""))
            cat = (m.get("structural_category") or
                   dbc.attrs.get(tx, {}).get("category") or "").strip()
            nc = novelty_of(cat, len(dbc.exons.get(tx, [])))
            fh.write(f"{tx}\t{v}\t{cat}\t{nc}\t"
                     f"{m.get('associated_gene', '')}\t"
                     f"{support.get(tx, '')}\t{d3}\t{d5}\n")
    print(f"   per-model verdicts: {vt}")

    # How far the KEPT alternative-end models actually sit from the GENCODE
    # transcript they share a chain with. This is the number to set --end-tol
    # from: everything at or below a bucket would have merged at that tolerance.
    alt = [end_dist[t] for t in verdict
           if verdict[t] == "alternative_ends" and t in end_dist]
    hist_lines: List[str] = []
    if alt:
        cuts = [50, 100, 200, 500, 1000, 2000, 5000, 10 ** 9]
        labels = ["<=50", "<=100", "<=200", "<=500", "<=1k", "<=2k", "<=5k", ">5k"]
        n = len(alt)
        hist_lines.append(f"\nKept 'alternative_ends' models by 3' distance to the "
                          f"same-chain GENCODE transcript (n={n:,}):")
        cum = 0
        for cut, lab in zip(cuts, labels):
            k = sum(1 for d3, _ in alt if d3 <= cut) - cum
            cum += k
            hist_lines.append(f"  {lab:>6}: {k:>8,}  ({100*k/n:5.1f}%)   "
                              f"cumulative {cum:>8,} ({100*cum/n:5.1f}%)")
        hist_lines.append("  Raising --end-tol to a bucket's cut would fold every "
                          "model at or below it back into GENCODE.")
        print("\n".join(hist_lines))

    rep = f"{args.output_prefix}_merge_report.txt"
    with open(rep, "w") as fh:
        fh.write(f"Merged catalogue: GENCODE + {db}\n{'=' * 60}\n\n")
        fh.write(f"GENCODE GTF: {args.gencode_gtf}\n")
        fh.write(f"{db} GTF: {args.db_gtf}\n")
        fh.write(f"{db} classification: {args.db_classification}\n\n")
        fh.write(f"fuzzy={args.fuzzy}  tss_tol={tss_tol}  tts_tol={tts_tol}\n")
        if args.exclude_categories:
            fh.write(f"excluded categories: {' '.join(args.exclude_categories)}\n")
        fh.write("\nRule: a de-novo model is redundant iff a GENCODE transcript has\n"
                 "the same intron chain AND both ends within tolerance. Same chain\n"
                 "with different ends is an alternative-end finding and is KEPT.\n\n")
        fh.write(f"GENCODE transcripts: {len(gc.exons):,}\n")
        fh.write(f"{db} models in: {len(dbc.exons):,}\n")
        for k, v in counts.most_common():
            fh.write(f"  {k}: {v:,}\n")
        fh.write(f"{db} models kept: {len(kept_db):,}\n")
        fh.write(f"merged catalogue: {len(gc.exons) + len(kept_db):,} transcripts\n")
        fh.write(f"junctions snapped onto GENCODE sites: {n_snapped_junctions:,}\n")
        if hist_lines:
            fh.write("\n".join(hist_lines) + "\n")
        nk = Counter(novelty_of(
            (meta.get(t, {}).get("structural_category") or
             dbc.attrs.get(t, {}).get("category") or "").strip(),
            len(dbc.exons.get(t, []))) for t in kept_db)
        fh.write("\nKept models by NORMALISED novelty_class "
                 "(comparable across callers):\n")
        for k, v in nk.most_common():
            fh.write(f"  {k}: {v:,}\n")
        if meta:
            fh.write(f"\nKept models by {db}'s OWN structural_category "
                     f"(vocabulary preserved):\n")
            kc = Counter((meta.get(t, {}).get("structural_category") or
                          dbc.attrs.get(t, {}).get("category") or "(none)")
                         for t in kept_db)
            for k, v in kc.most_common():
                fh.write(f"  {k}: {v:,}\n")
    print(f"   report: {rep}")

    print(f"\nNext:\n  isoform_matrix_builder_gencode.py "
          f"<barcodes> <bam> {out_gtf} -o <prefix>")
    return 0


if __name__ == "__main__":
    sys.exit(main())
