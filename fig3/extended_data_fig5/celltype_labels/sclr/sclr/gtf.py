"""
sclr.gtf
========

GTF parsing, consolidated from the several near-duplicate ``load_gtf_structures``
/ ``parse_gtf_exons`` helpers in the notebooks.

* :func:`parse_gtf_exons` — ``{transcript_id: [(start, end), ...]}`` plus strand,
  restricted to a set of transcript ids.
* :func:`parse_gtf_structures` — richer per-transcript dict with exons, CDS and
  span, suitable for drawing transcript models.
* :func:`load_hybrid_structures` — look up each transcript in the *right* GTF
  (pigeon vs GENCODE) based on a source mapping, for hybrid datasets.
"""

from __future__ import annotations

import re
from collections import defaultdict
from typing import Dict, Iterable, Optional

import pandas as pd

_TX_RE = re.compile(r'transcript_id\s+"([^"]+)"')


def _read_gtf(gtf_path: str) -> pd.DataFrame:
    return pd.read_csv(
        gtf_path, sep="\t", comment="#", header=None,
        names=["chrom", "source", "feature", "start", "end",
               "score", "strand", "frame", "attribute"],
        dtype={"chrom": str, "start": int, "end": int, "strand": str},
        low_memory=False,
    )


def _tx_id(attr: str) -> Optional[str]:
    m = _TX_RE.search(str(attr))
    return m.group(1) if m else None


def parse_gtf_exons(gtf_path: str, transcript_ids: Iterable[str]
                    ) -> Dict[str, dict]:
    """Return ``{tx_id: {'exons': [(s, e)...], 'strand': '+/-', 'chrom': str}}``.

    Only the requested ``transcript_ids`` are kept. Exons are sorted by start.
    """
    wanted = set(transcript_ids)
    gtf = _read_gtf(gtf_path)
    gtf = gtf[gtf["feature"] == "exon"].copy()
    gtf["tx"] = gtf["attribute"].map(_tx_id)
    gtf = gtf[gtf["tx"].isin(wanted)]

    out: Dict[str, dict] = {}
    for tx, sub in gtf.groupby("tx"):
        exons = sorted(zip(sub["start"], sub["end"]))
        out[tx] = {
            "exons": exons,
            "strand": sub["strand"].iloc[0],
            "chrom": sub["chrom"].iloc[0],
        }
    return out


def parse_gtf_structures(gtf_path: str, transcript_ids: Iterable[str],
                         want_cds: bool = True) -> Dict[str, dict]:
    """Per-transcript structure with exons, optional CDS, span and strand.

    Useful for drawing transcript models (exon boxes + CDS overlay).
    """
    wanted = set(transcript_ids)
    gtf = _read_gtf(gtf_path)
    feats = ["exon", "CDS"] if want_cds else ["exon"]
    gtf = gtf[gtf["feature"].isin(feats)].copy()
    gtf["tx"] = gtf["attribute"].map(_tx_id)
    gtf = gtf[gtf["tx"].isin(wanted)]

    structures: Dict[str, dict] = {}
    for tx, sub in gtf.groupby("tx"):
        exons = sorted(zip(sub.loc[sub["feature"] == "exon", "start"],
                           sub.loc[sub["feature"] == "exon", "end"]))
        cds = sorted(zip(sub.loc[sub["feature"] == "CDS", "start"],
                         sub.loc[sub["feature"] == "CDS", "end"]))
        if not exons:
            continue
        structures[tx] = {
            "exons": exons,
            "cds": cds,
            "strand": sub["strand"].iloc[0],
            "chrom": sub["chrom"].iloc[0],
            "start": min(s for s, _ in exons),
            "end": max(e for _, e in exons),
        }
    return structures


def load_hybrid_structures(transcript_to_source: Dict[str, str], *,
                           pigeon_gtf_path: str, gencode_gtf_path: str,
                           want_cds: bool = True) -> Dict[str, dict]:
    """Resolve transcript structures across two GTFs by source.

    ``transcript_to_source`` maps each transcript id to ``"pigeon"`` or
    ``"gencode"``. Each transcript is looked up only in the GTF that produced it,
    which avoids the cross-annotation id collisions you can get from searching
    both files blindly.
    """
    by_source = defaultdict(list)
    for tx, src in transcript_to_source.items():
        by_source[src].append(tx)

    structures: Dict[str, dict] = {}
    if by_source.get("pigeon"):
        structures.update(
            parse_gtf_structures(pigeon_gtf_path, by_source["pigeon"], want_cds))
    if by_source.get("gencode"):
        structures.update(
            parse_gtf_structures(gencode_gtf_path, by_source["gencode"], want_cds))
    return structures
