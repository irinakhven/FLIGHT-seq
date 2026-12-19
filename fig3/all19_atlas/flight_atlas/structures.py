"""Transcript tracks queried from the exact catalogue used for the count matrix."""

from collections import defaultdict
from functools import lru_cache
import re

import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path
from matplotlib.ticker import StrMethodFormatter
import numpy as np
import pandas as pd

from .build import CATALOGUE
from .markers import display_name


@lru_cache(maxsize=48)
def read_exons(path, identifiers):
    """Read zero-based, half-open exon intervals for requested chain IDs."""
    wanted = set(identifiers)
    chains = defaultdict(list)
    expression = re.compile(r'transcript_id "([^"]+)"')
    with open(path) as handle:
        active = None
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 8)
            if fields[2] == "transcript":
                match = expression.search(fields[8])
                active = match.group(1) if match and match.group(1) in wanted else None
            elif fields[2] == "exon" and active is not None:
                match = expression.search(fields[8])
                if match and match.group(1) == active:
                    chains[active].append((int(fields[3]) - 1, int(fields[4])))
    if wanted - chains.keys():
        raise KeyError(f"Catalogue lacks exon intervals for {sorted(wanted - chains.keys())}")
    return {chain: sorted(set(exons)) for chain, exons in chains.items()}


def draw_tracks(ax, records, exons, *, window=None, regions=(), stars=(), arches=False,
                xlabel="GRCh38 position (bp)"):
    """Draw aligned transcript exon boxes, with optional local event highlighting."""
    if window:
        ax.set_xlim(*window)
    track_y = np.arange(len(records), 0, -1)
    for lo, hi in regions:
        ax.axvspan(lo, hi, color="#ebad48", alpha=.13, lw=0, zorder=0)
    for y, row in zip(track_y, records):
        intervals = exons[row["chain"]]
        ax.hlines(y, intervals[0][0], intervals[-1][1], color=row["color"], lw=1.1, alpha=.75)
        if arches:
            for (_, donor), (acceptor, _) in zip(intervals, intervals[1:]):
                mid = (donor + acceptor) / 2
                arc = Path([(donor, y), (mid, y + .45), (acceptor, y)],
                           [Path.MOVETO, Path.CURVE3, Path.CURVE3])
                ax.add_patch(PathPatch(arc, fc="none", ec=row["color"], lw=1.25, alpha=.85))
        for lo, hi in intervals:
            ax.add_patch(Rectangle((lo, y - .16), hi - lo, .32, fc=row["color"], ec="none"))
            for a, b in regions:
                start, stop = max(lo, a), min(hi, b)
                if start < stop:
                    ax.add_patch(Rectangle((start, y - .16), stop - start, .32,
                                           fc="#e7aa3a", ec="#86561c", lw=.5, zorder=3))
        for chain, site in stars:
            if chain == row["chain"]:
                ax.scatter(site, y + .30, marker="*", s=118, fc="#ea9b18", ec="#86561c", lw=.5,
                           zorder=4)
    if window is None:
        ax.autoscale_view()
    ax.set_yticks(track_y, [row["label"] for row in records], fontsize=8)
    ax.set_ylim(.5, len(records) + .56)
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.set_xlabel(xlabel)
    ax.spines[["left", "right", "top"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color="#e9e9e9", linewidth=.7)


def _local_coordinates(tracks, window, max_intron=250):
    """Preserve exon widths and compress common unexonic gaps in the local view."""
    start, stop = window
    intervals = [(max(start, a), min(stop, b)) for exons in tracks.values()
                 for a, b in exons if a < stop and b > start]
    breaks = sorted({start, stop, *(point for interval in intervals for point in interval)})
    lengths = [b - a if any(i <= a and b <= j for i, j in intervals) else min(b - a, max_intron)
               for a, b in zip(breaks, breaks[1:])]
    lengths = np.r_[0, np.cumsum(lengths)]
    def transform(x):
        if x < start:
            return x - start
        if x > stop:
            return x - stop + lengths[-1]
        return float(np.interp(x, breaks, lengths))
    return transform


def _event_geometry(event):
    coord = list(map(int, event.coordinates.split(",")))
    kind = event.event_type
    if kind == "SE":
        left, start, end, right = coord
        return (left, right), [(start, end)], f"Cassette exon · {end - start} nt"
    if kind == "MXE_candidate":
        left, a, b, c, d, right = coord
        return (left, right), [(a, b), (c, d)], "Candidate mutually exclusive exons"
    if kind == "IR_candidate":
        a, b = coord
        return (a, b), [(a, b)], f"Candidate retained intron · {b - a:,} nt"
    a, b, c, d = coord
    variable = sorted((b, d) if a == c else (a, c))
    return (min(coord), max(coord)), [tuple(variable)], f"{kind} boundary shift · {variable[1] - variable[0]} nt"


def plot_event_structure(atlas, event, chain_umi, gtf=CATALOGUE, per_arm=2):
    """Show full and local views, ranking models separately within each event arm."""
    records = []
    for arm, color in (("inclusion", "#a84e44"), ("exclusion", "#417699")):
        members = event[f"{arm}_chains"].split(",")
        totals = chain_umi.reindex(members).fillna(0).nlargest(per_arm, keep="first")
        for chain, n in totals[totals.gt(0)].items():
            name = display_name(atlas, chain)
            records.append(dict(chain=chain, color=color, arm=arm,
                                label=f"{name}\n{arm} · {n:,.0f} UMIs"))
    if not records:
        return None, pd.DataFrame()
    tracks = read_exons(str(gtf), tuple(r["chain"] for r in records))
    (left, right), regions, title = _event_geometry(event)
    local_pad = max(100, (right - left) * .08)
    stars = []
    for row in records:
        for a, b in regions:
            intervals = tracks[row["chain"]]
            if event.event_type in {"SE", "MXE_candidate"}:
                included = (a, b) in intervals
            else:
                included = any(lo <= a and hi >= b for lo, hi in intervals)
            if included:
                stars.append((row["chain"], (a + b) / 2))
    fig, axes = plt.subplots(2, 1, figsize=(11, 2.3 + .95 * len(records)), layout="constrained")
    label = f"{event.chrom} · GRCh38 genomic coordinates · strand {event.strand}"
    draw_tracks(axes[0], records, tracks, regions=regions, stars=stars, xlabel=label)
    axes[0].set_title("Representative splice-chain models")
    window = (left - local_pad, right + local_pad)
    transform = _local_coordinates(tracks, window)
    local_tracks = {chain: [(transform(a), transform(b)) for a, b in exons]
                    for chain, exons in tracks.items()}
    draw_tracks(axes[1], records, local_tracks, window=tuple(map(transform, window)),
                regions=[(transform(a), transform(b)) for a, b in regions],
                stars=[(chain, transform(site)) for chain, site in stars], arches=True,
                xlabel="GRCh38 positions · common intron gaps compressed")
    ticks = [left, right]
    axes[1].set_xticks([transform(t) for t in ticks], [f"{t:,}" for t in ticks])
    axes[1].set_title(f"Local splice structure · {title}")
    fig.suptitle(f"{event.gene} · inclusion and exclusion")
    return fig, pd.DataFrame(records)
