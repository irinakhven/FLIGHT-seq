"""
gencode_as_plots.py
===================
Figure / table helpers for gencode_isoform_analysis.ipynb. Sample-agnostic:
everything takes the AnnData / analyzer / paths explicitly.

* plot_gene_isoform_figure  gene UMAPs + top-N isoform UMAPs + IGV-like models
* analyzer_events_for_gene  every measurable event of one gene, with PSI/diff flags
* cross_sample_differential differential-gene overlap across processed samples

PDFs use TrueType text (pdf.fonttype 42) so they stay editable in Illustrator.
"""
from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path
from typing import Dict, Iterable, Optional

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib.colors import LinearSegmentedColormap, to_rgb

# ============================== CONFIG ======================================
SETTINGS = {
    "N_TOP_ISOFORMS": 5,                   # 3-5
    "OVERVIEW_POINT_SIZE": 18,
    "ISOFORM_POINT_SIZE": 22,
    "GENE_UMAP_EXPRESSION": "log_normalized",      # or "raw_counts"
    "ISOFORM_UMAP_EXPRESSION": "log_normalized",   # or "raw_counts"
    "ISOFORM_UMAP_COLOR_MODE": "isoform",  # "isoform" or a cmap name, e.g. "Reds"
    "CLUSTER_KEY": "leiden",
    "CELLTYPE_KEY": "cell_type_simplified",
    "SHOW_ISOFORM_TRACK": True,
    "TRACK_SHOW_OTHER_RETAINED": True,
    "TRACK_MAX_OTHER_ROWS": 5,
    "TRACK_SHOW_UNDETECTED": False,
    "TRACK_ROW_HEIGHT_IN": 0.32,
    "GTF_LABEL": "GENCODE",
}
ISOFORM_COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4",
                  "#008300", "#4a3aa7", "#e34948"]
TRACK_OTHER_COLOR = "#8b959d"
TRACK_UNDETECTED_COLOR = "#c9cdd0"
TRACK_INK, TRACK_MUTED, TRACK_RULE = "#16202a", "#5a6670", "#dce1e2"
TRACK_CDS_HEIGHT = 0.50
TRACK_UTR_HEIGHT = 0.24
TRACK_NONCODING_HEIGHT = 0.36
TRACK_INTRON_CAP_FRACTION = 0.08
TRACK_WIDTH_RATIOS = (1.3, 7.0, 1.9)
TRACK_N_TICKS = 4
# ============================================================================

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"
_GTF_STRUCTURES: Dict[tuple, dict] = {}


# ---------------------------------------------------------------- small utils
def safe_token(value) -> str:
    return "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in str(value))


def square_umap_axis(ax):
    ax.set_box_aspect(1)
    ax.set_xlabel("")
    ax.set_ylabel("")
    return ax


def isoform_color(rank: int) -> str:
    return ISOFORM_COLORS[rank % len(ISOFORM_COLORS)]


def isoform_cmap(color, name="iso"):
    return LinearSegmentedColormap.from_list(name, ["#e6e8ea", to_rgb(color)])


def counts_matrix(adata):
    if "counts" in adata.layers:
        return adata.layers["counts"]
    return adata.raw.X if adata.raw is not None else adata.X


def _layer_for(mode: str, adata, what: str):
    mode = str(mode).lower()
    if mode == "log_normalized":
        return None                         # standard_pipeline keeps log1p-normalised .X
    if mode == "raw_counts":
        if "counts" not in adata.layers:
            raise RuntimeError(f"raw_counts requested but {what} layers['counts'] is missing")
        return "counts"
    raise ValueError(f"{what} expression mode must be 'log_normalized' or 'raw_counts', not {mode!r}")


# ---------------------------------------------------------------- GTF models
def _gtf_lines_for_gene(gtf, gene_id):
    key = f'gene_id "{gene_id}";'
    if shutil.which("grep"):
        res = subprocess.run(["grep", "-F", key, str(gtf)], capture_output=True, text=True)
        if res.returncode not in (0, 1):
            raise RuntimeError(f"grep failed on {gtf}: {res.stderr.strip()}")
        return res.stdout.splitlines()
    with open(gtf) as fh:
        return [ln.rstrip("\n") for ln in fh if key in ln]


def load_gene_structures(gtf, gene_id) -> dict:
    """Exons, CDS (stop codon merged in), transcript type and tags per transcript."""
    ck = (str(gtf), str(gene_id))
    if ck in _GTF_STRUCTURES:
        return _GTF_STRUCTURES[ck]
    tx = {}
    for line in _gtf_lines_for_gene(gtf, gene_id):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 9 or f[2] not in {"transcript", "exon", "CDS", "stop_codon"}:
            continue
        pairs = re.findall(r'(\S+) "([^"]*)"', f[8])
        attrs = dict(pairs)
        tid = attrs.get("transcript_id")
        if tid is None:
            continue
        rec = tx.setdefault(tid, {"transcript_id": tid, "chrom": f[0], "strand": f[6],
                                  "exons": [], "cds": [], "tags": set()})
        a, b = int(f[3]), int(f[4])
        if f[2] == "transcript":
            rec["transcript_name"] = attrs.get("transcript_name", tid)
            rec["transcript_type"] = attrs.get("transcript_type", "")
            rec["tags"] = {v for k, v in pairs if k == "tag"}
        elif f[2] == "exon":
            rec["exons"].append((a, b))
        else:
            rec["cds"].append((a, b))
    for rec in tx.values():
        rec["exons"].sort()
        merged = []
        for a, b in sorted(rec["cds"]):
            if merged and a <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else:
                merged.append((a, b))
        rec["cds"] = merged
        rec.setdefault("transcript_name", rec["transcript_id"])
        rec.setdefault("transcript_type", "")
    if not tx:
        raise KeyError(f"{gene_id!r} not found in {gtf}")
    _GTF_STRUCTURES[ck] = tx
    return tx


def _compressed_axis(transcripts):
    exons = sorted(e for t in transcripts for e in t["exons"])
    merged = []
    for a, b in exons:
        if merged and a <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    exonic = sum(b - a + 1 for a, b in merged)
    cap = max(TRACK_INTRON_CAP_FRACTION * exonic, 50)
    gx, px, pos = [], [], 0.0
    for k, (a, b) in enumerate(merged):
        if k:
            pos += min(a - merged[k - 1][1], cap)
        gx += [a, b]
        px += [pos, pos + b - a]
        pos += b - a
    compressed = any(a - merged[k - 1][1] > cap for k, (a, _) in enumerate(merged) if k)
    return np.asarray(gx, float), np.asarray(px, float), compressed


def plot_isoform_track(fig, subplot_spec, gtf, rows: pd.DataFrame, title=None, highlight=None,
                       highlight_color="#eda100"):
    """IGV-like models: thick = CDS, thin = UTR, medium = non-coding, chevrons =
    strand, flag = 5' end, introns shortened. Rows: transcript_id, label, color,
    umis, detected, top, gene_id."""
    structures = {}
    for gid in rows["gene_id"].dropna().astype(str).unique():
        structures.update(load_gene_structures(gtf, gid))
    missing = set(rows["transcript_id"]) - set(structures)
    if missing:
        print(f"no GTF structure for: {', '.join(sorted(missing))}")
    rows = rows.loc[rows["transcript_id"].isin(structures)].reset_index(drop=True)
    txs = [structures[t] for t in rows["transcript_id"]]
    gx, px, compressed = _compressed_axis(txs)
    span = px[-1] if px[-1] > 0 else 1.0
    X = lambda g: np.interp(g, gx, px)  # noqa: E731
    plus = txs[0]["strand"] == "+"

    grid = subplot_spec.subgridspec(1, 3, width_ratios=TRACK_WIDTH_RATIOS, wspace=0.0)
    ax_lab, ax, ax_info = (fig.add_subplot(grid[0, k]) for k in range(3))
    n = len(rows)
    for a in (ax_lab, ax, ax_info):
        a.set_ylim(n - 0.5, -0.5)
    for a in (ax_lab, ax_info):
        a.set_xlim(0, 1)
        a.axis("off")

    for r, (row, t) in enumerate(zip(rows.itertuples(index=False), txs)):
        col = row.color
        ex = [(X(a), X(b)) for a, b in t["exons"]]
        ax.plot([ex[0][0], ex[-1][1]], [r, r], color=col, lw=1.0, solid_capstyle="butt", zorder=1)
        for (_, a_end), (b_start, _) in zip(ex[:-1], ex[1:]):
            if b_start - a_end > 0.025 * span:
                ax.plot((a_end + b_start) / 2, r, marker=r"$>$" if plus else r"$<$",
                        ms=5, color=col, zorder=2, markeredgewidth=0)
        h_exon = TRACK_UTR_HEIGHT if t["cds"] else TRACK_NONCODING_HEIGHT
        min_w = 0.0015 * span
        for a, b in ex:
            ax.add_patch(plt.Rectangle((a, r - h_exon / 2), max(b - a, min_w), h_exon,
                                       facecolor=col, edgecolor="none", zorder=3))
        for a, b in t["cds"]:
            xa, xb = X(a), X(b)
            ax.add_patch(plt.Rectangle((xa, r - TRACK_CDS_HEIGHT / 2), max(xb - xa, min_w),
                                       TRACK_CDS_HEIGHT, facecolor=col, edgecolor="none", zorder=4))
        x5 = ex[0][0] if plus else ex[-1][1]
        d = (1 if plus else -1) * 0.012 * span
        ax.plot([x5, x5, x5 + d], [r - TRACK_CDS_HEIGHT / 2, r - 0.42, r - 0.42],
                color=col, lw=1.1, zorder=5, solid_capstyle="butt")
        mane = "MANE_Select" in t["tags"]
        ax_lab.text(0.97, r, ("★ " if mane else "") + str(row.label), ha="right", va="center",
                    fontsize=10, color=TRACK_INK if row.detected else TRACK_MUTED,
                    fontweight="bold" if row.top else "normal")
        ttype = str(t.get("transcript_type", "")).replace("_", " ")
        umi = f"{int(row.umis):,} UMI" if row.detected else "not detected"
        ax_info.text(0.03, r, f"{ttype} · {umi}" if ttype else umi, ha="left", va="center",
                     fontsize=8.5, color=TRACK_MUTED, family="monospace")

    # optional genomic interval(s) to shade, 1-based inclusive (e.g. an AS event)
    for a, b in (highlight or []):
        xa, xb = X(a), X(b)
        ax.axvspan(xa - 0.002 * span, max(xb, xa + 0.004 * span), color=highlight_color, alpha=0.22,
                   lw=0, zorder=0)
    ax.set_xlim(-0.01 * span, 1.01 * span)
    ticks = np.linspace(0, span, TRACK_N_TICKS + 1)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{int(round(np.interp(p, px, gx))):,}" for p in ticks],
                       fontsize=8, color=TRACK_MUTED, family="monospace")
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(TRACK_RULE)
    ax.tick_params(axis="x", color=TRACK_RULE, length=3)
    ax.set_xlabel(f"{txs[0]['chrom']} ({txs[0]['strand']} strand)"
                  + (" · introns shortened; ticks give genomic positions" if compressed else ""),
                  fontsize=9, color=TRACK_MUTED)
    if title:
        ax.set_title(title, fontsize=12, loc="left")
    return ax


# ---------------------------------------------------------------- gene figure
def top_isoforms_for_gene(adata_iso, gene: str, n_top: int = 5) -> dict:
    """Rank a gene's retained isoforms by total raw UMIs."""
    var = adata_iso.var
    if "associated_gene" not in var.columns:
        raise RuntimeError("isoform metadata lacks 'associated_gene'")
    mask = var["associated_gene"].astype(str).eq(gene).to_numpy()
    positions = np.flatnonzero(mask)
    if len(positions) == 0:
        raise KeyError(f"No retained isoforms are annotated to {gene!r}")
    totals = np.asarray(counts_matrix(adata_iso)[:, positions].sum(axis=0)).ravel()
    order = np.argsort(-totals, kind="stable")
    n_show = min(max(int(n_top), 3), 5, len(positions))
    top_pos = positions[order[:n_show]]
    top_ids = pd.Index(adata_iso.var_names[top_pos].astype(str))
    names = (var.loc[top_ids, "transcript_name"].astype(str).to_numpy()
             if "transcript_name" in var.columns else top_ids.to_numpy())
    table = pd.DataFrame({"transcript_id": top_ids, "transcript_name": names,
                          "total_umis": totals[order[:n_show]].astype(np.int64),
                          "color": [isoform_color(k) for k in range(n_show)]})
    if "transcript_type" in var.columns:
        table.insert(2, "transcript_type", var.loc[top_ids, "transcript_type"].astype(str).to_numpy())
    all_ids = pd.Index(adata_iso.var_names[positions].astype(str))
    return {"table": table, "gene_isoforms": all_ids, "gene_totals": totals, "n_show": n_show}


def isoform_track_rows(adata_iso, gtf, top: dict, s: dict) -> pd.DataFrame:
    var = adata_iso.var
    name = (lambda t: str(var.at[t, "transcript_name"])) if "transcript_name" in var.columns \
        else (lambda t: t)
    tbl = top["table"]
    rows = [dict(transcript_id=t, label=name(t), color=isoform_color(k), umis=u, detected=True,
                 top=True, gene_id=str(var.at[t, "gene_id"]))
            for k, (t, u) in enumerate(zip(tbl["transcript_id"], tbl["total_umis"]))]
    if s["TRACK_SHOW_OTHER_RETAINED"]:
        others = (pd.Series(top["gene_totals"], index=top["gene_isoforms"])
                  .drop(tbl["transcript_id"]).sort_values(ascending=False))
        rows += [dict(transcript_id=t, label=name(t), color=TRACK_OTHER_COLOR, umis=u,
                      detected=True, top=False, gene_id=str(var.at[t, "gene_id"]))
                 for t, u in others.head(s["TRACK_MAX_OTHER_ROWS"]).items()]
    rows = pd.DataFrame(rows)
    if s["TRACK_SHOW_UNDETECTED"]:
        have = set(top["gene_isoforms"])
        for gid in rows["gene_id"].unique():
            for tid, t in load_gene_structures(gtf, gid).items():
                if tid not in have:
                    rows.loc[len(rows)] = dict(transcript_id=tid, label=t["transcript_name"],
                                               color=TRACK_UNDETECTED_COLOR, umis=0,
                                               detected=False, top=False, gene_id=gid)
    return rows


def plot_gene_isoform_figure(adata_gene, adata_iso, gene: str, gtf=None, sample: str = "",
                             settings: Optional[dict] = None):
    """Row 1: gene-UMAP cell types, gene expression, isoform-UMAP clusters.
    Row 2: top 3-5 isoforms on the isoform UMAP. Row 3: transcript models.
    Returns (fig, top_isoform_table)."""
    s = {**SETTINGS, **(settings or {})}
    gene_names = pd.Index((adata_gene.raw.var_names if adata_gene.raw is not None
                           else adata_gene.var_names).astype(str))
    if gene not in gene_names:
        raise KeyError(f"{gene!r} is not in the gene matrix")
    top = top_isoforms_for_gene(adata_iso, gene, s["N_TOP_ISOFORMS"])
    n_show = top["n_show"]
    show_track = bool(s["SHOW_ISOFORM_TRACK"] and gtf)
    rows = isoform_track_rows(adata_iso, gtf, top, s) if show_track else None

    width = 4.2 * max(n_show, 3)
    th = (0.9 + s["TRACK_ROW_HEIGHT_IN"] * len(rows)) if show_track else 0
    fig = plt.figure(figsize=(width, 8.8 + th), constrained_layout=True)
    outer = (fig.add_gridspec(3, 1, height_ratios=[4.4, 4.4, th]) if show_track
             else fig.add_gridspec(2, 1, height_ratios=[1, 1]))
    top_axes = [fig.add_subplot(outer[0].subgridspec(1, 3)[0, k]) for k in range(3)]
    bottom_grid = outer[1].subgridspec(1, n_show)
    bottom_axes = [fig.add_subplot(bottom_grid[0, k]) for k in range(n_show)]

    ps = s["OVERVIEW_POINT_SIZE"]
    sc.pl.umap(adata_gene, color=s["CELLTYPE_KEY"], ax=top_axes[0], show=False, size=ps,
               title=f"{sample} · gene UMAP · cell type", frameon=False)
    sc.pl.umap(adata_gene, color=gene, ax=top_axes[1], show=False,
               layer=_layer_for(s["GENE_UMAP_EXPRESSION"], adata_gene, "gene"), use_raw=False,
               cmap="Reds", sort_order=True, size=ps, title=f"{sample} · gene UMAP · {gene}",
               frameon=False)
    sc.pl.umap(adata_iso, color=s["CLUSTER_KEY"], ax=top_axes[2], show=False, size=ps,
               title=f"{sample} · isoform UMAP · {s['CLUSTER_KEY']}", frameon=False)
    for ax in top_axes:
        square_umap_axis(ax)

    layer = _layer_for(s["ISOFORM_UMAP_EXPRESSION"], adata_iso, "isoform")
    tbl = top["table"]
    for k, (ax, tid, tname) in enumerate(zip(bottom_axes, tbl["transcript_id"], tbl["transcript_name"])):
        label = tid if tname in {"nan", "None", tid} else f"{tname}\n{tid}"
        color = isoform_color(k)
        cmap = (isoform_cmap(color, tid) if str(s["ISOFORM_UMAP_COLOR_MODE"]).lower() == "isoform"
                else s["ISOFORM_UMAP_COLOR_MODE"])
        sc.pl.umap(adata_iso, color=tid, ax=ax, show=False, layer=layer, use_raw=False, cmap=cmap,
                   sort_order=True, size=s["ISOFORM_POINT_SIZE"], title=label, frameon=False)
        ax.title.set_color(color)
        square_umap_axis(ax)

    if show_track:
        plot_isoform_track(fig, outer[2], gtf, rows,
                           title=f"{gene} isoform structures · {s['GTF_LABEL']}")
    fig.suptitle(f"{sample} · {gene}: gene and isoform expression", fontsize=16)
    return fig, tbl


# ---------------------------------------------------------------- events
def analyzer_events_for_gene(analyzer, gene: str) -> pd.DataFrame:
    """All measurable analyzer events for one gene, with has_cell_psi /
    is_differential flags and the differential metrics."""
    gu = str(gene).upper()
    frames = []
    for et, df in analyzer.events.items():
        if "gene_name" not in df.columns or not len(df):
            continue
        sel = df.loc[df["gene_name"].astype(str).str.upper().eq(gu)].copy()
        if len(sel):
            sel["event_type"] = et
            frames.append(sel)
    if not frames:
        return pd.DataFrame(columns=["event_id", "event_type", "gene_name",
                                     "has_cell_psi", "is_differential"])
    res = pd.concat(frames, ignore_index=True, sort=False)
    diff = analyzer.diff_events.drop_duplicates("event_id").copy() \
        if len(analyzer.diff_events) else pd.DataFrame(columns=["event_id"])
    res["has_cell_psi"] = res["event_id"].astype(str).isin(set(analyzer.psi_matrix.index.astype(str)))
    res["is_differential"] = res["event_id"].astype(str).isin(set(diff["event_id"].astype(str)))
    metrics = ["event_id"] + [c for c in ("delta_psi", "max_cluster", "max_psi", "max_n_cells",
                                          "min_cluster", "min_psi", "min_n_cells", "n_clusters")
                              if c in diff.columns and c not in res.columns]
    if len(metrics) > 1:
        res = res.merge(diff[metrics], on="event_id", how="left", validate="one_to_one")
    sort = [c for c in ("is_differential", "has_cell_psi", "event_type", "total_umis") if c in res.columns]
    return res.sort_values(sort, ascending=[False, False, True, False][:len(sort)]).reset_index(drop=True)


def pick_event(gene_events: pd.DataFrame, event_to_plot=None) -> Optional[str]:
    if event_to_plot:
        ev = str(event_to_plot)
        if ev not in set(gene_events["event_id"].astype(str)):
            raise ValueError(f"EVENT_TO_PLOT={ev!r} is not an event of this gene")
        return ev
    for mask in (gene_events["has_cell_psi"] & gene_events["is_differential"],
                 gene_events["has_cell_psi"]):
        cand = gene_events.loc[mask, "event_id"]
        if len(cand):
            return str(cand.iloc[0])
    return None


# ---------------------------------------------------------------- cross-sample
def cross_sample_differential(diff_tables: Dict[str, pd.DataFrame], event_type=None,
                              min_samples: int = 2):
    """Gene-level overlap of differential events across samples.

    Returns (presence, jaccard, recurrent): gene x sample boolean table,
    sample x sample Jaccard of differential genes, and genes differential in
    >= min_samples samples (with the events and max dPSI per sample)."""
    sets, best = {}, {}
    for s, df in diff_tables.items():
        if df is None or not len(df):
            sets[s] = set()
            continue
        d = df if event_type is None else df[df["event_type"] == event_type]
        sets[s] = set(d["gene_name"].astype(str))
        best[s] = d.groupby("gene_name")["delta_psi"].max()
    samples = list(sets)
    genes = sorted(set().union(*sets.values())) if sets else []
    presence = pd.DataFrame({s: [g in sets[s] for g in genes] for s in samples}, index=genes)
    jac = pd.DataFrame(index=samples, columns=samples, dtype=float)
    for a in samples:
        for b in samples:
            u = sets[a] | sets[b]
            jac.loc[a, b] = len(sets[a] & sets[b]) / len(u) if u else np.nan
    rec = presence.sum(axis=1).rename("n_samples").to_frame()
    for s in samples:
        rec[f"max_dpsi_{s}"] = best[s].reindex(rec.index) if s in best else np.nan
    rec = rec[rec["n_samples"] >= min_samples].sort_values("n_samples", ascending=False)
    return presence, jac, rec


def plot_jaccard(jac: pd.DataFrame, title: str = ""):
    n = len(jac)
    fig, ax = plt.subplots(figsize=(1.0 + 0.55 * n, 0.6 + 0.5 * n))
    im = ax.imshow(jac.to_numpy(dtype=float), cmap="Blues", vmin=0, vmax=max(0.05, np.nanmax(
        jac.to_numpy(dtype=float)[~np.eye(n, dtype=bool)]) if n > 1 else 1))
    ax.set_xticks(range(n)); ax.set_xticklabels(jac.columns, rotation=60, ha="right")
    ax.set_yticks(range(n)); ax.set_yticklabels(jac.index)
    for a in range(n):
        for b in range(n):
            v = jac.iat[a, b]
            if a != b and np.isfinite(v):
                ax.text(b, a, f"{v:.2f}", ha="center", va="center", fontsize=7)
    fig.colorbar(im, ax=ax, shrink=0.7, label="Jaccard (differential genes)")
    ax.set_title(title)
    fig.tight_layout()
    return fig
