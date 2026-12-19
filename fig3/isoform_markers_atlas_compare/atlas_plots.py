"""
atlas_plots.py
==============
Figures on the common (multi-sample) embedding built by atlas_core.py.

* plot_gene_atlas      gene expression on the gene embedding, top isoforms (one colour
                       each) on the isoform embedding, isoform usage per sample, and
                       the GENCODE structures of those isoforms
* plot_isoform_facets  one isoform split by developmental group or by sample
* plot_event_atlas     per-cell PSI of an AS event on the common embedding, PSI per
                       sample and per group x cell type, and the event on the structures
* plot_overview        embedding coloured by group / sample / cell type / cluster

All scatter panels draw every cell first as a faint background, then the cells that
carry signal on top, so low-expressed isoforms are not drowned out. Scatter points are
rasterised; text and lines stay vector (pdf.fonttype 42 -> editable in Illustrator).
"""
from __future__ import annotations

from typing import Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import gencode_as_plots as gp

# ============================== CONFIG ======================================
SETTINGS = {
    "EMBEDDING": "integrated",          # "integrated" | "unintegrated"
    "N_TOP_ISOFORMS": 5,                # 3-5
    "EXPRESSION": "log_normalized",     # "log_normalized" | "raw_counts"
    "POINT_SCALE": 1.0,                 # multiplies the automatic point size (120000 / n_cells)
    "BG_COLOR": "#cfd4d8",
    "BG_ALPHA": 0.18,                   # background (non-expressing) cells
    "FG_ALPHA": 0.9,
    "VMAX_QUANTILE": 0.99,              # colour scale caps at this quantile of expressing cells
    "PANEL_IN": 3.6,                    # inches per square UMAP panel
    "MIN_EVENT_UMIS_CELL": 2,           # cell gets a PSI value with >= this many event UMIs
    "MIN_CELLS_GROUP_CT": 20,           # group x cell type PSI shown with >= this many measured cells
    "SHOW_ISOFORM_TRACK": True,
    "TRACK_SHOW_OTHER_RETAINED": True,
    "TRACK_MAX_OTHER_ROWS": 5,
    "TRACK_SHOW_UNDETECTED": False,
    "TRACK_ROW_HEIGHT_IN": 0.32,
    "GTF_LABEL": "GENCODE v49",
}
GROUP_ORDER = ["early", "intermediate", "adult"]
GROUP_COLORS = {"early": "#86b6ef", "intermediate": "#2a78d6", "adult": "#104281", "unknown": "#a7adb2"}
INC_COLOR, EXC_COLOR = "#2a78d6", "#eb6834"     # inclusion / exclusion forms
CT_PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6",
              "#e34948", "#7f8c99", "#a05195", "#00a5b5", "#c2a300", "#5c3c1e", "#9ec5f4"]
# ============================================================================

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"
INK, MUTED = "#16202a", "#5a6670"


def S(settings=None):
    return {**SETTINGS, **(settings or {})}


# ------------------------------------------------------------------ data access
def coords(adata, embedding):
    key = f"X_umap_{embedding}"
    if key not in adata.obsm:
        raise KeyError(f"{key} not in the atlas (embeddings: {[k for k in adata.obsm if k.startswith('X_umap')]})")
    return np.asarray(adata.obsm[key])


def feature_values(adata, feature, mode):
    if feature not in adata.var_names:
        raise KeyError(f"{feature!r} not in the atlas")
    j = adata.var_names.get_loc(feature)
    X = adata.layers["counts"] if str(mode).lower() == "raw_counts" else adata.X
    col = X[:, j]
    return np.asarray(col.todense()).ravel() if hasattr(col, "todense") else np.asarray(col).ravel()


def counts_cols(adata, features):
    idx = [adata.var_names.get_loc(f) for f in features]
    M = adata.layers["counts"][:, idx]
    return np.asarray(M.todense()) if hasattr(M, "todense") else np.asarray(M)


def tint_cmap(color, name="tint"):
    """Pale tint -> full colour, so even low expressers read as the isoform's hue."""
    c = np.array(to_rgb(color))
    return LinearSegmentedColormap.from_list(name, [0.22 * c + 0.78, c])


def point_size(n, s):
    return max(0.6, 120000 / max(n, 1)) * s["POINT_SCALE"]


def square(ax):
    ax.set_box_aspect(1)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    return ax


# ------------------------------------------------------------------ scatter primitives
def scatter_values(ax, xy, values, color=None, cmap=None, title=None, s=None, colorbar=True,
                   vmin=0.0, vmax=None, mask=None):
    """Background = every cell (faint). Foreground = cells with value > 0 (or `mask`),
    coloured, highest on top."""
    s = S(s)
    n = len(xy)
    ps = point_size(n, s)
    ax.scatter(xy[:, 0], xy[:, 1], s=ps * 0.8, c=s["BG_COLOR"], alpha=s["BG_ALPHA"],
               linewidths=0, rasterized=True, zorder=1)
    on = (values > 0) if mask is None else mask
    sc_ = None
    if on.any():
        v = values[on]
        order = np.argsort(v, kind="stable")
        vmax_ = vmax if vmax is not None else max(np.quantile(v, s["VMAX_QUANTILE"]), 1e-9)
        cm = cmap if cmap is not None else tint_cmap(color or INC_COLOR)
        sc_ = ax.scatter(xy[on][order, 0], xy[on][order, 1], c=v[order], cmap=cm, vmin=vmin, vmax=vmax_,
                         s=ps, alpha=s["FG_ALPHA"], linewidths=0, rasterized=True, zorder=2)
        if colorbar:
            cb = plt.colorbar(sc_, ax=ax, fraction=0.04, pad=0.01)
            cb.outline.set_visible(False)
            cb.ax.tick_params(labelsize=7, length=2)
    if title:
        ax.set_title(title, fontsize=10, color=color if color else INK)
    ax.text(0.01, 0.01, f"{int(on.sum()):,} / {n:,} cells", transform=ax.transAxes, fontsize=7,
            color=MUTED, va="bottom")
    return square(ax), sc_


def scatter_categories(ax, xy, labels, palette: dict, order=None, title=None, s=None, legend=True,
                       legend_cols=1, alpha=0.7):
    s = S(s)
    labels = np.asarray(labels).astype(str)
    order = order or sorted(pd.unique(labels))
    ps = point_size(len(xy), s)
    rng = np.random.default_rng(0)
    perm = rng.permutation(len(xy))        # random draw order: no group hides another
    cols = np.array([palette.get(l, "#a7adb2") for l in labels])
    ax.scatter(xy[perm, 0], xy[perm, 1], c=cols[perm], s=ps, alpha=alpha, linewidths=0, rasterized=True)
    if legend:
        h = [Line2D([0], [0], marker="o", ls="", ms=5, mfc=palette.get(l, "#a7adb2"), mec="none", label=l)
             for l in order if l in set(labels)]
        ax.legend(handles=h, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=7,
                  ncol=legend_cols, handletextpad=0.2, borderaxespad=0.2)
    if title:
        ax.set_title(title, fontsize=10)
    return square(ax)


def palettes(adata):
    obs = adata.obs
    samples = (obs[["sample", "week_true", "week"]].drop_duplicates("sample")
               .sort_values(["week_true", "week"], na_position="last")["sample"].tolist())
    # samples ordered by week, coloured along a blue ramp (light = young, dark = old)
    ramp = LinearSegmentedColormap.from_list("wk", ["#9ec5f4", "#2a78d6", "#0d366b"])
    wk = obs.drop_duplicates("sample").set_index("sample")["week_true"].reindex(samples)
    wk = wk.fillna(obs.drop_duplicates("sample").set_index("sample")["week"].reindex(samples))
    lo, hi = np.nanmin(wk), np.nanmax(wk)
    spal = {s_: matplotlib_hex(ramp((w - lo) / (hi - lo or 1))) for s_, w in wk.items()}
    cts = obs["cell_type"].value_counts().index.tolist()
    ctpal = {c: CT_PALETTE[k % len(CT_PALETTE)] for k, c in enumerate(cts)}
    return {"sample": spal, "sample_order": samples, "group": GROUP_COLORS, "cell_type": ctpal, "ct_order": cts}


def matplotlib_hex(rgba):
    from matplotlib.colors import to_hex
    return to_hex(rgba)


def cluster_palette(labels):
    u = sorted(pd.unique(np.asarray(labels).astype(str)), key=lambda x: (len(x), x))
    import matplotlib
    cm = matplotlib.colormaps["tab20"]
    return {c: matplotlib_hex(cm(k % 20)) for k, c in enumerate(u)}, u


# ------------------------------------------------------------------ overview
def plot_overview(gene_ad, iso_ad, embedding="integrated", settings=None):
    s = S(settings)
    P = palettes(gene_ad)
    fig, axes = plt.subplots(2, 4, figsize=(4 * s["PANEL_IN"] + 4, 2 * s["PANEL_IN"]), constrained_layout=True)
    for r, (ad, lab) in enumerate(((gene_ad, "gene"), (iso_ad, "isoform"))):
        xy = coords(ad, embedding)
        scatter_categories(axes[r, 0], xy, ad.obs["group"], P["group"], GROUP_ORDER, f"{lab} · group", s)
        scatter_categories(axes[r, 1], xy, ad.obs["sample"], P["sample"], P["sample_order"], f"{lab} · sample", s)
        scatter_categories(axes[r, 2], xy, ad.obs["cell_type"], P["cell_type"], P["ct_order"], f"{lab} · cell type", s)
        key = f"leiden_{embedding}"
        if key in ad.obs:
            pal, order = cluster_palette(ad.obs[key])
            scatter_categories(axes[r, 3], xy, ad.obs[key], pal, order, f"{lab} · Leiden ({embedding})", s,
                               legend_cols=2)
        else:
            axes[r, 3].axis("off")
    fig.suptitle(f"Common embedding · {embedding} · {gene_ad.n_obs:,} cells from "
                 f"{gene_ad.obs['sample'].nunique()} samples", fontsize=13)
    return fig


def cluster_composition(adata, embedding="integrated", by="sample"):
    """Fraction of each integrated cluster coming from each sample (or group)."""
    key = f"leiden_{embedding}"
    t = pd.crosstab(adata.obs[key], adata.obs[by], normalize="index")
    return t.loc[sorted(t.index, key=lambda x: int(x))]


def plot_cluster_composition(adata, embedding="integrated", by="sample"):
    P = palettes(adata)
    t = cluster_composition(adata, embedding, by)
    order = P["sample_order"] if by == "sample" else [g for g in GROUP_ORDER if g in t.columns]
    t = t[[c for c in order if c in t.columns]]
    pal = P["sample"] if by == "sample" else P["group"]
    fig, ax = plt.subplots(figsize=(max(6, 0.32 * len(t) + 2), 3.2), constrained_layout=True)
    bottom = np.zeros(len(t))
    for c in t.columns:
        ax.bar(range(len(t)), t[c], bottom=bottom, color=pal.get(c, "#a7adb2"), width=0.8,
               edgecolor="white", linewidth=0.5, label=c)
        bottom += t[c].to_numpy()
    ax.set_xticks(range(len(t))); ax.set_xticklabels(t.index, fontsize=8)
    ax.set_xlabel(f"Leiden cluster ({embedding}, {adata.uns.get('atlas', {}).get('tag', '')})", fontsize=9)
    ax.set_ylabel(f"fraction of cells by {by}", fontsize=9)
    ax.set_ylim(0, 1)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, fontsize=7, bbox_to_anchor=(1.0, 1.0), loc="upper left")
    return fig


# ------------------------------------------------------------------ gene / isoform figure
def top_isoforms(iso_ad, gene, n, include=()):
    """Most abundant isoforms of `gene` (atlas-wide UMIs); isoforms in `include`
    (e.g. the reproducibility hits) are always kept, replacing the least abundant."""
    var = iso_ad.var
    if "associated_gene" not in var.columns:
        raise RuntimeError("atlas isoform var lacks 'associated_gene'")
    ids = var.index[var["associated_gene"].astype(str) == gene]
    if not len(ids):
        raise KeyError(f"no atlas isoforms annotated to {gene!r}")
    tot = pd.Series(counts_cols(iso_ad, ids).sum(0), index=ids)
    ranked = list(tot.sort_values(ascending=False, kind="stable").index)
    n = min(max(int(n), 3), 5, len(ids))
    forced = [t for t in include if t in tot.index]
    top = forced + [t for t in ranked if t not in forced]
    top = sorted(top[:max(n, len(forced))], key=lambda t: -tot[t])
    return top, [t for t in ranked if t not in top], tot


def usage_by_sample(iso_ad, iso_ids, other_ids):
    """Isoform usage per sample (UMIs of each top isoform / all gene UMIs in the atlas)."""
    feats = list(iso_ids) + list(other_ids)
    M = counts_cols(iso_ad, feats)
    df = pd.DataFrame(M, columns=feats)
    df["sample"] = iso_ad.obs["sample"].to_numpy()
    agg = df.groupby("sample").sum()
    tot = agg.sum(1)
    u = agg[list(iso_ids)].div(tot.replace(0, np.nan), axis=0)
    u["other"] = agg[list(other_ids)].sum(1) / tot.replace(0, np.nan) if len(other_ids) else 0.0
    return u, tot


def _usage_panel(ax, iso_ad, top, others, names, P):
    u, tot = usage_by_sample(iso_ad, top, others)
    order = [x for x in P["sample_order"] if x in u.index]
    u, tot = u.loc[order], tot.loc[order]
    x = np.arange(len(order)); bottom = np.zeros(len(order))
    for k, t in enumerate(top):
        ax.bar(x, u[t].fillna(0), bottom=bottom, color=gp.isoform_color(k), width=0.78,
               edgecolor="white", linewidth=0.6, label=names[t])
        bottom += u[t].fillna(0).to_numpy()
    if len(others):
        ax.bar(x, u["other"].fillna(0), bottom=bottom, color=gp.TRACK_OTHER_COLOR, width=0.78,
               edgecolor="white", linewidth=0.6, label="other isoforms")
    grp = iso_ad.obs.drop_duplicates("sample").set_index("sample")["group"].reindex(order)
    for i, (smp, g) in enumerate(grp.items()):
        ax.add_patch(plt.Rectangle((i - 0.39, 1.02), 0.78, 0.035, color=GROUP_COLORS.get(g, "#a7adb2"),
                                   clip_on=False, transform=ax.get_xaxis_transform()))
        ax.text(i, -0.03, f"{int(tot[smp]):,}", ha="center", va="top", fontsize=6.5, color=MUTED,
                transform=ax.get_xaxis_transform())
    ax.set_xticks(x); ax.set_xticklabels(order, fontsize=8, rotation=0)
    ax.tick_params(axis="x", pad=12, length=0)
    ax.set_ylim(0, 1); ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_ylabel("isoform usage", fontsize=9)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    hand = [Patch(color=GROUP_COLORS[g], label=g) for g in GROUP_ORDER if g in set(grp)]
    leg1 = ax.legend(frameon=False, fontsize=7.5, bbox_to_anchor=(1.0, 1.0), loc="upper left")
    ax.add_artist(leg1)
    ax.legend(handles=hand, frameon=False, fontsize=7.5, bbox_to_anchor=(1.0, 0.25), loc="upper left",
              title="group (top strip)", title_fontsize=7.5)
    ax.set_title("isoform usage per sample (ordered by week; number = gene UMIs in the atlas cells)",
                 fontsize=9, loc="left", color=MUTED, pad=14)


def _track_rows(iso_ad, gtf, top, others, tot, s, colors=None):
    var = iso_ad.var
    name = lambda t: str(var.at[t, "transcript_name"]) if "transcript_name" in var.columns else t  # noqa: E731
    rows = [dict(transcript_id=t, label=name(t), color=(colors or {}).get(t, gp.isoform_color(k)),
                 umis=float(tot[t]), detected=True, top=True, gene_id=str(var.at[t, "gene_id"]))
            for k, t in enumerate(top)]
    if s["TRACK_SHOW_OTHER_RETAINED"]:
        for t in pd.Series(tot).drop(top, errors="ignore").sort_values(ascending=False).head(s["TRACK_MAX_OTHER_ROWS"]).index:
            if t in others:
                rows.append(dict(transcript_id=t, label=name(t), color=gp.TRACK_OTHER_COLOR, umis=float(tot[t]),
                                 detected=True, top=False, gene_id=str(var.at[t, "gene_id"])))
    rows = pd.DataFrame(rows)
    if s["TRACK_SHOW_UNDETECTED"]:
        have = set(var.index)
        for gid in rows["gene_id"].unique():
            for tid, t in gp.load_gene_structures(gtf, gid).items():
                if tid not in have:
                    rows.loc[len(rows)] = dict(transcript_id=tid, label=t["transcript_name"],
                                               color=gp.TRACK_UNDETECTED_COLOR, umis=0, detected=False,
                                               top=False, gene_id=gid)
    return rows


def plot_gene_atlas(gene_ad, iso_ad, gene, gtf=None, embedding=None, settings=None, title_extra="",
                    include=(), notes=None):
    """Row 1: gene embedding by group, by cell type, gene expression; isoform embedding by
    cell type. Row 2: top isoforms on the isoform embedding, one colour each. Row 3: usage per
    sample. Row 4: GENCODE structures. Returns (fig, table)."""
    s = S(settings)
    emb = embedding or s["EMBEDDING"]
    P = palettes(gene_ad)
    top, others, tot = top_isoforms(iso_ad, gene, s["N_TOP_ISOFORMS"], include)
    notes = notes or {}
    names = {t: (str(iso_ad.var.at[t, "transcript_name"]) if "transcript_name" in iso_ad.var else t)
             for t in list(top) + list(others)}
    n_top = len(top)
    rows = _track_rows(iso_ad, gtf, top, others, tot, s) if (s["SHOW_ISOFORM_TRACK"] and gtf) else None
    pin = s["PANEL_IN"]
    th = (0.9 + s["TRACK_ROW_HEIGHT_IN"] * len(rows)) if rows is not None else 0
    ncol = max(4, n_top)
    fig = plt.figure(figsize=(pin * ncol + 1.5, pin * 2 + 2.6 + th), constrained_layout=True)
    hr = [pin, pin, 2.4] + ([th] if th else [])
    outer = fig.add_gridspec(len(hr), 1, height_ratios=hr)
    r1 = outer[0].subgridspec(1, 4)
    r2 = outer[1].subgridspec(1, n_top)
    gxy, ixy = coords(gene_ad, emb), coords(iso_ad, emb)
    scatter_categories(fig.add_subplot(r1[0, 0]), gxy, gene_ad.obs["group"], P["group"], GROUP_ORDER,
                       "gene embedding · group", s)
    scatter_categories(fig.add_subplot(r1[0, 1]), gxy, gene_ad.obs["cell_type"], P["cell_type"], P["ct_order"],
                       "gene embedding · cell type", s)
    if gene in gene_ad.var_names:
        scatter_values(fig.add_subplot(r1[0, 2]), gxy, feature_values(gene_ad, gene, s["EXPRESSION"]),
                       color="#c0392b", cmap=tint_cmap("#b3261e"), title=f"gene embedding · {gene}", s=s)
    else:
        a = fig.add_subplot(r1[0, 2]); a.axis("off"); a.text(0.5, 0.5, f"{gene} not in gene matrix", ha="center")
    scatter_categories(fig.add_subplot(r1[0, 3]), ixy, iso_ad.obs["cell_type"], P["cell_type"], P["ct_order"],
                       "isoform embedding · cell type", s, legend=False)
    table = []
    for k, t in enumerate(top):
        col = gp.isoform_color(k)
        lab = names[t] if names[t] not in ("nan", "None", t) else t
        scatter_values(fig.add_subplot(r2[0, k]), ixy, feature_values(iso_ad, t, s["EXPRESSION"]), color=col,
                       title=f"{lab}\n{t}" + (f"\n{notes[t]}" if t in notes else ""), s=s)
        table.append({"transcript_id": t, "transcript_name": lab, "color": col, "total_umis": int(tot[t]),
                      "transcript_type": str(iso_ad.var.at[t, "transcript_type"]) if "transcript_type" in iso_ad.var else ""})
    _usage_panel(fig.add_subplot(outer[2]), iso_ad, top, others, names, P)
    if rows is not None:
        gp.plot_isoform_track(fig, outer[3], gtf, rows, title=f"{gene} isoform structures · {s['GTF_LABEL']}")
    fig.suptitle(f"{gene} · {emb} embedding · {gene_ad.obs['sample'].nunique()} samples" + title_extra,
                 fontsize=14)
    return fig, pd.DataFrame(table)


def plot_isoform_facets(iso_ad, transcript_id, by="group", embedding=None, settings=None, color=None):
    """One panel per group (or sample): that group's cells coloured by the isoform, every
    other cell as background. Shared colour scale across panels."""
    s = S(settings)
    emb = embedding or s["EMBEDDING"]
    P = palettes(iso_ad)
    xy = coords(iso_ad, emb)
    v = feature_values(iso_ad, transcript_id, s["EXPRESSION"])
    labels = iso_ad.obs[by].astype(str).to_numpy()
    order = [g for g in GROUP_ORDER if g in set(labels)] if by == "group" else \
        [x for x in P["sample_order"] if x in set(labels)]
    vmax = max(np.quantile(v[v > 0], s["VMAX_QUANTILE"]), 1e-9) if (v > 0).any() else 1
    ncol = min(len(order), 7 if by == "sample" else 3)
    nrow = int(np.ceil(len(order) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(ncol * s["PANEL_IN"] * 0.85, nrow * s["PANEL_IN"] * 0.85),
                             constrained_layout=True, squeeze=False)
    col = color or gp.isoform_color(0)
    name = str(iso_ad.var.at[transcript_id, "transcript_name"]) if "transcript_name" in iso_ad.var else transcript_id
    for ax, g in zip(axes.ravel(), order):
        m = labels == g
        frac = (v[m] > 0).mean()
        scatter_values(ax, xy, np.where(m, v, 0), color=col, s=s, vmax=vmax, colorbar=False,
                       title=f"{g} · {frac:.0%} of {int(m.sum()):,} cells")
    for ax in axes.ravel()[len(order):]:
        ax.axis("off")
    fig.suptitle(f"{name} ({transcript_id}) · by {by} · {emb} isoform embedding", fontsize=12)
    return fig


# ------------------------------------------------------------------ AS events
def event_region(ev):
    """Event region(s) in 1-based genomic coordinates for highlighting."""
    st = ev["standard_type"]
    g = lambda c: int(float(ev[c]))  # noqa: E731
    if st == "SE":
        return [(g("skipped_exon_start") + 1, g("skipped_exon_end"))]
    if st == "MXE":
        return [(g("exon1_start") + 1, g("exon1_end")), (g("exon2_start") + 1, g("exon2_end"))]
    if st == "A3SS":       # detector A5SS: varying exon 5' end
        a, b = sorted([g("proximal_5prime"), g("distal_5prime")])
    else:                  # A5SS = detector A3SS: varying exon 3' end
        a, b = sorted([g("proximal_3prime"), g("distal_3prime")])
    return [(a + 1, max(b, a + 1))]


def event_label(ev):
    st = ev["standard_type"]
    long = {"SE": "cassette exon", "MXE": "mutually exclusive exons", "A3SS": "alternative acceptor",
            "A5SS": "alternative donor"}[st]
    r = event_region(ev)
    loc = f"{ev['chrom']}:{r[0][0]:,}-{r[-1][1]:,}"
    return f"{ev['gene_name']} · {long} · {loc} ({ev['strand']})"


def _split(v):
    return [t for t in str(v).split(",") if t and t.lower() not in ("nan", "none")]


def cell_psi(iso_ad, ev):
    inc = [t for t in _split(ev["inc_clean"]) if t in iso_ad.var_names]
    exc = [t for t in _split(ev["exc_clean"]) if t in iso_ad.var_names]
    if not inc or not exc:
        raise KeyError("no inclusion or no exclusion isoform of this event in the atlas "
                       "(gene not expressed, or isoforms below MIN_CELLS_ISOFORM)")
    I = counts_cols(iso_ad, inc).sum(1)
    E = counts_cols(iso_ad, exc).sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        psi = I / (I + E)
    return inc, exc, I, E, psi


def plot_event_atlas(gene_ad, iso_ad, ev, gtf=None, embedding=None, settings=None, stats: Optional[dict] = None):
    """Row 1: per-cell PSI, inclusion UMIs, exclusion UMIs (isoform embedding) and gene
    expression (gene embedding). Row 2: pseudobulk PSI per sample and mean PSI per group x
    cell type. Row 3: inclusion (blue) and exclusion (orange) forms with the event shaded."""
    s = S(settings)
    emb = embedding or s["EMBEDDING"]
    P = palettes(iso_ad)
    inc, exc, I, E, psi = cell_psi(iso_ad, ev)
    pin = s["PANEL_IN"]
    n_tr = min(len(inc), 6) + min(len(exc), 6)
    th = (0.9 + s["TRACK_ROW_HEIGHT_IN"] * n_tr) if (s["SHOW_ISOFORM_TRACK"] and gtf) else 0
    fig = plt.figure(figsize=(pin * 4 + 2, pin + 3.2 + th), constrained_layout=True)
    hr = [pin, 3.0] + ([th] if th else [])
    outer = fig.add_gridspec(len(hr), 1, height_ratios=hr)
    r1 = outer[0].subgridspec(1, 4)
    ixy, gxy = coords(iso_ad, emb), coords(gene_ad, emb)
    meas = (I + E) >= s["MIN_EVENT_UMIS_CELL"]
    psi_cmap = LinearSegmentedColormap.from_list("psi", [EXC_COLOR, "#e9e6e1", INC_COLOR])
    scatter_values(fig.add_subplot(r1[0, 0]), ixy, np.nan_to_num(psi), cmap=psi_cmap, vmin=0, vmax=1, mask=meas,
                   title=f"PSI (cells with ≥ {s['MIN_EVENT_UMIS_CELL']} event UMIs)", s=s)
    scatter_values(fig.add_subplot(r1[0, 1]), ixy, I.astype(float), color=INC_COLOR,
                   title="inclusion UMIs", s=s)
    scatter_values(fig.add_subplot(r1[0, 2]), ixy, E.astype(float), color=EXC_COLOR,
                   title="exclusion UMIs", s=s)
    g = ev["gene_name"]
    if g in gene_ad.var_names:
        scatter_values(fig.add_subplot(r1[0, 3]), gxy, feature_values(gene_ad, g, s["EXPRESSION"]),
                       cmap=tint_cmap("#b3261e"), color=INK, title=f"gene embedding · {g}", s=s)
    else:
        fig.add_subplot(r1[0, 3]).axis("off")

    # pseudobulk PSI per sample and group x cell type
    r2 = outer[1].subgridspec(1, 2, width_ratios=[1.25, 1])
    ax = fig.add_subplot(r2[0, 0])
    df = pd.DataFrame({"sample": iso_ad.obs["sample"].to_numpy(), "group": iso_ad.obs["group"].to_numpy(),
                       "ct": iso_ad.obs["cell_type"].to_numpy(), "I": I, "E": E})
    pb = df.groupby("sample")[["I", "E"]].sum()
    order = [x for x in P["sample_order"] if x in pb.index]
    pb = pb.loc[order]
    ps = pb["I"] / (pb["I"] + pb["E"]).replace(0, np.nan)
    grp = df.drop_duplicates("sample").set_index("sample")["group"].reindex(order)
    for i, (smp, v) in enumerate(ps.items()):
        tot = pb.loc[smp].sum()
        ax.scatter(i, v, s=18 + 60 * np.sqrt(tot / max(pb.sum(1).max(), 1)), color=GROUP_COLORS.get(grp[smp], "#a7adb2"),
                   edgecolor="white", linewidth=1, zorder=3)
        ax.text(i, 0.015, f"{int(tot):,}", ha="center", va="bottom", fontsize=6.5, color=MUTED,
                transform=ax.get_xaxis_transform())
    for gname in GROUP_ORDER:
        m = (grp == gname).to_numpy()
        if m.any():
            ax.hlines(np.nanmean(ps[m]), np.flatnonzero(m).min() - 0.3, np.flatnonzero(m).max() + 0.3,
                      color=GROUP_COLORS[gname], lw=2, alpha=0.6, zorder=2)
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order, fontsize=8)
    ax.tick_params(axis="x", length=0)
    ax.set_ylim(-0.08, 1.02); ax.set_ylabel("pseudobulk PSI", fontsize=9)
    ax.grid(axis="y", color="#e6e9eb", lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_title("pseudobulk PSI per sample (dot size and number = event UMIs; line = group mean)",
                 fontsize=9, loc="left", color=MUTED)

    ax2 = fig.add_subplot(r2[0, 1])
    dm = df[(df["I"] + df["E"]) >= s["MIN_EVENT_UMIS_CELL"]].copy()
    dm["psi"] = dm["I"] / (dm["I"] + dm["E"])
    agg = dm.groupby(["ct", "group"]).agg(psi=("psi", "mean"), n=("psi", "size")).reset_index()
    agg = agg[agg["n"] >= s["MIN_CELLS_GROUP_CT"]]
    cts = [c for c in P["ct_order"] if c in set(agg["ct"])]
    gs = [g_ for g_ in GROUP_ORDER if g_ in set(agg["group"])]
    for _, r in agg.iterrows():
        if r["ct"] in cts and r["group"] in gs:
            x, y = gs.index(r["group"]), cts.index(r["ct"])
            ax2.scatter(x, y, s=20 + 120 * np.sqrt(r["n"] / max(agg["n"].max(), 1)), c=[r["psi"]], cmap=psi_cmap,
                        vmin=0, vmax=1, edgecolor="white", linewidth=0.8)
            ax2.text(x + 0.18, y, f"{r['psi']:.2f}", va="center", fontsize=7, color=INK)
    ax2.set_xticks(range(len(gs))); ax2.set_xticklabels(gs, fontsize=8)
    ax2.set_yticks(range(len(cts))); ax2.set_yticklabels(cts, fontsize=8)
    ax2.set_xlim(-0.5, len(gs) - 0.2); ax2.set_ylim(len(cts) - 0.5, -0.5)
    for sp in ax2.spines.values():
        sp.set_visible(False)
    ax2.set_title(f"mean single-cell PSI · group × cell type (≥ {s['MIN_CELLS_GROUP_CT']} cells)",
                  fontsize=9, loc="left", color=MUTED)

    if th:
        tot = pd.Series(np.concatenate([counts_cols(iso_ad, inc).sum(0), counts_cols(iso_ad, exc).sum(0)]),
                        index=inc + exc)
        inc_s = list(tot[inc].sort_values(ascending=False).index[:6])
        exc_s = list(tot[exc].sort_values(ascending=False).index[:6])
        name = lambda t: str(iso_ad.var.at[t, "transcript_name"]) if "transcript_name" in iso_ad.var else t  # noqa: E731
        rows = pd.DataFrame([dict(transcript_id=t, label=name(t), color=INC_COLOR, umis=float(tot[t]), detected=True,
                                  top=True, gene_id=str(iso_ad.var.at[t, "gene_id"])) for t in inc_s] +
                            [dict(transcript_id=t, label=name(t), color=EXC_COLOR, umis=float(tot[t]), detected=True,
                                  top=False, gene_id=str(iso_ad.var.at[t, "gene_id"])) for t in exc_s])
        gp.plot_isoform_track(fig, outer[2], gtf, rows, highlight=event_region(ev),
                              title=f"inclusion (blue) vs exclusion (orange) forms · event shaded · {s['GTF_LABEL']}")
    sub = ("\n" + "  ·  ".join(f"{k}: {v}" for k, v in stats.items())) if stats else ""
    fig.suptitle(f"{event_label(ev)} · {emb} embedding{sub}", fontsize=13)
    return fig
