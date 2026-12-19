"""
atlas_heatmaps.py
=================
Publication heatmaps of isoform enrichment for the hits of the atlas analyses, laid out
as a clean diagonal (each isoform sits in the block of the column where it is highest):

  celltype      columns = refined cell types              rows = cluster/subcluster-specific isoforms
  subcluster    columns = Leiden subclusters, grouped by    rows = subcluster-specific isoforms
                the cell type they mostly contain
  stage         columns = early / intermediate / adult      rows = timepoint hits (reproducibility report
                                                                   + change classes)
  stage_samples same rows as `stage`, one column per sample ordered by week (shows reproducibility)

Every panel is drawn in two styles from the same numbers and the same rows:
  minmax  row scaled 0-1 (0 = lowest group, 1 = highest)  -> 'Reds'
  zscore  row z-score across the columns, clipped           -> 'coolwarm'

Metric per panel:
  expression  mean CP10k of the isoform per group, log1p (where the isoform is expressed)
  usage       isoform UMIs / UMIs of all isoforms of its gene, pooled per group
              (what the isoform-switch hits are about; independent of gene level)

Inputs (all written by gencode_multisample_atlas.ipynb into atlas/<tag>/):
  atlas_iso.h5ad, tables/cell_labels.tsv.gz (refined cell types + subclusters),
  tables/isoform_specificity_{cluster,subcluster}.tsv.gz, tables/isoform_change_classes.tsv.gz,
  and repro_results/timepoint_isoforms_all_tests.tsv.gz.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

HERE = Path(__file__).resolve().parent

# ============================== CONFIG ======================================
CONFIG = {
    "ATLAS_TAG_DIR": str(HERE / "atlas" / "n12_b05eb43a"),
    "REPRO_DIR": str(HERE / "repro_results"),
    "OUT_SUBDIR": "heatmaps",                 # figures + plotted values go to <ATLAS_TAG_DIR>/<OUT_SUBDIR>
    "CELLTYPE_ORDER": ["Precursors", "Rod_photoreceptors", "Cone_photoreceptors", "Bipolar_cells",
                       "Amacrine_cells", "Muller_glia", "MG_peripheral"],   # columns, left to right
    "GROUP_ORDER": ["early", "intermediate", "adult"],
    "MIN_CELLS_GROUP": 100,                   # cell types / stages need this many cells
    "MIN_CELLS_SUBCLUSTER": 50,
    "MIN_SUBCLUSTER_PURITY": 0.5,             # subcluster kept if >= this share is its majority cell type
    "MIN_GENE_UMIS": 30,                      # usage in a group needs this many UMIs of the gene
    "STYLES": [("minmax", "Reds"), ("zscore", "coolwarm")],
    "Z_CLIP": 2.0,
    "PANELS": {
        # pool: where the candidate rows come from
        #   "specificity"  candidates of isoform_specificity_cluster + _subcluster tables
        #   "specificity_subcluster" / "specificity_cluster"  one table only
        #   "timepoint"    reproducibility hits + isoforms with a change class other than "none"
        #   "all"          every isoform in the atlas (diagonal of the strongest ones)
        # force: transcript names / ids always shown, e.g. ["RBP4-201", "GNB5-202", "CNGA1-201"]
        "celltype":   {"pool": "specificity", "metric": "expression", "n_per_col": 8, "min_margin": 0.30},
        "subcluster": {"pool": "specificity_subcluster", "metric": "expression", "n_per_col": 3,
                       "min_margin": 0.25},
        "stage":      {"pool": "timepoint", "metric": "usage", "n_per_col": 15, "min_margin": 0.30,
                       "replicate": "sample"},   # group value = mean over that group's samples
    },
    "ONE_ISOFORM_PER_GENE": True,             # within a column block, keep a gene's best isoform only
    "TIMEPOINT_CLASSES": ["general", "general_weak", "celltype_specific", "within_one_type",
                          "within_one_type_weak", "mixed", "composition", "composition_plus_within",
                          "unresolved"],
    "ROW_LABELS": True,
    "ROW_GAPS": True,                         # thin white line between the diagonal row blocks
    "MAX_ROW_LABELS": 120,
    "CELL_IN": (0.16, 0.13),                  # inches per column, per row
    "FONT": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "FONT_SIZE": 6.5,
    "DPI": 300,
    "FORMATS": ("pdf", "png"),
}
# ============================================================================


def C_(cfg=None):
    c = {**CONFIG, **(cfg or {})}
    c["PANELS"] = {k: {**CONFIG["PANELS"].get(k, {}), **v} for k, v in {**CONFIG["PANELS"], **(cfg or {}).get("PANELS", {})}.items()}
    return c


def set_style(cfg=None):
    import matplotlib as mpl
    c = C_(cfg)
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": c["FONT"], "font.size": c["FONT_SIZE"],
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 0, "ytick.major.size": 0, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",   # editable text
        "savefig.dpi": c["DPI"], "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    })


# ------------------------------------------------------------------ inputs
def load_inputs(cfg=None, iso_ad=None):
    """Atlas isoform object with refined labels, and the hit tables."""
    import anndata as ad
    c = C_(cfg)
    d = Path(c["ATLAS_TAG_DIR"])
    if iso_ad is None:
        iso_ad = ad.read_h5ad(d / "atlas_iso.h5ad")
    lab = pd.read_csv(d / "tables" / "cell_labels.tsv.gz", sep="\t", index_col=0)
    missing = (~iso_ad.obs_names.isin(lab.index)).sum()
    if missing:
        raise ValueError(f"{missing} atlas cells are not in cell_labels.tsv.gz; re-run the atlas notebook")
    lab = lab.reindex(iso_ad.obs_names)
    for col in ("cell_type", "cell_type_original", "subcluster", "leiden_integrated"):
        if col in lab:
            iso_ad.obs[col] = lab[col].astype(str).values
    tabs = {}
    for k in ("cluster", "subcluster"):
        p = d / "tables" / f"isoform_specificity_{k}.tsv.gz"
        if p.exists():
            tabs[f"specificity_{k}"] = pd.read_csv(p, sep="\t")
    p = d / "tables" / "isoform_change_classes.tsv.gz"
    if p.exists():
        tabs["classes"] = pd.read_csv(p, sep="\t", low_memory=False)
    p = Path(c["REPRO_DIR"]) / "timepoint_isoforms_all_tests.tsv.gz"
    if p.exists():
        tabs["repro"] = pd.read_csv(p, sep="\t")
    return iso_ad, tabs


def candidate_pool(pool, tabs, iso_ad, cfg=None):
    """Isoform ids for a panel, with a short note on why each is in the pool."""
    c = C_(cfg)
    notes = {}
    if pool.startswith("specificity"):
        keys = ["specificity_cluster", "specificity_subcluster"] if pool == "specificity" else [pool]
        for k in keys:
            t = tabs.get(k)
            if t is None:
                continue
            for r in t[t["candidate"]].itertuples():
                notes.setdefault(r.transcript_id, f"{k.split('_')[1]} {r.best_cluster}")
    elif pool == "timepoint":
        t = tabs.get("repro")
        if t is not None:
            h = t[t["hit"]]
            for tid, g in zip(h["transcript_id"], h["group"]):
                notes.setdefault(tid, f"reproducible hit ({g})")
        t = tabs.get("classes")
        if t is not None:
            t = t[t["class"].isin(c["TIMEPOINT_CLASSES"])]
            for tid, g, cl in zip(t["transcript_id"], t["group"], t["class"]):
                notes.setdefault(tid, f"{cl} ({g})")
    elif pool == "all":
        notes = {t: "" for t in iso_ad.var_names}
    else:
        raise ValueError(f"unknown pool {pool}")
    ids = [t for t in notes if t in iso_ad.var_names]
    return ids, {t: notes[t] for t in ids}


def resolve_isoforms(iso_ad, names):
    """Transcript ids or names -> ids present in the atlas."""
    if not names:
        return []
    tn = iso_ad.var["transcript_name"].astype(str) if "transcript_name" in iso_ad.var else pd.Series(dtype=str)
    out = []
    for n in names:
        if n in iso_ad.var_names:
            out.append(n)
        else:
            hit = tn.index[tn == n]
            if len(hit):
                out.append(hit[0])
            else:
                print(f"note: {n} is not in the atlas")
    return out


# ------------------------------------------------------------------ scores
def _counts(adata):
    X = adata.layers["counts"] if "counts" in adata.layers else adata.X
    return X.tocsr() if sparse.issparse(X) else sparse.csr_matrix(X)


def group_scores(iso_ad, iso_ids, labels, metric="expression", min_cells=1, min_gene_umis=30,
                 replicate=None, order=None):
    """isoforms x groups matrix of the raw metric. `labels`: one group label per cell (NaN = skip).
    replicate: obs column (e.g. "sample"); if given, the metric is computed per replicate x group
    and averaged over the replicates of each group (each sample counts once).
    Returns (values, cells per group)."""
    X = _counts(iso_ad)
    var = iso_ad.var
    gene = var["associated_gene"].astype(str)
    ids = [t for t in iso_ad.var_names if t in set(iso_ids)]
    cols = iso_ad.var_names.get_indexer(ids)
    lab = pd.Series(np.asarray(labels, dtype=object), index=iso_ad.obs_names)
    ok = lab.notna().to_numpy() & ~lab.astype(str).isin(["nan", "None", ""]).to_numpy()
    rep = iso_ad.obs[replicate].astype(str).to_numpy() if replicate else np.full(iso_ad.n_obs, "_all")
    lab_s = lab.astype(str).to_numpy()
    unit = np.array([f"{a}\t{b}" for a, b in zip(lab_s[ok], rep[ok])])
    units, inv = np.unique(unit, return_inverse=True)
    rows = np.flatnonzero(ok)
    M = sparse.csr_matrix((np.ones(len(rows)), (inv, rows)), shape=(len(units), iso_ad.n_obs))
    n_cells_u = np.asarray(M.sum(1)).ravel()
    ug = np.array([u.split("\t")[0] for u in units])
    if metric == "expression":
        lib = np.asarray(X.sum(1)).ravel()
        Xn = sparse.diags(1e4 / np.maximum(lib, 1)) @ X[:, cols]
        V = np.asarray((M @ Xn).todense()) / np.maximum(n_cells_u, 1)[:, None]
        V = np.log1p(V)
        V[n_cells_u < min_cells] = np.nan
    elif metric == "usage":
        genes_needed = gene.iloc[cols].unique()
        gcols = np.flatnonzero(gene.isin(genes_needed).to_numpy())
        gidx = pd.Index(genes_needed)
        Gm = sparse.csr_matrix((np.ones(len(gcols)), (np.arange(len(gcols)), gidx.get_indexer(gene.iloc[gcols]))),
                               shape=(len(gcols), len(gidx)))
        Ug = np.asarray((M @ X[:, gcols] @ Gm).todense())            # units x genes
        Ui = np.asarray((M @ X[:, cols]).todense())                  # units x isoforms
        N = Ug[:, gidx.get_indexer(gene.iloc[cols])]
        with np.errstate(invalid="ignore", divide="ignore"):
            V = np.where(N >= min_gene_umis, Ui / np.where(N > 0, N, 1), np.nan)
        V[n_cells_u < min_cells] = np.nan
    else:
        raise ValueError(metric)
    df = pd.DataFrame(V.T, index=ids, columns=units)
    vals = df.T.groupby(ug).mean().T                                 # mean over replicates (NaN skipped)
    ncell = pd.Series(n_cells_u).groupby(ug).sum()
    if order is not None:
        keep = [g for g in order if g in vals.columns]
        vals, ncell = vals[keep], ncell.reindex(keep)
    if not replicate:
        vals = vals.loc[:, ncell.reindex(vals.columns).fillna(0).to_numpy() >= min_cells]
    return vals, ncell


def scale_rows(V, how, z_clip=2.0):
    A = V.to_numpy(float)
    if how == "minmax":
        lo, hi = np.nanmin(A, 1, keepdims=True), np.nanmax(A, 1, keepdims=True)
        S = (A - lo) / np.where(hi - lo > 0, hi - lo, np.nan)
    elif how == "zscore":
        mu, sd = np.nanmean(A, 1, keepdims=True), np.nanstd(A, 1, keepdims=True)
        S = np.clip((A - mu) / np.where(sd > 0, sd, np.nan), -z_clip, z_clip)
    else:
        raise ValueError(how)
    return pd.DataFrame(S, index=V.index, columns=V.columns)


def diagonal_order(V, iso_ad, n_per_col=8, min_margin=0.3, one_per_gene=True, force=None):
    """Assign each isoform to the column where it is highest; keep isoforms whose highest column
    beats the second by >= min_margin on the 0-1 row scale; per column keep the n_per_col with
    the largest margin (one isoform per gene within a column). Rows ordered column by column ->
    diagonal. `force`: transcript ids or names always shown (in their highest column, on top of
    n_per_col, whatever their margin). Returns a table (isoform, column, margin, top value, forced)
    in plotting order."""
    S = scale_rows(V, "minmax")
    A = S.to_numpy()
    A = np.where(np.isnan(A), -np.inf, A)
    o = np.argsort(-A, 1)
    top, second = A[np.arange(len(A)), o[:, 0]], A[np.arange(len(A)), o[:, 1]] if A.shape[1] > 1 else 0
    second = np.where(np.isfinite(second), second, 0)
    t = pd.DataFrame({"transcript_id": V.index, "column": V.columns[o[:, 0]], "margin": top - second,
                      "raw_max": V.max(1).to_numpy()})
    t["gene"] = iso_ad.var.loc[t["transcript_id"], "associated_gene"].astype(str).values
    t["transcript_name"] = iso_ad.var.loc[t["transcript_id"], "transcript_name"].astype(str).values \
        if "transcript_name" in iso_ad.var else t["transcript_id"]
    force = set(force or [])
    t["forced"] = t["transcript_id"].isin(force) | t["transcript_name"].isin(force)
    forced = t[t["forced"] & np.isfinite(top)]
    t = t[np.isfinite(top) & (t["margin"] >= min_margin) & ~t["forced"]]
    t = t.sort_values(["column", "margin", "raw_max"], ascending=[True, False, False])
    if one_per_gene:
        t = t.drop_duplicates(["column", "gene"])
    t = pd.concat([forced, t.groupby("column", group_keys=False).head(n_per_col)])
    pos = {c_: k for k, c_ in enumerate(V.columns)}
    t["col_pos"] = t["column"].map(pos)
    return t.sort_values(["col_pos", "margin"], ascending=[True, False]).drop(columns="col_pos").reset_index(drop=True)


# ------------------------------------------------------------------ figure
def plot_heatmap(S, style, cmap, row_labels=None, col_labels=None, col_annot=None, annot_colors=None,
                 col_blocks=None, cbar_label="", title="", cfg=None, z_clip=2.0, legend_title="",
                 row_blocks=None):
    """S: rows x cols (already scaled). col_annot: one category per column for the colour strip on
    top (annot_colors: category -> colour). col_blocks: block id per column; white gaps between
    blocks. Square-ish cells, no grid, editable text."""
    import matplotlib.pyplot as plt
    from matplotlib import colormaps
    from matplotlib.colors import Normalize, TwoSlopeNorm
    from matplotlib.patches import Patch
    c = C_(cfg)
    set_style(c)
    nr, nc = S.shape
    cw, rh = c["CELL_IN"]
    show_rows = row_labels is not None and c["ROW_LABELS"] and nr <= c["MAX_ROW_LABELS"]
    hm_w, hm_h = max(nc * cw, 0.6), max(nr * rh, 0.6)
    strip = 0.09 if col_annot is not None else 0
    left = 0.9 if show_rows else 0.15
    fig_w = left + hm_w + 0.9 + (1.2 if col_annot is not None else 0)
    fig_h = 0.35 + strip + hm_h + (0.75 if col_labels is not None else 0.2)
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([left / fig_w, (0.75 if col_labels is not None else 0.2) / fig_h, hm_w / fig_w, hm_h / fig_h])
    cm = colormaps[cmap].copy()
    cm.set_bad("#efefef")
    norm = Normalize(0, 1) if style == "minmax" else TwoSlopeNorm(0, -z_clip, z_clip)
    im = ax.imshow(np.ma.masked_invalid(S.to_numpy(float)), cmap=cm, norm=norm, aspect="auto",
                   interpolation="nearest")
    if col_blocks is not None:
        b = np.asarray(col_blocks)
        for x in np.flatnonzero(b[1:] != b[:-1]) + 0.5:
            ax.axvline(x, color="white", lw=1.2)
    if row_blocks is not None and c["ROW_GAPS"]:
        b = np.asarray(row_blocks)
        for y in np.flatnonzero(b[1:] != b[:-1]) + 0.5:
            ax.axhline(y, color="white", lw=0.8)
    ax.set_xticks(range(nc))
    ax.set_xticklabels(col_labels if col_labels is not None else [""] * nc, rotation=90)
    ax.set_yticks(range(nr) if show_rows else [])
    if show_rows:
        ax.set_yticklabels(row_labels)
    for sp in ax.spines.values():
        sp.set_visible(False)
    if col_annot is not None:
        ax2 = fig.add_axes([left / fig_w, ax.get_position().y1 + 0.03 / fig_h, hm_w / fig_w, strip / fig_h])
        cats = list(dict.fromkeys(col_annot))
        rgb = [annot_colors.get(x, "#a7adb2") for x in col_annot]
        from matplotlib.colors import ListedColormap
        ax2.imshow(np.arange(nc)[None, :], cmap=ListedColormap(rgb), aspect="auto", interpolation="nearest")
        ax2.set_xticks([]); ax2.set_yticks([])
        for sp in ax2.spines.values():
            sp.set_visible(False)
        if col_blocks is not None:
            for x in np.flatnonzero(np.asarray(col_blocks)[1:] != np.asarray(col_blocks)[:-1]) + 0.5:
                ax2.axvline(x, color="white", lw=1.2)
        handles = [Patch(facecolor=annot_colors.get(k, "#a7adb2"), edgecolor="none", label=k.replace("_", " "))
                   for k in cats]
        fig.legend(handles=handles, loc="upper left", frameon=False, title=legend_title or None,
                   bbox_to_anchor=((left + hm_w + 0.15) / fig_w, ax2.get_position().y1),
                   handlelength=0.9, handleheight=0.9, borderaxespad=0, fontsize=c["FONT_SIZE"],
                   title_fontsize=c["FONT_SIZE"])
        top_ax = ax2
    else:
        top_ax = ax
    # colour bar top-right, under the legend when there is one
    cb_h = min(0.9, max(0.45, hm_h * 0.3))
    top_in = top_ax.get_position().y1 * fig_h
    if col_annot is not None:
        top_in -= (len(cats) + 1) * 0.16 + 0.25
    cax = fig.add_axes([(left + hm_w + 0.15) / fig_w, max(ax.get_position().y0 * fig_h, top_in - cb_h) / fig_h,
                        0.08 / fig_w, cb_h / fig_h])
    cb = fig.colorbar(im, cax=cax)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0, labelsize=c["FONT_SIZE"])
    cb.set_ticks([0, 1] if style == "minmax" else [-z_clip, 0, z_clip])
    cb.set_label(cbar_label, fontsize=c["FONT_SIZE"])
    if title:
        top_ax.set_title(title, fontsize=c["FONT_SIZE"] + 1, loc="left", pad=3)
    return fig


def save(fig, out_dir, name, cfg=None):
    c = C_(cfg)
    out_dir = Path(out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for fmt in c["FORMATS"]:
        p = out_dir / f"{name}.{fmt}"
        fig.savefig(p, dpi=c["DPI"])
        paths.append(p)
    return paths


def _pretty(x):
    return str(x).replace("_", " ")


# ------------------------------------------------------------------ panels
def celltype_panel(iso_ad, tabs, cfg=None, palette=None):
    c = C_(cfg); p = c["PANELS"]["celltype"]
    ids, notes = candidate_pool(p["pool"], tabs, iso_ad, c)
    for t in resolve_isoforms(iso_ad, p.get("force")):
        if t not in notes:
            ids.append(t); notes[t] = "chosen"
    ct = iso_ad.obs["cell_type"].astype(str)
    lab = ct.where(ct.isin(c["CELLTYPE_ORDER"]))
    V, ncell = group_scores(iso_ad, ids, lab, p["metric"], c["MIN_CELLS_GROUP"], c["MIN_GENE_UMIS"],
                            order=c["CELLTYPE_ORDER"])
    sel = diagonal_order(V, iso_ad, p["n_per_col"], p["min_margin"], c["ONE_ISOFORM_PER_GENE"],
                         force=p.get("force"))
    sel["note"] = sel["transcript_id"].map(notes)
    return {"name": "celltype", "values": V.loc[sel["transcript_id"]], "rows": sel, "metric": p["metric"],
            "col_labels": [_pretty(x) for x in V.columns], "col_annot": list(V.columns),
            "annot_colors": palette or {}, "col_blocks": None, "legend_title": "cell type",
            "title": f"Cell-type enriched isoforms ({len(sel)})"}


def subcluster_panel(iso_ad, tabs, cfg=None, palette=None, key="subcluster"):
    c = C_(cfg); p = c["PANELS"]["subcluster"]
    ids, notes = candidate_pool(p["pool"], tabs, iso_ad, c)
    for t in resolve_isoforms(iso_ad, p.get("force")):
        if t not in notes:
            ids.append(t); notes[t] = "chosen"
    obs = iso_ad.obs
    sc_ = obs[key].astype(str)
    comp = pd.crosstab(sc_, obs["cell_type"].astype(str))
    size = comp.sum(1)
    maj = comp.idxmax(1)
    purity = comp.max(1) / size
    keep = (size >= c["MIN_CELLS_SUBCLUSTER"]) & maj.isin(c["CELLTYPE_ORDER"]) & (purity >= c["MIN_SUBCLUSTER_PURITY"])
    info = pd.DataFrame({"celltype": maj, "cells": size, "purity": purity})[keep]
    info["ct_pos"] = info["celltype"].map({k: i for i, k in enumerate(c["CELLTYPE_ORDER"])})
    info = info.sort_values(["ct_pos", "cells"], ascending=[True, False])
    order = list(info.index)
    lab = sc_.where(sc_.isin(order))
    V, ncell = group_scores(iso_ad, ids, lab, p["metric"], c["MIN_CELLS_SUBCLUSTER"], c["MIN_GENE_UMIS"], order=order)
    info = info.loc[V.columns]
    sel = diagonal_order(V, iso_ad, p["n_per_col"], p["min_margin"], c["ONE_ISOFORM_PER_GENE"],
                         force=p.get("force"))
    sel["note"] = sel["transcript_id"].map(notes)
    sel["celltype"] = sel["column"].map(info["celltype"])
    return {"name": "subcluster", "values": V.loc[sel["transcript_id"]], "rows": sel, "metric": p["metric"],
            "col_labels": list(V.columns), "col_annot": list(info["celltype"]), "annot_colors": palette or {},
            "col_blocks": list(info["celltype"]), "legend_title": "cell type", "subclusters": info,
            "title": f"Subcluster-enriched isoforms ({len(sel)}) · {len(V.columns)} subclusters"}


def stage_panels(iso_ad, tabs, cfg=None, group_colors=None, sample_colors=None):
    c = C_(cfg); p = c["PANELS"]["stage"]
    ids, notes = candidate_pool(p["pool"], tabs, iso_ad, c)
    for t in resolve_isoforms(iso_ad, p.get("force")):
        if t not in notes:
            ids.append(t); notes[t] = "chosen"
    rep = p.get("replicate")
    V, _ = group_scores(iso_ad, ids, iso_ad.obs["group"].astype(str), p["metric"], 1, c["MIN_GENE_UMIS"],
                        replicate=rep, order=c["GROUP_ORDER"])
    sel = diagonal_order(V, iso_ad, p["n_per_col"], p["min_margin"], c["ONE_ISOFORM_PER_GENE"],
                         force=p.get("force"))
    sel["note"] = sel["transcript_id"].map(notes)
    # note = the evidence for the stage the isoform is assigned to, when there is one
    by_group = {}
    t = tabs.get("classes")
    if t is not None:
        t = t[t["class"].isin(c["TIMEPOINT_CLASSES"])]
        by_group.update({(a, g): f"{cl} ({g})" for a, g, cl in zip(t["transcript_id"], t["group"], t["class"])})
    t = tabs.get("repro")
    if t is not None:
        h = t[t["hit"]]
        by_group.update({(a, g): f"reproducible hit ({g})" for a, g in zip(h["transcript_id"], h["group"])})
    sel["note"] = [by_group.get((a, g), n) for a, g, n in zip(sel["transcript_id"], sel["column"], sel["note"])]
    stage = {"name": "stage", "values": V.loc[sel["transcript_id"]], "rows": sel, "metric": p["metric"],
             "col_labels": [x.capitalize() for x in V.columns], "col_annot": list(V.columns),
             "annot_colors": group_colors or {}, "col_blocks": None, "legend_title": "stage",
             "title": f"Stage-enriched isoforms ({len(sel)})"}
    # same rows, one column per sample ordered by week
    sm = iso_ad.obs.drop_duplicates("sample").set_index("sample")
    wk = sm["week_true"].fillna(sm["week"]) if "week_true" in sm else sm["week"]
    order = list(wk.sort_values().index)
    Vs, _ = group_scores(iso_ad, list(sel["transcript_id"]), iso_ad.obs["sample"].astype(str), p["metric"], 1,
                         c["MIN_GENE_UMIS"], order=order)
    Vs = Vs.loc[sel["transcript_id"]]
    grp = sm.loc[Vs.columns, "group"].astype(str)
    samples = {"name": "stage_samples", "values": Vs, "rows": sel, "metric": p["metric"],
               "col_labels": [f"{s} (w{int(sm.at[s, 'week'])})" for s in Vs.columns], "col_annot": list(grp),
               "annot_colors": group_colors or {}, "col_blocks": list(grp), "legend_title": "stage",
               "title": f"Stage-enriched isoforms per sample ({len(sel)})"}
    return stage, samples


def draw(panel, cfg=None, out_dir=None):
    """Both styles of one panel; saves figures and the plotted values. Returns {style: fig}."""
    c = C_(cfg)
    figs = {}
    what = "usage" if panel["metric"] == "usage" else "expression"
    rows = list(panel["rows"]["transcript_name"])
    for style, cmap in c["STYLES"]:
        S = scale_rows(panel["values"], style, c["Z_CLIP"])
        lab = f"{what}, scaled per isoform" if style == "minmax" else f"{what}, row z-score"
        fig = plot_heatmap(S, style, cmap, row_labels=rows, col_labels=panel["col_labels"],
                           col_annot=panel["col_annot"], annot_colors=panel["annot_colors"],
                           col_blocks=panel["col_blocks"], cbar_label=lab, title=panel["title"], cfg=c,
                           z_clip=c["Z_CLIP"], legend_title=panel["legend_title"],
                           row_blocks=list(panel["rows"]["column"]))
        figs[style] = fig
        if out_dir is not None:
            save(fig, out_dir, f"heatmap_{panel['name']}_{panel['metric']}_{style}_{cmap}", c)
    if out_dir is not None:
        out = panel["values"].copy()
        out.insert(0, "transcript_name", rows)
        out = out.join(panel["rows"].set_index("transcript_id")[["column", "margin", "note"]])
        out.to_csv(Path(out_dir) / f"heatmap_{panel['name']}_{panel['metric']}_values.tsv", sep="\t")
    return figs
