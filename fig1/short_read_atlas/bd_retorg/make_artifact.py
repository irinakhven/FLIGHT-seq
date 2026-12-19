#!/usr/bin/env python3
"""
Build the interactive embedding explorer from the joint analysis outputs.

    python -m bd_retorg.make_artifact --depth raw
    python -m bd_retorg.make_artifact --depth raw --max-cells 80000

Reads   <OUTPUT_ROOT>/<depth>/comparison/joint/
            joint_embedding.csv.gz      per cell: UMAP, PCs, cell type, sample
            pseudobulk_table.csv        per sample: PCs, every factor, QC
            pseudobulk_variance_ratio.csv
            factor_ranking_pseudobulk.csv   (optional, for the context strip)
Writes  <OUTPUT_ROOT>/<depth>/comparison/joint/embedding_explorer.html
        — one self-contained file, data embedded as base64 typed arrays.

Cells are subsampled per sample (stratified) so every sample keeps
representation; factors are stored once per sample and looked up by index, not
repeated per cell, which is what keeps the page small.
"""
import os
import re
import json
import base64
import argparse
import numpy as np
import pandas as pd

from . import config as C

# ---------------------------------------------------------------- config ----

MAX_CELLS_DEFAULT = 60_000
# Cells carrying the per-cell marker layer. 25k reads the same as 60k on a
# UMAP and costs a third of the bytes; the heatmap is unaffected either way.
MARKER_CELLS_DEFAULT = 25_000

# Colour-by menu. The five primary factors come first; the rest follow.
PRIORITY_FACTORS = [
    ("age_week_nominal", "Organoid age (weeks)",   "numeric"),
    ("organoid_batch",   "Organoid batch",         "categorical"),
    ("experiment_date",  "Day of experiment",      "categorical"),
    ("rt_enzyme",        "RT enzyme",              "categorical"),
    ("predicted_cell_type", "Cell type (assigned)", "cell"),
]
SECONDARY_FACTORS = [
    ("sample",           "Sample",                 "cell"),
    ("rnase_inhibitor",  "RNase inhibitor",        "categorical"),
    ("condition_label",  "Condition",              "categorical"),
    ("seq_platform",     "Sequencing",             "categorical"),
    ("cells_loaded",     "Cells loaded",           "categorical"),
    ("preampl_cycles",   "Pre-ampl cycles",        "numeric"),
    ("age_week_true",    "True age (weeks)",       "numeric"),
    ("cdna_conc",        "cDNA conc (ng/ul)",      "numeric"),
    ("cdna_size_bp",     "cDNA size (bp)",         "numeric"),
    ("n_genes",          "Genes per cell",         "cellnum"),
    ("total_counts",     "UMIs per cell",          "cellnum"),
    ("pct_mt",           "% mitochondrial",        "cellnum"),
]

# Categorical colours: matplotlib CSS4 named colours, in a fixed order chosen
# for separation (teal, crimson, gold, navy, ...). The dark column swaps the
# names that are too dark on a dark ground for their lighter matplotlib
# siblings — still named colours, never a computed shade.
# Beyond three slots no palette clears the all-pairs colourblind floor, so the
# page never leans on hue alone: hovering names the value and clicking a legend
# entry isolates it.
SERIES_NAMES_LIGHT = ['teal', 'crimson', 'gold', 'navy', 'darkorange', 'mediumorchid', 'olive', 'steelblue', 'seagreen', 'firebrick', 'slateblue', 'chocolate', 'mediumvioletred', 'darkcyan', 'peru', 'darkkhaki', 'orchid', 'darkgreen']
SERIES_NAMES_DARK = ['lightseagreen', 'indianred', 'gold', 'cornflowerblue', 'darkorange', 'orchid', 'darkkhaki', 'steelblue', 'mediumseagreen', 'salmon', 'mediumslateblue', 'sandybrown', 'palevioletred', 'darkturquoise', 'burlywood', 'khaki', 'violet', 'yellowgreen']
SERIES_LIGHT = ['#008080', '#dc143c', '#ffd700', '#000080', '#ff8c00', '#ba55d3', '#808000', '#4682b4', '#2e8b57', '#b22222', '#6a5acd', '#d2691e', '#c71585', '#008b8b', '#cd853f', '#bdb76b', '#da70d6', '#006400']
SERIES_DARK = ['#20b2aa', '#cd5c5c', '#ffd700', '#6495ed', '#ff8c00', '#da70d6', '#bdb76b', '#4682b4', '#3cb371', '#fa8072', '#7b68ee', '#f4a460', '#db7093', '#00ced1', '#deb887', '#f0e68c', '#ee82ee', '#9acd32']

# Numeric factors are discretised and coloured with named colours too, in an
# order that reads low -> high. A numeric factor with few distinct values (organoid
# age has 9) keeps its own values as the bins; a continuous one is cut into
# quantile bins labelled with their ranges.
ORDINAL_NAMES_LIGHT = ['navy', 'steelblue', 'teal', 'mediumseagreen', 'olive', 'darkkhaki', 'gold', 'darkorange', 'crimson']
ORDINAL_NAMES_DARK = ['cornflowerblue', 'skyblue', 'lightseagreen', 'mediumaquamarine', 'darkkhaki', 'khaki', 'gold', 'sandybrown', 'lightcoral']
ORDINAL_LIGHT = ['#000080', '#4682b4', '#008080', '#3cb371', '#808000', '#bdb76b', '#ffd700', '#ff8c00', '#dc143c']
ORDINAL_DARK = ['#6495ed', '#87ceeb', '#20b2aa', '#66cdaa', '#bdb76b', '#f0e68c', '#ffd700', '#f4a460', '#f08080']
MAX_ORDINAL_BINS = 9
DISCRETE_IF_UNIQUE_AT_MOST = 12

# Marker-gene expression gets its own ramp: unexpressed has to read as absent
# rather than as the low end of a hue scale, so the ramp starts on a neutral
# named grey and climbs through the warm end.
EXPR_NAMES_LIGHT = ['gainsboro', 'lightsteelblue', 'powderblue', 'darkkhaki',
                    'gold', 'orange', 'darkorange', 'orangered', 'crimson']
EXPR_NAMES_DARK = ['dimgray', 'slategray', 'cadetblue', 'darkkhaki', 'khaki',
                   'gold', 'orange', 'tomato', 'crimson']
EXPR_LIGHT = ['#dcdcdc', '#b0c4de', '#b0e0e6', '#bdb76b', '#ffd700', '#ffa500',
              '#ff8c00', '#ff4500', '#dc143c']
EXPR_DARK = ['#696969', '#708090', '#5f9ea0', '#bdb76b', '#f0e68c', '#ffd700',
             '#ffa500', '#ff6347', '#dc143c']


# ------------------------------------------------------------- encoding ----

def b64(arr, dtype):
    return base64.b64encode(np.ascontiguousarray(arr, dtype=dtype).tobytes()).decode()


def stratified_positions(df, max_cells, seed=0):
    """Positions of a per-sample-stratified cap, so every sample stays visible.

    Positions rather than a frame: the caller also needs to know which rows of
    the full table survived, to line the marker matrix up with the drawn cells.
    """
    if len(df) <= max_cells:
        return np.arange(len(df))
    rng = np.random.default_rng(seed)
    groups = df.groupby("sample", observed=True).indices
    quota = max(50, max_cells // max(len(groups), 1))
    keep = []
    for _, idx in groups.items():
        take = min(len(idx), quota)
        keep.append(rng.choice(idx, take, replace=False) if take < len(idx) else idx)
    keep = np.sort(np.concatenate(keep))
    if len(keep) > max_cells:
        keep = np.sort(rng.choice(keep, max_cells, replace=False))
    return keep


def codes_and_levels(series, max_levels=64):
    """Integer codes + level names, with rare levels folded into 'Other'."""
    s = series.astype(str).fillna("unknown")
    counts = s.value_counts()
    if len(counts) > max_levels:
        keep = set(counts.index[:max_levels - 1])
        s = s.where(s.isin(keep), "Other")
    cat = pd.Categorical(s, categories=sorted(s.unique()))
    return cat.codes.astype(np.uint16), list(cat.categories)


def discretise(values, max_bins=None, max_unique=None):
    """Turn a numeric column into ordered bins with readable labels.

    Few distinct values (organoid age: 20, 26, 27 ... 38) keep their own values
    as the bins; a continuous column is cut into quantile bins labelled by range.
    Returns (codes, labels, mapper); mapper applies the same bins to another
    series, so a per-sample median lands in the bin its cells would.
    65535 marks a missing value.
    """
    max_bins = max_bins or MAX_ORDINAL_BINS
    max_unique = max_unique or DISCRETE_IF_UNIQUE_AT_MOST
    v = pd.to_numeric(pd.Series(values), errors="coerce")
    ok = v.notna()
    uniq = np.sort(v[ok].unique())

    if len(uniq) <= max_unique:
        labels = [f"{u:g}" for u in uniq]
        lut = {u: i for i, u in enumerate(uniq)}

        def mapper(other, _lut=lut, _uniq=uniq):
            o = pd.to_numeric(pd.Series(other), errors="coerce")
            out = np.full(len(o), 65535, dtype=np.uint16)
            for j, x in enumerate(o):
                if pd.isna(x):
                    continue
                out[j] = _lut.get(x, int(np.abs(_uniq - x).argmin()))
            return out

        codes = np.full(len(v), 65535, dtype=np.uint16)
        codes[ok.to_numpy()] = [lut[x] for x in v[ok]]
        return codes, labels, mapper

    qs = np.unique(np.quantile(v[ok], np.linspace(0, 1, max_bins + 1)))
    if len(qs) < 3:
        return (np.zeros(len(v), np.uint16), [f"{uniq[0]:g}"],
                lambda other: np.zeros(len(other), np.uint16))

    def mapper(other, _qs=qs):
        o = pd.to_numeric(pd.Series(other), errors="coerce")
        idx = np.clip(np.searchsorted(_qs, o.to_numpy(), side="right") - 1, 0, len(_qs) - 2)
        return np.where(o.notna().to_numpy(), idx, 65535).astype(np.uint16)

    idx = np.clip(np.searchsorted(qs, v.to_numpy(), side="right") - 1, 0, len(qs) - 2)
    codes = np.where(ok.to_numpy(), idx, 65535).astype(np.uint16)
    labels = [f"{qs[i]:.3g} – {qs[i+1]:.3g}" for i in range(len(qs) - 1)]
    return codes, labels, mapper


# ------------------------------------------------- composition and markers ----

def composition_payload(cells_all, samples, ct_levels):
    """Cell-type counts per sample, over every cell in the joint object.

    Counted on the full table rather than the drawn subsample, so the stacked
    bars are the real composition and do not move when --max-cells changes.
    """
    if "predicted_cell_type" not in cells_all.columns:
        return None
    s = cells_all["sample"].astype(str)
    t = cells_all["predicted_cell_type"].astype(str)
    ct_pos = {c: i for i, c in enumerate(ct_levels)}
    sp = {x: i for i, x in enumerate(samples)}
    counts = np.zeros((len(samples), len(ct_levels)), dtype=np.int64)
    si = s.map(sp).to_numpy()
    ti = t.map(ct_pos).to_numpy()
    ok = ~pd.isna(si) & ~pd.isna(ti)
    np.add.at(counts, (si[ok].astype(int), ti[ok].astype(int)), 1)

    score = None
    if "max_score" in cells_all.columns:
        v = pd.to_numeric(cells_all["max_score"], errors="coerce")
        # mean labelling score per sample x type: how confident the call was
        acc = np.zeros_like(counts, dtype=np.float64)
        np.add.at(acc, (si[ok].astype(int), ti[ok].astype(int)),
                  np.nan_to_num(v.to_numpy()[ok]))
        with np.errstate(invalid="ignore", divide="ignore"):
            score = np.where(counts > 0, acc / np.maximum(counts, 1), np.nan)
        score = [[None if not np.isfinite(x) else round(float(x), 4) for x in row]
                 for row in score]
    return dict(types=list(ct_levels),
                counts=[[int(x) for x in row] for row in counts],
                score=score)


def _quantise(v, hi, levels):
    """Values -> 0..levels-1 on a fixed 0..hi scale (hi itself lands on the top)."""
    if hi <= 0:
        return np.zeros(len(v), dtype=np.uint8)
    q = np.clip(v, 0, hi) / hi * (levels - 1)
    return np.rint(q).astype(np.uint8)


def marker_payload(joint_dir, cells_all, keep_pos, samples, ct_levels,
                   max_marker_cells=25_000, seed=0):
    """Marker-gene expression: a per-cell layer for the UMAP, plus exact
    per (sample x cell type) aggregates for the heatmap.

    The per-cell layer is packed 4 bits per value, because sixteen levels is
    all a colour ramp can show and the full layer would otherwise dominate the
    page. The heatmap does not use it: its aggregates are computed here over
    every cell, so selecting samples changes the heatmap exactly, not
    approximately.
    """
    path = os.path.join(joint_dir, "marker_expression.npz")
    if not os.path.exists(path):
        return None
    z = np.load(path, allow_pickle=False)
    genes = [str(g) for g in z["genes"]]
    expr = np.asarray(z["expr"], dtype=np.float32)          # all joint cells x genes
    src_cells = [str(c) for c in z["cells"]]
    panels = {str(n): [g for g in str(gs).split(";") if g]
              for n, gs in zip(z["panel_names"], z["panel_genes"])}

    # line the matrix up with the embedding table; a mismatch is fatal here
    # rather than silently painting the wrong cells
    if src_cells != list(cells_all.index.astype(str)):
        pos = pd.Index(src_cells).get_indexer(cells_all.index.astype(str))
        if (pos < 0).any():
            print(f"  ! marker matrix covers {int((pos >= 0).sum()):,} of "
                  f"{len(cells_all):,} cells; marker views disabled")
            return None
        expr = expr[pos]

    gi = {g: i for i, g in enumerate(genes)}
    # per-gene scale: the 99.5th percentile, so one saturated cell cannot
    # flatten the whole gene to zero
    hi = np.array([float(np.quantile(expr[:, i], 0.995)) or float(expr[:, i].max())
                   for i in range(expr.shape[1])], dtype=np.float32)
    hi[hi <= 0] = 1.0

    # ---- per-cell layer, on a subsample of the cells that are drawn
    rng = np.random.default_rng(seed)
    drawn = np.asarray(keep_pos)
    sel_local = (np.sort(rng.choice(len(drawn), max_marker_cells, replace=False))
                 if len(drawn) > max_marker_cells else np.arange(len(drawn)))
    rows = drawn[sel_local]
    n = len(rows)
    packed = {}
    for g, j in gi.items():
        q = _quantise(expr[rows, j], hi[j], 16)
        buf = np.zeros((n + 1) // 2, dtype=np.uint8)
        buf[: (n + 1) // 2] = q[0::2]
        buf[: n // 2] |= (q[1::2] << 4).astype(np.uint8)
        packed[g] = base64.b64encode(buf.tobytes()).decode()

    # ---- exact aggregates over every cell, per sample x cell type
    sp = {x: i for i, x in enumerate(samples)}
    cp = {c: i for i, c in enumerate(ct_levels)}
    si = cells_all["sample"].astype(str).map(sp).to_numpy()
    ti = cells_all["predicted_cell_type"].astype(str).map(cp).to_numpy()
    ok = ~pd.isna(si) & ~pd.isna(ti)
    si = si[ok].astype(int)
    ti = ti[ok].astype(int)
    flat = si * len(ct_levels) + ti
    nsl = len(samples) * len(ct_levels)
    cnt = np.bincount(flat, minlength=nsl)
    G = len(genes)
    mean_q = np.zeros((nsl, G), dtype=np.uint8)
    pct_q = np.zeros((nsl, G), dtype=np.uint8)
    E = expr[ok]
    for j in range(G):
        col = E[:, j]
        tot = np.bincount(flat, weights=col, minlength=nsl)
        pos = np.bincount(flat, weights=(col > 0).astype(np.float64), minlength=nsl)
        with np.errstate(invalid="ignore", divide="ignore"):
            m = np.where(cnt > 0, tot / np.maximum(cnt, 1), 0.0)
            p = np.where(cnt > 0, pos / np.maximum(cnt, 1), 0.0)
        mean_q[:, j] = _quantise(m, float(hi[j]), 256).astype(np.uint8)
        pct_q[:, j] = np.rint(np.clip(p, 0, 1) * 255).astype(np.uint8)

    return dict(
        genes=genes,
        panels={k: v for k, v in panels.items() if v},
        gene_max=[round(float(x), 4) for x in hi],
        n_cells=int(n),
        cell_index=b64(sel_local.astype(np.uint32), np.uint32),
        packed=packed,
        n_types=len(ct_levels), types=list(ct_levels),
        agg_n=[int(x) for x in cnt],
        agg_mean=b64(mean_q.reshape(-1), np.uint8),
        agg_pct=b64(pct_q.reshape(-1), np.uint8))


def fmt(v, nd=3):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "—"
    if isinstance(v, (int, np.integer)):
        return f"{int(v):,}"
    if isinstance(v, (float, np.floating)):
        return f"{v:,.{nd}g}"
    s = str(v)
    return "—" if s in ("nan", "unknown", "", "None") else s


# ------------------------------------------------------------- assembly ----

def build_payload(joint_dir, max_cells, seed=0, max_marker_cells=25_000):
    emb_path = os.path.join(joint_dir, "joint_embedding.csv.gz")
    pb_path = os.path.join(joint_dir, "pseudobulk_table.csv")
    if not os.path.exists(emb_path):
        raise FileNotFoundError(f"{emb_path} not found — run the joint analysis first")
    if not os.path.exists(pb_path):
        raise FileNotFoundError(f"{pb_path} not found — rerun with --joint-only "
                                f"so the pseudobulk table is written")

    cells_all = pd.read_csv(emb_path, index_col=0)
    pb = pd.read_csv(pb_path, index_col=0)

    samples = sorted(pb.index.astype(str))
    sample_index = {s: i for i, s in enumerate(samples)}
    cells_all = cells_all[cells_all["sample"].astype(str).isin(sample_index)]
    n_total = len(cells_all)
    keep_pos = stratified_positions(cells_all, max_cells, seed)
    cells = cells_all.iloc[keep_pos]
    scode = cells["sample"].astype(str).map(sample_index).to_numpy(np.uint16)

    # ---- embeddings actually present
    embeddings = []
    for xk, yk, key, label, corrected in (
        ("umap_1", "umap_2", "umap", "UMAP", False),
        ("umap_harmony_1", "umap_harmony_2", "umap_harmony", "UMAP", True),
        ("PC1", "PC2", "pca", "PCA", False),
        ("PCh1", "PCh2", "pca_harmony", "PCA", True),
    ):
        if xk in cells.columns and yk in cells.columns:
            embeddings.append(dict(
                key=key, label=label, corrected=corrected,
                x=b64(cells[xk].to_numpy(), np.float32),
                y=b64(cells[yk].to_numpy(), np.float32),
                ax=("UMAP 1" if label == "UMAP" else "PC1"),
                ay=("UMAP 2" if label == "UMAP" else "PC2")))

    # ---- pseudobulk coordinates (one point per sample)
    vr_path = os.path.join(joint_dir, "pseudobulk_variance_ratio.csv")
    vr = (pd.read_csv(vr_path, index_col=0)["variance_ratio"].to_dict()
          if os.path.exists(vr_path) else {})
    pb_pts = None
    if {"PC1", "PC2"}.issubset(pb.columns):
        pb_pts = dict(
            x=[float(pb.loc[s, "PC1"]) for s in samples],
            y=[float(pb.loc[s, "PC2"]) for s in samples],
            ax=f"PC1 ({vr.get('PC1', 0)*100:.1f}% of variance)" if vr else "PC1",
            ay=f"PC2 ({vr.get('PC2', 0)*100:.1f}% of variance)" if vr else "PC2")

    # ---- cell-level categorical/numeric columns
    cell_fields = {}
    for col in ("predicted_cell_type", "leiden_uncorrected", "leiden_harmony"):
        if col in cells.columns:
            code, levels = codes_and_levels(cells[col])
            cell_fields[col] = dict(kind="categorical", codes=b64(code, np.uint16),
                                    levels=levels)
    for col in ("n_genes", "total_counts", "pct_mt", "pct_ribo"):
        if col in cells.columns:
            code, labels, mapper = discretise(cells[col])
            cell_fields[col] = dict(kind="ordinal", codes=b64(code, np.uint16),
                                    levels=labels, _mapper=mapper)

    # ---- per-sample factor table (looked up by sample index, never per cell)
    factors, sample_values = [], {}
    for col, label, kind in PRIORITY_FACTORS + SECONDARY_FACTORS:
        if kind == "cell":
            if col == "sample":
                factors.append(dict(key="sample", label=label, kind="categorical",
                                    scope="sample", levels=samples))
                continue
            if col in cell_fields:
                # pseudobulk falls back to the sample's most common label
                lv = cell_fields[col]["levels"]
                if "dominant_cell_type" in pb.columns:
                    dom = pb["dominant_cell_type"].reindex(samples).astype(str)
                    sample_values[col] = [lv.index(x) if x in lv else 65535 for x in dom]
                factors.append(dict(key=col, label=label, kind="categorical",
                                    scope="cell", by_code=True,
                                    sample_summary=("most common label in the sample"
                                                    if "dominant_cell_type" in pb.columns
                                                    else None),
                                    levels=lv))
            continue
        if kind == "cellnum":
            if col in cell_fields:
                # the pseudobulk view shows this sample's median, binned on the
                # same edges as the cells, so switching view keeps the meaning
                med = f"median_{col}"
                if med in pb.columns:
                    sample_values[col] = [int(c) for c in
                                          cell_fields[col]["_mapper"](pb[med].reindex(samples))]
                factors.append(dict(key=col, label=label, kind="categorical",
                                    ordinal=True, scope="cell", by_code=True,
                                    sample_summary=("median across the sample's cells"
                                                    if med in pb.columns else None),
                                    levels=cell_fields[col]["levels"]))
            continue
        if col not in pb.columns:
            continue
        if kind == "numeric":
            v = pd.to_numeric(pb[col], errors="coerce").reindex(samples)
            if v.notna().sum() < 2 or v.nunique() < 2:
                continue
            code, labels, _ = discretise(v)
            sample_values[col] = [int(c) for c in code]
            factors.append(dict(key=col, label=label, kind="categorical",
                                ordinal=True, scope="sample", levels=labels,
                                by_code=True))
        else:
            v = pb[col].astype(str)
            levels = sorted(x for x in v.unique() if x not in ("nan", "unknown"))
            if len(levels) < 2:
                continue
            sample_values[col] = [str(v.get(s)) for s in samples]
            factors.append(dict(key=col, label=label, kind="categorical",
                                scope="sample", levels=levels))

    # ---- per-sample detail shown in the tooltip and the rail
    detail_cols = [c for c, _, k in PRIORITY_FACTORS + SECONDARY_FACTORS
                   if c in pb.columns and k != "cell"]
    detail = {}
    for s in samples:
        row = pb.loc[s]
        detail[s] = {c: fmt(row.get(c)) for c in detail_cols}
        for c in ("n_cells_in_joint", "median_n_genes", "median_total_counts",
                  "median_pct_mt", "dominant_cell_type"):
            if c in pb.columns:
                detail[s][c] = fmt(row.get(c))

    # ---- factor ranking, for the context strip
    ranking = []
    rk = os.path.join(joint_dir, "factor_ranking_pseudobulk.csv")
    if os.path.exists(rk):
        r = pd.read_csv(rk).head(6)
        label_of = {c: l for c, l, _ in PRIORITY_FACTORS + SECONDARY_FACTORS}
        label_of.update({
            "cell_type_sheet": "Cell type (sheet)", "sequencing_depth": "Sequencing depth",
            "n_cells": "Cells per sample", "pct_mt": "% mitochondrial",
            "rt_temp": "RT temperature", "rt_duration": "RT duration",
            "tso_conc": "TSO concentration", "betaine_M": "Betaine",
            "trehalose_M": "Trehalose", "elution_volume": "Elution volume",
            "rt_enzyme_conc": "RT enzyme conc"})
        for _, row in r.iterrows():
            ranking.append(dict(
                factor=label_of.get(row["factor"], row["factor"]),
                share=float(row.get("share_of_captured_variance") or 0)))

    # ---- cell-type composition and marker-gene layers
    ct_levels = cell_fields.get("predicted_cell_type", {}).get("levels", [])
    comp = composition_payload(cells_all, samples, ct_levels) if ct_levels else None
    markers = (marker_payload(joint_dir, cells_all, keep_pos, samples, ct_levels,
                              max_marker_cells=max_marker_cells, seed=seed)
               if ct_levels else None)

    for v in cell_fields.values():
        v.pop("_mapper", None)

    return dict(
        composition=comp, markers=markers,
        n_cells=int(len(cells)), n_cells_total=int(n_total),
        n_samples=len(samples), samples=samples,
        sample_codes=b64(scode, np.uint16),
        embeddings=embeddings, pseudobulk=pb_pts,
        cell_fields=cell_fields, factors=factors,
        sample_values=sample_values, detail=detail, ranking=ranking,
        series_light=SERIES_LIGHT, series_dark=SERIES_DARK,
        series_names_light=SERIES_NAMES_LIGHT,
        series_names_dark=SERIES_NAMES_DARK,
        ordinal_light=ORDINAL_LIGHT, ordinal_dark=ORDINAL_DARK,
        ordinal_names_light=ORDINAL_NAMES_LIGHT,
        ordinal_names_dark=ORDINAL_NAMES_DARK,
        expr_light=EXPR_LIGHT, expr_dark=EXPR_DARK,
        expr_names_light=EXPR_NAMES_LIGHT, expr_names_dark=EXPR_NAMES_DARK)


DEPTH_LABELS = {"raw": "Native depth", "ds3000": "3000 UMIs/cell",
                "ds5000": "5000 UMIs/cell", "ds1000": "1000 UMIs/cell"}
SET_LABELS = {"all": "All samples", "sheet2": "Sheet-2 set"}


def build_combined(specs, max_cells, seed=0, max_marker_cells=25_000):
    """One payload holding several runs, switchable in the page.

    `specs` is a list of (depth_key, set_key, joint_dir). Each run is built with
    the usual per-run payload, so nothing about a single view changes; the page
    just gains two more controls.
    """
    datasets, depths, sets = {}, [], []
    for depth, sset, path in specs:
        key = f"{depth}|{sset}"
        print(f"  {key:16s} <- {path}")
        pl = build_payload(path, max_cells, seed, max_marker_cells)
        pl["depth"] = depth
        pl["set"] = sset
        datasets[key] = pl
        if depth not in [d[0] for d in depths]:
            depths.append([depth, DEPTH_LABELS.get(depth, depth)])
        if sset not in [x[0] for x in sets]:
            sets.append([sset, SET_LABELS.get(sset, sset)])

    order = [d[0] for d in depths]
    depths.sort(key=lambda d: ("raw", "ds5000", "ds3000", "ds1000").index(d[0])
                if d[0] in ("raw", "ds5000", "ds3000", "ds1000") else 99)
    sets.sort(key=lambda x: 0 if x[0] == "all" else 1)
    default = f"{depths[0][0]}|{sets[0][0]}"
    if default not in datasets:
        default = next(iter(datasets))
    return dict(datasets=datasets, depths=depths, sets=sets, default=default)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--output-root", default=C.OUTPUT_ROOT)
    p.add_argument("--depth", default="raw", help="raw, 5000, 3000 or 1000")
    p.add_argument("--max-cells", type=int, default=MAX_CELLS_DEFAULT)
    p.add_argument("--max-marker-cells", type=int, default=MARKER_CELLS_DEFAULT,
                   help="cells carrying marker-gene expression for the UMAP "
                        "overlay (the heatmap always uses every cell); "
                        f"default {MARKER_CELLS_DEFAULT:,}. 0 disables the "
                        "per-cell gene layer.")
    p.add_argument("--out", default=None)
    p.add_argument("--artifact", action="store_true",
                   help="emit body-only content for publishing as an Artifact")
    p.add_argument("--dataset", action="append", default=None,
                   metavar="DEPTH:SET:DIR",
                   help="add a run to a combined page, e.g. "
                        "raw:all:/path/to/raw/comparison/joint . "
                        "Repeat for each run; the page gains depth and "
                        "sample-set switches.")
    args = p.parse_args(argv)

    from .artifact_template import render

    if args.dataset:
        specs = []
        for spec in args.dataset:
            parts = spec.split(":", 2)
            if len(parts) != 3:
                raise SystemExit(f"--dataset must be DEPTH:SET:DIR, got {spec!r}")
            specs.append(tuple(parts))
        print(f"combining {len(specs)} runs:")
        payload = build_combined(specs, args.max_cells,
                                 max_marker_cells=args.max_marker_cells)
        html = render(payload, artifact=args.artifact, combined=True)
        out = args.out or os.path.join(args.output_root,
                                       "embedding_explorer_combined.html")
        with open(out, "w", encoding="utf-8") as fh:
            fh.write(html)
        tot = sum(d["n_cells"] for d in payload["datasets"].values())
        print(f"wrote {out}  ({os.path.getsize(out)/1e6:.1f} MB, "
              f"{len(payload['datasets'])} runs, {tot:,} cells in total)")
        return 0

    tag = "raw" if args.depth == "raw" else f"ds{int(args.depth)}"
    joint_dir = os.path.join(args.output_root, tag, "comparison", "joint")
    payload = build_payload(joint_dir, args.max_cells,
                            max_marker_cells=args.max_marker_cells)
    payload["depth"] = tag

    html = render(payload, artifact=args.artifact)
    default = "embedding_explorer_artifact.html" if args.artifact else "embedding_explorer.html"
    out = args.out or os.path.join(joint_dir, default)
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(html)
    print(f"wrote {out}  ({os.path.getsize(out)/1e6:.1f} MB, "
          f"{payload['n_cells']:,} of {payload['n_cells_total']:,} cells, "
          f"{payload['n_samples']} samples)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
