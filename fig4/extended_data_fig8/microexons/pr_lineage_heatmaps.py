#!/usr/bin/env python3
"""
pr_lineage_heatmaps.py
======================

Heatmaps for the microexon program and the domain-changing isoform switches of the
all19 long-read atlas, drawn in the style of Figure 4B (RdBu_r, age / cell-type strips,
Liberation Sans 7 / 6 / 5.5 pt, editable text: pdf.fonttype 42).

H1  domain switches x cell type      (pseudobulk all19, cell-type level)
H2  microexons, photoreceptor lineage, cell type x organoid stage
                                     (pseudobulk all19, sample x cell type, pooled per stage)
H3  microexons along the photoreceptor lineage, per cell:
    std13 progenitors (ordered by age) -> Monocle 3 rod path / cone path of the
    std13 timecourse (Figure 4A), equal-cell bins; SRRM3 / SRRM4 / PTBP1 rows on top
H4  domain switches along the same per-cell lineage (pairs that change along it)

Values: share of one isoform within its pair, summed UMIs per column
        (microexons: inclusion = inc / (inc + skip); domain switches: cell-type isoform /
        (cell-type isoform + partner)). Colour centre 0.5 = both isoforms used equally.
H1 and H2 need only the pseudobulk exports; H3 and H4 need the atlas h5ad and the
lineage positions table (MODE = "all").

Edit CONFIG, then:  python pr_lineage_heatmaps.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.patches import Rectangle

ATLAS = f"{_FLIGHTSEQ_DATA}/all19_atlas/release"
LATEST = (f"{_FLIGHTSEQ_DATA}/"
          "isoform_specific_functional_analysis_latest_atlas")
FOLLOWUP = f"{LATEST}/domain_sequence_followup"
EXPORT = f"{LATEST}/isoform_function_export"

CONFIG = {
    "MODE": "all",                     # "pseudobulk" (H1, H2) or "all" (H1-H4; needs H5AD)
    # ---- inputs
    "PAIRS": f"{FOLLOWUP}/tables/isoform_pairs.tsv.gz",
    "UNIQUE_PAIRS": f"{FOLLOWUP}/tables/unique_pairs_with_flags.tsv.gz",   # strict flag
    "FEATURES": f"{FOLLOWUP}/tables/isoform_features.tsv.gz",
    "PFAM_HITS": f"{FOLLOWUP}/tables/pfam_hits_merged.tsv.gz",
    "EXONS": f"{EXPORT}/isoform_exons.tsv.gz",
    "PB_CELLTYPE": f"{EXPORT}/pseudobulk_all19_celltype.tsv.gz",
    "PB_SAMPLE_CELLTYPE": f"{EXPORT}/pseudobulk_all19_sample_celltype.tsv.gz",
    "SAMPLE_DESIGN": f"{ATLAS}/sample_design.tsv",
    "H5AD": f"{ATLAS}/all19_final_atlas.h5ad",
    "COUNTS_LAYER": "counts",          # raw UMIs; falls back to X
    "CELLTYPE_OBS": "cell_type",
    "LINEAGE_POS": f"{FOLLOWUP}/heatmaps/lineage_positions_std13.tsv.gz",  # cell_id, pos_rod, pos_cone, ...
    # ---- outputs
    "OUT_DIR": f"{FOLLOWUP}/heatmaps",
    # ---- selection
    "EXCLUDE_CELLTYPES": ["Unresolved", "RGC-like", "Vascular"],
    "DOMAIN_MIN_NEW_FRAC": 0.5,        # gained/lost Pfam envelope >= 50% in differing residues
    "DOMAIN_MECH_CLASSES": None,       # None = every mechanism class (class shown per row)
    "DROP_SAME_CDNA": True,            # samples sharing cDNA with another (BD180c_ribodepleted)
    "MIN_UMIS_CELL": 20,               # pair UMIs per heatmap cell, pseudobulk; fewer = grey
    "MIN_UMIS_BIN": 10,                # pair UMIs per per-cell bin; fewer = grey
    "MIN_FRAC_COVERED": 0.75,          # rows need this share of columns above the UMI floor
    # ---- per-cell lineage (H3, H4)
    "PROG_CELLTYPE": "Progenitors",
    "PROG_STD13_ONLY": True,           # progenitors from the std13 samples, like the paths
    "N_PROG_BINS": 3,
    "N_PATH_BINS": 16,
    "PATHS": [("rod", "Rods", "Rod_photoreceptors"), ("cone", "Cones", "Cone_photoreceptors")],
    "REGULATORS": ["SRRM3", "SRRM4", "PTBP1"],
    "H1_MIN_RANGE": 0.25,              # H1 rows: pair share varies >= this across cell types
    "H4_MIN_RANGE": 0.25,              # domain pairs whose share changes >= this along a path
    # ---- style (Figure 4)
    "FONT": "Liberation Sans",
    "SIZES": (7, 6, 5.5),
    "ROW_MM": 2.25,
    "COL_MM": 3.2,
    "BIN_MM": 1.5,
}

CT_ORDER = ["Progenitors", "Cycling_cells", "Precursors", "Rod_photoreceptors", "Cone_photoreceptors",
            "Bipolar_cells", "Amacrine_cells", "Horizontal_cells", "Muller_glia", "Glia", "RPE_cells"]
CELL_COLORS = {"Precursors": "mediumpurple", "Progenitors": "darkmagenta", "Cycling_cells": "mediumvioletred",
               "Rod_photoreceptors": "seagreen", "Cone_photoreceptors": "tomato", "Bipolar_cells": "darkorange",
               "Amacrine_cells": "gold", "Horizontal_cells": "olive", "Muller_glia": "royalblue", "Glia": "teal",
               "RPE_cells": "saddlebrown"}
ABBR = {"Progenitors": "Prog.", "Precursors": "PP", "Rod_photoreceptors": "Rods", "Cone_photoreceptors": "Cones",
        "Bipolar_cells": "BC", "Amacrine_cells": "AC", "Horizontal_cells": "HC", "Muller_glia": "MG",
        "Cycling_cells": "CC", "Glia": "Glia", "RPE_cells": "RPE"}
MECH_ABBR = {"GENCODE-exact": "exact", "FlightCollapse-discovered (novel splicing)": "novel splicing",
             "GENCODE-compatible (novel end)": "novel end", "Incomplete/other locus structure": "incomplete"}
HEAT_CMAP = mpl.colormaps["RdBu_r"]
REG_CMAP = mpl.colormaps["PuOr_r"]
DELTA_CMAP = mpl.colormaps["PuOr_r"]
WEEK_CMAP = LinearSegmentedColormap.from_list("wk", ["#f0f0f0", "#3a3a3a"])
MISSING = "#d9d9d9"
GREY_TXT = "#555555"


def style():
    b, s, t = CONFIG["SIZES"]
    mpl.rcParams.update({
        "font.family": CONFIG["FONT"], "font.size": b, "axes.labelsize": s, "xtick.labelsize": t,
        "ytick.labelsize": t, "pdf.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": 0.5,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2,
        "legend.frameon": False})


# ============================================================================ pairs
def diff_masks(p1, p2):
    pre = 0
    for a, b in zip(p1, p2):
        if a != b:
            break
        pre += 1
    suf = 0
    while suf < min(len(p1), len(p2)) - pre and p1[len(p1) - 1 - suf] == p2[len(p2) - 1 - suf]:
        suf += 1
    m1, m2 = np.zeros(len(p1), bool), np.zeros(len(p2), bool)
    m1[pre:len(p1) - suf] = True
    m2[pre:len(p2) - suf] = True
    return m1, m2


def domain_change(F, dom, t, p):
    """Pfam families present in one protein only, whose envelope lies mostly in differing residues"""
    p1, p2 = F.protein.get(t), F.protein.get(p)
    if not isinstance(p1, str) or not isinstance(p2, str) or p1 == p2:
        return ""
    if not (F.cds_complete.get(t) and F.cds_complete.get(p)):
        return ""
    m1, m2 = diff_masks(p1, p2)
    c1 = Counter(n for *_, n in dom.get(t, []))
    c2 = Counter(n for *_, n in dom.get(p, []))
    hits = []
    for pid, m, extra, sign in ((t, m1, c1 - c2, "+"), (p, m2, c2 - c1, "−")):
        for a, b, n in dom.get(pid, []):
            if extra.get(n, 0) > 0:
                seg = m[a - 1:b]
                if len(seg) and seg.mean() >= CONFIG["DOMAIN_MIN_NEW_FRAC"]:
                    hits.append(sign + n)
    return " ".join(sorted(set(hits), key=lambda s: (s[0] != "+", s)))


def microexon_coords(exons, inc, skip):
    """the <=30 nt exon present in the inclusion isoform only -> (start, end) or None"""
    a = {(s, e) for s, e in exons.get(inc, [])}
    b = {(s, e) for s, e in exons.get(skip, [])}
    extra = sorted(((e - s + 1, s, e) for s, e in a - b if e - s + 1 <= 30))
    return (extra[0][1], extra[0][2]) if extra else None


def load_pairs():
    P = pd.read_csv(CONFIG["PAIRS"], sep="\t", low_memory=False)
    P = P[(P.group == "candidate") & ~P.cell_type.isin(CONFIG["EXCLUDE_CELLTYPES"])]
    strict = set()
    if os.path.exists(CONFIG["UNIQUE_PAIRS"]):
        u = pd.read_csv(CONFIG["UNIQUE_PAIRS"], sep="\t", usecols=["transcript_id", "partner_id", "strict"])
        strict = {(r.transcript_id, r.partner_id) for r in u.itertuples() if r.strict}
    ex = pd.read_csv(CONFIG["EXONS"], sep="\t", usecols=["transcript_id", "start", "end"])
    exons = {t: list(zip(g.start, g.end)) for t, g in ex.groupby("transcript_id", sort=False)}

    # microexon pairs: one inclusion / skipping pair per unordered transcript pair
    m = P[(P.ev_microexon_inc > 0) ^ (P.ev_microexon_skip > 0)].copy()
    m["inc"] = np.where(m.ev_microexon_inc > 0, m.transcript_id, m.partner_id)
    m["skip"] = np.where(m.ev_microexon_inc > 0, m.partner_id, m.transcript_id)
    m["strict"] = [(a, b) in strict for a, b in zip(m.transcript_id, m.partner_id)]
    xy = [microexon_coords(exons, a, b) for a, b in zip(m.inc, m.skip)]
    m["mx"] = [f"{c[0]}-{c[1]}" if c else f"{a}|{b}" for c, a, b in zip(xy, m.inc, m.skip)]
    m["len_nt"] = [c[1] - c[0] + 1 if c else np.nan for c in xy]
    # one row per microexon: UMIs of every inclusion / skipping isoform pair that carries it
    me = (m.groupby(["gene", "mx"])
          .agg(inc=("inc", lambda s: tuple(sorted(set(s)))), skip=("skip", lambda s: tuple(sorted(set(s)))),
               n_pairs=("inc", "size"), cts=("cell_type", lambda s: ";".join(sorted(set(s)))),
               strict=("strict", "any"), len_nt=("len_nt", "first"), mech=("mechanism_class", "first"))
          .reset_index())
    me = me.rename(columns={"mx": "microexon"})

    # domain-changing pairs, oriented on the first called cell type in CT_ORDER
    F = pd.read_csv(CONFIG["FEATURES"], sep="\t", index_col=0)
    pf = pd.read_csv(CONFIG["PFAM_HITS"], sep="\t").dropna(subset=["pfam_name"])
    dom = defaultdict(list)
    for r in pf.itertuples():
        dom[r.protein_id].append((int(r.env_from), int(r.env_to), r.pfam_name))
    d = (P.groupby(["gene", "transcript_id", "partner_id"])
         .agg(cts=("cell_type", lambda s: sorted(set(s), key=CT_ORDER.index)), dmax=("delta_usage", "max"),
              mech=("mechanism_class", "first"), pchange=("protein_change", "first")).reset_index())
    if CONFIG["DOMAIN_MECH_CLASSES"]:
        d = d[d.mech.isin(CONFIG["DOMAIN_MECH_CLASSES"])]
    d["dom"] = [domain_change(F, dom, t, p) for t, p in zip(d.transcript_id, d.partner_id)]
    d = d[d.dom != ""].copy()
    d["strict"] = [(a, b) in strict for a, b in zip(d.transcript_id, d.partner_id)]
    d["key"] = [tuple(sorted(x)) for x in zip(d.transcript_id, d.partner_id)]
    d["first_ct"] = [CT_ORDER.index(c[0]) for c in d.cts]
    rows = []
    for k, g in d.sort_values(["first_ct", "dmax"], ascending=[True, False]).groupby("key", sort=False):
        r = g.iloc[0].to_dict()
        rev = [c for x in g.itertuples() if x.transcript_id != r["transcript_id"] for c in x.cts]
        r["cts_rev"] = sorted(set(rev), key=CT_ORDER.index)
        r["strict"] = bool(g.strict.any())
        rows.append(r)
    dp = pd.DataFrame(rows).sort_values(["first_ct", "dmax"], ascending=[True, False]).reset_index(drop=True)
    return me, dp


# ============================================================================ pseudobulk
def as_list(x):
    return list(x) if isinstance(x, (list, tuple)) else [x]


def pair_share(counts, a, b):
    """counts: DataFrame transcript x column -> (share of a in a+b, a+b UMIs); a, b: id or ids"""
    ca = counts.reindex(as_list(a)).fillna(0).to_numpy().sum(0)
    cb = counts.reindex(as_list(b)).fillna(0).to_numpy().sum(0)
    n = ca + cb
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, ca / n, np.nan), n


def h1_domain_by_celltype(dp):
    pb = pd.read_csv(CONFIG["PB_CELLTYPE"], sep="\t")
    pb = pb[pb.cell_type.isin(CT_ORDER)]
    cnt = pb.pivot_table(index="transcript_id", columns="cell_type", values="sum_counts", aggfunc="sum",
                         fill_value=0)[CT_ORDER]
    V, N = [], []
    for r in dp.itertuples():
        s, n = pair_share(cnt, r.transcript_id, r.partner_id)
        V.append(s)
        N.append(n)
    V, N = np.array(V), np.array(N)
    V[N < CONFIG["MIN_UMIS_CELL"]] = np.nan
    with np.errstate(all="ignore"):
        rng = np.nanmax(V, 1) - np.nanmin(V, 1)
    out = dp[["gene", "transcript_id", "partner_id", "mech", "dom", "strict", "dmax"]].copy()
    out["called_in"] = [";".join(c) for c in dp.cts]
    out["called_reverse_in"] = [";".join(c) for c in dp.cts_rev]
    out["share_range"] = rng
    out["shown"] = np.nan_to_num(rng) >= CONFIG["H1_MIN_RANGE"]
    tab = pd.concat([out, pd.DataFrame(V, columns=[f"share_{c}" for c in CT_ORDER]),
                     pd.DataFrame(N, columns=[f"umis_{c}" for c in CT_ORDER])], axis=1)
    return V, N, tab


def stage_columns(sd):
    st = (sd.groupby("stage").age_week.agg(["min", "max"]).sort_values("min"))
    lab = {s: (f"w{a}" if a == b else f"w{a}–{b}") for s, (a, b) in st.iterrows()}
    return list(st.index), lab, st["min"].to_dict(), st["max"].to_dict()


def h2_microexon_by_stage(me):
    sd = pd.read_csv(CONFIG["SAMPLE_DESIGN"], sep="\t")
    if CONFIG["DROP_SAME_CDNA"] and "same_cdna_as" in sd.columns:
        sd = sd[sd.same_cdna_as.isna()]
    sc = pd.read_csv(CONFIG["PB_SAMPLE_CELLTYPE"], sep="\t")
    sc = sc[sc["sample"].isin(sd["sample"])]
    sc["stage"] = sc["sample"].map(dict(zip(sd["sample"], sd["stage"])))
    stages, slab, smin, smax = stage_columns(sd)
    cts = ["Progenitors", "Precursors", "Rod_photoreceptors", "Cone_photoreceptors"]
    cols = [(c, s) for c in cts for s in stages]
    cnt = (sc[sc.cell_type.isin(cts)]
           .pivot_table(index="transcript_id", columns=["cell_type", "stage"], values="sum_counts",
                        aggfunc="sum", fill_value=0))
    cnt = cnt.reindex(columns=pd.MultiIndex.from_tuples(cols), fill_value=0)
    ncell = sc.groupby(["cell_type", "stage", "sample"]).n_cells.max().groupby(level=[0, 1]).sum()
    nsamp = sc.groupby(["cell_type", "stage"])["sample"].nunique()
    V, N = [], []
    for r in me.itertuples():
        s, n = pair_share(cnt, r.inc, r.skip)
        V.append(s)
        N.append(n)
    V, N = np.array(V), np.array(N)
    V[N < CONFIG["MIN_UMIS_CELL"]] = np.nan
    # all-event index per column
    inc_all = sorted({t for x in me.inc for t in x})
    skip_all = sorted({t for x in me.skip for t in x} - set(inc_all))
    ii = cnt.reindex(inc_all).fillna(0).to_numpy().sum(0)
    ss = cnt.reindex(skip_all).fillna(0).to_numpy().sum(0)
    idx = ii / np.maximum(ii + ss, 1)
    meta = pd.DataFrame({"cell_type": [c for c, _ in cols], "stage": [s for _, s in cols],
                         "label": [slab[s] for _, s in cols],
                         "week_mid": [(smin[s] + smax[s]) / 2 for _, s in cols],
                         "n_cells": [ncell.get((c, s), 0) for c, s in cols],
                         "n_samples": [nsamp.get((c, s), 0) for c, s in cols], "index_all": idx})
    return V, N, meta


# ============================================================================ per-cell lineage
def load_lineage_cells(tids, genes):
    import anndata as ad
    import scipy.sparse as sp
    pos = pd.read_csv(CONFIG["LINEAGE_POS"], sep="\t")
    a = ad.read_h5ad(CONFIG["H5AD"], backed="r")
    obs = a.obs
    ct = obs[CONFIG["CELLTYPE_OBS"]].astype(str)
    in13 = obs["in_std13"].astype(bool) if "in_std13" in obs.columns else pd.Series(True, index=obs.index)
    prog = obs.index[(ct == CONFIG["PROG_CELLTYPE"]) & (in13 if CONFIG["PROG_STD13_ONLY"] else True)]
    keep = pd.Index(pos.cell_id).intersection(obs.index).union(prog)
    rows = np.sort(obs.index.get_indexer(keep))
    var = pd.Index(a.var_names)
    gcol = next((c for c in ["gene", "gene_name", "gene_symbol", "gene_key"] if c in a.var.columns), None)
    vgenes = (a.var[gcol].astype(str).values if gcol else
              pd.Series(var).str.extract(r"^[A-Za-z]{2}_(.+)_[0-9a-f]{14}$")[0].fillna("").values)
    sub = a[rows].to_memory()
    X = sub.layers[CONFIG["COUNTS_LAYER"]] if CONFIG["COUNTS_LAYER"] in sub.layers else sub.X
    X = sp.csc_matrix(X)
    tot = np.asarray(X.sum(1)).ravel()
    tcols = {t: var.get_loc(t) for t in tids if t in var}
    T = pd.DataFrame({t: np.asarray(X[:, j].todense()).ravel() for t, j in tcols.items()},
                     index=sub.obs_names)
    G = pd.DataFrame({g: np.asarray(X[:, np.where(vgenes == g)[0]].sum(1)).ravel() for g in genes},
                     index=sub.obs_names)
    G = np.log1p(G.div(np.maximum(tot, 1), axis=0) * 1e4)
    cells = pd.DataFrame({"cell_type": ct.loc[sub.obs_names].values,
                          "week": obs.loc[sub.obs_names, "week"].values if "week" in obs.columns else np.nan},
                         index=sub.obs_names)
    cells = cells.join(pos.set_index("cell_id")[[f"pos_{k}" for k, *_ in CONFIG["PATHS"]]], how="left")
    cells["is_prog"] = cells.index.isin(prog)
    return cells, T, G


def lineage_bins(cells):
    """columns: progenitor bins (ordered by age) then equal-cell bins along each path"""
    rng = np.random.default_rng(0)
    pr = cells[cells.is_prog].copy()
    pr["o"] = pr.week + rng.uniform(0, 0.5, len(pr))
    pr = pr.sort_values("o")
    pbins = np.array_split(pr.index.to_numpy(), CONFIG["N_PROG_BINS"])
    out = {}
    for k, lab, _ in CONFIG["PATHS"]:
        p = cells[cells[f"pos_{k}"].notna() & ~cells.is_prog].sort_values(f"pos_{k}")
        bins = [("Prog.", b) for b in pbins] + [(lab, b) for b in np.array_split(p.index.to_numpy(),
                                                                                  CONFIG["N_PATH_BINS"])]
        meta = pd.DataFrame({"segment": [s for s, _ in bins], "n_cells": [len(b) for _, b in bins],
                             "mean_week": [cells.loc[b, "week"].mean() for _, b in bins],
                             "cell_type": [cells.loc[b, "cell_type"].mode().iat[0] for _, b in bins]})
        out[k] = (bins, meta)
    return out


def binned_share(T, bins, a, b):
    a = [t for t in as_list(a) if t in T]
    b = [t for t in as_list(b) if t in T]
    ca = np.array([T.loc[x, a].to_numpy().sum() for _, x in bins], float)
    cb = np.array([T.loc[x, b].to_numpy().sum() for _, x in bins], float)
    n = ca + cb
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, ca / n, np.nan), n


# ============================================================================ drawing
class Page:
    def __init__(self, w_mm, h_mm):
        self.W, self.H = w_mm, h_mm
        self.fig = plt.figure(figsize=(w_mm / 25.4, h_mm / 25.4))

    def ax(self, x, y, w, h):
        return self.fig.add_axes([x / self.W, 1 - (y + h) / self.H, w / self.W, h / self.H])

    def t(self, x, y, s, size=None, **kw):
        kw.setdefault("fontsize", size or CONFIG["SIZES"][0])
        return self.fig.text(x / self.W, 1 - y / self.H, s, **kw)


def heat(ax, V, cmap, vmin, vmax, missing=MISSING, flip=True):
    ax.set_facecolor(missing)
    ax.pcolormesh(np.ma.masked_invalid(V), cmap=cmap, vmin=vmin, vmax=vmax, edgecolors="face", lw=.15)
    ax.set_xlim(0, V.shape[1])
    ax.set_ylim(V.shape[0], 0) if flip else ax.set_ylim(0, V.shape[0])
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def colorbar(pg, x, y, w, cmap, vmin, vmax, ticks, label, ticklabels=None):
    cb = pg.ax(x, y, w, 1.1)
    c = pg.fig.colorbar(mpl.cm.ScalarMappable(Normalize(vmin, vmax), cmap), cax=cb, orientation="horizontal",
                        ticks=ticks)
    if ticklabels:
        c.set_ticklabels(ticklabels)
    c.outline.set_linewidth(.3)
    cb.tick_params(labelsize=5, length=1, pad=.6, width=.3)
    pg.t(x + w / 2, y - .5, label, size=CONFIG["SIZES"][2], ha="center", va="bottom")


def ct_strip(pg, x, y, w, cts):
    s = pg.ax(x, y, w, 1.3)
    s.set_axis_off()
    for j, c in enumerate(cts):
        col = to_rgb(CELL_COLORS.get(c, "#bbbbbb"))
        s.add_patch(Rectangle((j, 0), 1, 1, fc=col, ec=col, lw=.15))
    s.set_xlim(0, len(cts))
    s.set_ylim(0, 1)


def week_strip(pg, x, y, w, weeks):
    s = pg.ax(x, y, w, 1.3)
    s.set_axis_off()
    s.pcolormesh(np.asarray(weeks, float)[None], cmap=WEEK_CMAP, vmin=20, vmax=38, edgecolors="face", lw=.15)


def draw_h1(V, dp, path):
    b, s, t = CONFIG["SIZES"]
    n, m = V.shape
    RH, CW = CONFIG["ROW_MM"], CONFIG["COL_MM"]
    HX, HY = 16.0, 22.0
    hw = m * CW
    ax_mech = HX + hw + 1.2
    ax_dom = ax_mech + 14.5
    W, H = ax_dom + 50, HY + n * RH + 16
    pg = Page(W, H)
    pg.t(2, 3.2, "Domain-changing isoform switches across cell types", size=b, va="center")
    pg.t(2, 7.0, "share of the cell-type isoform within its pair (pseudobulk UMIs, 19 samples)",
         size=t, va="center", color=GREY_TXT)
    ct_strip(pg, HX, HY - 3.0, hw, CT_ORDER)
    for j, c in enumerate(CT_ORDER):
        pg.t(HX + (j + .5) * CW, HY - 3.6, ABBR[c], size=t, rotation=90, ha="center", va="bottom")
    a = pg.ax(HX, HY, hw, n * RH)
    heat(a, V, HEAT_CMAP, 0, 1)
    for i, r in enumerate(dp.itertuples()):
        for c in r.cts:
            a.scatter(CT_ORDER.index(c) + .5, i + .5, s=4.5, c="black", edgecolor="white", lw=.4, zorder=3)
        for c in r.cts_rev:
            a.scatter(CT_ORDER.index(c) + .5, i + .5, s=4.5, facecolor="white", edgecolor="black", lw=.45, zorder=3)
        y = HY + (i + .5) * RH
        pg.t(HX - .6, y, r.gene, size=t, ha="right", va="center", fontstyle="italic",
             fontweight="bold" if r.strict else "normal")
        pg.t(ax_mech, y, MECH_ABBR.get(r.mech, r.mech), size=t, va="center", color=GREY_TXT)
        dom = r.dom if len(r.dom) <= 44 else r.dom[:43] + "…"
        pg.t(ax_dom, y, dom, size=t, va="center")
    pg.t(ax_mech, HY - 1.2, "structure class", size=t, color=GREY_TXT, va="bottom")
    pg.t(ax_dom, HY - 3.6, "Pfam domains (+ gained, − lost", size=t, color=GREY_TXT, va="bottom")
    pg.t(ax_dom, HY - 1.2, "in the cell-type isoform)", size=t, color=GREY_TXT, va="bottom")
    ky = HY + n * RH + 5.5
    colorbar(pg, HX, ky, 16, HEAT_CMAP, 0, 1, [0, .5, 1], "share of cell-type isoform", ["0", "0.5", "1"])
    lx = HX + 22
    a2 = pg.ax(lx, ky - .3, 2, 1.6)
    a2.set_axis_off()
    a2.scatter([1], [.5], s=4.5, c="black", edgecolor="white", lw=.4)
    a2.set_xlim(0, 2)
    a2.set_ylim(0, 1)
    pg.t(lx + 2.2, ky + .5, "called in this cell type", size=t, va="center")
    a3 = pg.ax(lx + 26, ky - .3, 2, 1.6)
    a3.set_axis_off()
    a3.scatter([1], [.5], s=4.5, facecolor="white", edgecolor="black", lw=.45)
    a3.set_xlim(0, 2)
    a3.set_ylim(0, 1)
    pg.t(lx + 28.2, ky + .5, "partner called here (reverse switch)", size=t, va="center")
    pg.t(HX, ky + 5.0, "bold gene: replicates across samples (strict set); grey: < "
         f"{CONFIG['MIN_UMIS_CELL']} pair UMIs", size=t, va="center", color=GREY_TXT)
    pg.fig.savefig(path)
    return pg.fig


def draw_microexon(blocks, rows, path, title, subtitle, reg=None, index_rows=None, delta=None,
                   delta_label="Δ inclusion", notes=None, value_label="inclusion (inc / inc + skip)"):
    """blocks: list of (header, V [n x m], meta with cell_type / mean_week / segment, gap_after_prog)"""
    b, s, t = CONFIG["SIZES"]
    n = len(rows)
    RH = CONFIG["ROW_MM"]
    HX = 24.0
    nreg = 0 if reg is None else len(reg[0])
    top = 17.0 + (nreg * RH + 2.0 if nreg else 0) + (RH + 1.5 if index_rows is not None else 0)
    widths = [blk[1].shape[1] * blk[3] for blk in blocks]
    gap = 6.0
    dx = HX + sum(widths) + gap * (len(blocks) - 1) + 1.5
    W = dx + (4 if delta is not None else 0) + (max(len(x) for x in notes) * 1.05 + 4 if notes else 6)
    H = top + n * RH + 22
    pg = Page(W, H)
    pg.t(2, 3.2, title, size=b, va="center")
    pg.t(2, 7.0, subtitle, size=t, va="center", color=GREY_TXT)
    x0 = HX
    for bi, (hdr, V, meta, cw) in enumerate(blocks):
        w = V.shape[1] * cw
        pg.t(x0 + w / 2, 10.6, hdr, size=s, ha="center", va="center", fontweight="bold",
             color=CELL_COLORS.get(meta.get("hdr_ct", [None])[0] if isinstance(meta, dict) else None, "black"))
        week_strip(pg, x0, 12.2, w, meta["mean_week"])
        ct_strip(pg, x0, 14.2, w, list(meta["cell_type"]))
        if bi == 0:
            pg.t(x0 - .6, 12.85, "age", size=t, ha="right", va="center", color=GREY_TXT)
            pg.t(x0 - .6, 14.85, "cell type", size=t, ha="right", va="center", color=GREY_TXT)
        y = 17.0
        if nreg:
            a = pg.ax(x0, y, w, nreg * RH)
            heat(a, reg[2][bi], REG_CMAP, -2, 2)
            if bi == 0:
                for i, g in enumerate(reg[0]):
                    pg.t(x0 - .6, y + (i + .5) * RH, g, size=t, ha="right", va="center", fontstyle="italic")
            y += nreg * RH + 2.0
        if index_rows is not None:
            a = pg.ax(x0, y, w, RH)
            heat(a, index_rows[bi][None], HEAT_CMAP, 0, 1)
            if bi == 0:
                pg.t(x0 - .6, y + RH / 2, "all events", size=t, ha="right", va="center", fontweight="bold")
            y += RH + 1.5
        a = pg.ax(x0, y, w, n * RH)
        heat(a, V, HEAT_CMAP, 0, 1)
        seg = list(meta["segment"]) if "segment" in meta else None
        if seg:
            k = sum(1 for z in seg if z == seg[0])
            a.axvline(k, color="white", lw=1.2)
            pg.t(x0 + k * cw / 2, y + n * RH + 1.3, seg[0], size=t, ha="center", va="center", color=GREY_TXT)
            pg.t(x0 + k * cw + .3, y + n * RH + 1.3, "early", size=t, ha="left", va="center", color=GREY_TXT)
            pg.t(x0 + w - .3, y + n * RH + 1.3, "late", size=t, ha="right", va="center", color=GREY_TXT)
            pg.t(x0 + (k * cw + w) / 2, y + n * RH + 1.3, "→", size=t, ha="center", va="center", color=GREY_TXT)
        else:
            for j, lab in enumerate(meta["label"]):
                pg.t(x0 + (j + .5) * cw, y + n * RH + .8, lab, size=t, rotation=90, ha="center", va="top")
        x0 += w + gap
    ytop = top
    for i, r in enumerate(rows):
        yy = ytop + (i + .5) * RH
        pg.t(HX - (6.2 if r[1] else .6), yy, r[0], size=t, ha="right", va="center", fontstyle="italic",
             fontweight="bold" if r[2] else "normal")
        if r[1]:
            pg.t(HX - .6, yy, r[1], size=t, ha="right", va="center", color=GREY_TXT)
        if notes:
            pg.t(dx + (3.2 if delta is not None else 0), yy, notes[i], size=t, va="center")
    if delta is not None:
        a = pg.ax(dx, ytop, 1.8, n * RH)
        heat(a, np.asarray(delta)[:, None], DELTA_CMAP, -1, 1)
        pg.t(dx + .9, ytop + n * RH + 1.3, "Δ", size=t, ha="center", va="center", color=GREY_TXT)
    ky = ytop + n * RH + (11.5 if "segment" not in blocks[0][2] else 6.0)
    bars = [(HEAT_CMAP, 0, 1, [0, .5, 1], value_label, ["0", "0.5", "1"]),
            (WEEK_CMAP, 20, 38, [20, 29, 38], "age (weeks)", None)]
    if delta is not None:
        bars.append((DELTA_CMAP, -1, 1, [-1, 0, 1], delta_label, None))
    if nreg:
        bars.append((REG_CMAP, -2, 2, [-2, 0, 2], "regulator expression (row z)", None))
    for q, (cm, lo, hi, tk, lab, tl) in enumerate(bars):
        colorbar(pg, 4 + (q % 3) * 30, ky + (q // 3) * 6.5, 16, cm, lo, hi, tk, lab, tl)
    ky += ((len(bars) - 1) // 3) * 6.5
    pg.t(4, ky + 4.6, f"bold gene: replicates across samples (strict set); grey: < "
         f"{CONFIG['MIN_UMIS_CELL'] if 'segment' not in blocks[0][2] else CONFIG['MIN_UMIS_BIN']} pair UMIs",
         size=t, va="center", color=GREY_TXT)
    pg.fig.savefig(path)
    return pg.fig


def row_order(V, left, right):
    """order rows by inclusion change from the left columns to the right columns"""
    with np.errstate(all="ignore"):
        d = np.nanmean(V[:, right], 1) - np.nanmean(V[:, left], 1)
    return np.argsort(-np.nan_to_num(d, nan=-9)), d


def zrow(M):
    mu = np.nanmean(M, 1, keepdims=True)
    sd = np.nanstd(M, 1, keepdims=True)
    return (M - mu) / np.where(sd > 0, sd, 1)


# ============================================================================ main
def main():
    style()
    os.makedirs(CONFIG["OUT_DIR"], exist_ok=True)
    O = CONFIG["OUT_DIR"]
    me, dp = load_pairs()
    print(f"microexons: {len(me)} ({me.gene.nunique()} genes); domain-changing pairs: {len(dp)} "
          f"({dp.gene.nunique()} genes)")

    # ---- H1
    V1, N1, tab1 = h1_domain_by_celltype(dp)
    tab1.to_csv(f"{O}/H1_domain_switches_by_celltype.tsv", sep="\t", index=False)
    keep = tab1.shown.to_numpy()
    plt.close(draw_h1(V1[keep], dp[keep].reset_index(drop=True), f"{O}/H1_domain_switches_by_celltype.pdf"))
    print("H1 rows shown:", keep.sum())

    # ---- H2
    V2, N2, meta2 = h2_microexon_by_stage(me)
    cov = np.mean(np.isfinite(V2), 1) >= CONFIG["MIN_FRAC_COVERED"]
    prog = np.where(meta2.cell_type == "Progenitors")[0]
    prc = np.where(meta2.cell_type.isin(["Rod_photoreceptors", "Cone_photoreceptors"]))[0]
    o, d = row_order(V2, prog, prc)
    o = [i for i in o if cov[i]]
    rows = [(me.gene.iat[i], f"{int(me.len_nt.iat[i])} nt" if np.isfinite(me.len_nt.iat[i]) else "",
             bool(me.strict.iat[i])) for i in o]  # gene, microexon length, strict
    t2 = me.copy()
    for j, r in meta2.iterrows():
        t2[f"inc_{r.cell_type}_{r.stage}"] = V2[:, j]
        t2[f"umis_{r.cell_type}_{r.stage}"] = N2[:, j]
    t2["delta_prog_to_PR"] = d
    t2["shown"] = cov
    t2.to_csv(f"{O}/H2_microexons_PR_lineage_by_stage.tsv", sep="\t", index=False)
    meta2.to_csv(f"{O}/H2_columns.tsv", sep="\t", index=False)
    blocks = []
    for ct in ["Progenitors", "Precursors", "Rod_photoreceptors", "Cone_photoreceptors"]:
        jj = np.where(meta2.cell_type == ct)[0]
        mt = {"cell_type": list(meta2.cell_type.iloc[jj]), "mean_week": list(meta2.week_mid.iloc[jj]),
              "label": list(meta2.label.iloc[jj]), "hdr_ct": [ct]}
        blocks.append((ABBR[ct], V2[o][:, jj], mt, CONFIG["COL_MM"]))
    idx_rows = [meta2.index_all.to_numpy()[np.where(meta2.cell_type == ct)[0]]
                for ct in ["Progenitors", "Precursors", "Rod_photoreceptors", "Cone_photoreceptors"]]
    plt.close(draw_microexon(
        blocks, rows, f"{O}/H2_microexons_PR_lineage_by_stage.pdf",
        "Microexon inclusion from progenitors to photoreceptors",
        "isoform-specific microexon pairs; UMIs pooled over the samples of each stage (all19)",
        index_rows=idx_rows))
    print("H2 rows shown:", len(o))

    if CONFIG["MODE"] != "all":
        return
    # ---- H3 / H4 (per cell)
    inc_all = sorted({t for x in me.inc for t in x})
    skip_all = sorted({t for x in me.skip for t in x} - set(inc_all))
    tids = sorted(set(inc_all) | set(skip_all) | set(dp.transcript_id) | set(dp.partner_id))
    cells, T, G = load_lineage_cells(tids, CONFIG["REGULATORS"])
    B = lineage_bins(cells)
    keys = [k for k, *_ in CONFIG["PATHS"]]
    np_ = CONFIG["N_PROG_BINS"]
    VV = {k: np.array([binned_share(T, B[k][0], r.inc, r.skip) for r in me.itertuples()]) for k in keys}
    S3 = {k: VV[k][:, 0, :] for k in keys}
    N3 = {k: VV[k][:, 1, :] for k in keys}
    for k in keys:
        S3[k][N3[k] < CONFIG["MIN_UMIS_BIN"]] = np.nan
    allV = np.hstack([S3[k] for k in keys])
    cov = np.mean(np.isfinite(allV), 1) >= CONFIG["MIN_FRAC_COVERED"]
    left = list(range(np_))
    late = np.concatenate([np.arange(CONFIG["N_PATH_BINS"] // 2, CONFIG["N_PATH_BINS"]) + np_ + i * (np_ + CONFIG["N_PATH_BINS"])
                           for i in range(len(keys))])
    o, d = row_order(allV, left, late)
    o = [i for i in o if cov[i]]
    rows = [(me.gene.iat[i], f"{int(me.len_nt.iat[i])} nt" if np.isfinite(me.len_nt.iat[i]) else "",
             bool(me.strict.iat[i])) for i in o]  # gene, microexon length, strict
    regs = [g for g in CONFIG["REGULATORS"] if g in G.columns]
    blocks, idx_rows, regz = [], [], []
    regall = np.hstack([[[G.loc[x, g].mean() for _, x in B[k][0]] for g in regs] for k in keys])
    regall = zrow(np.asarray(regall, float))
    nb = np_ + CONFIG["N_PATH_BINS"]
    for i, (k, lab, ct) in enumerate(CONFIG["PATHS"]):
        bins, meta = B[k]
        blocks.append((f"Progenitors → {lab}", S3[k][o], {"cell_type": list(meta.cell_type),
                       "mean_week": list(meta.mean_week), "segment": list(meta.segment), "hdr_ct": [ct]},
                       CONFIG["BIN_MM"]))
        ii = np.array([T.loc[x, [t for t in inc_all if t in T]].to_numpy().sum() for _, x in bins], float)
        ss = np.array([T.loc[x, [t for t in skip_all if t in T]].to_numpy().sum() for _, x in bins], float)
        idx_rows.append(ii / np.maximum(ii + ss, 1))
        regz.append(regall[:, i * nb:(i + 1) * nb])
        meta.assign(index_all=idx_rows[-1]).to_csv(f"{O}/H3_bins_{k}.tsv", sep="\t", index=False)
    t3 = me.copy()
    for k in keys:
        for j in range(S3[k].shape[1]):
            t3[f"inc_{k}_bin{j + 1}"] = S3[k][:, j]
    t3["delta_prog_to_late"] = d
    t3["shown"] = cov
    t3.to_csv(f"{O}/H3_microexons_PR_lineage_cells.tsv", sep="\t", index=False)
    plt.close(draw_microexon(
        blocks, rows, f"{O}/H3_microexons_PR_lineage_cells.pdf",
        "Microexon inclusion along the photoreceptor lineage",
        f"std13 progenitors ({np_} bins by age), then the Monocle 3 rod and cone paths "
        f"({CONFIG['N_PATH_BINS']} equal-cell bins each)",
        reg=(regs, None, regz), index_rows=idx_rows))
    print("H3 rows shown:", len(o))

    # ---- H4: domain switches that move along the lineage
    WW = {k: np.array([binned_share(T, B[k][0], r.transcript_id, r.partner_id) for r in dp.itertuples()])
          for k in keys}
    S4 = {k: WW[k][:, 0, :] for k in keys}
    for k in keys:
        S4[k][WW[k][:, 1, :] < CONFIG["MIN_UMIS_BIN"]] = np.nan
    allW = np.hstack([S4[k] for k in keys])
    cov4 = np.mean(np.isfinite(allW), 1) >= CONFIG["MIN_FRAC_COVERED"]
    rng4 = np.nanmax(allW, 1) - np.nanmin(allW, 1)
    keep = cov4 & (np.nan_to_num(rng4) >= CONFIG["H4_MIN_RANGE"])
    o4, d4 = row_order(allW, left, late)
    o4 = [i for i in o4 if keep[i]]
    if o4:
        rows4 = [(dp.gene.iat[i], "", bool(dp.strict.iat[i])) for i in o4]
        blocks4 = [(f"Progenitors → {lab}", S4[k][o4], blocks[i][2], CONFIG["BIN_MM"])
                   for i, (k, lab, ct) in enumerate(CONFIG["PATHS"])]
        t4 = dp.iloc[o4][["gene", "transcript_id", "partner_id", "mech", "dom", "strict"]].copy()
        t4.to_csv(f"{O}/H4_domain_switches_PR_lineage_cells.tsv", sep="\t", index=False)
        fig = draw_microexon(blocks4, rows4, f"{O}/H4_domain_switches_PR_lineage_cells.pdf",
                             "Domain-changing isoform switches along the photoreceptor lineage",
                             "share of the cell-type isoform within its pair (+/−: Pfam domains only in "
                             "the cell-type isoform / only in its partner)",
                             notes=[dp.dom.iat[i] if len(dp.dom.iat[i]) <= 44 else dp.dom.iat[i][:43] + "…"
                                    for i in o4], value_label="share of cell-type isoform")
        plt.close(fig)
    print("H4 rows shown:", len(o4))


if __name__ == "__main__":
    main()
