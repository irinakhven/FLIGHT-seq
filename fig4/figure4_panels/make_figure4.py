"""Figure 4 (FLIGHT-seq): isoform usage along retinal organoid maturation (std13 pooled timecourse).

A  rod, cone and Muller-glia Monocle 3 lineages on the Harmony UMAP of all std13 cells
B  isoform usage within the gene along each lineage (selected rows, 30 equal-cell bins; per-bin age,
   cell type and batch strips in the colours of the lineage page)
C  SNAP25, GNB5 and ATP1B2: isoform shares along the rod and cone paths + chain structures
D  neuronal microexon inclusion index per sample and cell type (all19 atlas), and its median with age
E  microexon inclusion per event, progenitors -> precursors -> rods / cones by organoid stage (all19, H2)
F  four microexon examples: per-cell PSI on the atlas UMAP (needs panel_data/F_microexon_cells.csv.gz from
   extract_microexon_cells.py), a shared cell-type map, and the inclusion / skipping chains around the microexon
Run prep_figure4_data.py first to build panel_data/.

Reads only the tables in panel_data/. Same page conventions as Figure 3 (A4 canvas, mm placement,
Liberation Sans, editable text: pdf.fonttype 42, point clouds rasterised).
Usage: python make_figure4.py
"""
import os
import re
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.patches import Rectangle
import matplotlib.patheffects as pe
from scipy.ndimage import gaussian_filter1d

HERE = Path(__file__).resolve().parent
OUT = Path(os.environ.get("FIG4_OUT", HERE))
CONFIG = dict(
    data=Path(os.environ.get("FIG4_TABLES", HERE / "panel_data")),
    out_pdf=OUT / "Figure4_FLIGHTseq_timecourse.pdf",
    font="Liberation Sans",          # metric-compatible with Arial; set "Arial" where installed
    base_pt=7, small_pt=6, tiny_pt=5.5, letter_pt=9,
    page_mm=(210, 297),
    seed=0,
    heat_vmax=2.0,                   # z-score colour limit of B
    heat_row_mm=1.95,
    umap_bg="#c4c4c4",              # background cells of A
    psi_min_umis=2,                  # F: cells need this many inclusion + skipping UMIs for a PSI
)
# cell-type colours of Figure 3
CELL_COLORS = {"Precursors": "mediumpurple", "Progenitors": "darkmagenta", "Cycling_cells": "mediumvioletred",
               "Rod_photoreceptors": "seagreen", "Cone_photoreceptors": "tomato", "Bipolar_cells": "darkorange",
               "Amacrine_cells": "gold", "Horizontal_cells": "olive", "Muller_glia": "royalblue", "Glia": "teal",
               "RPE_cells": "saddlebrown", "Retinal_ganglion_cells": "black"}
CT_STD13 = {"Photoreceptor_precursors": "Precursors", "Retinal_progenitors": "Progenitors"}   # std13 -> atlas names
ABBR = {"Progenitors": "Prog.", "Precursors": "PP", "Rod_photoreceptors": "Rods", "Cone_photoreceptors": "Cones",
        "Bipolar_cells": "BC", "Amacrine_cells": "AC", "Horizontal_cells": "HC", "Muller_glia": "MG",
        "Cycling_cells": "CC", "Glia": "Glia", "RPE_cells": "RPE"}
LIN = [("rod", "Rods", "Rod_photoreceptors"), ("cone", "Cones", "Cone_photoreceptors"),
       ("glia", "Müller glia", "Muller_glia")]
LINCOL = {k: CELL_COLORS[c] for k, _, c in LIN}
NOVEL_COL = "#7b2cbf"
HEAT_CMAP = mpl.colormaps["RdBu_r"]
# age and batch colours of the lineage page (artifact): week ramp orange -> teal -> indigo over w20-w38;
# batch palette of the page, extended by three colours so that no two batches share one
WEEK_STOPS, WEEK_RANGE = ["#e39a23", "#1b8f84", "#3b2f9e"], (20, 38)
BATCH_COLORS = ["#3d3c38", "#9a9892", "#a0785a", "#5f7f8c", "#c9b99a", "#2f4f5f", "#7d6b91", "#b5838d", "#6b8f71"]


def week_color(w):
    t = (float(w) - WEEK_RANGE[0]) / (WEEK_RANGE[1] - WEEK_RANGE[0])
    a_, b_, u = (WEEK_STOPS[0], WEEK_STOPS[1], t * 2) if t < .5 else (WEEK_STOPS[1], WEEK_STOPS[2], (t - .5) * 2)
    return tuple(np.array(to_rgb(a_)) * (1 - u) + np.array(to_rgb(b_)) * u)
ISO_STYLE = {  # isoform: (colour, short label)
    "SNAP25-202": ("#9a9a9a", "SNAP25-202"), "SNAP25-201": ("#1f5fa8", "SNAP25-201 (MANE)"),
    "GNB5-202": ("#9a9a9a", "GNB5-202"), "GNB5-201": ("#1f5fa8", "GNB5-201 (MANE)"),
    "ATP1B2-201": ("#9a9a9a", "ATP1B2-201 (MANE)"), "ATP1B2 NIC_9 (near ATP1B2-203)": (NOVEL_COL, "ATP1B2 NIC_9"),
    "ATP1B2 NNC_8 (near ATP1B2-201)": ("#c27ad8", "ATP1B2 NNC_8"),
}
GENES_C = [("SNAP25", ["SNAP25-202", "SNAP25-201"]), ("GNB5", ["GNB5-202", "GNB5-201"]),
           ("ATP1B2", ["ATP1B2-201", "ATP1B2 NIC_9 (near ATP1B2-203)", "ATP1B2 NNC_8 (near ATP1B2-201)"])]

W, H = CONFIG["page_mm"]
TT, S, T = CONFIG["base_pt"], CONFIG["small_pt"], CONFIG["tiny_pt"]
mpl.rcParams.update({
    "font.family": CONFIG["font"], "font.size": TT, "axes.labelsize": S, "xtick.labelsize": T, "ytick.labelsize": T,
    "pdf.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": 0.5, "xtick.major.width": 0.5,
    "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2, "xtick.major.pad": 1.2,
    "ytick.major.pad": 1.2, "axes.labelpad": 1.5, "legend.frameon": False, "xtick.direction": "out",
    "ytick.direction": "out"})
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
D = CONFIG["data"]
rng = np.random.default_rng(CONFIG["seed"])


def ax_mm(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def t_mm(x, y, s, **kw):
    kw.setdefault("fontsize", TT)
    return fig.text(x / W, 1 - y / H, s, **kw)


def letter(x, y, s):
    t_mm(x, y, s, fontsize=CONFIG["letter_pt"], fontweight="bold", va="top")


def despine(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def tint_to(c, start=.15):
    r = np.array(to_rgb(c))
    return LinearSegmentedColormap.from_list("t", [1 - start * (1 - r), r * .8])


# ============================================================== A  lineages on the UMAP
AX, AY, AW, AH = 8.0, 13.0, 54.0, 54.0
letter(3, 8, "A")
t_mm(AX + 2, 10.2, "Maturation paths (Monocle 3)", fontsize=TT, va="center")
cells = pd.read_csv(D / "A_umap_cells.csv.gz", index_col=0)
xy = cells[["umap1", "umap2"]].to_numpy()
ax = ax_mm(AX, AY, AW, AH)
ax.set_axis_off()
ax.scatter(xy[:, 0], xy[:, 1], s=.2, c=CONFIG["umap_bg"], lw=0, rasterized=True)
for k, lab, ctn in LIN:
    pos = cells[f"pos_{k}"].to_numpy()
    on = np.isfinite(pos)
    o = np.argsort(pos[on])
    ax.scatter(xy[on][o, 0], xy[on][o, 1], s=.35, c=pos[on][o], cmap=tint_to(LINCOL[k]), vmin=0, vmax=1, lw=0,
               rasterized=True)
for k, lab, ctn in LIN:   # path arrows on top of all clouds
    pos = cells[f"pos_{k}"].to_numpy()
    on = np.isfinite(pos)
    q = pd.qcut(pos[on], 14, labels=False, duplicates="drop")
    px = pd.Series(xy[on, 0]).groupby(q).median().to_numpy()
    py = pd.Series(xy[on, 1]).groupby(q).median().to_numpy()
    px, py = gaussian_filter1d(px, 1.2, mode="nearest"), gaussian_filter1d(py, 1.2, mode="nearest")
    dark = np.array(to_rgb(LINCOL[k])) * .62
    ax.plot(px[:-1], py[:-1], color="white", lw=2.6, solid_capstyle="round", zorder=4)
    ax.plot(px[:-1], py[:-1], color=dark, lw=1.1, solid_capstyle="round", zorder=5)
    ax.annotate("", xy=(px[-1], py[-1]), xytext=(px[-2], py[-2]), zorder=6,
                arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.25", color=dark, lw=1.1,
                                shrinkA=0, shrinkB=0))
    ax.scatter(px[0], py[0], s=9, facecolor="white", edgecolor=dark, lw=.8, zorder=6)
ax.set_xlim(xy[:, 0].min() - .3, xy[:, 0].max() + .3)
ax.set_ylim(xy[:, 1].min() - .3, xy[:, 1].max() + .3)
# cell-type labels at robust centroids (std13 labels)
ctn = cells.cell_type.map(lambda c: CT_STD13.get(c, c))
LABPOS = {}
for c in ["Precursors", "Rod_photoreceptors", "Cone_photoreceptors", "Muller_glia", "Progenitors", "Bipolar_cells",
          "Amacrine_cells", "Horizontal_cells"]:
    m = (ctn == c).to_numpy()
    if m.sum() < 50:
        continue
    LABPOS[c] = np.median(xy[m], 0)
OFFS = {"Precursors": (0, 1.6), "Rod_photoreceptors": (-0.4, -3.6), "Cone_photoreceptors": (2.6, -1.6),
        "Muller_glia": (0.6, -4.2), "Progenitors": (-1.4, 1.6), "Bipolar_cells": (0, 2.0), "Amacrine_cells": (-2.2, 0),
        "Horizontal_cells": (2.0, 0)}
for c, (x0, y0) in LABPOS.items():
    dx, dy = OFFS.get(c, (0, 0))
    ax.text(x0 + dx, y0 + dy, ABBR[c], fontsize=T, ha="center", va="center", color="#555555", zorder=7,
            path_effects=[pe.withStroke(linewidth=1.6, foreground="white")])
# lineage key + position ramp
for i, (k, lab, _) in enumerate(LIN):
    yk = AY + AH + 2.2 + i * 2.5
    ka = ax_mm(AX + 1, yk - .55, 6, 1.1)
    ka.set_axis_off()
    ka.imshow(np.linspace(0, 1, 50)[None], aspect="auto", cmap=tint_to(LINCOL[k]), extent=(0, 1, 0, 1))
    t_mm(AX + 8, yk, f"{lab}  ({int(np.isfinite(cells[f'pos_{k}']).sum()):,} cells)", fontsize=T, va="center")
t_mm(AX + 1, AY + AH + 2.2 + 3 * 2.5, "start ○  →  end;  colour: position on path", fontsize=T, va="center",
     color="#555555")
# UMAP corner arrows
ca = ax_mm(AX + 1, AY + AH - 10, 6, 6)
ca.set_axis_off()
ca.set_xlim(0, 1)
ca.set_ylim(0, 1)
for dxy in [(.75, 0), (0, .75)]:
    ca.annotate("", xy=dxy, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>,head_length=0.3,head_width=0.15",
                                                           lw=.5, color="#444444", shrinkA=0, shrinkB=0))
ca.text(.85, 0, "UMAP1", fontsize=5, ha="left", va="center", color="#444444")
ca.text(0, .85, "UMAP2", fontsize=5, ha="center", va="bottom", color="#444444")

# ============================================================== B  usage heatmaps
B = pd.read_csv(D / "B_usage_heatmaps.csv")
strips = pd.read_csv(D / "B_bin_strips.csv")
BATCHES = pd.read_csv(D / "B_batches.csv").batch.tolist()
bcols = [c for c in B.columns if re.fullmatch(r"b\d+", c)]
BX0, BY0 = 66.0, 13.0
LBW, HW, GW, GAP = 18.5, 22.0, 1.8, 2.0
BLK = LBW + HW + GW + 1.0
ROWH = CONFIG["heat_row_mm"]
SH, SG = 1.3, .5                       # strip height and gap (mm)
letter(BX0 - 3, 8, "B")
t_mm(BX0 + 1, 10.2, "Isoform usage within the gene along each path (selected switches)", fontsize=TT, va="center")
vmax = CONFIG["heat_vmax"]
STRIPS = [("age", lambda v: week_color(v), "week"), ("cell type", lambda v: CELL_COLORS[CT_STD13.get(v, v)], "cell_type"),
          ("batch", lambda v: BATCH_COLORS[BATCHES.index(v)], "batch")]
hy = BY0 + 3.0 + len(STRIPS) * (SH + SG) + .5
nmax = B.groupby("lineage").size().max()
for bi, (k, lab, _) in enumerate(LIN):
    x0 = BX0 + bi * (BLK + GAP)
    b = B[B.lineage == k].sort_values("centre")
    st = strips[strips.lineage == k].sort_values("bin")
    n = len(b)
    t_mm(x0 + LBW + HW / 2, BY0 + 1.6, lab, fontsize=S, ha="center", va="center", color=LINCOL[k],
         fontweight="bold")
    for si, (sname, colf, col) in enumerate(STRIPS):    # per-bin metadata, as on the lineage page
        y_ = BY0 + 3.0 + si * (SH + SG)
        sa = ax_mm(x0 + LBW, y_, HW, SH)
        sa.set_axis_off()
        vals = st[col].tolist()
        for j, v in enumerate(vals):
            c_ = colf(v)
            sa.add_patch(Rectangle((j, 0), 1, 1, fc=c_, ec=c_, lw=.1))
        sa.set_xlim(0, len(vals))
        sa.set_ylim(0, 1)
        if bi == 0:
            t_mm(x0 + LBW - .6, y_ + SH / 2, sname, fontsize=5, ha="right", va="center", color="#555555")
    ha_ = ax_mm(x0 + LBW, hy, HW, n * ROWH)
    ha_.pcolormesh(b[bcols].to_numpy(), cmap=HEAT_CMAP, vmin=-vmax, vmax=vmax, edgecolors="face", lw=.15)
    ha_.set_ylim(n, 0)
    ha_.set_xticks([])
    ha_.set_yticks([])
    for sp in ha_.spines.values():
        sp.set_visible(False)
    ga = ax_mm(x0 + LBW + HW + .5, hy, GW, n * ROWH)
    ga.pcolormesh(b.gene_rho.to_numpy()[:, None], cmap=mpl.colormaps["PuOr_r"], vmin=-1, vmax=1,
                  edgecolors="face", lw=.15)
    ga.set_ylim(n, 0)
    ga.set_axis_off()
    yb = hy + n * ROWH + 1.3
    t_mm(x0 + LBW + HW + .5 + GW / 2, yb, "ρ", fontsize=T, ha="center", va="center", color="#555555")
    for i, r in enumerate(b.itertuples()):
        t_mm(x0 + LBW - .6, hy + (i + .5) * ROWH, r.label, fontsize=T, ha="right", va="center",
             fontweight="bold" if r.novel else "normal")
    t_mm(x0 + LBW, yb, "early", fontsize=T, ha="left", va="center", color="#555555")
    t_mm(x0 + LBW + HW - .3, yb, "late", fontsize=T, ha="right", va="center", color="#555555")
    t_mm(x0 + LBW + HW / 2, yb, "→", fontsize=T, ha="center", va="center", color="#555555")
# keys of B
ky = hy + nmax * ROWH + 5.0
KX = BX0 + 4
cb = ax_mm(KX, ky, 13, 1.1)
cbar = fig.colorbar(mpl.cm.ScalarMappable(Normalize(-vmax, vmax), HEAT_CMAP), cax=cb, orientation="horizontal",
                    ticks=[-vmax, 0, vmax])
cbar.outline.set_linewidth(.3)
cb.tick_params(labelsize=5, length=1, pad=.6, width=.3)
t_mm(KX + 6.5, ky - .5, "usage z-score", fontsize=T, ha="center", va="bottom")
cb2 = ax_mm(KX + 18, ky, 13, 1.1)
cbar2 = fig.colorbar(mpl.cm.ScalarMappable(Normalize(-1, 1), mpl.colormaps["PuOr_r"]), cax=cb2,
                     orientation="horizontal", ticks=[-1, 0, 1])
cbar2.outline.set_linewidth(.3)
cb2.tick_params(labelsize=5, length=1, pad=.6, width=.3)
t_mm(KX + 24.5, ky - .5, "gene trend (ρ)", fontsize=T, ha="center", va="bottom")


def swatch_row(x, y, items, colw, label):
    t_mm(x, y, label, fontsize=T, ha="right", va="center", color="#555555")
    for i, (txt, col_) in enumerate(items):
        sw = ax_mm(x + 1 + i * colw, y - .55, 1.6, 1.1)
        sw.set_axis_off()
        sw.add_patch(Rectangle((0, 0), 1, 1, fc=col_, lw=0, transform=sw.transAxes))
        t_mm(x + 3.0 + i * colw, y, txt, fontsize=T, va="center")


WEEKS = sorted(strips.week.unique())
swatch_row(KX + 47, ky - .2, [(f"w{int(w)}", week_color(w)) for w in WEEKS], 6.6, "age")
swatch_row(KX + 47, ky + 2.4, [(bt, BATCH_COLORS[i]) for i, bt in enumerate(BATCHES)], 9.2, "batch")
swatch_row(KX + 47, ky + 5.0, [(ABBR[c], CELL_COLORS[c]) for c in ["Progenitors", "Precursors", "Rod_photoreceptors",
                                                                   "Cone_photoreceptors", "Muller_glia"]],
           8.0, "cell type")
t_mm(KX, ky + 5.0, "bold: novel chain (absent from GENCODE)", fontsize=T, va="center", color="#555555")

# ============================================================== C  gene examples
C = pd.read_csv(D / "C_gene_shares.csv")
Sx = pd.read_csv(D / "C_structures.csv")
CY0 = 86.0
letter(3, CY0 - 4, "C")
t_mm(8, CY0 - 2.6, "Isoform switches along the rod and cone paths", fontsize=TT, va="center")
PW, PH, ROWC = 25.0, 15.5, 22.5
PX = [27.0, 57.0]
for gi, (g, isos) in enumerate(GENES_C):
    y0 = CY0 + 3 + gi * ROWC
    t_mm(6, y0 + PH / 2, g, fontsize=TT, fontstyle="italic", ha="left", va="center", fontweight="bold")
    for li, (k, lab, _) in enumerate(LIN[:2]):
        a = ax_mm(PX[li], y0, PW, PH)
        c = C[(C.gene == g) & (C.lineage == k)]
        for iso in isos:
            s = c[c.isoform == iso].sort_values("bin")
            col = ISO_STYLE[iso][0]
            a.plot(s.bin, s.share, color=col, lw=1.0, marker="o", ms=1.8, mew=0, zorder=3)
        a.set_ylim(0, 1)
        a.set_yticks([0, .5, 1], ["0", "0.5", "1"] if li == 0 else [])
        a.set_xlim(.5, 10.5)
        a.set_xticks([1, 10], ["early", "late"] if gi == 2 else [])
        despine(a)
        if li == 0:
            a.set_ylabel("share of gene", fontsize=T)
        if gi == 0:
            t_mm(PX[li] + PW / 2, y0 - 1.8, f"{lab} path", fontsize=S, ha="center", va="center",
                 color=LINCOL[k], fontweight="bold")
        if gi == 2:
            a.set_xlabel("position (10 equal-cell bins)", fontsize=T, labelpad=.5)
    # ---- structures (introns compressed, exons on a square-root scale)
    rows = Sx[(Sx.gene == g) & (Sx.kind == "exon")]
    ex_all = sorted({(r.start, r.end) for r in rows.itertuples()})
    segs = []
    for a_, b_ in ex_all:
        if segs and a_ <= segs[-1][1] + 1:
            segs[-1][1] = max(segs[-1][1], b_)
        else:
            segs.append([a_, b_])
    minus = rows.strand.iloc[0] == "-"
    gap = 7.0
    widths = [np.sqrt(b_ - a_ + 1) for a_, b_ in segs]
    starts = np.concatenate([[0], np.cumsum(np.array(widths) + gap)[:-1]])

    def pos(p):
        for (a_, b_), s0, wd in zip(segs, starts, widths):
            if p <= b_:
                f = 0 if p < a_ else (p - a_) / max(b_ - a_, 1)
                return s0 + f * wd
        return starts[-1] + widths[-1]
    total = starts[-1] + widths[-1]
    tx = (lambda p: total - pos(p)) if minus else pos
    annotated = {(r.start, r.end) for r in Sx[(Sx.gene == g) & (Sx.kind == "exon") & (~Sx.novel)].itertuples()}
    exsets = {i: {(e.start, e.end) for e in rows[rows.isoform == i].itertuples()} for i in isos}
    SX, SW = 112.0, 92.0
    rh = 3.0
    sa = ax_mm(SX, y0 + PH / 2 - rh * len(isos) / 2, SW, rh * len(isos))
    sa.set_axis_off()
    for i, iso in enumerate(isos):
        col, nm = ISO_STYLE[iso]
        yv = -i
        ex = sorted(exsets[iso])
        lo, hi = sorted([tx(ex[0][0]), tx(ex[-1][1])])
        sa.plot([lo, hi], [yv, yv], color=col, lw=.5, zorder=1)
        for e1, e2 in ex:
            a_, b_ = sorted([tx(e1), tx(e2)])
            in_other = all(any(e1 <= f2 and e2 >= f1 for f1, f2 in exsets[o]) for o in isos if o != iso)
            novel_ex = not any(e1 <= f2 and e2 >= f1 for f1, f2 in annotated)
            fc = NOVEL_COL if novel_ex else col
            sa.add_patch(Rectangle((a_, yv - .3), max(b_ - a_, .6), .6, fc=fc, lw=.45,
                                   ec="black" if not in_other else "none", zorder=2))
        t_mm(SX - .8, y0 + PH / 2 - rh * len(isos) / 2 + rh * (i + .5), nm, fontsize=T, ha="right", va="center",
             color=col if col != "#9a9a9a" else "#6e6e6e", fontweight="bold" if "N" in nm.split()[-1][:3] else "normal")
    sa.set_xlim(-2, total + 2)
    sa.set_ylim(-len(isos) + .45, .7)
t_mm(112, CY0 + 3 + 3 * ROWC - 4.2, "5′ → 3′; introns compressed, exons on a square-root length scale", fontsize=T,
     va="center", color="#555555")
t_mm(112, CY0 + 3 + 3 * ROWC - 2.0, "outlined: exon not in the other isoform(s); purple fill: exon in no annotated chain shown",
     fontsize=T, va="center", color="#555555")

# ============================================================== D  microexon index per sample (all19 atlas)
M = pd.read_csv(D / "D_microexon_index_by_sample.tsv", sep="\t")
DY0 = 170.0
letter(3, DY0 - 4, "D")
t_mm(8, DY0 - 2.6, "Neuronal microexon programme", fontsize=TT, va="center")
ORDER = ["Cone_photoreceptors", "Rod_photoreceptors", "Precursors", "Amacrine_cells", "Bipolar_cells",
         "Horizontal_cells", "Progenitors", "Cycling_cells", "Glia", "Muller_glia", "RPE_cells"]
EDGE = {"Amacrine_cells": "#a88a00"}
a = ax_mm(15, DY0 + 4, 64, 36)
piv = M.pivot_table(index="sample", columns="cell_type", values="index").reindex(columns=ORDER)
for smp, r in piv.iterrows():
    ok = r.notna().to_numpy()
    a.plot(np.arange(len(ORDER))[ok], r.to_numpy()[ok], color="#cfcfcf", lw=.35, zorder=1)
for i, c in enumerate(ORDER):
    v = M[M.cell_type == c]["index"].to_numpy()
    a.scatter(i + rng.uniform(-.17, .17, len(v)), v, s=4.5, color=CELL_COLORS[c], lw=.3,
              edgecolor=EDGE.get(c, "white"), zorder=3)
    a.plot([i - .3, i + .3], [np.median(v)] * 2, color="black", lw=1.0, zorder=4)
a.set_xticks(range(len(ORDER)), [ABBR[c] for c in ORDER], fontsize=T)
for tl, c in zip(a.get_xticklabels(), ORDER):
    tl.set_color(CELL_COLORS[c] if c != "Amacrine_cells" else "#a88a00")
a.set_xlim(-.6, len(ORDER) - .4)
a.set_ylim(0, 1)
a.set_yticks([0, .2, .4, .6, .8, 1], ["0", "0.2", "0.4", "0.6", "0.8", "1"])
a.set_ylabel("microexon inclusion index", fontsize=S)
despine(a)
t_mm(15 + 32, DY0 + 2.6, f"per sample (n = {M['sample'].nunique()}); lines join the cell types of one sample",
     fontsize=T, ha="center", va="center", color="#555555")
# ---- median across samples vs age
b2 = ax_mm(88, DY0 + 4, 30, 36)
AGE_CT = ["Cone_photoreceptors", "Rod_photoreceptors", "Precursors", "Amacrine_cells", "Muller_glia"]
lab_y = {}
for c in AGE_CT:
    med = M[M.cell_type == c].groupby("age_week")["index"].median()
    b2.plot(med.index, med.values, color=CELL_COLORS[c] if c != "Amacrine_cells" else "#c9a400", lw=.8,
            marker="o", ms=2.2, mew=0, zorder=2)
    lab_y[c] = med.values[-1]
ys = []
for c in sorted(lab_y, key=lab_y.get):
    y = lab_y[c] if not ys or lab_y[c] - ys[-1] >= .055 else ys[-1] + .055
    ys.append(y)
    b2.text(39.2, y, ABBR[c], fontsize=T, va="center", ha="left",
            color=CELL_COLORS[c] if c != "Amacrine_cells" else "#a88a00")
b2.set_xlim(19, 39)
b2.set_ylim(0, 1)
b2.set_xticks([20, 26, 32, 38])
b2.set_yticks([0, .2, .4, .6, .8, 1], [])
b2.set_xlabel("organoid age (weeks)", fontsize=S)
despine(b2)
t_mm(88 + 15, DY0 + 2.6, "median across samples", fontsize=T, ha="center", va="center", color="#555555")

# ============================================================== E  microexon events, progenitors -> photoreceptors
Er = pd.read_csv(D / "E_microexon_rows.tsv", sep="\t")
Ec = pd.read_csv(D / "E_columns.tsv", sep="\t")
ECT = ["Progenitors", "Precursors", "Rod_photoreceptors", "Cone_photoreceptors"]
EX0, EY0 = 145.0, DY0
letter(EX0 - 13, EY0 - 4, "E")
t_mm(EX0 - 8, EY0 - 2.6, "Microexon inclusion, progenitors → photoreceptors", fontsize=TT, va="center")
CW, ERH, BG = 3.1, 1.95, 1.0
blkw = 3 * CW
ey = EY0 + 7.0
for ci, ct in enumerate(ECT):
    xb = EX0 + ci * (blkw + BG)
    cols = Ec[Ec.cell_type == ct]
    t_mm(xb + blkw / 2, EY0 + .6, ABBR[ct], fontsize=S, ha="center", va="center", fontweight="bold",
         color=CELL_COLORS[ct])
    for si, (sname, cfun) in enumerate([("age", lambda r: week_color(r.week_mid)),
                                         ("cell type", lambda r: CELL_COLORS[r.cell_type])]):
        sa = ax_mm(xb, EY0 + 1.9 + si * (SH + SG), blkw, SH)
        sa.set_axis_off()
        for j, r in enumerate(cols.itertuples()):
            sa.add_patch(Rectangle((j, 0), 1, 1, fc=cfun(r), ec=cfun(r), lw=.1))
        sa.set_xlim(0, 3)
        sa.set_ylim(0, 1)
        if ci == 0:
            t_mm(xb - .6, EY0 + 1.9 + si * (SH + SG) + SH / 2, sname, fontsize=5, ha="right", va="center",
                 color="#555555")
    # all-events row
    aa = ax_mm(xb, ey, blkw, ERH)
    aa.pcolormesh(cols.index_all.to_numpy()[None], cmap=HEAT_CMAP, vmin=0, vmax=1, edgecolors="white", lw=.25)
    aa.set_axis_off()
    # event rows
    vals = np.array([[r[f"inc_{ct}_{st}"] if r[f"umis_{ct}_{st}"] >= 20 else np.nan for st in cols.stage]
                     for _, r in Er.iterrows()])
    ha_ = ax_mm(xb, ey + ERH + .8, blkw, len(Er) * ERH)
    ha_.pcolormesh(np.ma.masked_invalid(vals), cmap=HEAT_CMAP, vmin=0, vmax=1, edgecolors="white", lw=.25)
    ha_.set_facecolor("#d9d9d9")
    ha_.set_ylim(len(Er), 0)
    ha_.set_xticks(np.arange(3) + .5, cols.label.tolist(), rotation=90, fontsize=5)
    ha_.set_yticks([])
    ha_.tick_params(axis="x", length=0, pad=.8)
    for sp in ha_.spines.values():
        sp.set_visible(False)
t_mm(EX0 - .6, ey + ERH / 2, "all 52 events", fontsize=T, ha="right", va="center", fontweight="bold")
for i, r in enumerate(Er.itertuples()):
    yy = ey + ERH + .8 + (i + .5) * ERH
    novel = r.mech.startswith("FlightCollapse")
    t_mm(EX0 - 5.6, yy, r.gene, fontsize=T, ha="right", va="center", fontstyle="italic",
         fontweight="bold" if novel else "normal")
    t_mm(EX0 - .6, yy, f"{int(r.len_nt)} nt", fontsize=5, ha="right", va="center", color="#555555")
eb = ey + ERH + .8 + len(Er) * ERH + 9.5
cb4 = ax_mm(EX0 + 2, eb, 16, 1.1)
c4 = fig.colorbar(mpl.cm.ScalarMappable(Normalize(0, 1), HEAT_CMAP), cax=cb4, orientation="horizontal",
                  ticks=[0, .5, 1])
c4.outline.set_linewidth(.3)
cb4.tick_params(labelsize=5, length=1, pad=.6, width=.3)
t_mm(EX0 + 10, eb - .5, "inclusion (inc / inc + skip)", fontsize=T, ha="center", va="bottom")
t_mm(EX0 + 21, eb + .2, "grey: < 20 UMIs", fontsize=T, va="center", color="#555555")
t_mm(EX0 + 21, eb + 2.4, "bold: novel splicing", fontsize=T, va="center", color="#555555")

# ============================================================== F  microexon examples (atlas)
FY0 = 246.0
letter(3, FY0 - 4, "F")
t_mm(8, FY0 - 2.6, "Microexon examples on the 19-library atlas (isoform UMAP as in Fig. 3b)", fontsize=TT, va="center")
FU = pd.read_csv(D / "F_atlas_umap_cells.csv.gz", index_col=0)
fxy = FU[["umap1", "umap2"]].to_numpy()
FLIM = (fxy[:, 0].min() - .4, fxy[:, 0].max() + .4, fxy[:, 1].min() - .4, fxy[:, 1].max() + .4)
ATLAS_COLORS = dict(CELL_COLORS, Vascular="slategray", **{"RGC-like": "black", "Unresolved": "silver"})
# shared cell-type map
ua = ax_mm(8, FY0 + 2, 34, 32)
ua.set_axis_off()
o = rng.permutation(len(FU))
ua.scatter(fxy[o, 0], fxy[o, 1], s=.06, c=[ATLAS_COLORS.get(c, "silver") for c in FU.cell_type.to_numpy()[o]],
           lw=0, rasterized=True)
ua.set_xlim(*FLIM[:2])
ua.set_ylim(*FLIM[2:])
for c in ["Precursors", "Rod_photoreceptors", "Cone_photoreceptors", "Bipolar_cells", "Amacrine_cells",
          "Horizontal_cells", "Muller_glia", "Progenitors", "Glia", "RPE_cells"]:
    m = (FU.cell_type == c).to_numpy()
    if m.sum() < 100:
        continue
    x_, y_ = np.median(fxy[m], 0) + {"Horizontal_cells": (1.2, -.4), "Amacrine_cells": (-.6, .3)}.get(c, (0, 0))
    ua.text(x_, y_, ABBR[c], fontsize=5, ha="center", va="center", color="black",
            path_effects=[pe.withStroke(linewidth=1.5, foreground="white")])
t_mm(25, FY0 + 1.2, "cell types", fontsize=T, ha="center", va="center", color="#555555")
# per-cell PSI (from extract_microexon_cells.py)
FX = pd.read_csv(D / "F_examples.tsv", sep="\t")
FS = pd.read_csv(D / "F_structures.csv")
cells_file = D / "F_microexon_cells.csv.gz"
PC = pd.read_csv(cells_file) if cells_file.exists() else None
MIN_INF = CONFIG["psi_min_umis"]
EXON_HL = "#eda100"


def local_structure(ax, chains, cols, mx, n_flank=3):
    """Exons of the chains around the microexon (n_flank exon blocks each side); introns compressed."""
    a_, b_ = map(int, mx.split("-"))
    rows = FS[FS.transcript_id.isin(chains)]
    segs = []
    for s0, e0 in sorted({(r.start, r.end) for r in rows.itertuples()}):
        if segs and s0 <= segs[-1][1] + 1:
            segs[-1][1] = max(segs[-1][1], e0)
        else:
            segs.append([s0, e0])
    k = next(i for i, (s0, e0) in enumerate(segs) if s0 <= b_ and e0 >= a_)
    segs = segs[max(0, k - n_flank): k + n_flank + 1]
    lo, hi = segs[0][0], segs[-1][1]
    minus = rows.strand.iloc[0] == "-"
    widths = [max(np.sqrt(e0 - s0 + 1), 2.2) for s0, e0 in segs]
    starts = np.concatenate([[0], np.cumsum(np.array(widths) + 6.0)[:-1]])
    total = starts[-1] + widths[-1]

    def pos(p):
        for (s0, e0), x0_, wd in zip(segs, starts, widths):
            if p <= e0:
                return x0_ + (0 if p < s0 else (p - s0) / max(e0 - s0, 1) * wd)
        return total
    tx = (lambda p: total - pos(p)) if minus else pos
    for i, (c, col) in enumerate(zip(chains, cols)):
        ex = sorted((r.start, r.end) for r in rows[rows.transcript_id == c].itertuples())
        ex = [(s0, e0) for s0, e0 in ex if e0 >= lo and s0 <= hi]
        if not ex:
            continue
        x1, x2 = sorted([tx(max(ex[0][0], lo)), tx(min(ex[-1][1], hi))])
        ax.plot([x1, x2], [-i, -i], color=col, lw=.5, zorder=1)
        for s0, e0 in ex:
            p1, p2 = sorted([tx(max(s0, lo)), tx(min(e0, hi))])
            me = s0 <= b_ and e0 >= a_
            ax.add_patch(Rectangle((p1, -i - .3), max(p2 - p1, .8), .6, fc=EXON_HL if me else col,
                                   ec="black" if me else "none", lw=.4, zorder=2))
    ax.set_xlim(-2, total + 2)
    ax.set_ylim(-len(chains) + .5, .6)
    ax.set_axis_off()


EXW = 40.5
for i, r in enumerate(FX.itertuples()):
    x0 = 45.0 + i * EXW
    t_mm(x0 + 2, FY0 + .2, r.gene, fontsize=S, fontstyle="italic", fontweight="bold", va="center")
    t_mm(x0 + 2 + 1.35 * len(r.gene) + 1.2, FY0 + .2, f"{int(r.len_nt)}-nt microexon", fontsize=T, va="center")
    t_mm(x0 + 2, FY0 + 2.6, r.note, fontsize=5, va="center", color="#555555")
    pa = ax_mm(x0 + 1, FY0 + 4, 31, 27)
    pa.set_axis_off()
    pa.set_xlim(*FLIM[:2])
    pa.set_ylim(*FLIM[2:])
    if PC is not None:
        d = PC[PC.event == r.event].set_index("cell_id").reindex(FU.index)
        n_ = (d.inc + d.skip).to_numpy()
        psi = np.where(n_ >= MIN_INF, d.inc / np.where(n_ > 0, n_, 1), np.nan)
        show = np.isfinite(psi)
        pa.scatter(fxy[~show, 0], fxy[~show, 1], s=.05, c="#dcdcdc", lw=0, rasterized=True)
        oo = np.argsort(np.abs(psi[show] - .5))
        pa.scatter(fxy[show][oo, 0], fxy[show][oo, 1], s=.08, c=psi[show][oo], cmap=HEAT_CMAP, vmin=0, vmax=1,
                   lw=0, rasterized=True)
        t_mm(x0 + 32, FY0 + 5.5, f"{int(show.sum()):,} cells", fontsize=5, ha="right", va="center",
             color="#555555")
    else:
        pa.scatter(fxy[:, 0], fxy[:, 1], s=.05, c="#dcdcdc", lw=0, rasterized=True)
        pa.text(np.mean(FLIM[:2]), np.mean(FLIM[2:]), "per-cell PSI:\nrun extract_microexon_cells.py",
                fontsize=5, ha="center", va="center", color="#b00000")
    sa = ax_mm(x0 + 9.5, FY0 + 32.5, 28, 5.2)
    local_structure(sa, [r.inc_chain, r.skip_chain], ["#444444", "#a8a8a8"], r.event.split(":")[1])
    t_mm(x0 + 9.2, FY0 + 33.8, "inclusion", fontsize=5, ha="right", va="center", color="#444444")
    t_mm(x0 + 9.2, FY0 + 36.4, "skipping", fontsize=5, ha="right", va="center", color="#7a7a7a")
cbf = ax_mm(10, FY0 + 37.5, 16, 1.1)
cf = fig.colorbar(mpl.cm.ScalarMappable(Normalize(0, 1), HEAT_CMAP), cax=cbf, orientation="horizontal",
                  ticks=[0, .5, 1])
cf.outline.set_linewidth(.3)
cbf.tick_params(labelsize=5, length=1, pad=.6, width=.3)
t_mm(18, FY0 + 37.0, f"microexon PSI (cells ≥{MIN_INF} UMIs)", fontsize=T, ha="center", va="bottom")
t_mm(8, FY0 + 42.0, "orange: microexon; ±3 neighbouring exons, introns compressed", fontsize=5, va="center",
     color="#555555")

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(CONFIG["out_pdf"], dpi=600)
