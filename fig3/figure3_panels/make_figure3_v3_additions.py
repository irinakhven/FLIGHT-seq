"""Draw Fig. 3c and 3f miniature examples and Fig. 3d gene classes.
The optional base PDF must use the earlier 210 × 297 mm layout.
Use reviewer/run.py figure3 with the study package to export individual components.
"""
import json
import sys
import os
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
OUT = Path(os.environ.get("FIG3_OUT", HERE))
CONFIG = dict(
    data=Path(os.environ.get("FIG3_TABLES", HERE / "panel_data")),
    base_pdf=Path(sys.argv[1]) if len(sys.argv) > 1 else None,
    out_overlay=OUT / "figure3_v3_additions_overlay.pdf",
    out_full=OUT / "Figure3_FLIGHTseq_A-H_v3_illustrator.pdf",
    font="Liberation Sans",
    page_mm=(210, 297),
    # regions on the ver2 page (mm from top-left)
    d_mini=(169.5, 54.0, 36.5),     # x, y-top, width
    f_mini=(169.5, 115.5, 36.5),
    h_box=(142.5, 189.5, 65.0, 54.0),  # white mask over the old UMAP block: x, y, w, h
    mask_umaps=True,
)
CELL_COLORS = {"Precursors": "mediumpurple", "Progenitors": "darkmagenta", "Rod_photoreceptors": "seagreen",
               "Cone_photoreceptors": "tomato", "Bipolar_cells": "darkorange", "Amacrine_cells": "#d4a900",
               "Horizontal_cells": "olive", "Muller_glia": "royalblue", "Glia": "teal", "RPE_cells": "saddlebrown"}
GENE_COL = "#bd443d"
NOVEL_COL = "#7b2cbf"      # novel splice / exon colour of the notebook structure tracks
EXON_HL = "#eda100"        # event highlight colour of the notebook structure tracks
STRICT_COL = "#f07c2e"
PSI_CMAP = mpl.colormaps["RdYlBu_r"]
W, H = CONFIG["page_mm"]
S, T = 6, 5.5

mpl.rcParams.update({"font.family": CONFIG["font"], "font.size": S, "pdf.fonttype": 42, "axes.linewidth": .5,
                     "xtick.major.width": .5, "ytick.major.width": .5, "xtick.major.size": 2, "ytick.major.size": 2,
                     "xtick.major.pad": 1.2, "ytick.major.pad": 1.2, "xtick.labelsize": T, "ytick.labelsize": T,
                     "axes.labelpad": 1.5, "legend.frameon": False})
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
D = CONFIG["data"]


def ax_mm(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def t_mm(x, y, s, **kw):
    kw.setdefault("fontsize", S)
    return fig.text(x / W, 1 - y / H, s, **kw)


def tint_to(c, start=.12):
    r = np.array(to_rgb(c))
    return LinearSegmentedColormap.from_list("t", [1 - start * (1 - r), r])


cells = pd.read_csv(D / "V3_miniature_cells.csv.gz", index_col=0)
xy = pd.read_csv(D / "E_bsg_cells.csv.gz", index_col=0)[["umap1", "umap2"]].loc[cells.index].to_numpy()
LIM = (xy[:, 0].min() - .4, xy[:, 0].max() + .4, xy[:, 1].min() - .4, xy[:, 1].max() + .4)
struct = pd.read_csv(D / "V3_miniature_structures.csv")
labels = json.load(open(D / "V3_chain_labels.json"))
arms = json.load(open(D / "V3_event_arms.json"))
Ft = pd.read_csv(D / "F_SE_events.csv").set_index("gene")


def mini_umap(x, y, w, h, vals, cmap, vmin, vmax, title, title_col="black", cbar=None):
    ax = ax_mm(x, y, w, h)
    ax.set_axis_off()
    show = np.isfinite(vals)
    ax.scatter(xy[~show, 0], xy[~show, 1], s=.05, c="#e6e6e6", lw=0, rasterized=True)
    o = np.argsort(vals[show])
    sc = ax.scatter(xy[show][o, 0], xy[show][o, 1], s=.05, c=vals[show][o], cmap=cmap, vmin=vmin, vmax=vmax, lw=0,
                    rasterized=True)
    ax.set_xlim(*LIM[:2])
    ax.set_ylim(*LIM[2:])
    t_mm(x + w / 2, y - .2, title, ha="center", va="bottom", fontsize=T, color=title_col)
    if cbar:
        cax = fig.add_axes([(x + 3.5) / W, 1 - (y + h + 1.3) / H, 7 / W, .7 / H])
        cb = fig.colorbar(sc, cax=cax, orientation="horizontal", ticks=cbar)
        cb.outline.set_linewidth(.25)
        cax.tick_params(labelsize=5, length=1, pad=.5, width=.3)
    return ax


def structures(x, y, w, gene, chains, colors, names, highlight=None, row_h=2.6, label_w=10.5):
    """Introns drawn at a fixed short length, exons on a square-root length scale."""
    rows = struct[struct.gene == gene]
    ex_all = sorted({(r.start, r.end) for r in rows[rows.kind == "exon"].itertuples()})
    segs = []
    for a, b in ex_all:
        if segs and a <= segs[-1][1] + 1:
            segs[-1][1] = max(segs[-1][1], b)
        else:
            segs.append([a, b])
    minus = rows.strand.iloc[0] == "-"
    gap = 8.0
    widths = [np.sqrt(b - a + 1) for a, b in segs]
    starts = np.concatenate([[0], np.cumsum(np.array(widths) + gap)[:-1]])

    def pos(p):
        for (a, b), s0, wd in zip(segs, starts, widths):
            if p <= b:
                f = 0 if p < a else (p - a) / max(b - a, 1)
                return s0 + f * wd
        return starts[-1] + widths[-1]

    total = starts[-1] + widths[-1]
    tx = (lambda p: total - pos(p)) if minus else pos
    ax = ax_mm(x + label_w, y, w - label_w, row_h * len(chains))
    ax.set_axis_off()
    exsets = {c: {(e.start, e.end) for e in rows[(rows.chain == c) & (rows.kind == "exon")].itertuples()} for c in chains}

    def unique_exon(c, a, b):
        return any(not any(a <= e2 and b >= e1 for e1, e2 in exsets[o]) for o in chains if o != c)
    for i, (c, col, nm) in enumerate(zip(chains, colors, names)):
        yv = -i
        r = rows[rows.chain == c]
        exs = r[r.kind == "exon"]
        lo, hi = sorted([tx(exs.start.min()), tx(exs.end.max())])
        ax.plot([lo, hi], [yv, yv], color=col, lw=.5, zorder=1)
        for e in exs.itertuples():
            a, b = sorted([tx(e.start), tx(e.end)])
            hl = highlight is not None and e.start <= highlight[1] and e.end >= highlight[0]
            fc = NOVEL_COL if e.novel else (EXON_HL if hl else col)
            outline = hl or (highlight is None and unique_exon(c, e.start, e.end))
            ax.add_patch(Rectangle((a, yv - .3), max(b - a, .6), .6, fc=fc, ec="black" if outline else "none",
                                   lw=.4, zorder=2))
        for j in r[(r.kind == "junction") & r.novel].itertuples():
            a, b = sorted([tx(j.start), tx(j.end)])
            xs = np.linspace(a, b, 30)
            ax.plot(xs, yv + .32 + .35 * np.sin(np.linspace(0, np.pi, 30)), color=NOVEL_COL, lw=.6, zorder=3)
        t_mm(x + label_w - .8, y + row_h * (i + .5) - .1, nm, ha="right", va="center", fontsize=T, color=col)
    ax.set_xlim(-2, total + 2)
    ax.set_ylim(-len(chains) + .45, .85)
    return ax


# ---------------------------------------------------------------- D miniatures
x0, y0, wd = CONFIG["d_mini"]
uw, uh, gapx = 17.5, 12.5, 1.5
# CLTA: two isoforms, two cell classes
c201, c203 = "SC_CLTA_b4aa538e48ee96", "SC_CLTA_afa9cd82227210"
t_mm(x0, y0 + .4, "CLTA: isoform switch", fontsize=S, va="top", fontweight="bold", style="normal")
for k, (col_, c, ct) in enumerate([("CLTA_201", c201, "Cone_photoreceptors"), ("CLTA_203", c203, "Amacrine_cells")]):
    v = cells[col_].to_numpy()
    vm = round(float(np.quantile(v[v > 0], .99)), 1)
    mini_umap(x0 + k * (uw + gapx), y0 + 5, uw, uh, np.where(v > 0, v, np.nan), tint_to(CELL_COLORS[ct]), 0, vm,
              labels[c], CELL_COLORS[ct], cbar=[0, vm])
structures(x0, y0 + 22.0, wd, "CLTA", [c201, c203], [CELL_COLORS["Cone_photoreceptors"], CELL_COLORS["Amacrine_cells"]],
           [labels[c201], labels[c203]])
# CD47: novel chain marks cones
y1 = y0 + 30.5
cref, cnov = "SC_CD47_4fcb5937aef0fc", "SC_CD47_1049221edac68a"
t_mm(x0, y1 + .4, "CD47: novel chain in cones", fontsize=S, va="top", fontweight="bold")
v = cells.CD47_gene.to_numpy()
vm = round(float(np.quantile(v[v > 0], .99)), 1)
mini_umap(x0, y1 + 5, uw, uh, np.where(v > 0, v, np.nan), tint_to(GENE_COL), 0, vm, "CD47 gene", GENE_COL, cbar=[0, vm])
v = cells.CD47_NNC.to_numpy()
vm = round(float(np.quantile(v[v > 0], .99)), 1)
mini_umap(x0 + uw + gapx, y1 + 5, uw, uh, np.where(v > 0, v, np.nan), tint_to(CELL_COLORS["Cone_photoreceptors"]), 0,
          vm, labels[cnov], CELL_COLORS["Cone_photoreceptors"], cbar=[0, vm])
structures(x0, y1 + 22.0, wd, "CD47", [cref, cnov], [CELL_COLORS["Horizontal_cells"], CELL_COLORS["Cone_photoreceptors"]],
           [labels[cref], labels[cnov]])
t_mm(x0, y1 + 27.9, "log CP10k; outlined: exon in one isoform only", fontsize=5, va="center", color="#555555")
t_mm(x0, y1 + 29.7, "purple: novel exon / junction (flightcollapse)", fontsize=5, va="center", color="#555555")

# ---------------------------------------------------------------- F miniatures
x0, y0, wd = CONFIG["f_mini"]
uw2, uh2 = 18.5, 15.0
for k, (gene, head) in enumerate([("DYNC1I2", "largest ΔPSI"), ("CHCHD3", "microexon")]):
    yk = y0 + k * 34.0
    ev = arms[gene]
    c = [int(v) for v in ev["coords"].split(",")]
    ex_len = c[2] - c[1]
    r = Ft.loc[gene]
    t_mm(x0, yk + .4, f"{gene}: {head}", fontsize=S, va="top", fontweight="bold")
    mini_umap(x0, yk + 5, uw2, uh2, cells[f"{gene}_psi"].to_numpy(), PSI_CMAP, 0, 1, "exon PSI per cell")
    tgt = {"Muller_glia": "MG"}.get(r.target, r.target)
    lines = [f"{ex_len}-nt cassette exon", f"ΔPSI {r.dpsi:+.2f} in {tgt}",
             f"{int(r.paired)} paired libraries", f"{ev['n_cells']:,} cells ≥2 UMIs"]
    for i, s_ in enumerate(lines):
        t_mm(x0 + uw2 + 1.2, yk + 7.5 + i * 2.6, s_, fontsize=T, va="center")
    exon = (c[1] + 1, c[2]) if True else None
    structures(x0, yk + 22.0, wd, gene, [ev["inc_top"], ev["exc_top"]], ["#444444", "#9a9a9a"],
               [labels[ev["inc_top"]], labels[ev["exc_top"]]], highlight=(c[1] + 1, c[2]))
t_mm(x0, y0 + 64.5, "Highlighted exon, PSI scale as in Fig. 3f", fontsize=5, va="center", color="#555555")

# ---------------------------------------------------------------- H (replaces G per-cell UMAPs)
hx, hy, hw, hh = CONFIG["h_box"]
if CONFIG["mask_umaps"]:
    m = ax_mm(hx, hy, hw, hh)
    m.set_axis_off()
    m.add_patch(Rectangle((0, 0), 1, 1, fc="white", ec="none", transform=m.transAxes))
t_mm(hx + .5, hy + 1.0, "d", fontsize=9, fontweight="bold", va="top")
t_mm(hx + 5.5, hy + 2.3, "Gene classes of isoform-specific markers", fontsize=7, va="center")
Ht = pd.read_csv(D / "H_gene_class_strict.csv")
ypos = np.array([0, 1, 2, 3, 4.6, 5.6, 6.6])
ax = ax_mm(hx + 27, hy + 7, 26.5, 34)
for yv, r in zip(ypos, Ht.itertuples()):
    sig = r.fdr < 0.1
    col = STRICT_COL if sig else "#d9b9a3"
    ax.plot([r.lo, r.hi], [yv, yv], color=col, lw=1.0, solid_capstyle="round")
    ax.plot(r.strict_or, yv, "D", ms=3.2, color=col, mec="white", mew=.5)
    t_mm(hx + 27 + 26.5 + 1, hy + 7 + 34 * (yv + .6) / (ypos[-1] + 1.2), f"{r.strict_n}/{r.n_genes}",
         fontsize=T, va="center", color="#555555")
ax.axvline(1, color="#9a9a9a", lw=.5, ls=(0, (2, 2)))
ax.set_xscale("log")
ax.set_xlim(.03, 40)
ax.set_xticks([.1, 1, 10], ["0.1", "1", "10"])
ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
ax.set_ylim(ypos[-1] + .6, -.6)
ax.set_yticks(ypos, Ht.label, fontsize=S)
ax.tick_params(axis="y", length=0)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.set_xlabel("Adjusted odds ratio (95% CI)", fontsize=S)
t_mm(hx + 27 + 26.5 + 1, hy + 6.3, "strict/\nclass", fontsize=5, va="bottom", color="#555555")
t_mm(hx + 1, hy + 48.6, "Strict candidates (113 genes) vs 4,012 marker genes; adjusted for isoform number,",
     fontsize=5, va="center", color="#555555")
t_mm(hx + 1, hy + 50.8, "gene UMIs, detection, abundance. Filled: FDR < 0.1; pale: n.s.", fontsize=5,
     va="center", color="#555555")

OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(CONFIG["out_overlay"], transparent=True, dpi=600)

if CONFIG["base_pdf"] is not None:
    from pypdf import PdfReader, PdfWriter
    from pypdf.generic import NameObject
    out = PdfWriter(clone_from=str(CONFIG["base_pdf"]))
    base = out.pages[0]
    for k in ("/PieceInfo", "/LastModified", "/Thumb"):
        if k in base:
            del base[NameObject(k)]
    base.merge_page(PdfReader(str(CONFIG["out_overlay"])).pages[0])
    with open(CONFIG["out_full"], "wb") as fh:
        out.write(fh)
