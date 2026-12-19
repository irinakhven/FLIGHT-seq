"""Plot the retained catalogue and marker components in the archived Fig. 3 layout.

Catalogue: Extended Data Fig. 5c. Marker heatmaps, BSG and cassette exons: Fig. 3c,e,f.
Run with an optional A/B base PDF. The separate v3 overlay supplies the miniature examples
and gene-class comparison. See the figure README for current panel labels.
"""
import json
import os
import sys
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
OUT = Path(os.environ.get("FIG3_OUT", HERE))
CONFIG = dict(
    data=Path(os.environ.get("FIG3_TABLES", HERE / "panel_data")),
    out_overlay=OUT / "figure3_catalogue_and_markers.pdf",
    out_full=OUT / "Figure3_catalogue_and_markers_with_base.pdf",
    ab_pdf=Path(sys.argv[1]) if len(sys.argv) > 1 else None,
    font="Liberation Sans",   # metric-compatible with Arial; set "Arial" where installed
    base_pt=7, small_pt=6, tiny_pt=5.5, letter_pt=9,
    page_mm=(210, 297),
    seed=0,
)

CELL_COLORS = {"Precursors": "mediumpurple", "Progenitors": "darkmagenta", "Cycling_cells": "mediumvioletred",
               "Rod_photoreceptors": "seagreen", "Cone_photoreceptors": "tomato", "Bipolar_cells": "darkorange",
               "Amacrine_cells": "gold", "Horizontal_cells": "olive", "Muller_glia": "royalblue", "Glia": "teal",
               "RPE_cells": "saddlebrown", "Vascular": "slategray", "RGC-like": "black", "Unresolved": "silver"}
ABBR = {"Progenitors": "Prog.", "Precursors": "PP", "Cycling_cells": "CC", "Rod_photoreceptors": "Rods",
        "Cone_photoreceptors": "Cones", "Bipolar_cells": "BC", "Amacrine_cells": "AC", "Horizontal_cells": "HC",
        "Muller_glia": "MG", "Glia": "Glia", "RPE_cells": "RPE"}
CCOL = {"FSM": "#2f6db5", "Novel 3′ end": "#7fa8dc", "Novel 5′ end": "#b9cfee", "NIC": "#e3a22f",
        "NNC": "#d6608a", "Intron retention": "#5c9e58", "Mono-exon": "#9a86c6", "Other": "#a8a8a8"}
# isoform rank colours of the notebook gene figures (02_genes_original_style)
ISO_COL = {"BSG-203": "#2a78d6", "BSG-201": "#eb6834", "BSG-218": "#1baf7a", "BSG-225": "#eda100",
           "BSG-215": "#e87ba4", "other": "#8b959d"}
ISO_ORDER = ["BSG-203", "BSG-201", "BSG-218", "BSG-225", "BSG-215", "other"]
GENE_COL = "#bd443d"
EXON2 = (577774, 578121)
PSI_CMAP = mpl.colormaps["RdYlBu_r"]
REDS = mpl.colormaps["Reds"]
W, H = CONFIG["page_mm"]
S, T, TT = CONFIG["small_pt"], CONFIG["tiny_pt"], CONFIG["base_pt"]
rng = np.random.default_rng(CONFIG["seed"])
mpl.rcParams.update({
    "font.family": CONFIG["font"], "font.size": TT, "axes.labelsize": TT, "xtick.labelsize": S, "ytick.labelsize": S,
    "pdf.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": 0.5, "xtick.major.width": 0.5,
    "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2, "xtick.major.pad": 1.5,
    "ytick.major.pad": 1.5, "axes.labelpad": 2, "legend.frameon": False, "xtick.direction": "out",
    "ytick.direction": "out"})

fig = plt.figure(figsize=(W / 25.4, H / 25.4))
D = CONFIG["data"]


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


def key(x, y, items, ncol, colw, rowh=2.4, fs=T):
    """Swatch-first categorical key at (x, y) mm, filled row by row."""
    for i, (lab, col) in enumerate(items):
        cx, cy = x + (i % ncol) * colw, y + (i // ncol) * rowh
        a = ax_mm(cx, cy - .7, 1.6, 1.4)
        a.set_axis_off()
        a.add_patch(Rectangle((0, 0), 1, 1, fc=col, lw=0, transform=a.transAxes))
        t_mm(cx + 2.2, cy, lab, fontsize=fs, va="center")


def stacked_h(ax, frac, ypos, colors, xmax=100):
    left = np.zeros(frac.shape[0])
    for j in range(frac.shape[1]):
        ax.barh(ypos, frac[:, j], left=left, height=.78, color=colors[j], lw=0)
        left += frac[:, j]
    ax.set_xlim(0, xmax)
    despine(ax)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def heat(ax, mat, cmap, cols, targets, ring="square"):
    nr, nc = mat.shape
    ax.pcolormesh(np.arange(nc + 1) - .5, np.arange(nr + 1) - .5, np.ma.masked_invalid(mat), cmap=cmap, vmin=0,
                  vmax=1, shading="flat", edgecolors="white", linewidth=.25)
    ax.set_xlim(-.5, nc - .5)
    ax.set_ylim(nr - .5, -.5)
    for i, tg in enumerate(targets):
        if ring == "square":
            ax.add_patch(Rectangle((cols.index(tg) - .5, i - .5), 1, 1, fill=False, ec="black", lw=.6))
        else:
            ax.scatter(cols.index(tg), i, s=9, facecolors="none", edgecolors="black", linewidths=.6)
    ax.set_xticks(range(nc), [ABBR[c] for c in cols], rotation=90, fontsize=S)
    ax.set_yticks([])
    ax.tick_params(axis="x", length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.scatter(range(nc), [-.95] * nc, marker="s", s=5, c=[CELL_COLORS[c] for c in cols], lw=0, clip_on=False)


def tint_to(c, start=.12):
    r = np.array(to_rgb(c))
    return LinearSegmentedColormap.from_list("t", [1 - start * (1 - r), r])


# ------------------------------------------------------------------ C
letter(4, 56, "ED5c")
cat = pd.read_csv(D / "C_catalogue_category_composition.tsv", sep="\t")
CATS = [("FSM", "FSM"), ("end3_novel", "Novel 3′ end"), ("end5 (novel / extended / alt)", "Novel 5′ end"),
        ("NIC", "NIC"), ("NNC", "NNC"), ("IR", "Intron retention"),
        ("monoexon (3'UTR / internal / intergenic)", "Mono-exon"), ("other (INFERRED / READTHROUGH)", "Other")]
labs = [lab for _, lab in CATS]
cols = [CCOL[lab] for lab in labs]
samples = cat.loc[1:, "row"].str.split(r"\s+·\s+").str[0].tolist()
weeks = cat.loc[1:, "row"].str.extract(r"w(\d+)")[0].astype(int).tolist()
stage = cat.loc[1:, "row"].str.split().str[-1].tolist()
ypos, y = [0.0], 1.5
for i, st in enumerate(stage):
    if i and st != stage[i - 1]:
        y += .5
    ypos.append(y)
    y += 1
ypos = np.array(ypos)
row_labels = ["All samples"] + [f"{s}  w{w}" for s, w in zip(samples, weeks)]
asg = pd.read_csv(D / "C_assigned_reads_by_class.csv", index_col=0)
afr = 100 * asg.div(asg.sum(axis=1), axis=0)
ACATS = [("GENCODE chain · exact splice match", "GENCODE, exact", CCOL["FSM"]),
         ("GENCODE chain · partial (ISM / 3′-truncated)", "GENCODE, partial", CCOL["Novel 3′ end"]),
         ("Mono-exon", "Mono-exon", CCOL["Mono-exon"]),
         ("FC NIC", "Novel, NIC", CCOL["NIC"]), ("FC NNC", "Novel, NNC", CCOL["NNC"]),
         ("FC other (fusion / intergenic / genic / FC-only ISM)", "Novel, other", CCOL["Other"])]
arows = ["Pooled"] + samples
yC, hC = 65, 41
panels = [
    (28, 100 * cat[[f"models_share:{c}" for c, _ in CATS]].to_numpy(float), cols, "% of models",
     f"Models ({int(cat.loc[0, 'models_present']) / 1e3:.0f}k)"),
    (52.5, 100 * cat[[f"umi_share:{c}" for c, _ in CATS]].to_numpy(float), cols, "% of UMIs",
     f"UMIs ({cat.loc[0, 'umis'] / 1e6:.0f}M)"),
    (78, afr.loc[arows, [a for a, _, _ in ACATS]].to_numpy(), [c for *_, c in ACATS], "% of assigned reads",
     f"Assigned reads ({asg.loc['Pooled'].sum() / 1e6:.0f}M)"),
]
for k, (x0, frac, colors, xlabel, title) in enumerate(panels):
    ax = ax_mm(x0, yC, 21, hC)
    stacked_h(ax, frac, ypos, colors)
    ax.set_ylim(ypos[-1] + .6, -.6)
    ax.set_yticks(ypos, row_labels if k == 0 else [""] * len(ypos), fontsize=T)
    ax.set_xticks([0, 50, 100])
    ax.set_xlabel(xlabel, labelpad=1)
    t_mm(x0, yC - .6, title, fontsize=S, va="bottom", color="#444444")
t_mm(28, 60.6, "flightcollapse catalogue", va="bottom")
t_mm(78, 60.6, "Read assignment (hybrid matrix)", va="bottom")
key(28, 113.3, [(lab, CCOL[lab]) for lab in labs], ncol=3, colw=15.5, rowh=2.3)
key(78, 113.3, [(b, c) for _, b, c in ACATS][:3], ncol=1, colw=0, rowh=2.3)
key(100, 113.3, [(b, c) for _, b, c in ACATS][3:], ncol=1, colw=0, rowh=2.3)

# ------------------------------------------------------------------ D
letter(121, 56, "c")
Dt = pd.read_csv(D / "D_isoform_markers.csv")
DT = ["Progenitors", "Precursors", "Rod_photoreceptors", "Cone_photoreceptors", "Bipolar_cells", "Amacrine_cells",
      "Horizontal_cells", "Muller_glia", "Glia", "RPE_cells"]
G_m = Dt[[f"gene_lin:{c}" for c in DT]].to_numpy()
I_m = Dt[[f"iso_lin:{c}" for c in DT]].to_numpy()
nr, cw, rh, y0 = len(Dt), 2.2, 2.45, 66
for mat, x0, title in [(G_m / G_m.max(1, keepdims=True), 147.5, "Gene"), (I_m / I_m.max(1, keepdims=True), 171.5, "Isoform")]:
    ax = ax_mm(x0, y0, cw * len(DT), rh * nr)
    heat(ax, mat, REDS, DT, Dt.target)
    t_mm(x0 + cw * len(DT) / 2, y0 - 2.4, title, ha="center", va="bottom")
for i, r in Dt.iterrows():
    yy = y0 + rh * (i + .5)
    t_mm(122, yy, r.gene, fontsize=S, style="italic", va="center")
    t_mm(132.5, yy, r.isoform_label.replace(" (novel)", ""), fontsize=S, va="center",
         fontweight="bold" if r.source == "flightcollapse" else "normal")
    t_mm(195.8, yy, f"{r.tau_gene:.2f}", fontsize=S, va="center", color="#555555")
    t_mm(201.3, yy, f"{r.tau_iso:.2f}", fontsize=S, va="center")
t_mm(200.5, y0 - 2.4, "τ", ha="center", va="bottom")
t_mm(197.6, y0 - .5, "gene", fontsize=T, va="bottom", ha="center", color="#555555")
t_mm(203.2, y0 - .5, "iso.", fontsize=T, va="bottom", ha="center")
cax = ax_mm(122, 114.2, 14, 1.3)
cb = fig.colorbar(mpl.cm.ScalarMappable(Normalize(0, 1), REDS), cax=cax, orientation="horizontal", ticks=[0, 1])
cb.outline.set_linewidth(.4)
cax.tick_params(labelsize=T, length=1.2, pad=.8)
cax.set_xticklabels(["0", "max"])
t_mm(137.5, 115, "Mean expression, scaled per row", fontsize=S, va="center")
t_mm(171.5, 115, "Bold: novel flightcollapse chain", fontsize=S, va="center", fontweight="bold")

# ------------------------------------------------------------------ E
letter(4, 121, "e")
cE = pd.read_csv(D / "E_bsg_cells.csv.gz", index_col=0)
xy = cE[["umap1", "umap2"]].to_numpy()
LIMS = (xy[:, 0].min() - .5, xy[:, 0].max() + .5, xy[:, 1].min() - .5, xy[:, 1].max() + .5)


def umap_panel(x, ytop, vals, cmap, vmin, vmax, title, ticks, cblab, size=(30, 28), cb_w=12, fs_title=TT, cb_dy=3.2):
    w, h = size
    ax = ax_mm(x, ytop, w, h)
    ax.set_axis_off()
    show = np.isfinite(vals)
    ax.scatter(xy[~show, 0], xy[~show, 1], s=.12, c="#e4e4e4", lw=0, rasterized=True)
    o = np.argsort(vals[show])
    sc = ax.scatter(xy[show][o, 0], xy[show][o, 1], s=.12, c=vals[show][o], cmap=cmap, vmin=vmin, vmax=vmax, lw=0,
                    rasterized=True)
    ax.set_xlim(*LIMS[:2])
    ax.set_ylim(*LIMS[2:])
    t_mm(x + w / 2, ytop - .3, title, ha="center", va="bottom", fontsize=fs_title)
    cax = fig.add_axes([(x + w - cb_w - 5) / W, 1 - (ytop + h + cb_dy) / H, cb_w / W, 1.1 / H])
    cbar = fig.colorbar(sc, cax=cax, orientation="horizontal", ticks=ticks)
    cbar.outline.set_linewidth(.3)
    cax.tick_params(labelsize=T, length=1.2, pad=.8)
    t_mm(x + w - cb_w - 5.7, ytop + h + cb_dy - .55, cblab, fontsize=T, va="center", ha="right")
    return ax


def q99(v):
    return round(float(np.quantile(v[v > 0], .99)), 1)


ge = cE.gene_logcp10k.to_numpy()
axU = umap_panel(4, 125, np.where(ge > 0, ge, np.nan), tint_to(GENE_COL), 0, q99(ge), "BSG gene",
                 [0, q99(ge)], "log CP10k")
for dx, dy in [(.18, 0), (0, .18)]:
    axU.annotate("", xy=(dx, dy), xytext=(0, 0), xycoords="axes fraction",
                 arrowprops=dict(arrowstyle="-|>", lw=.5, color="k", mutation_scale=4))
axU.text(0, .21, "UMAP2", rotation=90, fontsize=T, transform=axU.transAxes, va="bottom", ha="right")
axU.text(.21, 0, "UMAP1", fontsize=T, transform=axU.transAxes, va="center")
for name, x in [("BSG-203", 36), ("BSG-201", 68)]:
    v = cE[f"{name}_logcp10k"].to_numpy()
    umap_panel(x, 125, np.where(v > 0, v, np.nan), tint_to(ISO_COL[name]), 0, q99(v), f"{name} isoform",
               [0, q99(v)], "log CP10k")
umap_panel(100, 125, cE.psi.to_numpy(), PSI_CMAP, 0, 1, "Exon 2 inclusion (PSI)", [0, .5, 1], "PSI, ≥2 UMIs")

ex = json.load(open(D / "E_bsg_ensembl_exons.json"))
memb = pd.read_csv(D / "E_bsg_chain_members.csv")
TX = [("BSG-203", "ENST00000353555", "SC_BSG_083fbf79a25779"), ("BSG-201", "ENST00000333511", "SC_BSG_d968ec487f883d"),
      ("BSG-218", "ENST00000680065", "SC_BSG_0ba84b8f9c15e4"), ("BSG-225", "ENST00000952323", "SC_BSG_c35f057a1848d5"),
      ("BSG-215", "ENST00000618006", "SC_BSG_cf21b79edf6ad4")]
segs = []
for a, b in sorted({tuple(e) for _, t, _ in TX for e in ex[t]["exons"]}):
    if segs and a <= segs[-1][1] + 1:
        segs[-1][1] = max(segs[-1][1], b)
    else:
        segs.append([a, b])
GAP = 150  # each intron drawn as 150 bp


def comp(p):
    off = 0
    for k, (a, b) in enumerate(segs):
        off += GAP if k else 0
        if p < a:
            return off
        if p <= b:
            return off + p - a
        off += b - a
    return off


axS = ax_mm(146, 128, 59, 23)
axS.set_axis_off()
axS.axvspan(comp(EXON2[0]) - 15, comp(EXON2[1]) + 15, ymin=0, ymax=.9, color="#e6e6e6", lw=0, zorder=0)
axS.text((comp(EXON2[0]) + comp(EXON2[1])) / 2, .62, "exon 2", ha="center", va="bottom", fontsize=T)
for i, (name, tid, chain) in enumerate(TX):
    yv, exs = -i, ex[tid]["exons"]
    axS.plot([comp(exs[0][0]), comp(exs[-1][1])], [yv, yv], color=ISO_COL[name], lw=.6, zorder=1)
    for a, b in exs:
        axS.add_patch(Rectangle((comp(a), yv - .3), comp(b) - comp(a), .6, fc=ISO_COL[name], lw=0, zorder=2))
    ends = sorted(set(memb[(memb.chain_id == chain) & (memb.member_source == "flightcollapse")].tts))
    ends = [t for t in ends if abs(t - exs[-1][1]) > 10]
    axS.scatter([comp(t) for t in ends], [yv + .46] * len(ends), marker="v", s=5, c="black", lw=0, zorder=3)
    axS.text(-60, yv, name, ha="right", va="center", fontsize=S)
axS.set_xlim(-60, comp(segs[-1][1]) + 30)
axS.set_ylim(-len(TX) + .45, 1.1)
t_mm(146 + 59 / 2, 125.5, "Isoform structures (introns compressed)", ha="center", va="bottom")
axl = ax_mm(165, 152.3, 40, 2.5)
axl.set_axis_off()
axl.set_xlim(0, 40)
axl.set_ylim(0, 1)
axl.scatter([1], [.6], marker="v", s=6, c="black", lw=0)
axl.text(2.5, .5, "novel 3′ ends (flightcollapse)", va="center", fontsize=S)

uE = pd.read_csv(D / "E_bsg_usage_celltype.csv")
ax = ax_mm(14, 166, 70, 24)
bottom = np.zeros(len(uE))
for k in ISO_ORDER:
    ax.bar(range(len(uE)), 100 * uE[k], bottom=bottom, color=ISO_COL[k], width=.75, lw=0)
    bottom += 100 * uE[k].to_numpy()
ax.set_xticks(range(len(uE)), [ABBR[c] for c in uE.cell_type])
ax.tick_params(axis="x", length=0)
ax.set(ylim=(0, 100), yticks=[0, 50, 100], ylabel="Isoform usage (%)", xlim=(-.6, len(uE) - .4))
despine(ax)
ax.scatter(range(len(uE)), [104] * len(uE), marker="s", s=6, c=[CELL_COLORS[c] for c in uE.cell_type], lw=0,
           clip_on=False)
ax.legend(handles=[Rectangle((0, 0), 1, 1, fc=ISO_COL[k]) for k in ISO_ORDER], labels=ISO_ORDER, loc="upper left",
          bbox_to_anchor=(1.01, 1), fontsize=S, handlelength=.9, handleheight=.9, borderaxespad=0, labelspacing=.3)
t_mm(14, 162.3, "BSG isoform usage by cell type", va="bottom")

dE = pd.read_csv(D / "E_bsg_by_library.csv")
ax = ax_mm(120, 166, 70, 24)
label_offset = {"Cone_photoreceptors": .065, "Rod_photoreceptors": -.02, "Precursors": -.04}
for c in ["Cone_photoreceptors", "Rod_photoreceptors", "Precursors", "Bipolar_cells", "Muller_glia"]:
    d = dE[dE.cell_type == c]
    ax.scatter(d.week + rng.uniform(-.25, .25, len(d)), d.psi, s=3, color=CELL_COLORS[c], lw=0, alpha=.8)
    m = d.groupby("stage").agg(w=("week", "median"), p=("psi", "median")).loc[["early", "intermediate", "adult"]]
    ax.plot(m.w, m.p, color=CELL_COLORS[c], lw=.9)
    ax.text(39.3, m.p.iloc[-1] + label_offset.get(c, 0), ABBR[c], fontsize=S, va="center")
ax.set(xlim=(19, 39), ylim=(-.03, 1.03), xticks=[20, 26, 32, 38], yticks=[0, .5, 1],
       xlabel="Organoid age (weeks)", ylabel="Exon 2 PSI")
despine(ax)
t_mm(120, 162.3, "Exon 2 inclusion over development (per library)", va="bottom")

# ------------------------------------------------------------------ F
letter(4, 201, "f")
Ft = pd.read_csv(D / "F_SE_events.csv")
FT = ["Progenitors", "Precursors", "Rod_photoreceptors", "Cone_photoreceptors", "Amacrine_cells", "Horizontal_cells",
      "Muller_glia"]
nrF, rhF, cwF, xF, yF = len(Ft), 2.6, 4.6, 24, 208
ax = ax_mm(xF, yF, cwF * len(FT), rhF * nrF)
heat(ax, Ft[[f"psi:{c}" for c in FT]].to_numpy(float), PSI_CMAP.with_extremes(bad="#d9d9d9"), FT, Ft.target,
     ring="circle")
for i, r in Ft.iterrows():
    yy = yF + rhF * (i + .5)
    t_mm(xF - 1, yy, r.gene, fontsize=S, style="italic", va="center", ha="right",
         fontweight="bold" if r.novel_arm else "normal")
    t_mm(xF + cwF * len(FT) + 1, yy, f"{r.dpsi:+.2f}", fontsize=S, va="center")
t_mm(xF + cwF * len(FT) + 1, yF - .6, "ΔPSI", fontsize=S, va="bottom")
t_mm(10, 205, "Cassette exons (SE), median library PSI", va="bottom")
yl = yF + rhF * nrF + 12
cax = ax_mm(6, yl, 16, 1.3)
cb = fig.colorbar(mpl.cm.ScalarMappable(Normalize(0, 1), PSI_CMAP), cax=cax, orientation="horizontal",
                  ticks=[0, .5, 1])
cb.outline.set_linewidth(.4)
cax.tick_params(labelsize=T, length=1.2, pad=.8)
t_mm(6, yl - .5, "PSI", fontsize=S, va="bottom")
axl = ax_mm(26, yl - 2.5, 40, 12)
axl.set_axis_off()
axl.set_xlim(0, 40)
axl.set_ylim(0, 12)
axl.add_patch(Rectangle((0, 9.6), 1.8, 1.8, fc="#d9d9d9"))
axl.text(2.6, 10.5, "<4 libraries", fontsize=S, va="center")
axl.scatter([.9], [6.6], s=9, facecolors="none", edgecolors="black", linewidths=.6)
axl.text(2.6, 6.6, "target type", fontsize=S, va="center")
axl.text(0, 2.3, "Bold: event arm only in\nnovel flightcollapse chains", fontsize=S, va="center", fontweight="bold")

OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(CONFIG["out_overlay"], transparent=True, dpi=600)

if CONFIG["ab_pdf"] is not None:
    from pypdf import PdfReader, PdfWriter
    base = PdfReader(str(CONFIG["ab_pdf"])).pages[0]
    base.merge_page(PdfReader(str(CONFIG["out_overlay"])).pages[0])
    out = PdfWriter()
    out.add_page(base)
    with open(CONFIG["out_full"], "wb") as fh:
        out.write(fh)
