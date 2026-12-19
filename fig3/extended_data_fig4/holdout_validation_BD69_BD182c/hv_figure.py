#!/usr/bin/env python3
"""Stage `figure`: supplementary figure for the hold-out validation (PDF with live text, PNG, panel data).

  a  read assignment against the all19 catalogue, every library (hold-outs last)
  b  catalogue-chain detection by expression bin: hold-outs vs in-sample intermediates thinned to depth
  c  3'-end decisions re-scored with hold-out molecules: frac_long by all19 decision
  d  hold-out cells placed on the frozen atlas UMAP, coloured by transferred cell type
  e  mapping quality: label vote share and neighbour-distance ratio, hold-outs vs LOSO in-sample libraries
  f  cell-type composition: hold-outs (transferred) vs in-sample intermediates (atlas labels)
  g  developmental placement: gene maturation score vs isoform maturation index, all libraries
Writes figure/: SuppFig_holdout_validation.pdf/.png, panel_data/*.tsv, legend.md
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hv_config import CONFIG, PATHS  # noqa: E402

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 7,
                     "axes.titlesize": 7.5, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                     "legend.fontsize": 6, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "axes.spines.top": False, "axes.spines.right": False})
INK, INK2, GRID, NEUTRAL = "#191919", "#666666", "#e6e6e6", "#c2c2c2"
STAGE = {"early": "#86b6ef", "intermediate": "#2a78d6", "adult": "#104281"}
HOLD = ["#e4572e", "#a23b72", "#2e9e6b", "#f2a600"]
CELL_COLORS = {"Precursors": "mediumpurple", "Progenitors": "darkmagenta", "Cycling_cells": "mediumvioletred",
               "Rod_photoreceptors": "seagreen", "Cone_photoreceptors": "tomato", "Bipolar_cells": "darkorange",
               "Amacrine_cells": "gold", "Horizontal_cells": "olive", "Muller_glia": "royalblue", "Glia": "teal",
               "RPE_cells": "saddlebrown", "Vascular": "slategray", "RGC-like": "black", "Unresolved": "silver"}
CELL_NAMES = {"Precursors": "PR precursors", "Progenitors": "Progenitors", "Cycling_cells": "Cycling",
              "Rod_photoreceptors": "Rods", "Cone_photoreceptors": "Cones", "Bipolar_cells": "Bipolar",
              "Amacrine_cells": "Amacrine", "Horizontal_cells": "Horizontal", "Muller_glia": "Müller glia",
              "Glia": "Other glia", "RPE_cells": "RPE", "Vascular": "Vascular", "RGC-like": "RGC-like",
              "Unresolved": "Unresolved"}
ASSIGN = [("FSM (exact chain)", ["fsm_exact"], "#2a78d6"), ("ISM (5' truncated)", ["ism_suffix"], "#86b6ef"),
          ("Mono-exon", ["monoexon"], "#9ecae1"),
          ("3' truncated / internal rescue", ["fb_3p_trunc", "fb_internal"], "#c6dbef"),
          ("Unassigned: novel combination", ["nm_nic"], "#e4572e"),
          ("Unassigned: novel junction", ["nm_nnc"], "#f4a582"),
          ("Unassigned: mono-exon in exon/intron", ["nm_mono_in_exon", "nm_mono_intronic"], "#d9d9d9"),
          ("Unassigned: intergenic", ["nm_intergenic"], "#969696")]
SHORT = {"BD180c_ribodepleted": "BD180c_ribo", "BD45_FS_ctrl": "BD45"}
DEC = [("kept", "kept"), ("removed_IP", "removed:\ninternal priming"), ("removed_unsupported", "removed:\nunsupported")]


def hold_color():
    return {s: HOLD[i % len(HOLD)] for i, s in enumerate(CONFIG["HOLDOUTS"])}


def tag(ax, letter):
    ax.text(-0.02, 1.04, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="right")


def missing(ax, what):
    ax.axis("off")
    ax.text(0.5, 0.5, f"{what}\nnot available yet", ha="center", va="center", color=INK2, transform=ax.transAxes)


def panel_assignment(ax, qc, out):
    p = f"{PATHS['libs']}/assignment.tsv"
    if not os.path.exists(p):
        return missing(ax, "read assignment")
    a = pd.read_csv(p, sep="\t", index_col="library")
    lib = qc.set_index("library")
    order = (lib.assign(o=lib.role.eq("holdout").astype(int)).sort_values(["o", "age_week"]).index.tolist())
    order = [o for o in order if o in a.index][::-1]
    tab = pd.DataFrame({name: a.loc[order, [f"pct_{c}" for c in cols if f"pct_{c}" in a.columns]].sum(axis=1)
                        for name, cols, _ in ASSIGN})
    tab.to_csv(f"{out}/a_read_assignment_pct.tsv", sep="\t", float_format="%.3f")
    left = np.zeros(len(order))
    for name, _, col in ASSIGN:
        ax.barh(range(len(order)), tab[name], left=left, color=col, height=0.78, edgecolor="white", linewidth=0.3,
                label=name)
        left += tab[name].to_numpy()
    hc = hold_color()
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([SHORT.get(o, o) for o in order], fontsize=5.5)
    for t, l in zip(ax.get_yticklabels(), order):  # noqa: B007
        if l in hc:
            t.set_color(hc[l]); t.set_fontweight("bold")
    n_ho = sum(l in hc for l in order)
    ax.axhline(n_ho - 0.5, color=INK2, lw=0.6, ls=(0, (2, 2)))
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of admitted reads")
    ax.set_title("Reads explained by the all19 catalogue", loc="left")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, handlelength=1, borderaxespad=0)


def panel_detection(axs, out):
    p = f"{PATHS['timecourse']}/detection_curves.tsv"
    if not os.path.exists(p):
        for ax in axs:
            missing(ax, "detection")
        return
    c = pd.read_csv(p, sep="\t")
    c.to_csv(f"{out}/b_detection_curves.tsv", sep="\t", index=False)
    bins = list(dict.fromkeys(c.expr_bin))
    hc = hold_color()
    for ax, cls, title in zip(axs, ["reference", "NIC", "NNC"],
                              ["Reference chains", "Novel: NIC", "Novel: NNC"]):
        for s, col in hc.items():
            ref = c[(c.role == f"in_sample_thinned_to_{s}") & (c.chain_class == cls)]
            if not ref.empty:
                g = ref.groupby("expr_bin", sort=False).frac_detected
                lo, md, hi = g.min().reindex(bins), g.median().reindex(bins), g.max().reindex(bins)
                ax.fill_between(range(len(bins)), lo, hi, color=col, alpha=0.12, lw=0)
                ax.plot(range(len(bins)), md, color=col, lw=0.8, ls=(0, (2, 1.5)))
            h = c[(c.library == s) & (c.chain_class == cls)].set_index("expr_bin").frac_detected.reindex(bins)
            ax.plot(range(len(bins)), h, color=col, lw=1.4, marker="o", ms=2.5)
        ax.set_xticks(range(len(bins)))
        ax.set_xticklabels(bins, rotation=45, ha="right")
        ax.set_ylim(0, 1.02)
        ax.set_title(title, loc="left")
        ax.grid(axis="y", color=GRID, lw=0.5)
        ax.set_axisbelow(True)
    axs[0].set_ylabel(f"fraction detected (≥{CONFIG['DETECT_MIN_UMI']} UMI)")
    axs[1].set_xlabel("mean CPM in in-sample intermediates")
    handles = [Line2D([], [], color=INK2, lw=1.4, marker="o", ms=2.5, label="hold-out"),
               Line2D([], [], color=INK2, lw=0.8, ls=(0, (2, 1.5)), label="in-sample, thinned (median, range)")]
    axs[2].legend(handles=handles, loc="lower right", frameon=False)


def panel_ends(ax, out):
    p = f"{PATHS['ends']}"
    files = {s: f"{p}/{s}_ends.tsv.gz" for s in CONFIG["HOLDOUTS"]}
    if not all(os.path.exists(f) for f in files.values()):
        return missing(ax, "3'-end re-scoring")
    hc = hold_color()
    data, rows = [], []
    first = pd.read_csv(next(iter(files.values())), sep="\t")
    for k, (cls, lab) in enumerate(DEC):
        groups = [("in-sample", first[(first.cls == cls)].insample_frac_long.dropna(), NEUTRAL)]
        for s, f in files.items():
            r = pd.read_csv(f, sep="\t")
            r = r[(r.cls == cls) & (r.n_mol >= CONFIG["END_MIN_MOL"])]
            groups.append((s, r.frac_long, hc[s]))
            rows.append(dict(holdout=s, decision=cls, ends=len(r), median_frac_long=r.frac_long.median(),
                             recalled_internal_priming=r.holdout_verdict.isin(
                                 ["internal_priming", "oligo_only_no_tract"]).mean()))
        for j, (name, v, col) in enumerate(groups):
            x = k * (len(groups) + 1) + j
            if len(v):
                bp = ax.boxplot([v], positions=[x], widths=0.7, showfliers=False, patch_artist=True,
                                medianprops=dict(color=INK, lw=0.8), whiskerprops=dict(lw=0.6),
                                capprops=dict(lw=0.6), boxprops=dict(lw=0.6))
                bp["boxes"][0].set_facecolor(col)
    n = len(CONFIG["HOLDOUTS"]) + 1
    ax.set_xticks([k * (n + 1) + (n - 1) / 2 for k in range(len(DEC))])
    ax.set_xticklabels([lab for _, lab in DEC])
    ax.set_ylabel("share of molecules with a long poly(A) tail\n(≥35 nt, per end)")
    ax.set_ylim(-0.02, 1.22)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_title("3' ends re-scored with hold-out molecules", loc="left")
    handles = [Patch(fc=NEUTRAL, label="in-sample (all19 decision)")] + [Patch(fc=c, label=s) for s, c in hc.items()]
    ax.legend(handles=handles, loc="upper left", frameon=False, ncol=3, handlelength=1, columnspacing=0.8)
    pd.DataFrame(rows).to_csv(f"{out}/c_end_rescoring.tsv", sep="\t", index=False, float_format="%.4f")


def panel_umap(axs, out):
    pa, pq = f"{PATHS['project']}/atlas_cells.tsv.gz", f"{PATHS['project']}/query_cells.tsv.gz"
    if not (os.path.exists(pa) and os.path.exists(pq)):
        for ax in axs:
            missing(ax, "atlas projection")
        return
    a = pd.read_csv(pa, sep="\t")
    q = pd.read_csv(pq, sep="\t")
    q = q[q.role == "holdout"]
    for ax, s in zip(axs, CONFIG["HOLDOUTS"]):
        ax.scatter(a.umap_1, a.umap_2, s=0.15, c=NEUTRAL, lw=0, rasterized=True)
        g = q[q.library == s]
        ax.scatter(g.umap_1, g.umap_2, s=0.6, c=g.cell_type.map(CELL_COLORS).fillna("silver"), lw=0,
                   rasterized=True)
        ax.set_title(f"{s} on the all19 atlas (n = {len(g):,})", loc="left")
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
    present = [c for c in CELL_COLORS if c in set(q.cell_type)]
    axs[0].legend(handles=[Line2D([], [], ls="", marker="o", ms=3, color=CELL_COLORS[c], label=CELL_NAMES[c])
                           for c in present], loc="upper left", bbox_to_anchor=(0.0, -0.06), frameon=False,
                  handletextpad=0.1, ncol=6, columnspacing=0.8)
    q[["library", "cell", "cell_type", "cell_type_confidence", "umap_1", "umap_2"]].to_csv(
        f"{out}/d_holdout_cells_on_atlas.tsv.gz", sep="\t", index=False)


def panel_mapping(axs, out):
    pq, ps = f"{PATHS['project']}/query_cells.tsv.gz", f"{PATHS['project']}/summary.tsv"
    if not (os.path.exists(pq) and os.path.exists(ps)):
        for ax in axs:
            missing(ax, "mapping quality")
        return
    q = pd.read_csv(pq, sep="\t")
    S = pd.read_csv(ps, sep="\t").set_index("library")
    hc = hold_color()
    libs = [l for l in S.index if S.loc[l, "role"] == "loso"] + [l for l in S.index if S.loc[l, "role"] == "holdout"]
    for ax, col, lab in zip(axs, ["cell_type_confidence", "dist_ratio"],
                            ["label vote share", "neighbour distance /\natlas self-distance"]):
        vals = [q.loc[q.library == l, col].dropna() for l in libs]
        bp = ax.boxplot(vals, positions=range(len(libs)), widths=0.65, showfliers=False, patch_artist=True,
                        medianprops=dict(color=INK, lw=0.8), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6),
                        boxprops=dict(lw=0.6))
        for b, l in zip(bp["boxes"], libs):
            b.set_facecolor(hc.get(l, NEUTRAL))
        ax.set_xticks(range(len(libs)))
        ax.set_xticklabels([SHORT.get(l, l) for l in libs], rotation=90)
        for t, l in zip(ax.get_xticklabels(), libs):
            if l in hc:
                t.set_color(hc[l]); t.set_fontweight("bold")
        n_loso = sum(l not in hc for l in libs)
        ax.axvline(n_loso - 0.5, color=INK2, lw=0.6, ls=(0, (2, 2)))
        ax.set_ylabel(lab)
        ax.grid(axis="y", color=GRID, lw=0.5)
        ax.set_axisbelow(True)
    if "cell_type_accuracy" in S.columns:
        acc = S.loc[S.role == "loso", "cell_type_accuracy"]
        axs[0].set_title("Mapping quality", loc="left")
        axs[0].text(0.02, 0.02, f"LOSO accuracy\n{acc.min():.0%}–{acc.max():.0%}", transform=axs[0].transAxes,
                    fontsize=5.5, color=INK2, va="bottom")
    axs[0].set_ylim(0, 1.02)
    axs[1].axhline(1, color=INK2, lw=0.6, ls=(0, (2, 2)))
    S.to_csv(f"{out}/e_mapping_summary.tsv", sep="\t", float_format="%.4f")


def panel_composition(ax, qc, out):
    p = f"{PATHS['project']}/composition.tsv"
    if not os.path.exists(p):
        return missing(ax, "composition")
    c = pd.read_csv(p, sep="\t", index_col="library")
    lib = qc.set_index("library")
    inter = [l for l in lib.index if lib.loc[l, "role"] == "in_sample" and lib.loc[l, "stage"] == "intermediate"
             and l in c.index and c.loc[l, "source"] == "atlas_label"]
    inter = sorted(inter, key=lambda l: lib.loc[l, "age_week"])
    ho = [s for s in CONFIG["HOLDOUTS"] if s in c.index]
    order = inter + ho
    types = [t for t in CELL_COLORS if t in c.columns]
    tab = c.loc[order, types]
    tab.to_csv(f"{out}/f_cell_type_composition.tsv", sep="\t", float_format="%.4f")
    bottom = np.zeros(len(order))
    for t in types:
        ax.bar(range(len(order)), tab[t], bottom=bottom, color=CELL_COLORS[t], width=0.8, edgecolor="white",
               linewidth=0.3)
        bottom += tab[t].to_numpy()
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([SHORT.get(o, o) for o in order], rotation=90)
    hc = hold_color()
    for t, l in zip(ax.get_xticklabels(), order):
        if l in hc:
            t.set_color(hc[l]); t.set_fontweight("bold")
    ax.axvline(len(inter) - 0.5, color=INK2, lw=0.6, ls=(0, (2, 2)))
    ax.set_ylim(0, 1)
    ax.set_ylabel("fraction of QC cells")
    ax.set_title("Cell types (hold-outs: transferred)", loc="left")


def panel_maturation(ax, out):
    p = f"{PATHS['timecourse']}/maturation.tsv"
    if not os.path.exists(p):
        return missing(ax, "maturation")
    m = pd.read_csv(p, sep="\t", index_col="library")
    m.to_csv(f"{out}/g_maturation.tsv", sep="\t", float_format="%.4f")
    hc = hold_color()
    for l, r in m.iterrows():
        if l in hc:
            ax.scatter(r.gene_maturation_score, r.isoform_maturation_index, s=36, marker="D", color=hc[l],
                       edgecolor=INK, lw=0.6, zorder=4)
            ax.annotate(l, (r.gene_maturation_score, r.isoform_maturation_index), xytext=(4, 3),
                        textcoords="offset points", fontsize=6.5, color=hc[l], fontweight="bold")
        else:
            ax.scatter(r.gene_maturation_score, r.isoform_maturation_index, s=18, color=STAGE.get(r.stage, NEUTRAL),
                       edgecolor="white", lw=0.5, zorder=3)
    ax.axhline(0, color=GRID, lw=0.6); ax.axhline(1, color=GRID, lw=0.6)
    ax.axvline(0, color=GRID, lw=0.6); ax.axvline(1, color=GRID, lw=0.6)
    ax.set_xlabel("gene maturation score (0 = early, 1 = adult)")
    ax.set_ylabel("isoform maturation index")
    ax.set_title("Developmental placement", loc="left")
    ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=c, label=s) for s, c in STAGE.items()],
              loc="lower right", frameon=False)


def legend_text(qc):
    hs = ", ".join(CONFIG["HOLDOUTS"])
    return f"""**Supplementary Figure | Hold-out validation of the pooled catalogue and atlas.**
Libraries {hs} (intermediate stage) were not used to build the pooled flightcollapse catalogue, the 3'-end
filter, the 2/3 stage filter or the integrated atlas, and were processed afterwards with the same pipeline.
(a) Reads assigned to the all19 splice-chain catalogue with the counting rules of the atlas build (exact FSM,
5'-truncated ISM, mono-exon, 3'-truncated/internal rescue); unassigned reads by reason. Hold-outs below the
dashed line. (b) Fraction of catalogue chains detected (≥{CONFIG['DETECT_MIN_UMI']} UMI in QC cells) by
expression in the in-sample intermediate libraries, for reference chains and flightcollapse-only novel
chains (NIC, NNC). Solid: hold-outs; dashed line and band: each independent in-sample intermediate library
binomially thinned to the hold-out's depth, with expression bins computed from the other libraries (median
and range). (c) Every all19 3'-end decision re-scored with hold-out molecules only (same read parsing and
definitions as the original filter); boxes show the per-end share of molecules with a ≥35-nt non-templated
poly(A) tail for ends with ≥{CONFIG['END_MIN_MOL']} hold-out molecules, next to the in-sample value of the
same ends. (d) Hold-out QC cells projected onto the frozen atlas PCA, Harmony-integrated together with the
atlas cells, and placed by their {CONFIG['KNN']} nearest atlas neighbours; colour = transferred cell type.
(e) Label vote share and nearest-neighbour distance relative to the atlas's own neighbour distance, for
hold-outs and for in-sample intermediate libraries mapped the same way after leaving them out (LOSO).
(f) Cell-type composition of in-sample intermediate libraries (atlas labels) and hold-outs (transferred).
(g) Gene maturation score and isoform maturation index (anchors: early {', '.join(CONFIG['EARLY_ANCHORS'])};
adult {', '.join(CONFIG['ADULT_ANCHORS'])}) for every library; diamonds = hold-outs.
"""


def main():
    out = f"{PATHS['figure']}/panel_data"
    os.makedirs(out, exist_ok=True)
    qc = pd.read_csv(f"{PATHS['libs']}/library_qc.tsv", sep="\t")
    fig = plt.figure(figsize=(7.2, 9.4))
    gs = fig.add_gridspec(4, 6, height_ratios=[1.15, 0.85, 1.15, 1.0], hspace=0.6, wspace=1.1,
                          left=0.09, right=0.97, top=0.97, bottom=0.07)
    ax_a = fig.add_subplot(gs[0, :3]); tag(ax_a, "a"); panel_assignment(ax_a, qc, out)
    ax_b = [fig.add_subplot(gs[1, 2 * i:2 * i + 2]) for i in range(3)]; tag(ax_b[0], "b")
    panel_detection(ax_b, out)
    ax_c = fig.add_subplot(gs[2, :2]); tag(ax_c, "c"); panel_ends(ax_c, out)
    ax_d = [fig.add_subplot(gs[2, 2:4]), fig.add_subplot(gs[2, 4:6])]; tag(ax_d[0], "d"); panel_umap(ax_d, out)
    ax_e = [fig.add_subplot(gs[3, 0]), fig.add_subplot(gs[3, 1])]; tag(ax_e[0], "e"); panel_mapping(ax_e, out)
    ax_f = fig.add_subplot(gs[3, 2:4]); tag(ax_f, "f"); panel_composition(ax_f, qc, out)
    ax_g = fig.add_subplot(gs[3, 4:6]); tag(ax_g, "g"); panel_maturation(ax_g, out)
    for ext in ("pdf", "png"):
        fig.savefig(f"{PATHS['figure']}/SuppFig_holdout_validation.{ext}", dpi=300)
    with open(f"{PATHS['figure']}/legend.md", "w") as fh:
        fh.write(legend_text(qc))
    print(f"[figure] done -> {PATHS['figure']}")


if __name__ == "__main__":
    main()
