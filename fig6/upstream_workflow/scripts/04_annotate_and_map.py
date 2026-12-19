#!/usr/bin/env python3
"""Name the clusters, put the nuclei on the tile and draw the figures.

Usage:
  04_annotate_and_map.py <output tag> <BD113 location csv> <BD114 location csv>

Inputs : analysis/clustered.h5ad (script 03), scripts/cluster_annotation.tsv (cluster -> population, group),
         the two *_Location_ConfPositionedNuclei.csv files of the Trekker pipeline.
Outputs: analysis/<tag>/nuclei_table.csv, population_summary.csv, figures/*.png and *.pdf
"""
import sys
from pathlib import Path

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

W = Path(__file__).resolve().parents[1]
TAG, LOC113, LOC114 = sys.argv[1], sys.argv[2], sys.argv[3]
OUT = W / "analysis" / TAG
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

INK, INK2, GRID, BG_PT = "#191919", "#666666", "#e7e7e7", "#dcdcdc"
GROUPS = {
    "Cortex and hippocampus, excitatory": "#257de0",
    "Telencephalic GABAergic neurons": "#f47230",
    "Thalamus, midbrain and hindbrain, glutamatergic": "#00b894",
    "Subcortical inhibitory and modulatory neurons": "#f2a600",
    "Cerebellar neurons": "#ee7fac",
    "Oligodendrocyte lineage": "#008a17",
    "Astrocytes": "#6a4ce2",
    "Immune and vascular cells": "#ec4647",
    "Not assigned": "#b5b5b5",
}
SEQ = LinearSegmentedColormap.from_list("blue_seq", ["#e9f2fd", "#84b9f3", "#257de0", "#0e3d7e"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.titlesize": 8.5,
                     "pdf.fonttype": 42, "savefig.dpi": 300, "figure.dpi": 100})


def save(fig, name):
    fig.savefig(FIG / f"{name}.png", bbox_inches="tight", facecolor="white")
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- data
adata = ad.read_h5ad(W / "analysis/clustered.h5ad")
ann = pd.read_csv(W / "scripts/cluster_annotation.tsv", sep="\t", dtype={"leiden": str})
obs = adata.obs.copy()
obs["leiden"] = obs["leiden"].astype(str)
obs = obs.join(ann.set_index("leiden")[["population", "group"]], on="leiden")
assert obs["population"].notna().all(), "a cluster has no name in cluster_annotation.tsv"

obs["x_tile"] = np.nan
obs["y_tile"] = np.nan
for lib, path in (("BD113", LOC113), ("BD114", LOC114)):
    loc = pd.read_csv(path, index_col=0)
    sel = obs["library"] == lib
    bc = obs.loc[sel, "barcode"]
    obs.loc[sel, "x_tile"] = bc.map(loc["SPATIAL_1"]).values
    obs.loc[sel, "y_tile"] = bc.map(loc["SPATIAL_2"]).values
    print(lib, "placed nuclei in the location file:", len(loc), "| found among the called nuclei:", int(obs.loc[sel, "x_tile"].notna().sum()))
obs["placed"] = obs["x_tile"].notna()

# display orientation. The section lies at an angle on the tile, so for display only it is turned:
# the long axis of the BD-114 nuclei (first principal axis) is laid horizontally, then mirrored where
# needed so that the cerebellum is to the right of the striatum and the cortex is up (the usual way
# to show a sagittal section). The tile coordinates themselves are kept in x_tile and y_tile.
p = obs[obs["placed"] & (obs["library"] == "BD114")]
cx, cy = p["x_tile"].mean(), p["y_tile"].mean()
_, _, vt = np.linalg.svd(np.c_[p["x_tile"] - cx, p["y_tile"] - cy], full_matrices=False)
ROT = vt.T  # columns: long axis, short axis


def turn(x, y, sx=1.0, sy=1.0):
    xy = np.c_[x - cx, y - cy] @ ROT
    return sx * xy[:, 0], sy * xy[:, 1]


x0_, y0_ = turn(p["x_tile"].values, p["y_tile"].values)
ctx = (p["population"] == "Cortex layer 2/3").values
cb = (p["population"] == "Cerebellar granule cells").values
st = (p["population"] == "Striatal medium spiny neurons").values
SX = 1.0 if x0_[cb].mean() > x0_[st].mean() else -1.0
SY = 1.0 if y0_[ctx].mean() > np.median(y0_) else -1.0
ANGLE = float(np.degrees(np.arctan2(ROT[1, 0], ROT[0, 0])))
print(f"display orientation: long axis at {ANGLE:.1f} degrees on the tile, mirror x = {SX < 0}, mirror y = {SY < 0}")
xs, ys = turn(obs["x_tile"].values, obs["y_tile"].values, SX, SY)
obs["x"], obs["y"] = xs / 1000.0, ys / 1000.0  # mm, if one pipeline unit is one micrometre

adata.obs = obs
cols = ["library", "barcode", "bd_cell_index", "leiden", "population", "group", "total_counts", "n_genes_by_counts",
        "pct_counts_mt", "doublet_score", "predicted_doublet", "placed", "x_tile", "y_tile", "x", "y"]
obs[cols].to_csv(OUT / "nuclei_table.csv")

# ---------------------------------------------------------------- tables
named = obs["group"] != "Not assigned"
rows = []
for pop, d in obs.groupby("population", observed=True):
    r = {"population": pop, "group": d["group"].iloc[0], "clusters": ",".join(sorted(d["leiden"].unique(), key=int))}
    for lib in ("BD114", "BD113"):
        dl = d[d["library"] == lib]
        r[f"nuclei_{lib}"] = len(dl)
        r[f"placed_{lib}"] = int(dl["placed"].sum())
        r[f"pct_placed_{lib}"] = round(100 * dl["placed"].mean(), 1) if len(dl) else np.nan
    r["median_molecules"] = d["total_counts"].median()
    r["median_genes"] = d["n_genes_by_counts"].median()
    r["pct_flagged_doublet"] = round(100 * d["predicted_doublet"].mean(), 1)
    rows.append(r)
order_groups = list(GROUPS)
summ = pd.DataFrame(rows)
summ["g"] = summ["group"].map({g: i for i, g in enumerate(order_groups)})
summ = summ.sort_values(["g", "nuclei_BD114"], ascending=[True, False]).drop(columns="g")
summ.to_csv(OUT / "population_summary.csv", index=False)
pops = [p_ for p_ in summ["population"] if not p_.startswith("Not assigned")]

tot = []
for lib in ("BD114", "BD113"):
    d = obs[obs["library"] == lib]
    dp = d[d["placed"]]
    tot.append({"library": lib, "nuclei": len(d), "placed": len(dp), "pct_placed": round(100 * len(dp) / len(d), 1),
                "placed_in_named_population": int((dp["group"] != "Not assigned").sum()),
                "populations_with_10_or_more_placed": int((dp[dp["group"] != "Not assigned"].groupby("population", observed=True).size() >= 10).sum()),
                "median_molecules_placed": dp["total_counts"].median(), "median_genes_placed": dp["n_genes_by_counts"].median(),
                "median_molecules_all": d["total_counts"].median(), "median_genes_all": d["n_genes_by_counts"].median()})
pd.DataFrame(tot).to_csv(OUT / "library_summary.csv", index=False)
print(pd.DataFrame(tot).T)

# ---------------------------------------------------------------- figures
P114 = obs[obs["placed"] & (obs["library"] == "BD114")]
P113 = obs[obs["placed"] & (obs["library"] == "BD113")]


def frame(ax, d=P114, bar=True):
    ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    if bar:
        x0, y0 = d["x"].min(), d["y"].min() - 0.35
        ax.plot([x0, x0 + 1], [y0, y0], color=INK, lw=1.5, solid_capstyle="butt")
        ax.text(x0 + 0.5, y0 - 0.12, "1 mm", ha="center", va="top", fontsize=7, color=INK2)


# 1. map by group
fig, ax = plt.subplots(figsize=(7.2, 5.6))
na = P114[P114["group"] == "Not assigned"]
ax.scatter(na["x"], na["y"], s=1.2, c=GROUPS["Not assigned"], linewidths=0, rasterized=True)
rng = np.random.default_rng(0)
d = P114[P114["group"] != "Not assigned"]
d = d.iloc[rng.permutation(len(d))]
ax.scatter(d["x"], d["y"], s=2.6, c=d["group"].map(GROUPS), linewidths=0, rasterized=True)
frame(ax)
handles = [plt.Line2D([], [], marker="o", ls="", ms=5, mfc=c, mec="none",
                      label=f"{g} ({int((P114['group'] == g).sum()):,})") for g, c in GROUPS.items()]
ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=7.5, handletextpad=0.3, labelcolor=INK)
ax.set_title(f"BD-114: {len(P114):,} nuclei placed on the tile, coloured by cell group", loc="left", color=INK)
save(fig, "fig1_map_groups_BD114")

# 2. one panel per population
n = len(pops)
ncol = 8
nrow = int(np.ceil(n / ncol))
fig, axs = plt.subplots(nrow, ncol, figsize=(ncol * 1.75, nrow * 1.72))
for ax in axs.ravel():
    ax.axis("off")
for ax, pop in zip(axs.ravel(), pops):
    s = P114[P114["population"] == pop]
    ax.scatter(P114["x"], P114["y"], s=0.15, c=BG_PT, linewidths=0, rasterized=True)
    ax.scatter(s["x"], s["y"], s=1.6, c=GROUPS[s["group"].iloc[0]] if len(s) else INK, linewidths=0, rasterized=True)
    ax.set_aspect("equal")
    words = pop.split(" ")
    lines, cur = [], ""
    for w in words:
        if len(cur) + len(w) > 26:
            lines.append(cur.strip()); cur = ""
        cur += w + " "
    lines.append(cur.strip())
    ax.set_title("\n".join(lines) + f"\n{len(s):,} nuclei", fontsize=6.3, color=INK, pad=2)
fig.subplots_adjust(wspace=0.02, hspace=0.42)
save(fig, "fig2_map_populations_BD114")

# 3. UMAP by group (all called nuclei of both libraries)
um = adata.obsm["X_umap"]
fig, ax = plt.subplots(figsize=(5.2, 4.6))
perm = rng.permutation(len(obs))
ax.scatter(um[perm, 0], um[perm, 1], s=0.5, c=obs["group"].map(GROUPS).values[perm], linewidths=0, rasterized=True)
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
handles = [plt.Line2D([], [], marker="o", ls="", ms=5, mfc=c, mec="none", label=f"{g} ({int((obs['group'] == g).sum()):,})") for g, c in GROUPS.items()]
ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=7.5, handletextpad=0.3)
ax.set_title(f"All {len(obs):,} called nuclei of BD-113 and BD-114, clustered by expression", loc="left")
save(fig, "fig3_umap_groups")

# 4. marker dot plot
markers = {
    "Cortex layer 2/3": ["Slc17a7", "Slc30a3"], "Cortex layer 4/5 (Scnn1a)": ["Scnn1a"], "Cortex layer 5": ["Fezf2", "Bcl11b"],
    "Cortex layer 5 near-projecting and 6b": ["Tshz2", "Ccn2"], "Cortex layer 6": ["Rprm", "Hs3st4"],
    "Subiculum and retrohippocampal cortex": ["Ddit4l"], "Hippocampus CA pyramidal cells": ["Fibcd1", "Spink8"],
    "Dentate gyrus granule cells": ["Prox1", "C1ql2"], "Cortical and hippocampal interneurons": ["Gad2", "Lhx6"],
    "Striatal medium spiny neurons": ["Ppp1r1b", "Gpr88"], "Lateral septum neurons": ["Trpc4", "Zic1"],
    "Thalamus": ["Tcf7l2", "Prkcd"], "Thalamic nucleus (Foxp2, Cbln4)": ["Cbln4"], "Midbrain colliculus, glutamatergic": ["Lhx9"],
    "Hypothalamus, midbrain and hindbrain, glutamatergic": ["Slc17a6"], "Hypothalamus, midbrain and hindbrain, GABAergic": ["Slc32a1"],
    "Midbrain GABAergic (Gata3, Tal1)": ["Tal1"], "Hindbrain neurons (glycinergic)": ["Slc6a5"], "Dopaminergic neurons": ["Th", "Slc6a3"],
    "Cholinergic motor neurons": ["Chat"], "Cerebellar granule cells": ["Gabra6", "Cbln3"], "Purkinje cells": ["Pcp2"],
    "Cerebellar molecular-layer interneurons": ["Kit"], "Oligodendrocytes": ["Mog", "Mal"], "Oligodendrocytes (Klk6, hindbrain)": ["Klk6"],
    "Oligodendrocyte precursor cells": ["Pdgfra"], "Astrocytes": ["Gja1", "Aqp4"], "Astrocytes (many mitochondrial reads)": ["Slc1a2"],
    "Bergmann glia": ["Gdf10"], "Microglia": ["Csf1r", "P2ry12"], "Endothelial and mural cells": ["Flt1"], "Leptomeningeal cells": ["Dcn"],
}
sym2id = {s: i for i, s in zip(adata.var_names, adata.var["symbol"].astype(str))}
genes = [g for pop in pops for g in markers.get(pop, []) if g in sym2id]
genes = list(dict.fromkeys(genes))
X = adata[:, [sym2id[g] for g in genes]].X.toarray()
frac = pd.DataFrame(X > 0, columns=genes).groupby(obs["population"].values).mean().loc[pops]
mean = pd.DataFrame(X, columns=genes).groupby(obs["population"].values).mean().loc[pops]
mean = mean / mean.max(axis=0)
fig, ax = plt.subplots(figsize=(0.215 * len(genes) + 3.4, 0.2 * len(pops) + 1.3))
gx, py = np.meshgrid(range(len(genes)), range(len(pops)))
sca = ax.scatter(gx.ravel(), py.ravel(), s=frac.values.ravel() * 62 + 0.5, c=mean.values.ravel(), cmap=SEQ, vmin=0, vmax=1, linewidths=0)
ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=90, fontsize=6.5, style="italic")
ax.set_yticks(range(len(pops))); ax.set_yticklabels(pops, fontsize=6.5)
ax.set_xlim(-0.7, len(genes) - 0.3); ax.set_ylim(len(pops) - 0.4, -0.6)
ax.tick_params(length=0)
for i, pop in enumerate(pops):
    ax.plot(-0.7, i, marker="s", ms=4, color=GROUPS[summ.set_index("population").loc[pop, "group"]], clip_on=False, zorder=5)
ax.set_axisbelow(True); ax.grid(color=GRID, lw=0.4)
for s in ax.spines.values():
    s.set_visible(False)
cb = fig.colorbar(sca, ax=ax, fraction=0.018, pad=0.02, shrink=0.35, anchor=(0, 0.9))
cb.set_label("mean expression\n(scaled to the highest population)", fontsize=6.5); cb.ax.tick_params(labelsize=6); cb.outline.set_visible(False)
for f_ in (0.25, 0.5, 1.0):
    ax.scatter([], [], s=f_ * 62 + 0.5, c="#84b9f3", linewidths=0, label=f"{int(f_ * 100)}%")
ax.legend(title="nuclei with the gene", loc="lower left", bbox_to_anchor=(1.02, 0.0), frameon=False, fontsize=6.5, title_fontsize=6.5)
ax.set_title("Marker genes of the populations (all called nuclei)", loc="left")
save(fig, "fig4_marker_dotplot")

# 5. share of nuclei that could be placed, per population
s5 = summ[~summ["population"].str.startswith("Not assigned")].sort_values("pct_placed_BD114")
fig, ax = plt.subplots(figsize=(5.4, 0.19 * len(s5) + 0.9))
ax.barh(range(len(s5)), s5["pct_placed_BD114"], height=0.62, color="#257de0")
ax.set_yticks(range(len(s5))); ax.set_yticklabels(s5["population"], fontsize=6.5)
overall = 100 * (obs["library"].eq("BD114") & obs["placed"]).sum() / obs["library"].eq("BD114").sum()
ax.axvline(overall, color=INK2, lw=0.8, ls=(0, (3, 2)), zorder=1)
ax.text(overall, len(s5) - 0.3, f"all nuclei {overall:.0f}%", ha="center", va="bottom", fontsize=6.5, color=INK2)
for i, (v, npl) in enumerate(zip(s5["pct_placed_BD114"], s5["placed_BD114"])):
    ax.text(v + 0.8, i, f"{v:.0f}%  ({npl:,})", va="center", fontsize=6, color=INK2, zorder=3,
            bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
ax.set_xlim(0, max(100, s5["pct_placed_BD114"].max() + 14)); ax.set_ylim(-0.6, len(s5) + 0.4)
ax.set_xlabel("nuclei placed on the tile, % of the called nuclei of the population (BD-114)")
ax.tick_params(axis="y", length=0)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.set_axisbelow(True); ax.xaxis.grid(color=GRID, lw=0.5)
save(fig, "fig5_placed_share_by_population")

# 6. BD-113 on the tile
fig, ax = plt.subplots(figsize=(7.2, 5.6))
ax.scatter(P114["x"], P114["y"], s=0.25, c="#e3e3e3", linewidths=0, rasterized=True)
d = P113.iloc[rng.permutation(len(P113))]
ax.scatter(d["x"], d["y"], s=7, c=d["group"].map(GROUPS), linewidths=0.25, edgecolors="white", rasterized=True)
frame(ax)
handles = [plt.Line2D([], [], marker="o", ls="", ms=5, mfc=c, mec="none", label=f"{g} ({int((P113['group'] == g).sum()):,})") for g, c in GROUPS.items()]
handles.append(plt.Line2D([], [], marker="o", ls="", ms=3, mfc="#e3e3e3", mec="none", label="nuclei of BD-114 (outline of the section)"))
ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=7.5, handletextpad=0.3)
ax.set_title(f"BD-113 (long-read library): {len(P113):,} nuclei placed on the same tile", loc="left")
save(fig, "fig6_map_groups_BD113")

# 7. marker genes on the tile
gmap = ["Slc17a7", "Gad2", "Ppp1r1b", "Prox1", "Tcf7l2", "Gabra6", "Mog", "Slc6a5"]
gmap = [g for g in gmap if g in sym2id]
sub = adata[P114.index, [sym2id[g] for g in gmap]].X.toarray()
fig, axs = plt.subplots(2, 4, figsize=(11, 5.4))
for ax, g, v in zip(axs.ravel(), gmap, sub.T):
    o_ = np.argsort(v)
    vmax = np.percentile(v[v > 0], 98) if (v > 0).any() else 1
    ax.scatter(P114["x"].values[o_], P114["y"].values[o_], s=1.1, c=v[o_], cmap=SEQ, vmin=0, vmax=vmax, linewidths=0, rasterized=True)
    frame(ax, bar=False)
    ax.set_title(g, style="italic", color=INK)
fig.subplots_adjust(wspace=0.02, hspace=0.1)
save(fig, "fig7_marker_genes_on_tile_BD114")
print("figures written to", FIG)
