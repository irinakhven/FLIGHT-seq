#!/usr/bin/env python3
"""Join the Allen Whole Mouse Brain labels (script 08) to the nuclei, compare them with the cluster names
given by hand, and draw the maps.

Usage: 09_atlas_summary.py <output tag> [minimum bootstrapping probability of the class, default 0.9]

Inputs : analysis/<tag>/nuclei_table.csv (script 04), atlas/mapping/mapping_output.csv (script 08)
Outputs: analysis/<tag>/atlas_labels.csv, atlas_confidence.csv, atlas_class_summary.csv, atlas_vs_population.csv,
         atlas_region_composition.csv, figures/fig10 to fig14 (png and pdf)

A label is called confident when the class was chosen in at least the given share of the 100 bootstrap rounds.
Regions are read from the name of the neuronal class (for example "18 TH Glut" is thalamus). Glia carry no region
of their own, so every placed nucleus also gets a neighbourhood region: the most frequent region among its 15 nearest
confident neurons within 150 micrometres.
"""
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

W = Path(__file__).resolve().parents[1]
TAG = sys.argv[1]
CONF = float(sys.argv[2]) if len(sys.argv) > 2 else 0.9
OUT = W / "analysis" / TAG
FIG = OUT / "figures"

INK, INK2, GRID, BG_PT = "#191919", "#666666", "#e7e7e7", "#dcdcdc"
SEQ = LinearSegmentedColormap.from_list("blue_seq", ["#e9f2fd", "#84b9f3", "#257de0", "#0e3d7e"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.titlesize": 8.5,
                     "pdf.fonttype": 42, "savefig.dpi": 300, "figure.dpi": 100})
REGION_COL = {"Cortex and hippocampus": "#257de0", "Cerebral nuclei": "#f47230", "Thalamus and habenula": "#00b894",
              "Midbrain": "#f2a600", "Cerebellum": "#ee7fac", "Pons and medulla": "#008a17", "Hypothalamus": "#6a4ce2",
              "Olfactory areas": "#ec4647"}
REGION_OF_CLASS = {"01": "Cortex and hippocampus", "02": "Cortex and hippocampus", "04": "Cortex and hippocampus",
                   "06": "Cortex and hippocampus", "07": "Cortex and hippocampus", "03": "Olfactory areas", "05": "Olfactory areas",
                   "08": "Cerebral nuclei", "09": "Cerebral nuclei", "10": "Cerebral nuclei", "11": "Cerebral nuclei", "13": "Cerebral nuclei",
                   "12": "Hypothalamus", "14": "Hypothalamus", "15": "Hypothalamus", "16": "Hypothalamus",
                   "17": "Thalamus and habenula", "18": "Thalamus and habenula", "19": "Midbrain", "20": "Midbrain", "21": "Midbrain",
                   "22": "Midbrain", "23": "Pons and medulla", "24": "Pons and medulla", "26": "Pons and medulla", "27": "Pons and medulla",
                   "28": "Cerebellum", "29": "Cerebellum"}
TYPE_COL = {"Glutamatergic neurons": "#257de0", "GABAergic neurons": "#f47230", "Dopaminergic and serotonergic neurons": "#f2a600",
            "Astrocytes and ependymal cells": "#6a4ce2", "Oligodendrocyte lineage": "#008a17", "Vascular cells": "#ec4647",
            "Immune cells": "#00b894"}


def major_type(name):
    num = name[:2]
    if num == "30" or num == "32":
        return "Astrocytes and ependymal cells"
    if num == "31":
        return "Oligodendrocyte lineage"
    if num == "33":
        return "Vascular cells"
    if num == "34":
        return "Immune cells"
    if name.endswith("Dopa") or name.endswith("Sero"):
        return "Dopaminergic and serotonergic neurons"
    return "GABAergic neurons" if name.endswith("GABA") else "Glutamatergic neurons"


def save(fig, name):
    fig.savefig(FIG / f"{name}.png", bbox_inches="tight", facecolor="white")
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- data
nuc = pd.read_csv(OUT / "nuclei_table.csv", index_col=0)
m = pd.read_csv(W / "atlas/mapping/mapping_output.csv", comment="#", index_col=0)
assert set(nuc.index) == set(m.index), "the mapping does not hold the same nuclei as the table"
m = m.loc[nuc.index]
lab = pd.DataFrame({"atlas_class": m["class_name"], "atlas_class_probability": m["class_bootstrapping_probability"],
                    "atlas_subclass": m["subclass_name"], "atlas_subclass_probability": m["subclass_bootstrapping_probability"],
                    "atlas_cluster": m["cluster_name"], "atlas_cluster_probability": m["cluster_bootstrapping_probability"]}, index=nuc.index)
lab["atlas_confident"] = lab["atlas_class_probability"] >= CONF
lab["atlas_major_type"] = lab["atlas_class"].map(major_type)
lab["atlas_region"] = lab["atlas_class"].str[:2].map(REGION_OF_CLASS)
d = nuc.join(lab)
named = d["group"] != "Not assigned"

# confidence at the three levels
rows = []
for name, sel in (("all called nuclei", np.ones(len(d), bool)), ("BD-114", d["library"] == "BD114"), ("BD-113", d["library"] == "BD113"),
                  ("placed", d["placed"]), ("in a named population", named), ("not assigned by hand", ~named)):
    s = d[sel]
    row = {"nuclei": name, "n": len(s)}
    for lv in ("class", "subclass", "cluster"):
        p = s[f"atlas_{lv}_probability"]
        row[f"{lv}_median_probability"] = round(p.median(), 2)
        for t in (0.5, 0.7, 0.9):
            row[f"{lv}_pct_at_least_{t}"] = round(100 * (p >= t).mean(), 1)
    rows.append(row)
pd.DataFrame(rows).to_csv(OUT / "atlas_confidence.csv", index=False)
print(pd.DataFrame(rows).T.to_string())

# ---------------------------------------------------------------- neighbourhood region and fibre tracts (placed nuclei)
pl = d[d["placed"]].copy()
neur = pl[pl["atlas_confident"] & pl["atlas_region"].notna()]
tree = cKDTree(neur[["x_tile", "y_tile"]].values)
dist, idx = tree.query(pl[["x_tile", "y_tile"]].values, k=16)        # 16: a neuron finds itself first
reg = neur["atlas_region"].to_numpy(dtype=object)
dom = []
for i in range(len(pl)):
    own = pl.index[i] in neur.index
    j = idx[i, 1:] if own else idx[i, :15]
    dd = dist[i, 1:] if own else dist[i, :15]
    r = reg[j[dd <= 150]]
    if len(r) < 5:
        dom.append("No region")
        continue
    v, c = np.unique(r, return_counts=True)
    dom.append(v[c.argmax()])
pl["neighbourhood_region"] = dom
conf_pl = pl[pl["atlas_confident"]]
tree_all = cKDTree(conf_pl[["x_tile", "y_tile"]].values)
dist2, idx2 = tree_all.query(pl[["x_tile", "y_tile"]].values, k=16)
is_oligo = (conf_pl["atlas_major_type"] == "Oligodendrocyte lineage").to_numpy()
pl["oligodendrocyte_share_15_neighbours"] = is_oligo[idx2[:, 1:]].mean(axis=1)
lab = lab.join(pl[["neighbourhood_region", "oligodendrocyte_share_15_neighbours"]])
lab.to_csv(OUT / "atlas_labels.csv")
d = nuc.join(lab)

# ---------------------------------------------------------------- tables
cs = d.groupby("atlas_class").agg(called=("library", "size"), confident=("atlas_confident", "sum"),
                                  placed_confident=("placed", lambda v: int((v & d.loc[v.index, "atlas_confident"]).sum())),
                                  placed_confident_BD114=("placed", lambda v: int((v & d.loc[v.index, "atlas_confident"] & (d.loc[v.index, "library"] == "BD114")).sum())),
                                  median_class_probability=("atlas_class_probability", "median")).sort_index()
cs["region"] = [REGION_OF_CLASS.get(c[:2], "") for c in cs.index]
cs["major_type"] = [major_type(c) for c in cs.index]
cs.to_csv(OUT / "atlas_class_summary.csv")
print(cs.to_string())

rows = []
for pop, g in d.groupby("population"):
    vc = g["atlas_class"].value_counts()
    vs = g["atlas_subclass"].value_counts()
    rows.append({"population": pop, "group": g["group"].iloc[0], "nuclei": len(g), "top_atlas_class": vc.index[0],
                 "share_pct": round(100 * vc.iloc[0] / len(g), 1), "second_atlas_class": vc.index[1] if len(vc) > 1 else "",
                 "second_share_pct": round(100 * vc.iloc[1] / len(g), 1) if len(vc) > 1 else 0.0, "top_atlas_subclass": vs.index[0],
                 "subclass_share_pct": round(100 * vs.iloc[0] / len(g), 1), "confident_pct": round(100 * g["atlas_confident"].mean(), 1),
                 "median_class_probability": round(g["atlas_class_probability"].median(), 2)})
vp = pd.DataFrame(rows).sort_values(["group", "population"])
vp.to_csv(OUT / "atlas_vs_population.csv", index=False)
print(vp.to_string(index=False))

comp_src = d[d["placed"] & d["atlas_confident"] & (d["neighbourhood_region"] != "No region")]
comp = pd.crosstab(comp_src["neighbourhood_region"], comp_src["atlas_major_type"])
comp_pct = (100 * comp.div(comp.sum(axis=1), axis=0)).round(1)
comp_pct.insert(0, "nuclei", comp.sum(axis=1))
comp_pct.to_csv(OUT / "atlas_region_composition.csv")
print(comp_pct.to_string())

# ---------------------------------------------------------------- figures
P114 = d[(d["library"] == "BD114") & d["placed"]]


def frame(ax, bar=True):
    ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    if bar:
        x0, y0 = P114["x"].min(), P114["y"].min() - 0.25
        ax.plot([x0, x0 + 1], [y0, y0], color=INK, lw=1.5, solid_capstyle="butt")
        ax.text(x0 + 0.5, y0 - 0.12, "1 mm", ha="center", va="top", fontsize=7, color=INK2)


def legend(ax, colours, counts):
    handles = [plt.Line2D([], [], marker="o", ls="", ms=5, mfc=c, mec="none", label=f"{k}  ({counts.get(k, 0):,})") for k, c in colours.items() if counts.get(k, 0)]
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=7.5, handletextpad=0.3, labelcolor=INK)


# fig10: region of confident neurons
fig, ax = plt.subplots(figsize=(8.2, 4.6))
ax.scatter(P114["x"], P114["y"], s=1.2, c=BG_PT, linewidths=0, rasterized=True)
s = P114[P114["atlas_confident"] & P114["atlas_region"].notna()]
for r, c in REGION_COL.items():
    t = s[s["atlas_region"] == r]
    ax.scatter(t["x"], t["y"], s=2.2, c=c, linewidths=0, rasterized=True)
frame(ax); legend(ax, REGION_COL, s["atlas_region"].value_counts().to_dict())
ax.set_title(f"BD-114: {len(s):,} neurons with a confident Allen class, coloured by the brain region of that class", loc="left", color=INK)
save(fig, "fig10_atlas_regions_BD114")

# fig11: one small map per atlas class
keep = cs[cs["placed_confident_BD114"] >= 40].index.tolist()
ncol = 6
nrow = int(np.ceil(len(keep) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(ncol * 1.9, nrow * 1.45))
for ax, c in zip(axes.ravel(), keep):
    t = P114[(P114["atlas_class"] == c) & P114["atlas_confident"]]
    ax.scatter(P114["x"], P114["y"], s=0.25, c=BG_PT, linewidths=0, rasterized=True)
    ax.scatter(t["x"], t["y"], s=1.6, c=REGION_COL.get(REGION_OF_CLASS.get(c[:2], ""), TYPE_COL.get(major_type(c), INK)), linewidths=0, rasterized=True)
    frame(ax, bar=False)
    ax.set_title(f"{c}\n{len(t):,} nuclei", fontsize=6.3, color=INK, pad=2)
for ax in axes.ravel()[len(keep):]:
    ax.axis("off")
fig.suptitle("BD-114: nuclei of each Allen class on the tile (classes with 40 or more confident nuclei)", x=0.01, ha="left", fontsize=9, color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.97))
save(fig, "fig11_atlas_classes_BD114")

# fig12: cluster names given by hand against Allen classes
t = d[named]
order_rows = vp[vp["group"] != "Not assigned"]["population"].tolist()
ct = pd.crosstab(t["population"], t["atlas_class"]).loc[order_rows]
ct = ct.loc[:, ct.sum(axis=0) >= 30]
share = 100 * ct.div(d[named].groupby("population").size().loc[order_rows], axis=0)
fig, ax = plt.subplots(figsize=(0.33 * share.shape[1] + 3.2, 0.2 * share.shape[0] + 1.6))
im = ax.imshow(share.values, cmap=SEQ, vmin=0, vmax=100, aspect="auto")
ax.set_xticks(range(share.shape[1])); ax.set_xticklabels(share.columns, rotation=60, ha="right", fontsize=6.5)
ax.set_yticks(range(share.shape[0])); ax.set_yticklabels(share.index, fontsize=6.5)
for i in range(share.shape[0]):
    for j in range(share.shape[1]):
        v = share.values[i, j]
        if v >= 15:
            ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=5.5, color="white" if v >= 55 else INK)
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
cb.ax.set_title("% of the\npopulation", fontsize=6.5, color=INK2, pad=4)
cb.outline.set_visible(False)
ax.set_title("Populations named by hand (rows) against the Allen class of their nuclei (columns)", loc="left", color=INK)
save(fig, "fig12_atlas_vs_hand_names")

# fig13: major cell types and fibre tracts
fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.4), gridspec_kw={"wspace": 0.42})
ax = axes[0]
s = P114[P114["atlas_confident"]]
ax.scatter(P114["x"], P114["y"], s=1.0, c=BG_PT, linewidths=0, rasterized=True)
for k, c in TYPE_COL.items():
    tt = s[s["atlas_major_type"] == k]
    ax.scatter(tt["x"], tt["y"], s=1.8, c=c, linewidths=0, rasterized=True)
frame(ax); legend(ax, TYPE_COL, s["atlas_major_type"].value_counts().to_dict())
ax.set_title("Major cell types (Allen class, confident nuclei)", loc="left", color=INK)
ax = axes[1]
o = P114[P114["atlas_confident"] & (P114["atlas_major_type"] == "Oligodendrocyte lineage")].sort_values("oligodendrocyte_share_15_neighbours")
ax.scatter(P114["x"], P114["y"], s=1.0, c=BG_PT, linewidths=0, rasterized=True)
sc_ = ax.scatter(o["x"], o["y"], s=2.2, c=100 * o["oligodendrocyte_share_15_neighbours"], cmap=SEQ, vmin=0, vmax=100, linewidths=0, rasterized=True)
frame(ax)
cb = fig.colorbar(sc_, ax=ax, fraction=0.03, pad=0.02)
cb.ax.set_title("% oligodendrocyte\nlineage among the\n15 nearest nuclei", fontsize=6.5, color=INK2, pad=4)
cb.outline.set_visible(False)
ax.set_title(f"Oligodendrocyte lineage ({len(o):,} nuclei): dense where the fibre tracts run", loc="left", color=INK)
save(fig, "fig13_atlas_major_types_and_fibre_tracts_BD114")

# fig14: what each neighbourhood region is made of
cols = [c for c in TYPE_COL if c in comp.columns]
rows_ = [r for r in REGION_COL if r in comp.index]
val = comp_pct.loc[rows_, cols]
fig, ax = plt.subplots(figsize=(5.6, 0.3 * len(rows_) + 1.7))
im = ax.imshow(val.values, cmap=SEQ, vmin=0, vmax=100, aspect="auto")
ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=40, ha="right", fontsize=7)
ax.set_yticks(range(len(rows_))); ax.set_yticklabels([f"{r}  ({int(comp_pct.loc[r, 'nuclei']):,})" for r in rows_], fontsize=7)
for i in range(val.shape[0]):
    for j in range(val.shape[1]):
        v = val.values[i, j]
        ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=6.5, color="white" if v >= 55 else INK)
ax.set_title("Cell types in each region of the section (% of the placed, confident nuclei)", loc="left", color=INK)
for s_ in ax.spines.values():
    s_.set_visible(False)
save(fig, "fig14_atlas_region_composition")
print("done; confidence threshold", CONF)
