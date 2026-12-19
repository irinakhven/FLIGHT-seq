"""Recompute the Extended Data Fig. 6g source tables and draw the five plots."""
import argparse
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from scipy import sparse


HERE = Path(__file__).resolve().parent
CLASSES = {
    "protein_coding": "Protein coding",
    "protein_coding_CDS_not_defined": "PC, CDS undefined",
    "retained_intron": "Retained intron",
    "nonsense_mediated_decay": "NMD",
    "lncRNA": "lncRNA",
}
COLORS = {
    "Protein coding": "#2f6db5", "PC, CDS undefined": "#7fa8dc",
    "Retained intron": "#5c9e58", "NMD": "#7a2a2a", "lncRNA": "#a6761d",
    "Pseudogene": "#c9c9c9", "Mitochondrial rRNA/tRNA": "#9a9a9a",
    "Other ncRNA": "#6b6b6b", "Novel chain (FC)": "#e3a22f", "Unknown": "#dddddd",
}
TYPES = {
    "Progenitors": "Prog.", "Precursors": "PP", "Rod_photoreceptors": "Rods",
    "Cone_photoreceptors": "Cones", "Bipolar_cells": "BC", "Amacrine_cells": "AC",
    "Horizontal_cells": "HC", "Muller_glia": "MG", "Glia": "Glia", "RPE_cells": "RPE",
}
MAPS = {
    "Novel chain (FC)": ("Novel chains", "#b94147"), "Retained intron": ("Retained-intron chains", "#781d57"),
    "NMD": ("GENCODE NMD chains", "#781d57"), "lncRNA": ("lncRNA chains", "#590d40"),
}


def biotype(source, annotation):
    if source == "flightcollapse":
        return "Novel chain (FC)"
    if pd.isna(annotation):
        return "Unknown"
    if annotation in CLASSES:
        return CLASSES[annotation]
    if annotation.startswith("Mt_"):
        return "Mitochondrial rRNA/tRNA"
    if "pseudogene" in annotation:
        return "Pseudogene"
    return "Other ncRNA"


def tables(atlas, metadata):
    missing = atlas.var_names.difference(metadata.index)
    if len(missing):
        raise ValueError(f"Biotype annotations are missing for {len(missing)} atlas chains.")
    metadata = metadata.loc[atlas.var_names]
    categories = [biotype(row.source, row.transcript_type) for row in metadata.itertuples()]
    codes = pd.Index(COLORS).get_indexer(categories)
    membership = sparse.csr_matrix(
        (np.ones(len(codes), dtype=np.int32), (np.arange(len(codes)), codes)),
        shape=(len(codes), len(COLORS)),
    )
    counts = (sparse.csr_matrix(atlas.layers["counts"]) @ membership).toarray()
    cell_counts = pd.DataFrame(counts, columns=list(COLORS), index=atlas.obs_names)
    grouped = cell_counts.groupby(atlas.obs["cell_type"].astype(str)).sum().loc[list(TYPES)]
    percent = 100 * grouped.div(grouped.sum(axis=1), axis=0)
    percent["n_cells"] = atlas.obs["cell_type"].value_counts().reindex(list(TYPES)).to_numpy()
    return cell_counts, percent


def draw(atlas, counts, composition, out):
    plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 7, "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 6, figsize=(11.6, 2.45), width_ratios=(1.35, 1.15, 1, 1, 1, 1))
    bars = axes[0]
    bottom = np.zeros(len(TYPES))
    for label, color in COLORS.items():
        if label == "Protein coding" or (label == "Unknown" and not composition[label].any()):
            continue
        bars.bar(list(TYPES.values()), composition[label], bottom=bottom, color=color, width=0.76,
                 label="Novel chain" if label == "Novel chain (FC)" else label)
        bottom += composition[label].to_numpy()
    bars.tick_params(axis="x", rotation=90)
    bars.set(ylim=(0, 20), ylabel="% of UMIs", title="UMIs outside protein-coding GENCODE isoforms")
    bars.spines[["top", "right"]].set_visible(False)
    handles, labels = bars.get_legend_handles_labels()
    axes[1].set_axis_off()
    axes[1].legend(handles, labels, frameon=False, loc="center left", fontsize=6, handlelength=0.8,
                   borderaxespad=0)
    xy = atlas.obsm["X_umap_release"]
    percentages = 100 * counts.div(counts.sum(axis=1), axis=0)
    limits = []
    for ax, (key, (label, color)) in zip(axes[2:], MAPS.items()):
        x = percentages[key].to_numpy()
        vmax = np.quantile(x, 0.99)
        order = np.argsort(x, kind="stable")
        cmap = LinearSegmentedColormap.from_list(key, ["#ededed", color])
        points = ax.scatter(xy[order, 0], xy[order, 1], c=x[order], s=0.4, cmap=cmap,
                            vmin=0, vmax=vmax, linewidths=0, rasterized=True)
        ax.set_title(label)
        ax.set_aspect("equal")
        ax.set_axis_off()
        fig.colorbar(points, ax=ax, orientation="horizontal", shrink=0.6,
                     pad=0.04, ticks=[0, vmax], format="%.2g")
        limits.append((key, vmax))
    fig.subplots_adjust(left=0.057, right=0.985, top=0.89, bottom=0.24, wspace=0.4)
    fig.savefig(out / "ED6g_biotypes.pdf", dpi=300)
    plt.close(fig)
    pd.DataFrame(limits, columns=["category", "p99_percent"]).to_csv(
        out / "ED6g_colour_limits.tsv", sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", required=True, type=Path)
    parser.add_argument("--biotypes", default=HERE / "gencode_chain_biotypes.tsv.gz", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    atlas = ad.read_h5ad(args.atlas)
    meta = pd.read_csv(args.biotypes, sep="\t", index_col="transcript_id")
    counts, composition = tables(atlas, meta)
    counts.to_csv(args.out / "G_cell_biotype_umis.csv.gz")
    composition.to_csv(args.out / "G_biotype_by_celltype.csv")
    draw(atlas, counts, composition, args.out)


if __name__ == "__main__":
    main()
