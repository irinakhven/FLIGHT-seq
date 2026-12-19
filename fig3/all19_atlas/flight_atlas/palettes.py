"""Fixed colors for named atlas annotations, independent of cohort and plot order."""

import pandas as pd
from matplotlib.colors import to_hex


CELL_NAMES = {
    "Precursors": "Photoreceptor precursors",
    "Progenitors": "Retinal progenitors",
    "Cycling_cells": "Cycling cells",
    "Rod_photoreceptors": "Rods",
    "Cone_photoreceptors": "Cones",
    "Bipolar_cells": "Bipolar cells",
    "Amacrine_cells": "Amacrine cells",
    "Horizontal_cells": "Horizontal cells",
    "Muller_glia": "Müller glia",
    "Glia": "Other glia",
    "RPE_cells": "RPE",
    "Vascular": "Vascular (provisional)",
    "RGC-like": "RGC-like (provisional)",
    "Unresolved": "Unresolved",
}

CELL_COLORS = {
    "Precursors": "mediumpurple",
    "Progenitors": "darkmagenta",
    "Cycling_cells": "mediumvioletred",
    "Rod_photoreceptors": "seagreen",
    "Cone_photoreceptors": "tomato",
    "Bipolar_cells": "darkorange",
    "Amacrine_cells": "gold",
    "Horizontal_cells": "olive",
    "Muller_glia": "royalblue",
    "Glia": "teal",
    "RPE_cells": "saddlebrown",
    "Vascular": "slategray",
    "RGC-like": "black",
    "Unresolved": "silver",
}

ISOFORM_CLUSTER_COLORS = {
    "Rods_1": "seagreen",
    "Photoreceptor_lineage_1": "yellowgreen",
    "Muller_glia_1": "royalblue",
    "Cone_lineage_1": "tomato",
    "Bipolar_enriched_1": "darkorange",
    "Photoreceptor_lineage_2": "darkolivegreen",
    "Muller_glia_2": "cornflowerblue",
    "Glia_mixed_1": "lightseagreen",
    "Interneurons_1": "gold",
    "Bipolar_enriched_2": "chocolate",
    "Precursor_glia_mixed_1": "mediumvioletred",
    "Precursors_1": "mediumpurple",
    "Muller_glia_3": "navy",
    "Glia_mixed_2": "teal",
    "Cycling_glia_1": "hotpink",
    "RPE_glia_mixed_1": "saddlebrown",
    "Unresolved_mixed_1": "dimgray",
    "Glia_neurons_mixed_1": "plum",
    "Muller_glia_4": "deepskyblue",
    "Cones_1": "firebrick",
    "Rod_lineage_2": "darkgreen",
    "Other_glia_1": "indigo",
}


def palette_table():
    rows = []
    for level, colors in (("cell_type", CELL_COLORS), ("isoform_cluster", ISOFORM_CLUSTER_COLORS)):
        for key, name in colors.items():
            label = CELL_NAMES[key] if level == "cell_type" else key
            rows.append((level, key, label, name, to_hex(name).upper()))
    return pd.DataFrame(rows, columns=["level", "key", "label", "matplotlib_color", "hex"])


def category_swatches(ax, labels, palette):
    """Draw small group colors above a quantitative panel without recoloring its data."""
    entries = [(i, palette[label]) for i, label in enumerate(labels) if label in palette]
    if entries:
        positions, colors = zip(*entries)
        ax.scatter(positions, [1.015] * len(positions), c=colors, s=12, marker="s",
                   edgecolors="#4e4e4e", linewidths=.25, transform=ax.get_xaxis_transform(),
                   clip_on=False, zorder=5)


def plot_palette_key():
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    fig, axes = plt.subplots(1, 2, figsize=(10, 7.7), layout="constrained")
    for ax, title, colors, names in (
        (axes[0], "Revised cell types", CELL_COLORS, CELL_NAMES),
        (axes[1], "Named isoform clusters", ISOFORM_CLUSTER_COLORS, {}),
    ):
        ax.set(title=title, xlim=(0, 1), ylim=(len(colors), 0))
        ax.axis("off")
        for i, (key, color) in enumerate(colors.items()):
            ax.add_patch(Rectangle((.02, i + .21), .065, .60, facecolor=color,
                                   edgecolor="#555555", linewidth=.3))
            ax.text(.11, i + .51, names.get(key, key), va="center", fontsize=9)
            ax.text(.98, i + .51, to_hex(color).upper(), va="center", ha="right",
                    fontfamily="monospace", fontsize=8, color="#454545")
    return fig
