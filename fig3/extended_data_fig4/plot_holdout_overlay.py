"""Draw the library overlay for Extended Data Fig. 4i."""
import argparse
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D



LIBRARIES = {
    "BD69": (28, "#c51b7d"),
    "BD182c": (32, "#1b7837"),
}
ATLAS_COLOR = "#bdbdbd"


def plot_holdouts(queries, atlas_path, output):
    """Draw both projected libraries on the saved release UMAP."""
    with h5py.File(atlas_path, "r") as atlas:
        xy = atlas["obsm/X_umap_release"][:]

    with plt.rc_context({"pdf.fonttype": 42, "font.size": 8, "font.family": "Liberation Sans"}):
        figure, axis = plt.subplots(figsize=(3.1, 3.2))
        axis.set_title("Hold-outs on atlas", loc="left")
        axis.scatter(xy[:, 0], xy[:, 1], s=0.32, color=ATLAS_COLOR, linewidths=0, rasterized=True)
        legend = []
        for sample, (week, color) in LIBRARIES.items():
            cells = queries[queries.library == sample]
            axis.scatter(cells.umap_1, cells.umap_2, s=0.55, color=color, linewidths=0, rasterized=True)
            legend.append(Line2D([], [], marker="o", linestyle="", color=color, markersize=4,
                                 label=f"{sample} (w{week})"))
        legend.append(Line2D([], [], marker="o", linestyle="", color=ATLAS_COLOR, markersize=4,
                             label="atlas cells"))
        axis.set_aspect("equal")
        axis.set_axis_off()
        axis.legend(handles=legend, loc="upper left", bbox_to_anchor=(0, 0), frameon=False,
                    handlelength=0.8, handletextpad=0.5)
        figure.subplots_adjust(bottom=0.21, top=0.92, left=0.06, right=0.96)
        figure.savefig(output, dpi=300, bbox_inches="tight")
        plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", required=True, type=Path)
    parser.add_argument("--coordinates", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    plot_holdouts(pd.read_csv(args.coordinates, sep="\t"), args.atlas, args.out)


if __name__ == "__main__":
    main()
