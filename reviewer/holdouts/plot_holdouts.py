"""Draw the published library overlay for Extended Data Fig. 4i."""
import h5py
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

from hv_config import CONFIG, PACKAGE


LIBRARIES = {
    "BD69": (28, "#c51b7d"),
    "BD182c": (32, "#1b7837"),
}
ATLAS_COLOR = "#bdbdbd"


def plot_holdouts(queries):
    """Draw both projected libraries on the saved release UMAP."""
    with h5py.File(CONFIG["ATLAS_H5AD"], "r") as atlas:
        xy = atlas["obsm"][CONFIG["UMAP_KEY"]][:]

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
        figure.savefig("ED4i_holdout_projection.pdf", dpi=300, bbox_inches="tight")
        plt.close(figure)


if __name__ == "__main__":
    inputs = PACKAGE / "holdouts" / "panel_data" / "d_holdout_cells_on_atlas.tsv.gz"
    plot_holdouts(pd.read_csv(inputs, sep="\t"))
