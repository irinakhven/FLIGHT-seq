"""Matplotlib layout helpers used by the Extended Data Fig. 9 plots."""
from pathlib import Path
import shutil

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


SIZES = {"text": 7}
LINEWIDTHS = {"axis": 0.6}


def apply_style():
    plt.rcParams.update({
        "font.family": "Liberation Sans", "font.size": SIZES["text"],
        "pdf.fonttype": 42, "svg.fonttype": "none",
        "axes.linewidth": LINEWIDTHS["axis"], "axes.spines.top": False,
        "axes.spines.right": False, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "xtick.major.size": 2.5,
        "ytick.major.size": 2.5, "legend.fontsize": 6.5,
    })


def new_figure(width, height):
    return plt.figure(figsize=(width / 25.4, height / 25.4))


def add_axes_mm(fig, left, top, width, height, **kwargs):
    w, h = fig.get_size_inches() * 25.4
    return fig.add_axes((left / w, 1 - (top + height) / h, width / w, height / h), **kwargs)


def panel_letter(fig, letter, left, top, *, title, over=None):
    w, h = fig.get_size_inches() * 25.4
    fig.text((left + 1.2) / w, 1 - (top + 1) / h, letter, fontsize=9, weight="bold", va="top")
    if title:
        axes = over if isinstance(over, list) else [over]
        bounds = [axis.get_position() for axis in axes]
        center = (bounds[0].x0 + bounds[-1].x1) / 2
        fig.text(center, 1 - (top + 1) / h, title, fontsize=7, weight="bold", va="top", ha="center")


def ylabel(axis, label, pad):
    axis.set_ylabel(label, labelpad=pad)


def key(axis, colors, *, title=None, markers="o", anchor=(1, 1), loc="upper left", ncols=1):
    handles = [
        Line2D([], [], color=col, linestyle="", marker=markers[name] if isinstance(markers, dict) else markers,
               markersize=3.6, label=name)
        for name, col in colors.items()
    ]
    legend = axis.legend(handles=handles, title=title, bbox_to_anchor=anchor, loc=loc, ncols=ncols,
                         borderaxespad=0, frameon=False, handletextpad=0.35, labelspacing=0.3)
    axis.add_artist(legend)
    return legend


def colorbar(image, axis, label):
    color = axis.figure.colorbar(image, cax=axis)
    color.set_label(label)
    return color


def save(fig, path, *, formats, legend=None):
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(target.with_suffix("." + fmt))
    if legend:
        shutil.copyfile(legend, target.with_name(target.name + "_legend.md"))
