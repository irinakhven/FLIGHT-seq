"""Notebook figure export with vector objects and embedded TrueType fonts."""

import hashlib
import re
import tempfile
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.collections import PathCollection
from matplotlib.image import AxesImage, BboxImage, FigureImage

from .build import BUNDLE


FIGURE_ROOT = BUNDLE / "figures" / "pdf"


def show_pdf(fig, notebook, cohort, name, *, save=True, raster_dpi=None, raster_points_only=False):
    """Export vector artwork or rasterize marked artists, optionally only point collections."""
    if fig is None:
        return None
    path = None
    if save:
        if fig.findobj(match=lambda artist: isinstance(artist, (AxesImage, BboxImage, FigureImage))):
            raise ValueError(f"{name} contains a bitmap. Use vector artists before exporting.")
        name = re.sub(r"[^a-zA-Z0-9_.-]+", "_", name).strip("._-")
        if len(name) > 160:
            name = f"{name[:140]}_{hashlib.sha256(name.encode()).hexdigest()[:10]}"
        folder = FIGURE_ROOT / notebook / cohort
        folder.mkdir(parents=True, exist_ok=True)
        path = folder / f"{name}.pdf"
        # Matplotlib can rasterize even the solid patches inside a colorbar.
        original = [(artist, artist.get_rasterized()) for artist in fig.findobj()
                    if artist.get_rasterized()]
        raster_zorders = [(ax, ax.get_rasterization_zorder()) for ax in fig.axes]
        try:
            if raster_dpi is None or raster_points_only:
                for artist, _ in original:
                    if raster_dpi is None or not isinstance(artist, PathCollection):
                        artist.set_rasterized(False)
                for ax, _ in raster_zorders:
                    ax.set_rasterization_zorder(None)
            with mpl.rc_context({"pdf.fonttype": 42, "pdf.use14corefonts": False,
                                 "font.family": "DejaVu Sans", "text.usetex": False,
                                 "image.composite_image": False}):
                with tempfile.TemporaryDirectory(dir=folder) as temp:
                    pending = Path(temp) / path.name
                    fig.savefig(pending, format="pdf", bbox_inches="tight", pad_inches=.08,
                                dpi=raster_dpi if raster_dpi is not None else "figure")
                    pending.replace(path)
        finally:
            for artist, value in original:
                artist.set_rasterized(value)
            for ax, value in raster_zorders:
                ax.set_rasterization_zorder(value)
    plt.show()
    return path
