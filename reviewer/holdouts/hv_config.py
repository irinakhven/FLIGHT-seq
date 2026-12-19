"""Inputs and production projection settings for the reviewer package."""
from pathlib import Path

import os
PACKAGE = Path(os.environ["FLIGHTSEQ_DATA"])

CONFIG = {
    "ATLAS_H5AD": PACKAGE / "atlases" / "all19" / "all19_final_atlas.h5ad",
    "HOLDOUTS": ("BD69", "BD182c"),
    "KNN": 31,
    "SEED": 0,
    "UMAP_KEY": "X_umap_release",
}

PATHS = {
    "libs": PACKAGE / "holdouts",
    "project": Path.cwd() / "projection",
}
