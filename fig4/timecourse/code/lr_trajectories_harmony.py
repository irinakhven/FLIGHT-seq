"""Harmony variant of lr_trajectories.py.

    python lr_trajectories_harmony.py

Same stages, with Harmony (by sample) on each lineage group's PCA before neighbours,
UMAP, leiden and DPT, and in the pca.csv that R's Slingshot reads. Writes to
r_export_lr_harmony/ and trajectories_harmony/; the uncorrected run is untouched.
"""
import importlib.util
import os

# =============================================================================
# CONFIG
# =============================================================================
HARMONY_KEY = "sample"          # sample = batch = week in the three-sample run
FORCE = []                      # "export", "heatmaps"
# =============================================================================

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("lr_trajectories", os.path.join(here, "lr_trajectories.py"))
T = importlib.util.module_from_spec(spec)
spec.loader.exec_module(T)
T.set_harmony(HARMONY_KEY)
T.FORCE = FORCE
T.main()
