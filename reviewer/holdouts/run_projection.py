"""Reproject supplied matrices and compare labels, confidence and coordinates."""
import pandas as pd
import hv_project
from hv_config import PATHS
from plot_holdouts import plot_holdouts

if __name__ == "__main__":
    hv_project.main()
    queries = pd.read_csv(PATHS["project"] / "query_cells.tsv.gz", sep="\t")
    frozen = pd.read_csv(PATHS["libs"] / "panel_data/d_holdout_cells_on_atlas.tsv.gz", sep="\t")
    keys = ["library","cell"]
    observed = queries[frozen.columns].set_index(keys).sort_index()
    expected = frozen.set_index(keys).sort_index()
    pd.testing.assert_frame_equal(observed, expected, check_exact=True)
    print(f"Matched {len(observed)} transferred labels, confidences and positions at archived precision.")
    plot_holdouts(queries)
