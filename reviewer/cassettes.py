"""Recompute ED6f from all19 and check the full screen and 16 Fig. 3f examples."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1] / "fig3/extended_data_fig6"
sys.path.insert(0, str(HERE))
import ed6f_cassette_exons as ed


def run(root, out):
    hits = ed.main(dict(ed.CONFIG, data=root, out_dir=out))["fig3f"]
    expected = pd.read_csv(HERE / "cassette_exon_hits_fig3f.csv.gz", float_precision="round_trip")
    keys = ["target", "event_id"]
    pd.testing.assert_frame_equal(
        hits.set_index(keys, verify_integrity=True).sort_index(),
        expected.set_index(keys, verify_integrity=True).sort_index(),
        check_exact=True,
    )
    counts = ed.bar_counts(hits, ed.CONFIG)
    pd.testing.assert_frame_equal(counts, pd.read_csv(HERE / "panel_f_counts_fig3f.csv", index_col=0))
    assert hits.event_id.nunique() == 577 and counts.to_numpy().sum() == len(hits) == 1135
    summary = ed.exon_intervals(hits)
    assert len(summary) == 563
    pd.testing.assert_frame_equal(
        summary.loc[summary.n_events > 1].reset_index(drop=True),
        pd.read_csv(HERE / "shared_exon_intervals_fig3f.tsv", sep="\t"),
    )
    examples = pd.read_csv(root / "figure3/panel_data/F_SE_events.csv")
    match = examples.merge(hits, on=keys, validate="one_to_one")
    assert len(match) == len(examples) == 16
    for col in ("dpsi", "batches", "paired"):
        np.testing.assert_allclose(match[col + "_x"], match[col + "_y"], atol=1e-6, rtol=0)
    print("ED6f matched 577 events at 563 distinct intervals, 1,135 event–type hits and 14 bar counts.")
    print("All 16 Fig. 3f examples matched on target, event, median ΔPSI, libraries and batches.")


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path.cwd())
