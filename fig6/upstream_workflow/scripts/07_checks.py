#!/usr/bin/env python3
"""Three checks on the positions.

Usage: 07_checks.py <output tag> <BD113 run folder> <BD114 run folder> [<BD113 run folder without trimmed reads>]
  a run folder is trekker_out/<run>/20261205_<run>/trekker_<run>

1. Nuclei with two or more positions against the doublet call made from expression (Scrublet).
2. Do the BD-113 nuclei sit among BD-114 nuclei of the same cell group? (two libraries, one tile)
3. The same for the BD-113 nuclei that could only be placed thanks to the trimmed tag reads.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

W = Path(__file__).resolve().parents[1]
TAG = sys.argv[1]
OUT = W / "analysis" / TAG
nuc = pd.read_csv(OUT / "nuclei_table.csv", index_col=0)


def placed_sets(run_dir):
    """Nuclei with one position and nuclei with two or more, read from the pipeline's own table of clusters
    per nucleus (output/coords_<run>.txt, column number_clusters)."""
    run_dir = Path(run_dir)
    name = run_dir.name.replace("trekker_", "")
    c = pd.read_csv(run_dir / "output" / f"coords_{name}.txt", sep=" ", quotechar='"').set_index("cell_bc")
    return set(c.index[c["number_clusters"] == 1]), set(c.index[c["number_clusters"] > 1])


# ---- 1. several positions and doublets
rows = []
for lib, run_dir in (("BD113", sys.argv[2]), ("BD114", sys.argv[3])):
    one, several = placed_sets(run_dir)
    d = nuc[nuc["library"] == lib].copy()
    d["status"] = np.where(d["barcode"].isin(one), "one position", np.where(d["barcode"].isin(several), "two or more positions", "no position"))
    for s, g in d.groupby("status"):
        rows.append({"library": lib, "status": s, "nuclei": len(g), "pct_of_library": round(100 * len(g) / len(d), 1),
                     "flagged_doublet_pct": round(100 * g["predicted_doublet"].mean(), 1),
                     "in_doublet_cluster_pct": round(100 * g["population"].eq("Not assigned (doublets)").mean(), 1),
                     "median_doublet_score": round(g["doublet_score"].median(), 3), "median_molecules": g["total_counts"].median()})
t1 = pd.DataFrame(rows)
t1.to_csv(OUT / "check1_positions_vs_doublets.csv", index=False)
print(t1.to_string(index=False))

# ---- 2. BD-113 nuclei among BD-114 nuclei of the same group
K = 10
ref = nuc[(nuc["library"] == "BD114") & nuc["placed"] & (nuc["group"] != "Not assigned")]
q = nuc[(nuc["library"] == "BD113") & nuc["placed"] & (nuc["group"] != "Not assigned")].copy()
tree = cKDTree(ref[["x_tile", "y_tile"]].values)
dist, idx = tree.query(q[["x_tile", "y_tile"]].values, k=K)
refg = ref["group"].to_numpy(dtype=object)
refp = ref["population"].to_numpy(dtype=object)
q["same_group_share"] = (refg[idx] == q["group"].to_numpy(dtype=object)[:, None]).mean(axis=1)
q["same_population_share"] = (refp[idx] == q["population"].to_numpy(dtype=object)[:, None]).mean(axis=1)
q["dist_to_10th_neighbour"] = dist[:, -1]
rng = np.random.default_rng(0)
exp_g = ref["group"].value_counts(normalize=True)
exp_p = ref["population"].value_counts(normalize=True)
rows = []
for g, d in list(q.groupby("group")) + [("All groups", q)]:
    rows.append({"group": g, "placed_BD113_nuclei": len(d), "same_group_among_10_nearest_BD114_pct": round(100 * d["same_group_share"].mean(), 1),
                 "expected_by_chance_pct": round(100 * (d["group"].map(exp_g)).mean(), 1),
                 "same_population_pct": round(100 * d["same_population_share"].mean(), 1),
                 "same_population_expected_pct": round(100 * (d["population"].map(exp_p)).mean(), 1)})
t2 = pd.DataFrame(rows)
t2.to_csv(OUT / "check2_BD113_among_BD114.csv", index=False)
print(t2.to_string(index=False))
# the same number for BD-114 against itself (leave the nucleus out): the ceiling this measure can reach
dist2, idx2 = tree.query(ref[["x_tile", "y_tile"]].values, k=K + 1)
self_g = (refg[idx2[:, 1:]] == refg[:, None]).mean()
self_p = (refp[idx2[:, 1:]] == refp[:, None]).mean()
print(f"BD-114 against itself: same group {100 * self_g:.1f}%, same population {100 * self_p:.1f}%")

# ---- 3. nuclei placed only thanks to the trimmed reads
if len(sys.argv) > 4:
    one_inplace, _ = placed_sets(sys.argv[4])
    q["placed_without_trimmed_reads"] = q["barcode"].isin(one_inplace)
    t3 = q.groupby("placed_without_trimmed_reads").agg(nuclei=("same_group_share", "size"), same_group_pct=("same_group_share", lambda v: round(100 * v.mean(), 1)),
                                                       same_population_pct=("same_population_share", lambda v: round(100 * v.mean(), 1)),
                                                       median_molecules=("total_counts", "median"))
    t3.to_csv(OUT / "check3_trimmed_only.csv")
    print(t3.to_string())
with open(OUT / "check2_self_reference.txt", "w") as fh:
    fh.write(f"BD-114 against itself, 10 nearest neighbours: same group {100 * self_g:.1f}%, same population {100 * self_p:.1f}%\n")
