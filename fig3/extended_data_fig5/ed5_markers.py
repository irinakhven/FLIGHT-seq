"""Recompute the two all19 heatmaps in the 180-mm Extended Data Fig. 5."""
from pathlib import Path
from types import SimpleNamespace
import json
import os
import sys

import h5py
from anndata.io import read_elem
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from scipy import sparse

FIG3 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(FIG3 / "isoform_markers_atlas_compare"))
import atlas_heatmaps as hm
sys.path.insert(0, str(FIG3 / "all19_atlas"))
from flight_atlas.comparison_markers import MARKER_CFG, PANEL_TO_FINAL_LABEL, marker_groups
import atlas_compare as cmp

DATA = Path(os.environ.get("FLIGHTSEQ_DATA", FIG3.parent / "data"))
SRC = DATA / "figure3/ED5"
ORDER = ["Precursors", "Progenitors", "Rod_photoreceptors", "Cone_photoreceptors",
         "Bipolar_cells", "Amacrine_cells", "Horizontal_cells", "Muller_glia",
         "Glia", "RPE_cells", "Cycling_cells"]
SHORT = ["PP", "Prog.", "Rods", "Cones", "BC", "AC", "HC", "MG", "Glia", "RPE", "CC"]
COLORS = ["mediumpurple", "darkmagenta", "seagreen", "tomato", "darkorange", "#dfa900",
          "olive", "royalblue", "teal", "saddlebrown", "mediumvioletred"]
PANEL_NAMES = PANEL_TO_FINAL_LABEL


def gene_panel(iso):
    """Notebook 01, curated_gene_heatmaps. Sum chains within cells before log normalization."""
    panel_lists = json.loads((SRC / "marker_panels.json").read_text())
    genes = iso.var.associated_gene.astype(str)
    meta = pd.DataFrame([(PANEL_NAMES.get(p, p), p, g) for p, group in panel_lists.items() for g in group],
                        columns=["target", "panel", "gene"])
    meta = meta.loc[meta.target.isin(ORDER) & meta.gene.isin(genes)].reset_index(drop=True)
    pos = pd.Index(meta.gene.unique()).get_indexer(genes)
    keep = pos >= 0
    projection = sparse.csr_matrix((np.ones(keep.sum(), np.float32), (np.flatnonzero(keep), pos[keep])),
                                   shape=(len(genes), meta.gene.nunique()))
    counts = iso.layers["counts"]
    x = (counts @ projection).tocsr()
    totals = np.asarray(counts.sum(axis=1)).ravel()
    np.testing.assert_array_equal(totals, iso.obs.total_counts_retained)
    x.data /= np.repeat((totals / 1e4).clip(min=1e-12), np.diff(x.indptr))
    np.log1p(x.data, out=x.data)
    idx = pd.Index(ORDER).get_indexer(iso.obs.cell_type)
    ok = idx >= 0
    m = sparse.csr_matrix((np.ones(ok.sum(), np.float32), (idx[ok], np.flatnonzero(ok))),
                          shape=(len(ORDER), len(idx)))
    mean = (m @ x).toarray().T / np.asarray(m.sum(axis=1)).ravel()
    mean = mean[pd.Index(meta.gene.unique()).get_indexer(meta.gene)]
    z = (mean - mean.mean(1, keepdims=True)) / mean.std(1, keepdims=True).clip(min=1e-6)
    meta["target_z"] = z[np.arange(len(meta)), pd.Index(ORDER).get_indexer(meta.target)]
    meta["order"] = pd.Categorical(meta.target, categories=ORDER, ordered=True)
    meta = meta.sort_values(["order", "panel", "target_z", "gene"],
                            ascending=[True, True, False, True], kind="stable").drop(columns="order")
    mean, z = mean[meta.index], z[meta.index]
    meta = meta.reset_index(drop=True)
    ref = pd.read_csv(SRC / "gene_marker_reference.tsv", sep="\t")
    pd.testing.assert_frame_equal(meta[["target", "panel", "gene"]], ref[["target", "panel", "gene"]])
    np.testing.assert_allclose(mean, ref[ORDER], atol=1e-6, rtol=1e-6)
    print("ED5a", mean.shape, "maximum absolute error", np.abs(mean - ref[ORDER].values).max())
    return meta, mean, z


def isoform_panel(iso):
    """Run the isoform branch of discover_markers and the selection from discovered_heatmaps."""
    labels, order = marker_groups(iso)
    if order != ORDER:
        raise ValueError("Check all19 cell-type labels")
    stats = cmp.cluster_stats(cmp.lognorm(iso), labels, iso.obs["sample"], MARKER_CFG, cats=order)
    rows, _ = cmp.marker_table(iso, labels, MARKER_CFG, wilcoxon=False, st=stats,
                               extra_var=["category", "structural_diff", "associated_transcript"])
    pool = rows[rows.is_marker].groupby("cluster", sort=False).head(25).reset_index(drop=True)
    ref_pool = pd.read_csv(SRC / "marker_candidates.tsv", sep="\t")
    fields = ["cluster", "transcript_id", "rank", "category", "structural_diff"]
    pd.testing.assert_frame_equal(pool[fields], ref_pool[fields], check_dtype=False)
    print("ED5b tested rows", len(rows), "candidate entries", len(pool))
    pool.to_csv("panel_b_candidates.tsv", sep="\t", index=False)
    values, _ = hm.group_scores(iso, pool.transcript_id.tolist(), labels,
                                metric="expression", order=ORDER)
    sel = hm.diagonal_order(values, iso, n_per_col=4, min_margin=.15, one_per_gene=True)
    ref = pd.read_csv(SRC / "isoform_marker_reference.tsv", sep="\t", index_col=0)
    if sel.transcript_id.tolist() != ref.index.tolist():
        raise ValueError("Selected chains or their order differ from ED5b")
    mean = values.loc[sel.transcript_id, ORDER]
    np.testing.assert_allclose(mean, ref[ORDER], atol=1e-6, rtol=1e-6)
    print("ED5b", mean.shape, "maximum absolute error", np.abs(mean.values - ref[ORDER].values).max())
    annotations = pool.drop_duplicates("transcript_id").set_index("transcript_id").loc[sel.transcript_id]
    categories = {"incomplete":"ISM", "mono_fragment":"mono-exonic fragment", "novel_in_catalog":"NIC",
                  "novel_not_in_catalog":"NNC", "reference":"GENCODE", "reference_match":"FSM"}
    kind = annotations.category.map(categories).mask(
        annotations.structural_diff.eq("full-splice_match:alternative_3end"), "FSM, alt. 3' end")
    sel["display_label"] = sel.gene.replace({"novelGene":"novel gene"}) + " · " + kind.to_numpy()
    if sel.display_label.tolist() != ref.display_label.tolist():
        raise ValueError("Check ED5b gene and structural labels")
    return sel.rename(columns={"column":"target"}), mean.values, hm.scale_rows(mean, "zscore", np.inf).values


def draw(ax, z, labels, targets, title):
    # Both heatmaps in the 180-mm plate use ±2.5. Keep unclipped values in the TSVs.
    mesh = ax.pcolormesh(z, cmap="coolwarm", vmin=-2.5, vmax=2.5, linewidth=.35, edgecolor="white")
    ax.set(xlim=(0, len(ORDER)), ylim=(len(z), -1.15))
    ax.set_xticks(np.arange(len(ORDER)) + .5, SHORT, rotation=90)
    ax.set_yticks(np.arange(len(z)) + .5, labels)
    ax.tick_params(length=0, pad=3, labelsize=7.5)
    ax.set_title(title, fontsize=11, loc="left", weight="bold", pad=10)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for i, target in enumerate(ORDER):
        ax.add_patch(Rectangle((i+.03,-.94),.94,.64,facecolor=COLORS[i],lw=0))
        rows = np.flatnonzero(targets.to_numpy() == target)
        ax.add_patch(Rectangle((i, rows.min()),1,len(rows),fill=False,ec="black",lw=.8))
        if i:
            ax.axhline(rows.min(), color="black", lw=.65)
    return mesh


def main():
    with h5py.File(DATA / "atlases/all19/all19_final_atlas.h5ad") as f:
        obs, var, counts, x = (read_elem(f[k]) for k in ("obs", "var", "layers/counts", "X"))
    iso = SimpleNamespace(X=x, obs=obs, var=var, n_obs=len(obs), obs_names=obs.index,
                          var_names=var.index, layers={"counts":counts})
    a, b = gene_panel(iso), isoform_panel(iso)
    for letter, (meta, means, z) in zip("ab", (a,b)):
        for suffix, vals in (("means",means),("row_z",z)):
            pd.concat([meta, pd.DataFrame(vals,columns=ORDER)],axis=1).to_csv(
                f"panel_{letter}_{suffix}.tsv", index=False, sep="\t")
    plt.rcParams["pdf.fonttype"] = 42
    fig = plt.figure(figsize=(9.2,12.7))
    ax = fig.add_axes([.12,.07,.29,.88])
    bx = fig.add_axes([.682,.413,.29,.537])
    draw(ax, a[2], a[0].gene, a[0].target, "a    Curated marker panels")
    mesh = draw(bx, b[2], b[0].display_label, b[0].target, "b    Isoform markers")
    cb = fig.colorbar(mesh, cax=fig.add_axes([.682,.328,.29,.013]), orientation="horizontal",
                      ticks=[-2,0,2])
    cb.ax.tick_params(labelsize=8)
    cb.set_label("Row z-score (a, b)   ·   clipped at ±2.5", fontsize=8)
    for i,(tag,name) in enumerate(zip(SHORT, ORDER)):
        y = .245 - i*.017
        fig.text(.682,y,tag,fontsize=8,color=COLORS[i],weight="bold")
        label = {"Precursors":"Photoreceptor precursors","Progenitors":"Retinal progenitors",
                 "Glia":"Astrocyte-like glia","Muller_glia":"Müller glia","RPE_cells":"Pigment epithelium"}
        fig.text(.756,y,label.get(name,name.replace("_"," ")),fontsize=8)
    fig.savefig("EDFig5_a_b.pdf", bbox_inches="tight")
    fig.savefig("EDFig5_a_b.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
