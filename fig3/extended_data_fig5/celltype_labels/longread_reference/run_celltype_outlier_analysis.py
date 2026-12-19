
from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse
from sklearn.neighbors import NearestNeighbors


RUN = Path(
    f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/fc_atlas_pipeline/"
    "native_std13_vs_all19_comparison/216dcb8a40"
)
ALL19_H5AD = RUN / "cache/all19_qc_atlas.h5ad"
REFERENCE_H5AD = Path(
    f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/fc_atlas_pipeline/"
    "native_fc063_stagefilt_standalone/c150a4b13d/gene_annotation/ee3edda613/"
    "native_fc063_stagefilt_qc_atlas_annotated.h5ad"
)
OUT = Path("/tmp/native_celltype_outlier")
OUT.mkdir(parents=True, exist_ok=True)

K = 31
MIN_CONFIDENCE = 0.60
MIN_CELLS = 30
MIN_GENE_UMIS = 20
TOP_VARIABLE_GENES = 2000
BAD_LABELS = {"Gene_QC_fail", "Unknown", "Immune_cells"}


def knn_vote(reference_rep, reference_labels, query_rep, classes, k=31):
    k = min(k, len(reference_rep))
    nn = NearestNeighbors(n_neighbors=k, n_jobs=-1).fit(reference_rep)
    distance, neighbor = nn.kneighbors(query_rep)
    label_code = classes.get_indexer(reference_labels)[neighbor]
    weight = 1.0 / (distance + 1e-3)
    votes = np.zeros((len(query_rep), len(classes)), dtype=np.float32)
    rows = np.repeat(np.arange(len(query_rep)), k)
    np.add.at(votes, (rows, label_code.ravel()), weight.ravel())
    best = votes.argmax(axis=1)
    confidence = votes[np.arange(len(votes)), best] / np.maximum(votes.sum(axis=1), 1e-9)
    return classes[best].to_numpy(), confidence


def age_group_1(week):
    week = int(week)
    if week <= 21:
        return "early_w20_21"
    if week <= 29:
        return "w26_29"
    if week <= 32:
        return "w31_32"
    return "adult_w38"


def age_group_2(week):
    week = int(week)
    if week <= 21:
        return "early_w20_21"
    if week <= 32:
        return "intermediate_w26_32"
    return "adult_w38"


def robust_z(values):
    values = np.asarray(values, dtype=float)
    median = np.nanmedian(values)
    mad = np.nanmedian(np.abs(values - median))
    if not np.isfinite(mad) or mad == 0:
        return np.full(len(values), np.nan)
    return (values - median) / (1.4826 * mad)


print("Loading all19 atlas")
all19 = ad.read_h5ad(ALL19_H5AD)
rep_key = "X_pca_harmony" if "X_pca_harmony" in all19.obsm else "X_pca"
representation = np.asarray(all19.obsm[rep_key], dtype=np.float32)

reference = ad.read_h5ad(REFERENCE_H5AD, backed="r")
reference_labels = pd.Series(
    reference.obs["cell_type"].astype(str).to_numpy(),
    index=reference.obs_names.astype(str),
)
reference.file.close()
reference_labels = reference_labels[~reference_labels.isin(BAD_LABELS)]
reference_pos = all19.obs_names.get_indexer(reference_labels.index)
found = reference_pos >= 0
reference_labels = reference_labels.iloc[np.flatnonzero(found)]
reference_pos = reference_pos[found]
classes = pd.Index(reference_labels.value_counts().index, name="cell_type")

# Leave-one-sample-out validation measures how well this transfer generalizes.
reference_sample = all19.obs.iloc[reference_pos]["sample"].astype(str).to_numpy()
validation_rows = []
for sample in sorted(set(reference_sample)):
    train = reference_sample != sample
    test = ~train
    predicted, confidence = knn_vote(
        representation[reference_pos[train]],
        reference_labels.iloc[np.flatnonzero(train)].to_numpy(),
        representation[reference_pos[test]],
        classes,
        K,
    )
    truth = reference_labels.iloc[np.flatnonzero(test)].to_numpy()
    validation_rows.append(
        {
            "sample": sample,
            "n_cells": len(truth),
            "accuracy": np.mean(predicted == truth),
            "median_confidence": np.median(confidence),
            "fraction_confidence_ge_0.60": np.mean(confidence >= MIN_CONFIDENCE),
        }
    )
validation = pd.DataFrame(validation_rows)
validation.to_csv(OUT / "annotation_transfer_loso.tsv", sep="\t", index=False)

# Keep exact reference calls and predict only cells without a usable reference label.
cell_type = np.full(all19.n_obs, "", dtype=object)
confidence = np.zeros(all19.n_obs, dtype=np.float32)
source = np.full(all19.n_obs, "knn_transfer", dtype=object)
cell_type[reference_pos] = reference_labels.to_numpy()
confidence[reference_pos] = 1.0
source[reference_pos] = "exact_reference"
query_pos = np.flatnonzero(cell_type == "")
cell_type[query_pos], confidence[query_pos] = knn_vote(
    representation[reference_pos],
    reference_labels.to_numpy(),
    representation[query_pos],
    classes,
    K,
)
all19.obs["outlier_cell_type"] = cell_type
all19.obs["outlier_annotation_confidence"] = confidence
all19.obs["outlier_annotation_source"] = source
all19.obs[[
    "sample", "week", "outlier_cell_type", "outlier_annotation_confidence",
    "outlier_annotation_source",
]].to_csv(OUT / "all19_celltype_labels.tsv.gz", sep="\t", compression="gzip")

usable = confidence >= MIN_CONFIDENCE
profile_cells = (
    all19.obs.loc[usable]
    .groupby(["sample", "outlier_cell_type"], observed=True)
    .size()
    .rename("n_cells")
    .reset_index()
)
profile_cells = (
    profile_cells.loc[profile_cells["n_cells"] >= MIN_CELLS]
    .copy()
    .reset_index(drop=True)
)
profile_cells = profile_cells.rename(columns={"outlier_cell_type": "cell_type"})
profile_cells["profile_id"] = (
    profile_cells["sample"].astype(str) + "|" + profile_cells["cell_type"].astype(str)
)

profile_lookup = pd.Series(
    np.arange(len(profile_cells)), index=profile_cells["profile_id"]
)
cell_profile_id = (
    all19.obs["sample"].astype(str) + "|" + pd.Series(cell_type, index=all19.obs_names)
)
profile_code = profile_lookup.reindex(cell_profile_id).fillna(-1).astype(int).to_numpy()
aggregate_cells = usable & (profile_code >= 0)
aggregate_position = np.flatnonzero(aggregate_cells)
membership = sparse.csr_matrix(
    (
        np.ones(len(aggregate_position), dtype=np.float32),
        (profile_code[aggregate_position], aggregate_position),
    ),
    shape=(len(profile_cells), all19.n_obs),
)
pseudobulk_isoform = (membership @ sparse.csr_matrix(all19.layers["counts"])).tocsr()

sample_design = all19.obs[["sample", "week"]].drop_duplicates("sample").set_index("sample")
profile_cells["week"] = profile_cells["sample"].map(sample_design["week"]).astype(int)
profile_cells["age_group_1"] = profile_cells["week"].map(age_group_1)
profile_cells["age_group_2"] = profile_cells["week"].map(age_group_2)
profile_cells.to_csv(OUT / "sample_celltype_profile_sizes.tsv", sep="\t", index=False)

# Aggregate isoform-model counts to genes for gene-expression distances.
gene_name = all19.var["associated_gene"].astype(str)
gene_name = gene_name.mask(gene_name.isin({"", "nan", "None"}), all19.var_names.astype(str))
gene_code, gene_levels = pd.factorize(gene_name, sort=True)
gene_levels = pd.Index(gene_levels, name="gene")
isoform_to_gene = sparse.csr_matrix(
    (
        np.ones(all19.n_vars, dtype=np.float32),
        (np.arange(all19.n_vars), gene_code),
    ),
    shape=(all19.n_vars, len(gene_levels)),
)
pseudobulk_gene = (pseudobulk_isoform @ isoform_to_gene).tocsr()
gene_dense = pseudobulk_gene.toarray().astype(np.float32)
gene_logcpm = np.log1p(
    gene_dense * (1e6 / np.maximum(gene_dense.sum(axis=1), 1))[:, None]
)
# Choose variable genes separately within each cell type, not across cell types.
variable_gene = {}
for ct in profile_cells["cell_type"].unique():
    idx = np.flatnonzero(profile_cells["cell_type"].to_numpy() == ct)
    eligible_gene = gene_dense[idx].sum(axis=0) >= 100
    variance = np.var(gene_logcpm[idx], axis=0)
    candidates = np.flatnonzero(eligible_gene & np.isfinite(variance))
    keep = candidates[np.argsort(variance[candidates])[::-1][:TOP_VARIABLE_GENES]]
    variable_gene[ct] = keep

# Dense profile-by-isoform counts make within-gene usage comparisons tractable.
iso_dense = pseudobulk_isoform.toarray().astype(np.float32)
gene_isoform_count = np.bincount(gene_code, minlength=len(gene_levels))

metric_rows = []
for grouping in ("age_group_1", "age_group_2"):
    for ct in profile_cells["cell_type"].unique():
        ct_idx = np.flatnonzero(profile_cells["cell_type"].to_numpy() == ct)
        selected_gene = variable_gene[ct]
        for i in ct_idx:
            age_bin = profile_cells.loc[i, grouping]
            peers = ct_idx[
                (profile_cells.loc[ct_idx, grouping].to_numpy() == age_bin) & (ct_idx != i)
            ]
            group_n = len(peers) + 1
            gene_r = np.nan
            iso_tvd = np.nan
            n_tvd_genes = 0
            if len(peers) >= 1:
                sample_vector = gene_logcpm[i, selected_gene]
                peer_vector = np.median(gene_logcpm[peers][:, selected_gene], axis=0)
                if np.std(sample_vector) > 0 and np.std(peer_vector) > 0:
                    gene_r = float(np.corrcoef(sample_vector, peer_vector)[0, 1])

                sample_gene_count = gene_dense[i]
                peer_gene_count = gene_dense[peers]
                sample_usage = np.divide(
                    iso_dense[i], sample_gene_count[gene_code],
                    out=np.full(all19.n_vars, np.nan, dtype=np.float32),
                    where=sample_gene_count[gene_code] >= MIN_GENE_UMIS,
                )
                peer_usage = np.divide(
                    iso_dense[peers], peer_gene_count[:, gene_code],
                    out=np.full((len(peers), all19.n_vars), np.nan, dtype=np.float32),
                    where=peer_gene_count[:, gene_code] >= MIN_GENE_UMIS,
                )
                peer_usage_n = np.sum(np.isfinite(peer_usage), axis=0)
                peer_usage_mean = np.divide(
                    np.nansum(peer_usage, axis=0), peer_usage_n,
                    out=np.full(all19.n_vars, np.nan, dtype=np.float32),
                    where=peer_usage_n > 0,
                )
                valid_isoform = np.isfinite(sample_usage) & np.isfinite(peer_usage_mean)
                absolute_difference = np.zeros(all19.n_vars, dtype=np.float32)
                absolute_difference[valid_isoform] = np.abs(
                    sample_usage[valid_isoform] - peer_usage_mean[valid_isoform]
                )
                tvd_by_gene = np.bincount(
                    gene_code, weights=absolute_difference, minlength=len(gene_levels)
                ) * 0.5
                peer_gene_coverage = np.sum(peer_gene_count >= MIN_GENE_UMIS, axis=0)
                valid_gene = (
                    (sample_gene_count >= MIN_GENE_UMIS)
                    & (peer_gene_coverage >= min(2, len(peers)))
                    & (gene_isoform_count >= 2)
                )
                n_tvd_genes = int(valid_gene.sum())
                if n_tvd_genes:
                    iso_tvd = float(np.mean(tvd_by_gene[valid_gene]))

            metric_rows.append(
                {
                    "grouping": grouping,
                    "sample": profile_cells.loc[i, "sample"],
                    "week": int(profile_cells.loc[i, "week"]),
                    "age_bin": age_bin,
                    "cell_type": ct,
                    "n_cells": int(profile_cells.loc[i, "n_cells"]),
                    "group_n_samples": group_n,
                    "outlier_eligible": group_n >= 3,
                    "gene_pearson_r": gene_r,
                    "gene_distance": 1.0 - gene_r if np.isfinite(gene_r) else np.nan,
                    "isoform_usage_tvd": iso_tvd,
                    "n_isoform_usage_genes": n_tvd_genes,
                }
            )

metrics = pd.DataFrame(metric_rows)
metrics["gene_distance_percentile"] = np.nan
metrics["isoform_tvd_percentile"] = np.nan
metrics["gene_distance_robust_z"] = np.nan
metrics["isoform_tvd_robust_z"] = np.nan
for _, idx in metrics.groupby(["grouping", "age_bin", "cell_type"], observed=True).groups.items():
    idx = np.asarray(list(idx), dtype=int)
    if len(idx) < 3:
        continue
    for value_col, pct_col, z_col in [
        ("gene_distance", "gene_distance_percentile", "gene_distance_robust_z"),
        ("isoform_usage_tvd", "isoform_tvd_percentile", "isoform_tvd_robust_z"),
    ]:
        values = metrics.loc[idx, value_col]
        metrics.loc[idx, pct_col] = values.rank(method="average", pct=True).to_numpy()
        metrics.loc[idx, z_col] = robust_z(values.to_numpy())

metrics["combined_outlier_percentile"] = metrics[
    ["gene_distance_percentile", "isoform_tvd_percentile"]
].mean(axis=1, skipna=False)
metrics.to_csv(OUT / "celltype_outlier_metrics.tsv", sep="\t", index=False)

eligible = metrics.loc[metrics["outlier_eligible"] & metrics["combined_outlier_percentile"].notna()]
sample_summary = (
    eligible.groupby(["grouping", "sample", "week"], observed=True)
    .agg(
        n_cell_types=("cell_type", "size"),
        median_outlier_percentile=("combined_outlier_percentile", "median"),
        mean_outlier_percentile=("combined_outlier_percentile", "mean"),
        max_outlier_percentile=("combined_outlier_percentile", "max"),
        fraction_celltypes_top20=("combined_outlier_percentile", lambda x: np.mean(x >= 0.8)),
        median_gene_r=("gene_pearson_r", "median"),
        median_isoform_tvd=("isoform_usage_tvd", "median"),
    )
    .reset_index()
    .sort_values(["grouping", "median_outlier_percentile"], ascending=[True, False])
)
sample_summary.to_csv(OUT / "sample_outlier_summary.tsv", sep="\t", index=False)

sample_order = (
    sample_design.reset_index().sort_values(["week", "sample"])["sample"].astype(str).tolist()
)
celltype_order = (
    profile_cells.groupby("cell_type")["n_cells"].sum().sort_values(ascending=False).index.tolist()
)
fig, axes = plt.subplots(2, 1, figsize=(14, 12), constrained_layout=True)
for ax, grouping in zip(axes, ["age_group_1", "age_group_2"]):
    matrix = metrics.loc[metrics["grouping"] == grouping].pivot(
        index="sample", columns="cell_type", values="combined_outlier_percentile"
    ).reindex(index=sample_order, columns=celltype_order)
    sns.heatmap(
        matrix, ax=ax, cmap="magma", vmin=0, vmax=1,
        linewidths=0.25, linecolor="white", cbar_kws={"label": "within-bin outlier percentile"},
    )
    ax.set_title(f"Cell-type-specific sample outlier scores · {grouping}")
    ax.set(xlabel="cell type", ylabel="sample")
fig.savefig(OUT / "celltype_outlier_heatmaps.png", dpi=180, bbox_inches="tight")

print("\nLOSO annotation transfer")
print(validation.to_string(index=False))
print("\nSample outlier summary")
print(sample_summary.to_string(index=False))
print("\nTop cell-type-specific results")
print(
    eligible.sort_values(
        ["grouping", "combined_outlier_percentile"], ascending=[True, False]
    ).groupby("grouping", observed=True).head(30)[
        ["grouping", "sample", "week", "age_bin", "cell_type", "n_cells",
         "gene_pearson_r", "isoform_usage_tvd", "combined_outlier_percentile"]
    ].to_string(index=False)
)
print("\nWrote", OUT)
