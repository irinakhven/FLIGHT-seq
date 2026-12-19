"""Build, audit and freeze the all19 hybrid splice-chain atlas."""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import hashlib
import json
import os
from contextlib import contextmanager
from importlib.metadata import version
from pathlib import Path
import random

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits


BUNDLE = Path(__file__).resolve().parents[1]
RELEASE = BUNDLE / "release"
ATLAS_FILE = RELEASE / "all19_final_atlas.h5ad"
LABEL_FILE = BUNDLE / "results/cell_label_audit.tsv.gz"
BASE = Path(f"{_FLIGHTSEQ_DATA}/flightcollapse_dev")
POOL = BASE / "organoid_pooled_all19_063"
MATRIX_ROOT = POOL / "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial"
MATRIX_NAME = "organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint"
CATALOGUE = MATRIX_ROOT / "catalogue/organoids_pooled_3endfilt_stagefilt_joint_splice_chains.gtf"
SOURCE_ATLAS = BASE / (
    "organoid_shared_063/fc_atlas_pipeline/hybrid_chain_std13_vs_all19_comparison/"
    "19a9f8e5b8/cache/all19_qc_atlas.h5ad"
)
STD13_MANIFEST = BASE / "organoid_pooled_std13_063/samples.tsv"
LABEL_REFERENCE = BASE / (
    "organoid_shared_063/fc_atlas_pipeline/native_fc063_stagefilt_standalone/c150a4b13d/"
    "gene_annotation/ee3edda613/native_fc063_stagefilt_qc_atlas_annotated.h5ad"
)
SEED = 0
LEIDEN_RESOLUTION = 0.8
QC = dict(min_umis=500, max_umis=50_000, min_chains=200, max_chains=10_000,
          min_raw_cells_per_chain=20, min_qc_cells_in_one_library=20)
EMBEDDING = dict(target_sum=10_000, n_hvg=5_000, n_pcs=40, n_neighbors=20,
                 min_dist=0.3, leiden_resolution=LEIDEN_RESOLUTION, seed=SEED,
                 hvg_method="seurat", integration="Harmony", integration_key="sample")
# IDs are anchored to the original all19, seed-0 partition. Numbering within each
# lineage follows the original cluster IDs, with mixed assignments named explicitly.
CLUSTER_NAMES = {
    "0": "Rods_1", "1": "Photoreceptor_lineage_1", "2": "Muller_glia_1",
    "3": "Cone_lineage_1", "4": "Bipolar_enriched_1", "5": "Photoreceptor_lineage_2",
    "6": "Muller_glia_2", "7": "Glia_mixed_1", "8": "Interneurons_1",
    "9": "Bipolar_enriched_2", "10": "Precursor_glia_mixed_1", "11": "Precursors_1",
    "12": "Muller_glia_3", "13": "Glia_mixed_2", "14": "Cycling_glia_1",
    "15": "RPE_glia_mixed_1", "16": "Unresolved_mixed_1", "17": "Glia_neurons_mixed_1",
    "18": "Muller_glia_4", "19": "Cones_1", "20": "Rod_lineage_2", "21": "Other_glia_1",
}
NON_MARKER_LABELS = {"Unresolved", "RGC-like", "Vascular"}


def sample_design():
    manifest = pd.read_csv(POOL / "samples.tsv", sep="\t")
    std13 = set(pd.read_csv(STD13_MANIFEST, sep="\t")["sample"])
    design = manifest[["sample", "age_week", "stage", "organoid_batch", "condition"]].copy()
    design["in_std13"] = design["sample"].isin(std13)
    design["chemistry_exact_std"] = design["condition"].eq("STD")
    design["same_cdna_as"] = np.where(design["sample"].eq("BD180c_ribodepleted"), "BD180c", "")
    if len(design) != 19 or not design["sample"].is_unique or design.in_std13.sum() != 13:
        raise ValueError("Unexpected all19/std13 sample manifests")
    return design


def _source_file(suffix, root):
    return root / "matrix" / f"{MATRIX_NAME}_{suffix}"


def read_retained_counts(matrix_root, expected_obs, expected_var, chunksize=5_000_000):
    """Rebuild the original strict cell and chain QC, returning cells × chains."""
    path = _source_file("umi_corrected_isoform_matrix.mtx", matrix_root)
    with path.open() as reader:
        for line_no, line in enumerate(reader, 1):
            if not line.startswith("%"):
                n_chain, n_cell, n_entries = map(int, line.split())
                break
    def chunks():
        return pd.read_csv(path, skiprows=line_no, sep=r"\s+", names=["chain", "cell", "umi"],
                           dtype={"chain": "int32", "cell": "int32", "umi": "int32"}, chunksize=chunksize)

    total = np.zeros(n_cell, dtype=np.int64)
    n_detected = np.zeros(n_cell, dtype=np.int64)
    raw_chain_cells = np.zeros(n_chain, dtype=np.int64)
    seen = 0
    for part in chunks():
        row, col = part.cell.to_numpy() - 1, part.chain.to_numpy() - 1
        total += np.bincount(row, weights=part.umi, minlength=n_cell).astype(np.int64)
        n_detected += np.bincount(row, minlength=n_cell)
        raw_chain_cells += np.bincount(col, minlength=n_chain)
        seen += len(part)
    if seen != n_entries:
        raise ValueError("Merged matrix length differs from its Matrix Market header")
    cell_keep = ((total > QC["min_umis"]) & (total < QC["max_umis"]) &
                 (n_detected > QC["min_chains"]) & (n_detected < QC["max_chains"]))
    preliminary = raw_chain_cells >= QC["min_raw_cells_per_chain"]
    cell_pos = np.full(n_cell, -1, dtype=np.int32)
    cell_pos[cell_keep] = np.arange(cell_keep.sum())
    chain_pos = np.full(n_chain, -1, dtype=np.int32)
    chain_pos[preliminary] = np.arange(preliminary.sum())
    cells = pd.read_csv(_source_file("cells.txt", matrix_root), header=None)[0]
    chains = pd.read_csv(_source_file("isoforms.txt", matrix_root), header=None)[0]
    kept_cells = pd.Index(cells[cell_keep])
    if not kept_cells.equals(expected_obs.index):
        raise ValueError("Rebuilt cell QC differs from the released barcode set or order")
    rows, cols, vals = [], [], []
    for part in chunks():
        row, col = cell_pos[part.cell - 1], chain_pos[part.chain - 1]
        take = (row >= 0) & (col >= 0)
        rows.append(row[take])
        cols.append(col[take])
        vals.append(part.umi.to_numpy(dtype=np.float32)[take])
    counts = sparse.csr_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(cell_keep.sum(), preliminary.sum()), dtype=np.float32,
    )
    keep = np.zeros(counts.shape[1], dtype=bool)
    for sample in expected_obs["sample"].unique():
        sample_rows = expected_obs["sample"].eq(sample).to_numpy()
        keep |= np.asarray(counts[sample_rows].getnnz(axis=0)).ravel() >= QC["min_qc_cells_in_one_library"]
    if not pd.Index(chains[preliminary].to_numpy()[keep]).equals(expected_var.index):
        raise ValueError("Rebuilt chain QC differs from the released splice-chain set or order")
    return counts[:, keep].tocsr()


@contextmanager
def _single_thread_scanpy(sc):
    previous = sc.settings.n_jobs
    sc.settings.n_jobs = 1
    try:
        with threadpool_limits(limits=1):
            yield
    finally:
        sc.settings.n_jobs = previous


def seeded_embedding(counts, obs, var, *, hvg_limit=None):
    """Mirror the original normalized/HVG/PCA/Harmony/UMAP/Leiden sequence."""
    os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/flight_atlas_numba")
    import harmonypy
    import scanpy as sc

    random.seed(SEED)
    np.random.seed(SEED)
    atlas = ad.AnnData(X=counts.copy(), obs=obs.copy(), var=var.copy())
    atlas.layers["counts"] = counts
    with _single_thread_scanpy(sc):
        sc.pp.normalize_total(atlas, target_sum=EMBEDDING["target_sum"])
        sc.pp.log1p(atlas)
        n_hvg = min(hvg_limit or EMBEDDING["n_hvg"], atlas.n_vars - 1)
        sc.pp.highly_variable_genes(atlas, n_top_genes=n_hvg, batch_key="sample", flavor="seurat")
        sub = atlas[:, atlas.var.highly_variable].copy()
        sc.pp.scale(sub, max_value=10)
        n_pcs = min(EMBEDDING["n_pcs"], sub.n_vars - 1, sub.n_obs - 1)
        sc.tl.pca(sub, n_comps=n_pcs, svd_solver="arpack", random_state=SEED)
        atlas.obsm["X_pca"] = sub.obsm["X_pca"].copy()
        del sub
        result = harmonypy.run_harmony(atlas.obsm["X_pca"], atlas.obs, "sample",
                                      random_state=SEED, verbose=False)
        z = np.asarray(result.Z_corr)
        atlas.obsm["X_pca_harmony"] = z if z.shape[0] == atlas.n_obs else z.T
        for kind, representation in (("unintegrated", "X_pca"), ("integrated", "X_pca_harmony")):
            sc.pp.neighbors(atlas, n_neighbors=EMBEDDING["n_neighbors"], use_rep=representation,
                            random_state=SEED)
            sc.tl.umap(atlas, min_dist=EMBEDDING["min_dist"], random_state=SEED)
            atlas.obsm[f"X_umap_{kind}"] = atlas.obsm.pop("X_umap")
            sc.tl.leiden(atlas, resolution=LEIDEN_RESOLUTION, key_added=f"leiden_{kind}",
                         random_state=SEED, flavor="leidenalg", directed=True, n_iterations=-1)
    return atlas


def rebuild_label_audit(out, atlas_path=SOURCE_ATLAS, reference_path=LABEL_REFERENCE):
    """Replay the original exact-label transfer and the reviewed RGC marker rule."""
    from sklearn.neighbors import NearestNeighbors
    from .events import annotation_audit

    atlas = ad.read_h5ad(atlas_path, backed="r")
    reference = ad.read_h5ad(reference_path, backed="r")
    try:
        labels = reference.obs["cell_type"].astype(str)
        labels = labels.loc[~labels.isin({"Gene_QC_fail", "Unknown", "Immune_cells"})]
        labels = labels.loc[labels.index.isin(atlas.obs_names)]
        ref_pos = atlas.obs_names.get_indexer(labels.index)
        classes = labels.value_counts().index
        obs, var = atlas.obs.copy(), atlas.var.copy()
        rep = np.asarray(atlas.obsm["X_pca_harmony"], dtype=np.float32)
    finally:
        reference.file.close()
        atlas.file.close()
    if len(labels) < 31:
        raise ValueError("Original annotation reference has fewer than 31 matching cells")
    query = np.flatnonzero(~obs.index.isin(labels.index))
    with threadpool_limits(limits=1):
        nn = NearestNeighbors(n_neighbors=31, n_jobs=1).fit(rep[ref_pos])
        distance, neighbors = nn.kneighbors(rep[query])
    votes = np.zeros((len(query), len(classes)), dtype=np.float32)
    np.add.at(votes, (np.repeat(np.arange(len(query)), 31),
                     classes.get_indexer(labels)[neighbors].ravel()),
              (1.0 / (distance + 1e-3)).ravel())
    best = votes.argmax(axis=1)
    obs["outlier_cell_type"] = ""
    obs["outlier_annotation_confidence"] = np.float32(1)
    obs["outlier_annotation_source"] = "exact_reference"
    obs.loc[labels.index, "outlier_cell_type"] = labels
    obs.loc[obs.index[query], "outlier_cell_type"] = classes[best].to_numpy()
    obs.loc[obs.index[query], "outlier_annotation_confidence"] = votes[np.arange(len(query)), best] / votes.sum(1)
    obs.loc[obs.index[query], "outlier_annotation_source"] = "knn_transfer"
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    return annotation_audit(atlas_path, obs, var, out)


def revised_annotations(atlas, audit_path=LABEL_FILE):
    """Exact cell-ID join of reviewed calls, with provenance and both cohort definitions."""
    audited = pd.read_csv(audit_path, sep="\t", index_col="cell_id")
    if not audited.index.is_unique or set(atlas.obs_names) != set(audited.index):
        raise ValueError("The fixed cell-label release and embedding must have identical cell IDs")
    audited = audited.loc[atlas.obs_names]
    if not audited["sample"].astype(str).equals(atlas.obs["sample"].astype(str)):
        raise ValueError("Sample identities differ between labels and embedding")
    for column in ("analysis_cell_type", "outlier_cell_type", "outlier_annotation_source",
                   "outlier_annotation_confidence", "annotation_review", "rgc_anchor_genes_detected",
                   "rgc_support_genes_detected", "amacrine_genes_detected"):
        atlas.obs[column] = audited[column]
    atlas.obs["cell_type"] = pd.Categorical(audited["analysis_cell_type"])
    design = sample_design().set_index("sample")
    for column in ("in_std13", "chemistry_exact_std", "same_cdna_as"):
        atlas.obs[column] = design[column].loc[atlas.obs["sample"]].to_numpy()
    atlas.obs["independent_library"] = atlas.obs["same_cdna_as"].eq("")
    return atlas


def cluster_annotations(atlas, reference_leiden, allow_rebuilt=False):
    """Anchor friendly names to fixed IDs, aligning a rebuilt partition by cell overlap."""
    current = atlas.obs["leiden_integrated"].astype(str)
    reference = reference_leiden.loc[atlas.obs_names].astype(str)
    alignment = pd.crosstab(index=current, columns=reference)
    ri, ci = linear_sum_assignment(-alignment.to_numpy())
    agreement = float(alignment.to_numpy()[ri, ci].sum() / len(current))
    ari = float(adjusted_rand_score(reference, current))
    if allow_rebuilt:
        atlas.obs["leiden_rebuilt"] = current
        # Publication cluster names are tied to released barcodes. Keep rebuild
        # diagnostics separate even if software/threads change the fit.
    elif not current.equals(reference):
        raise ValueError("Frozen atlas is not the official Leiden partition")
    atlas.obs["leiden_release"] = pd.Categorical(reference, categories=list(CLUSTER_NAMES))
    atlas.obs["isoform_cluster"] = pd.Categorical(reference.map(CLUSTER_NAMES),
                                                   categories=list(CLUSTER_NAMES.values()))
    if atlas.obs.isoform_cluster.isna().any():
        raise ValueError("Release contains an unconfigured cluster ID")
    atlas.uns["partition_audit"] = {"matched_overlap": agreement, "adjusted_rand_index": ari}
    table = pd.crosstab(atlas.obs.isoform_cluster, atlas.obs.cell_type)
    return table.reindex(list(CLUSTER_NAMES.values()), fill_value=0)


def _digest(values):
    return hashlib.sha256("\n".join(map(str, values)).encode()).hexdigest()


def freeze_atlas(source=SOURCE_ATLAS, *, run="frozen", destination=ATLAS_FILE):
    """Create the named atlas. Optional reruns write distinct outputs."""
    if run not in {"frozen", "embedding", "matrix"}:
        raise ValueError("run must be frozen, embedding, or matrix")
    if run != "frozen" and destination == ATLAS_FILE:
        raise ValueError("Write an embedding rerun to a distinct file")
    atlas = ad.read_h5ad(source)
    reference = atlas.obs.leiden_integrated.copy()
    if run != "frozen":
        if run == "matrix":
            counts = read_retained_counts(MATRIX_ROOT, atlas.obs, atlas.var)
            if (counts != atlas.layers["counts"]).nnz:
                raise ValueError("Rebuilt counts differ from the official count layer")
        else:
            counts = atlas.layers["counts"]
        reference_umap = atlas.obsm["X_umap_integrated"].copy()
        atlas = seeded_embedding(counts, atlas.obs, atlas.var)
        atlas.obsm["X_umap_release"] = reference_umap
    else:
        atlas.obsm["X_umap_release"] = atlas.obsm["X_umap_integrated"].copy()
    revised_annotations(atlas)
    composition = cluster_annotations(atlas, reference, allow_rebuilt=run != "frozen")
    software = {name: version(name) for name in (
        "anndata", "scanpy", "numpy", "scipy", "pandas", "umap-learn", "harmonypy",
        "igraph", "leidenalg", "h5py", "matplotlib", "numba", "scikit-learn",
    )}
    manifest = dict(run=run, source_atlas=str(source), label_audit=str(LABEL_FILE),
                    raw_matrix=str(_source_file("umi_corrected_isoform_matrix.mtx", MATRIX_ROOT)),
                    catalogue=str(CATALOGUE), qc=QC, embedding=EMBEDDING, software=software,
                    cells=atlas.n_obs, chains=atlas.n_vars, cell_id_sha256=_digest(atlas.obs_names),
                    chain_id_sha256=_digest(atlas.var_names),
                    labels_sha256=_digest(atlas.obs.cell_type), partition_sha256=_digest(reference),
                    partition_audit=atlas.uns["partition_audit"])
    atlas.uns["flight_atlas_release_json"] = json.dumps(manifest, sort_keys=True)
    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_suffix(".partial.h5ad")
    atlas.write_h5ad(partial)
    partial.replace(destination)
    destination.with_suffix(".json").write_text(json.dumps(manifest, indent=2) + "\n")
    if run == "frozen":
        composition.to_csv(destination.parent / "cluster_composition.tsv", sep="\t")
        atlas.obs.to_csv(destination.parent / "final_cell_annotations.tsv.gz", sep="\t", compression="gzip")
        sample_design().to_csv(destination.parent / "sample_design.tsv", sep="\t", index=False)
    return atlas
