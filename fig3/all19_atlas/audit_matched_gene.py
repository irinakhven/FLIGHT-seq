"""Second marker check using the earlier gene-level count matrix on matched cells."""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

from pathlib import Path

from anndata.io import read_elem, sparse_dataset
import h5py
import numpy as np
import pandas as pd

from all19_atlas import RGC, RGC_ANCHORS, RGC_SUPPORT, AC_EXCLUSION, RESULTS


GENE_ATLAS = Path(f"{_FLIGHTSEQ_DATA}/oranoids_matrices/gencode_as_pipeline/atlas/n12_b05eb43a/atlas_gene.h5ad")


def run():
    labels = pd.read_csv(RESULTS / "cell_label_audit.tsv.gz", sep="\t", index_col="cell_id")
    genes = RGC_SUPPORT + AC_EXCLUSION + ["ISL1", "GAP43", "NEFL", "ATOH7"]
    with h5py.File(GENE_ATLAS, "r") as handle:
        obs = read_elem(handle["obs"])
        var = read_elem(handle["var"])
        available = [g for g in genes if g in var.index]
        gene_columns = var.index.get_indexer(available)
        shared = obs.index.isin(labels.index)
        output = np.zeros((shared.sum(), len(available)), dtype=np.int64)
        matrix = sparse_dataset(handle["layers/counts"])
        offset = 0
        for start in range(0, len(obs), 2048):
            stop = min(start + 2048, len(obs))
            keep = shared[start:stop]
            if keep.any():
                block = matrix[start:stop][keep][:, gene_columns].toarray()
                output[offset:offset + len(block)] = block
                offset += len(block)
        shared_cells = obs.index[shared]
    if not shared_cells.is_unique or offset != len(shared_cells):
        raise ValueError("Unaligned gene atlas cells")
    counts = pd.DataFrame(output, index=shared_cells, columns=available)
    detected = counts.reindex(columns=genes, fill_value=0).gt(0)
    corroborates = (detected[RGC_ANCHORS].sum(axis=1).ge(1)
                    & detected[RGC_SUPPORT].sum(axis=1).ge(2)
                    & detected[AC_EXCLUSION].sum(axis=1).lt(2))
    shared_labels = labels.loc[shared_cells].copy()
    shared_labels["gene_atlas_cell_type"] = obs.loc[shared_cells, "cell_type"].astype(str)
    shared_labels["gene_atlas_rgc_panel_supported"] = corroborates
    shared_labels = shared_labels.join(counts.add_prefix("gene_atlas_UMI_"))
    candidates = shared_labels.loc[shared_labels.outlier_cell_type.eq(RGC)].copy()
    candidates.to_csv(RESULTS / "rgc_matches_earlier_gene_atlas.tsv.gz", sep="\t", compression="gzip")
    summary = candidates.groupby(["week", "annotation_review"]).gene_atlas_rgc_panel_supported.agg(
        matched_cells="size", gene_atlas_marker_supported="sum"
    )
    summary.to_csv(RESULTS / "rgc_earlier_gene_atlas_summary.tsv", sep="\t")
    print(f"Shared cells: {len(shared_cells):,}; inherited RGC matches: {len(candidates):,}")
    print(f"Markers available in gene atlas: {', '.join(available)}")
    print(summary.to_string())


if __name__ == "__main__":
    run()
