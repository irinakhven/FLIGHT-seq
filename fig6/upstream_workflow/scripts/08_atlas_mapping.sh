#!/usr/bin/env bash
# Label every called nucleus with the Allen Whole Mouse Brain taxonomy (CCN20230722), locally.
# Tool: cell_type_mapper (Allen Institute, the code behind MapMyCells), hierarchical mapping with its default settings.
# Reference files (atlas/reference/): mouse_markers_230821.json and precomputed_stats_ABC_revision_230821.h5, from
#   https://allen-brain-cell-atlas.s3-us-west-2.amazonaws.com/mapmycells/WMB-10X/20240831/
# Usage: bash scripts/08_atlas_mapping.sh [clustered file, default analysis/clustered.h5ad] [output folder in atlas/, default mapping]
set -euo pipefail
W=/data/element_runs/Trekker_MsBrain_BD113_BD114
A=$W/atlas
PY=$A/.venv/bin/python
export H5AD=$W/${1:-analysis/clustered.h5ad}
M=$A/${2:-mapping}
export QUERY=$M/query_counts.h5ad
mkdir -p $M $A/tmp

# 1. the query file: raw counts of all called nuclei, genes named by Ensembl ID without version
$PY - <<'EOF'
import anndata as ad
import scipy.sparse as sp
import os
a = ad.read_h5ad(os.environ["H5AD"])
x = sp.csr_matrix(a.layers["counts"]).astype("float32")
var = a.var[["symbol"]].copy()
var.index = [g.split(".")[0] for g in a.var_names]
assert var.index.is_unique
q = ad.AnnData(X=x, obs=a.obs[["library", "barcode"]].copy(), var=var)
q.write_h5ad(os.environ["QUERY"])
print("query written:", q.shape)
EOF

# 2. the mapping (command as in the tool's documentation for this taxonomy)
$PY -m cell_type_mapper.cli.from_specified_markers \
    --query_path $M/query_counts.h5ad \
    --extended_result_path $M/mapping_output.json \
    --csv_result_path $M/mapping_output.csv \
    --log_path $M/mapping_log.txt \
    --drop_level CCN20230722_SUPT \
    --cloud_safe False \
    --query_markers.serialized_lookup $A/reference/mouse_markers_230821.json \
    --precomputed_stats.path $A/reference/precomputed_stats_ABC_revision_230821.h5 \
    --type_assignment.normalization raw \
    --type_assignment.n_processors 16 \
    --tmp_dir $A/tmp
