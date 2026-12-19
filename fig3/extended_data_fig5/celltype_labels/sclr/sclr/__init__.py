"""
sclr — single-cell long-read isoform analysis toolkit
=====================================================

A small, dataset-agnostic library factored out of the FLIGHT-seq / 10x
long-read analysis notebooks. The same functions work on GENCODE-only and
"hybrid" (pigeon + GENCODE) isoform matrices; the difference is auto-detected at
load time and carried in ``adata.uns['sclr']``.

Typical flow
------------
>>> import sclr
>>> cfg = sclr.DatasetConfig(sample="BD67", data_dir="data/PB457_hifi_reads_BD67")
>>> adata_iso = sclr.load_isoform_adata(cfg)
>>> adata_gene = sclr.load_gene_adata(cfg)
>>> qc = sclr.QCConfig()
>>> adata_iso = sclr.filter_adata(adata_iso, qc, modality="isoform")
>>> sclr.top_expressed(adata_iso, n=20)

For a hybrid sample use the pre-filled constructor:
>>> cfg = sclr.hybrid_config(sample="BD14", data_dir="data")
"""

from .config import (
    DatasetConfig, QCConfig, hybrid_config,
    BIOTYPE_SUPERGROUP, CATEGORY_ORDER, CATEGORY_COLORS,
    RETINAL_MARKERS, SIMPLIFIED_MAPPING,
    DEFAULT_GENCODE_GTF, DEFAULT_MANE_SUMMARY, DEFAULT_MANE_GTF,
)
from .io import (
    load_isoform_adata, load_gene_adata, is_hybrid, gene_col,
)
from .qc import compute_qc_metrics, filter_adata
from .summary import (
    top_expressed, compare_iso_vs_gene, source_statistics, source_by_gene,
)
from .clustering import (
    standard_pipeline, annotate_cell_types, match_modalities,
)
from .variability import (
    genes_with_n_isoforms, isoform_variability, isoform_diversity_by_celltype,
)
from .plotting import (
    plot_top_isoforms_umap, plot_genes_on_umap, plot_gene_isoform_comparison,
    plot_biotype_breakdown, plot_source_distribution_by_cluster,
)
from .biotype import (
    annotate_biotype_supergroup, biotype_summary, per_cell_biotype_fractions,
    build_gene_biotype_matrices, find_nmd_biased_genes,
    find_cluster_biased_nmd_genes, gene_id_to_name_from_gtf, attach_gene_names,
)
from .mane import annotate_mane, mane_counts_summary
from .pigeon_biotype import predict_pigeon_biotypes, predict_biotype, load_gene_biotypes
from . import gtf, splicing, pigeon_biotype

__version__ = "0.1.0"

__all__ = [
    # config
    "DatasetConfig", "QCConfig", "hybrid_config",
    "BIOTYPE_SUPERGROUP", "CATEGORY_ORDER", "CATEGORY_COLORS",
    "RETINAL_MARKERS", "SIMPLIFIED_MAPPING",
    "DEFAULT_GENCODE_GTF", "DEFAULT_MANE_SUMMARY", "DEFAULT_MANE_GTF",
    # io
    "load_isoform_adata", "load_gene_adata", "is_hybrid", "gene_col",
    # qc
    "compute_qc_metrics", "filter_adata",
    # summary
    "top_expressed", "compare_iso_vs_gene", "source_statistics", "source_by_gene",
    # clustering
    "standard_pipeline", "annotate_cell_types", "match_modalities",
    # variability
    "genes_with_n_isoforms", "isoform_variability", "isoform_diversity_by_celltype",
    # plotting
    "plot_top_isoforms_umap", "plot_genes_on_umap", "plot_gene_isoform_comparison",
    "plot_biotype_breakdown", "plot_source_distribution_by_cluster",
    # biotype
    "annotate_biotype_supergroup", "biotype_summary", "per_cell_biotype_fractions",
    "build_gene_biotype_matrices", "find_nmd_biased_genes",
    "find_cluster_biased_nmd_genes", "gene_id_to_name_from_gtf", "attach_gene_names",
    # mane
    "annotate_mane", "mane_counts_summary",
    # pigeon biotype
    "predict_pigeon_biotypes", "predict_biotype", "load_gene_biotypes",
    # submodules
    "gtf", "splicing", "pigeon_biotype",
]
