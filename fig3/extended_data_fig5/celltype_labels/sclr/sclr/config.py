"""
sclr.config
===========

Central place for everything that changes between datasets:

* where the files live (:class:`DatasetConfig`)
* what the QC thresholds are (:class:`QCConfig`)
* the column names your metadata uses (handled inside :class:`DatasetConfig`)
* shared biology constants (biotype groups, retinal markers, colours)

The whole point of this module is that switching from a GENCODE-only sample
to a "hybrid" (pigeon + GENCODE) sample, or to a completely different sample,
should be a *config change*, not a code change.
"""

from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[5]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional


# ---------------------------------------------------------------------------
# Dataset configuration
# ---------------------------------------------------------------------------
@dataclass
class DatasetConfig:
    """Describes one sample: where its matrices are and how to read them.

    You normally only set ``sample`` and ``data_dir`` and let the default
    filename templates do the rest. Override individual paths only when a
    file does not follow the usual naming.

    Parameters
    ----------
    sample
        Sample label, e.g. ``"BD67"`` or ``"BD14"``. Used in filename
        templates and as a label on plots.
    data_dir
        Directory that contains the matrix / txt files.
    kind
        ``"gencode"`` for a reference-only isoform matrix, ``"hybrid"`` for a
        matrix that mixes de-novo (pigeon) and GENCODE isoforms. If left as
        ``"auto"`` the loader decides based on whether a ``source`` column is
        present in the isoform metadata.
    iso_index_col
        Which metadata column to use as the isoform index. ``"auto"`` tries
        ``transcript_id`` then ``isoform_id`` then the first column.
    gene_col
        Metadata column holding the gene symbol an isoform belongs to.
    biotype_col
        Metadata column holding the transcript biotype (for NMD / PC analysis).
    """

    sample: str
    data_dir: str
    kind: str = "auto"  # "gencode" | "hybrid" | "auto"

    # ---- column-name schema (rarely needs changing) ----
    iso_index_col: str = "auto"
    gene_col: str = "associated_gene"
    biotype_col: str = "transcript_type"
    source_col: str = "source"
    structural_category_col: str = "structural_category"

    # ---- explicit path overrides (optional) ----
    iso_matrix_path: Optional[str] = None
    iso_features_path: Optional[str] = None
    iso_cells_path: Optional[str] = None
    iso_metadata_path: Optional[str] = None
    gene_matrix_path: Optional[str] = None
    gene_features_path: Optional[str] = None
    gene_cells_path: Optional[str] = None

    # ---- filename templates (used when the explicit path is None) ----
    iso_matrix_tpl: str = "{sample}_isoform_gencode_umi_corrected_isoform_matrix.mtx"
    iso_features_tpl: str = "{sample}_isoform_gencode_isoforms.txt"
    iso_cells_tpl: str = "{sample}_isoform_gencode_cells.txt"
    iso_metadata_tpl: str = "{sample}_isoform_gencode_isoform_metadata.txt"
    gene_matrix_tpl: str = "{sample}_gene_count_matrix_umi_corrected_matrix.mtx"
    gene_features_tpl: str = "{sample}_gene_count_matrix_genes.txt"
    gene_cells_tpl: str = "{sample}_gene_count_matrix_cells.txt"

    def _resolve(self, explicit: Optional[str], template: str) -> str:
        if explicit is not None:
            return explicit
        return str(Path(self.data_dir) / template.format(sample=self.sample))

    # -- isoform files --
    @property
    def iso_matrix(self) -> str:
        return self._resolve(self.iso_matrix_path, self.iso_matrix_tpl)

    @property
    def iso_features(self) -> str:
        return self._resolve(self.iso_features_path, self.iso_features_tpl)

    @property
    def iso_cells(self) -> str:
        return self._resolve(self.iso_cells_path, self.iso_cells_tpl)

    @property
    def iso_metadata(self) -> str:
        return self._resolve(self.iso_metadata_path, self.iso_metadata_tpl)

    # -- gene files --
    @property
    def gene_matrix(self) -> str:
        return self._resolve(self.gene_matrix_path, self.gene_matrix_tpl)

    @property
    def gene_features(self) -> str:
        return self._resolve(self.gene_features_path, self.gene_features_tpl)

    @property
    def gene_cells(self) -> str:
        return self._resolve(self.gene_cells_path, self.gene_cells_tpl)


def hybrid_config(sample: str, data_dir: str, **kwargs) -> DatasetConfig:
    """Convenience constructor pre-filled with the hybrid filename templates.

    These match the ``*_hybrid_isoforms_matrix_*`` and
    ``*_gene_counts_matrix_bestmatch_*`` naming used in the hybrid notebooks.
    """
    defaults = dict(
        kind="hybrid",
        iso_index_col="auto",
        iso_matrix_tpl="{sample}_hybrid_isoforms_matrix_umi_corrected_isoform_matrix.mtx",
        iso_features_tpl="{sample}_hybrid_isoforms_matrix_isoforms.txt",
        iso_cells_tpl="{sample}_hybrid_isoforms_matrix_cells.txt",
        iso_metadata_tpl="{sample}_hybrid_isoforms_matrix_isoform_metadata.txt",
        gene_matrix_tpl="{sample}_gene_counts_matrix_bestmatch_umi_corrected_matrix.mtx",
        gene_features_tpl="{sample}_gene_counts_matrix_bestmatch_genes.txt",
        gene_cells_tpl="{sample}_gene_counts_matrix_bestmatch_cells.txt",
    )
    defaults.update(kwargs)
    return DatasetConfig(sample=sample, data_dir=data_dir, **defaults)


# ---------------------------------------------------------------------------
# QC configuration
# ---------------------------------------------------------------------------
@dataclass
class QCConfig:
    """Cell / feature filtering thresholds.

    The same object is used for both the isoform matrix and the gene matrix;
    that is intentional, since your notebooks deliberately apply matched
    thresholds so the two modalities stay comparable.
    """

    min_counts: int = 500
    max_counts: int = 50_000
    min_features: int = 200          # min genes (gene matrix) / isoforms (iso matrix)
    max_features: int = 6_000
    max_pct_mt: float = 25.0
    min_cells_per_feature: int = 3   # used for the gene matrix
    min_cells_per_isoform: int = 50  # the stricter threshold you use for isoforms
    min_cells_post_filter: int = 2   # cleanup after cell filtering

    def describe(self) -> str:
        return (
            f"counts [{self.min_counts:,}, {self.max_counts:,}], "
            f"features [{self.min_features:,}, {self.max_features:,}], "
            f"pct_mt < {self.max_pct_mt}%"
        )


# ---------------------------------------------------------------------------
# Shared biology constants (ported verbatim from the notebooks)
# ---------------------------------------------------------------------------
BIOTYPE_SUPERGROUP = {
    # Canonical protein-coding
    "protein_coding": "protein_coding",
    "protein_coding_LoF": "protein_coding",
    "protein_coding_CDS_not_defined": "protein_coding_CDS_undefined",
    # Variant / regulatory protein-coding transcripts
    "nonsense_mediated_decay": "NMD",
    "non_stop_decay": "NMD",
    # Potentially incomplete / nuclear / nascent
    "retained_intron": "retained_intron",
    "processed_transcript": "processed_transcript",
    # Long non-coding
    "lncRNA": "lncRNA",
    "antisense": "lncRNA",
    "sense_intronic": "lncRNA",
    "sense_overlapping": "lncRNA",
    "macro_lncRNA": "lncRNA",
    "bidirectional_promoter_lncRNA": "lncRNA",
    # Small ncRNA
    "miRNA": "small_ncRNA", "snoRNA": "small_ncRNA", "snRNA": "small_ncRNA",
    "rRNA": "small_ncRNA", "misc_RNA": "small_ncRNA", "Mt_rRNA": "small_ncRNA",
    "Mt_tRNA": "small_ncRNA", "scaRNA": "small_ncRNA", "ribozyme": "small_ncRNA",
    "sRNA": "small_ncRNA", "vaultRNA": "small_ncRNA",
    # Pseudogenes
    "processed_pseudogene": "pseudogene",
    "unprocessed_pseudogene": "pseudogene",
    "transcribed_processed_pseudogene": "pseudogene",
    "transcribed_unprocessed_pseudogene": "pseudogene",
    "transcribed_unitary_pseudogene": "pseudogene",
    "translated_processed_pseudogene": "pseudogene",
    "translated_unprocessed_pseudogene": "pseudogene",
    "unitary_pseudogene": "pseudogene",
    "polymorphic_pseudogene": "pseudogene",
    "pseudogene": "pseudogene",
    "IG_pseudogene": "pseudogene", "IG_C_pseudogene": "pseudogene",
    "IG_J_pseudogene": "pseudogene", "IG_V_pseudogene": "pseudogene",
    "TR_pseudogene": "pseudogene", "TR_J_pseudogene": "pseudogene",
    "TR_V_pseudogene": "pseudogene",
    "rRNA_pseudogene": "pseudogene",
    # Immunoglobulin / T-cell receptor
    "IG_C_gene": "IG_TR", "IG_D_gene": "IG_TR", "IG_J_gene": "IG_TR",
    "IG_V_gene": "IG_TR", "IG_LV_gene": "IG_TR",
    "TR_C_gene": "IG_TR", "TR_D_gene": "IG_TR", "TR_J_gene": "IG_TR",
    "TR_V_gene": "IG_TR",
    # Other
    "TEC": "TEC",
    "artifact": "artifact",
    "Mt_protein_coding": "mitochondrial",
}

CATEGORY_ORDER = [
    "protein_coding", "NMD", "retained_intron", "processed_transcript",
    "protein_coding_CDS_undefined", "lncRNA", "small_ncRNA",
    "pseudogene", "IG_TR", "mitochondrial", "TEC", "artifact", "other",
]

CATEGORY_COLORS = {
    "protein_coding": "#2ca02c",
    "NMD": "#9467bd",
    "retained_intron": "#ff7f0e",
    "processed_transcript": "#f1c40f",
    "protein_coding_CDS_undefined": "#8c564b",
    "lncRNA": "#1f77b4",
    "small_ncRNA": "#17becf",
    "pseudogene": "#7f7f7f",
    "IG_TR": "#e377c2",
    "mitochondrial": "#d62728",
    "TEC": "#bcbd22",
    "artifact": "#000000",
    "other": "#cccccc",
}

# Retinal cell-type markers used for automatic annotation
RETINAL_MARKERS = {
    "Rod_photoreceptors": ["RHO", "NRL", "NR2E3", "GNAT1", "PDE6A", "CNGA1", "ROM1", "SAG"],
    "Cone_photoreceptors": ["OPN1SW", "OPN1MW", "OPN1LW", "ARR3", "GNAT2", "PDE6C", "CNGA3", "CNGB3"],
    "Bipolar_cells": ["VSX2", "VSX1", "OTX2", "PRKCA", "GRM6", "TRPM1", "CABP5", "NETO1"],
    "Amacrine_cells": ["GAD1", "GAD2", "SLC6A9", "TFAP2A", "TFAP2B", "PAX6", "SLC32A1"],
    "Horizontal_cells": ["ONECUT1", "ONECUT2", "LHX1", "CALB1"],
    "Retinal_ganglion_cells": ["RBPMS", "SLC17A6", "POU4F1", "POU4F2", "THY1", "NEFL", "GAP43", "SNCG"],
    "Muller_glia": ["RLBP1", "GLUL", "SLC1A3", "CLU", "VIM", "SOX9", "HES1", "APOE"],
    "Astrocytes": ["GFAP", "AQP4", "S100B"],
    "RPE_cells": ["RPE65", "BEST1", "TYRP1", "MITF", "LRAT", "RGR", "MERTK", "TYR"],
    "Retinal_progenitors": ["PAX6", "SOX2", "VSX2", "RAX", "SIX3", "LHX2", "HES5", "NOTCH1"],
    "Photoreceptor_precursors": ["CRX", "OTX2", "NEUROD1", "RCVRN", "AIPL1"],
    "Microglia": ["AIF1", "CX3CR1", "TMEM119", "P2RY12", "CSF1R"],
    "Vascular_endothelium": ["PECAM1", "CDH5", "VWF", "FLT1"],
    "Cycling_cells": ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "CCNA2"],
}

SIMPLIFIED_MAPPING = {
    "Rod_photoreceptors": "Rod_photoreceptors",
    "Cone_photoreceptors": "Cone_photoreceptors",
    "Bipolar_cells": "Bipolar_cells",
    "Amacrine_cells": "Amacrine_cells",
    "Horizontal_cells": "Horizontal_cells",
    "Retinal_ganglion_cells": "Retinal_ganglion_cells",
    "Muller_glia": "Muller_glia",
    "Astrocytes": "Glia",
    "RPE_cells": "RPE_cells",
    "Retinal_progenitors": "Progenitors",
    "Photoreceptor_precursors": "Precursors",
    "Microglia": "Immune_cells",
    "Vascular_endothelium": "Vascular",
    "Cycling_cells": "Cycling_cells",
    "Unknown": "Unknown",
}

# Reference paths (override per-environment as needed)
DEFAULT_GENCODE_GTF = f"{_FLIGHTSEQ_DATA}/references/gencode.v44.annotation.gtf"
DEFAULT_MANE_SUMMARY = f"{_FLIGHTSEQ_DATA}/references/MANE_v1.5/MANE.GRCh38.v1.5.summary.txt.gz"
DEFAULT_MANE_GTF = f"{_FLIGHTSEQ_DATA}/references/MANE_v1.5/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz"
