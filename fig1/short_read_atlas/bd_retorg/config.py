"""
Central configuration for the retinal-organoid multi-depth QC / batch analysis.

Everything tunable lives here. No other module hard-codes a path, threshold,
colour or factor name.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os

# ==============================================================================
# PATHS
# ==============================================================================

# Consolidated sample tree produced by consolidate_BD_SR.sh
INPUT_DIR   = f"{_FLIGHTSEQ_DATA}/BD_SR_master/samples"

# Everything this pipeline writes
OUTPUT_ROOT = f"{_FLIGHTSEQ_DATA}/BD_SR_analysis"

# Master sample sheet (one worksheet is read for per-sample factors).
# Dated, because the sheet grows: the Sept 2026 version stays on disk as
# List_all_tests.xlsx, so an older run can be reproduced by pointing here at it.
SAMPLE_SHEET       = f"{_FLIGHTSEQ_DATA}/BD_SR_master/List_all_tests_2026-11.xlsx"
# The worksheet was called "samples" up to the Sept 2026 sheet and
# "ALL_samples" from the Nov 2026 one. metadata.read_sample_sheet falls back
# to the other name, and to the first worksheet, if this one is absent.
SAMPLE_SHEET_TAB   = "ALL_samples"
SAMPLE_SHEET_TAB_FALLBACKS = ["samples", "ALL_samples"]
# Cached, tidied version written by metadata.py; used if the xlsx is absent
SAMPLE_METADATA_CSV = os.path.join(OUTPUT_ROOT, "sample_metadata.csv")

# Only folders matching this glob under INPUT_DIR are considered
FOLDER_GLOB = "BD_*"

# Use the same library IDs for Fig. 1b and the ED2 protocol comparison.
_RELEASE_LIST = _ReleasePath(__file__).resolve().parents[2] / "short_read_libraries.txt"
RELEASE_SAMPLES = frozenset(_RELEASE_LIST.read_text(encoding="utf-8").split())
EXCLUDE_SAMPLES = []  # optional further exclusions

# Samples that were sequenced but never got their own row in the sheet, because
# they are a second library off an existing sample. Each one inherits every
# factor of its parent that it does not state for itself, so it stops arriving
# with a blank age and batch and dropping out of every by-age figure.
#
#   "<sample>": {"from": "<parent>", "<factor>": "<value>", ...}
#
# The extra keys are short factor names (config.FACTORS column 2) and override
# what the parent supplies. Give at least the one that says how it differs, so
# the derivative is not silently identical to its parent.
DERIVED_SAMPLES = {
    "BD_46_ribodpl": {"from": "BD_46",
                      "condition_label": "STD, ribo-depleted"},
}

# Straight per-sample corrections, applied after the sheet is read. Use this
# where the sheet states a fact in a column the pipeline does not read, or
# states it wrongly. Keys are short factor names (config.FACTORS column 2).
#
# These win over both the sheet and DERIVED_SAMPLES, so keep the reason next to
# each one - an override with no reason is indistinguishable from a typo later.
FACTOR_OVERRIDES = {
    # LU-31, 02.03.2026. The sheet carries the age only in "Cell type"
    # ("organoids w30"); its two age columns are "-", so these arrived blank.
    # age_week_true is deliberately left alone rather than guessed.
    "BD_81": {"age_week_nominal": 30.0},
    "BD_82": {"age_week_nominal": 30.0},
    "BD_84": {"age_week_nominal": 30.0},
    "BD_85": {"age_week_nominal": 30.0},
    "BD_87": {"age_week_nominal": 30.0},
    "BD_88": {"age_week_nominal": 30.0},

    # Recorded organoid ages for libraries with no age in the sample sheet.
    "BD_132": {"age_week_nominal": 38.0},
    "BD_133": {"age_week_nominal": 38.0},
    "BD_134": {"age_week_nominal": 38.0},
    "BD_135": {"age_week_nominal": 38.0},
    "BD_136": {"age_week_nominal": 38.0},
}

# ==============================================================================
# DOWNSAMPLING LEVELS
# ==============================================================================
# "raw" means no downsampling. Each level gets its own complete output tree.
DEPTH_LEVELS = ["raw", 5000, 3000, 1000]

# Run the full pipeline (HVG -> PCA -> UMAP -> leiden -> markers -> cell types)
# at every level. Set to a subset of DEPTH_LEVELS to run QC only elsewhere.
FULL_PIPELINE_LEVELS = ["raw", 5000, 3000, 1000]

# Cells whose raw depth is below the target pass through unchanged; the fraction
# that qualified is recorded as pct_cells_above_target. Below this percentage a
# level is flagged as unreliable for that sample (it is still computed).
MIN_ELIGIBLE_PCT = 25.0

DOWNSAMPLE_SEED = 42

# ==============================================================================
# QC FILTERING  (kept identical to batch_scanpy_analysis_retorg_* )
# ==============================================================================
MIN_GENES          = 200
MAX_GENES          = 10000
MIN_COUNTS         = 300
MAX_COUNTS         = 50000
MAX_PCT_MT         = 25
MIN_CELLS_PER_GENE = 3
MIN_GENE_DETECTION = 2      # genes seen in fewer cells than this are dropped

# A sample with fewer post-filter cells than this is reported but not processed
MIN_CELLS_PER_SAMPLE = 50

# ==============================================================================
# PER-SAMPLE ANALYSIS
# ==============================================================================
N_PCS              = 30
N_COMPS_PCA        = 50
N_NEIGHBORS        = 15
UMAP_MIN_DIST      = 0.3
UMAP_SPREAD        = 1.0
LEIDEN_RESOLUTION  = 0.8
LEIDEN_SWEEP       = [0.4, 0.6, 0.8, 1.0, 1.2]
HVG_MIN_MEAN       = 0.0125
HVG_MAX_MEAN       = 3
HVG_MIN_DISP       = 0.5
NORM_TARGET_SUM    = 1e4
SCALE_MAX_VALUE    = 10

RANK_GENES_METHOD  = "wilcoxon"
SAVE_MARKERS       = True          # markers.csv can be large; set False to skip

# ==============================================================================
# SATURATION CURVES
# ==============================================================================
SATURATION_TARGETS   = [100, 200, 300, 500, 750, 1000, 1500, 2000, 3000,
                        4000, 5000, 7000, 10000, 15000]
SATURATION_MIN_CELLS = 50

# ==============================================================================
# JOINT (ALL-SAMPLE) ANALYSIS
# ==============================================================================
JOINT_CELLS_PER_SAMPLE = 2000      # per-sample cap before concatenation
JOINT_SUBSAMPLE_SEED   = 0
JOINT_N_HVG            = 3000      # HVGs selected on the concatenated object
JOINT_N_PCS            = 50
JOINT_N_PCS_NEIGHBORS  = 30
JOINT_N_NEIGHBORS      = 15
JOINT_LEIDEN_RES       = 1.0

# Memory guards for the joint step. The joint object is the only place where
# all samples are in RAM at once, so these are the knobs that decide whether it
# fits. 97 samples x 2000 cells ~= 178k cells needs roughly 12-15 GB peak.
JOINT_MAX_TOTAL_CELLS  = None      # hard cap; per-sample quota is reduced to fit
JOINT_DTYPE            = "float32" # never let the joint matrix become float64
JOINT_KEEP_RAW         = False     # storing .raw doubles the joint object
JOINT_PCA_SOLVER       = "randomized"   # far lighter than arpack on a dense block
JOINT_SAVE_H5AD        = True      # the joint h5ad is ~2 GB; set False to skip
# After PCA the dense scaled matrix is dead weight: neighbours, UMAP and leiden
# all run off X_pca. Keeping the sparse log-normalised values instead frees the
# dense block, shrinks the saved h5ad, and leaves gene expression available for
# colouring the interactive UMAP later.
JOINT_STORE_LOGNORM    = True
JOINT_FREE_DENSE_AFTER_PCA = True
# Compact per-cell table (UMAP + PCs + leiden + every factor) for downstream
# artifacts, so nothing has to open the full h5ad.
JOINT_EXPORT_EMBEDDING = True
JOINT_EXPORT_N_PCS     = 10

RUN_HARMONY      = True
HARMONY_BATCH_KEY = "sample"       # what Harmony is asked to remove
HARMONY_MAX_ITER  = 20

# Number of PCs entering the factor-association tests
VARIANCE_N_PCS = 20

# ==============================================================================
# FACTORS OF VARIABILITY
# ==============================================================================
# (column in the sample sheet, short name used in filenames/plots, type)
#   type: "categorical" or "numeric"
# Columns that are constant across the loaded samples are dropped automatically.
FACTORS = [
    ("Nominal age, in weeks (organoids only)",              "age_week_nominal",  "numeric"),
    ("True age on experimental day, in weeks (organoids only)", "age_week_true", "numeric"),
    ("Organoid batch\n(when relevant)",                     "organoid_batch",    "categorical"),
    ("Date experiment",                                     "experiment_date",   "categorical"),
    ("RT enzyme",                                           "rt_enzyme",         "categorical"),
    ("Conc RT enzyme (U/ul)",                               "rt_enzyme_conc",    "categorical"),
    ("Temp RT (°C)",                                        "rt_temp",           "numeric"),
    ("Duration RT (min)",                                   "rt_duration",       "numeric"),
    ("RI used",                                             "rnase_inhibitor",   "categorical"),
    ("TSO conc (uM)",                                       "tso_conc",          "numeric"),
    ("Conc. betaine (M)",                                   "betaine_M",         "numeric"),
    ("Conc. trehalose (M)",                                 "trehalose_M",       "numeric"),
    ("No. pre-ampl cycles",                                 "preampl_cycles",    "numeric"),
    ("Estimated no. cells processed",                       "cells_loaded",      "categorical"),
    ("elution volume (ul)",                                 "elution_volume",    "categorical"),
    ("conc. after pre-ampl (ng/ul)",                        "cdna_conc",         "numeric"),
    ("avg size cDNA pre-ampl (bp)",                         "cdna_size_bp",      "numeric"),
    ("Key infos condition",                                 "condition_label",   "categorical"),
    ("Cell type",                                           "cell_type_sheet",   "categorical"),
]

# Numeric factors where a blank cell means "not added" rather than "unknown".
# Missing values become 0 so e.g. trehalose becomes a real present/absent factor.
NUMERIC_MISSING_AS_ZERO = ["betaine_M", "trehalose_M"]

# Factors also carried as technical covariates derived from the data itself
DERIVED_FACTORS = [
    ("median_counts_raw", "sequencing_depth", "numeric"),
    ("filtered_cells",    "n_cells",          "numeric"),
    ("median_pct_mt",     "pct_mt",           "numeric"),
]

# Factors shown in the headline PCA/UMAP colour grid (order matters)
HEADLINE_FACTORS = ["age_week_nominal", "organoid_batch", "rt_enzyme",
                    "rnase_inhibitor", "experiment_date", "condition_label"]

# A categorical factor with more levels than this is not used as a colour
MAX_CATEGORICAL_LEVELS = 40

# ==============================================================================
# CELL TYPES
# ==============================================================================
RETINAL_MARKERS = {
    'Rod_photoreceptors': ['RHO', 'NRL', 'NR2E3', 'GNAT1', 'PDE6A', 'CNGA1', 'ROM1', 'SAG'],
    'Cone_photoreceptors': ['OPN1SW', 'OPN1MW', 'OPN1LW', 'ARR3', 'GNAT2', 'PDE6C', 'CNGA3', 'CNGB3'],
    'Bipolar_cells': ['VSX2', 'VSX1', 'OTX2', 'PRKCA', 'GRM6', 'TRPM1', 'CABP5', 'NETO1'],
    'Amacrine_cells': ['GAD1', 'GAD2', 'SLC6A9', 'TFAP2A', 'TFAP2B', 'PAX6', 'SLC32A1'],
    'Horizontal_cells': ['ONECUT1', 'ONECUT2', 'LHX1', 'CALB1'],
    'Retinal_ganglion_cells': ['RBPMS', 'SLC17A6', 'POU4F1', 'POU4F2', 'THY1', 'NEFL', 'GAP43', 'SNCG'],
    'Muller_glia': ['RLBP1', 'GLUL', 'SLC1A3', 'CLU', 'VIM', 'SOX9', 'HES1', 'APOE'],
    'RPE_cells': ['RPE65', 'BEST1', 'TYRP1', 'MITF', 'LRAT', 'RGR', 'MERTK', 'TYR'],
    'Retinal_progenitors': ['PAX6', 'SOX2', 'VSX2', 'RAX', 'SIX3', 'LHX2', 'HES5', 'NOTCH1'],
    'Photoreceptor_precursors': ['CRX', 'OTX2', 'NEUROD1', 'RCVRN', 'AIPL1'],
    'Microglia': ['AIF1', 'CX3CR1', 'TMEM119', 'P2RY12', 'CSF1R'],
    'Cycling_cells': ['MKI67', 'TOP2A', 'PCNA', 'CDK1', 'CCNB1', 'CCNA2'],
}
KEY_MARKERS = ['RHO', 'OPN1SW', 'VSX2', 'RBPMS', 'RLBP1', 'RPE65', 'PAX6',
               'CRX', 'NRL', 'ARR3', 'GNAT1', 'GLUL', 'MKI67', 'VIM']
MIN_MARKERS_FOR_SCORE = 2
UNKNOWN_SCORE_CUTOFF  = 0.1

# ==============================================================================
# QC METRICS CARRIED INTO THE CROSS-SAMPLE TABLES
# ==============================================================================
# (column, short label, higher_is_better)
SUMMARY_METRICS = [
    ("filtered_cells",           "cells",           True),
    ("median_genes_raw",         "genes_cell",      True),
    ("median_counts_raw",        "counts_cell",     True),
    ("median_pct_mt",            "pct_mt",          False),
    ("median_pct_ribo",          "pct_ribo",        False),
    ("n_hvg",                    "hvgs",            True),
    ("n_clusters",               "clusters",        True),
    ("pct_cells_above_target",   "pct_eligible",    True),
]

# ==============================================================================
# RUNTIME
# ==============================================================================
N_JOBS          = 1        # per-sample loop is sequential; scanpy uses BLAS threads
FIGURE_DPI      = 150
FIGURE_FORMAT   = "png"
SAVE_H5AD       = True
OVERWRITE       = False    # skip a sample whose _processed.h5ad already exists
VERBOSITY       = 1
RANDOM_SEED     = 0
