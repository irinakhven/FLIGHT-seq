"""
CONFIG for the MOFAcell / LIANA extension of the retinal-organoid short-read
analysis (132 released BD Rhapsody FLIGHT-seq short-read libraries).

Every path, threshold and switch lives here. The modules in mofaliana/ read
this file and nothing else. To run somewhere other than the VM, put a
`config_local.py` next to this file that redefines whatever differs
(it is imported at the bottom and wins).

Two analysis VERSIONS are produced for every step:

  nonint   - no integration. Cell-type labels are smoothed on the
             uncorrected joint PCA graph; pseudobulk expression is the plain
             mean log-normalised expression.
  harmony  - Harmony-integrated. Labels are smoothed on the Harmony-corrected
             PCA graph, and pseudobulk expression carries the Harmony
             correction projected back into gene space
             (x_corr = x + sigma * (Z_harmony - Z) @ V^T, averaged per group).
             LIANA uses the Harmony labels but uncorrected expression
             (cell-cell communication scores need real expression values;
             batch-corrected values are not counts and are not recommended).
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os

HERE = os.path.dirname(os.path.abspath(__file__))

# ==============================================================================
# PATHS
# ==============================================================================
# Per-sample BD Rhapsody outputs (one folder per BD_* sample, as consolidated)
SAMPLES_DIR = f"{_FLIGHTSEQ_DATA}/BD_SR_master/samples"

# Optional TSV "sample<TAB>path" pointing at each sample's count source
# (an *_RSEC_MolsPerCell_MEX.zip or an *_matrix.mtx). None = discover by glob
# inside SAMPLES_DIR/<sample>/.
SAMPLE_MANIFEST = None

# Outputs of the existing bd_retorg pipeline that are reused here
BD_RETORG_ROOT   = f"{_FLIGHTSEQ_DATA}/BD_SR_analysis"
DEPTH            = "raw"          # "raw" or "ds3000" etc. (same tree layout)
JOINT_EMBEDDING  = os.path.join(BD_RETORG_ROOT, DEPTH, "comparison", "joint",
                                "joint_embedding.csv.gz")   # which cells + marker labels
SAMPLES_SUMMARY  = os.path.join(BD_RETORG_ROOT, DEPTH, "comparison",
                                "samples_summary.csv")      # per-sample factors + QC
STD_SAMPLES_FILE = os.path.join(BD_RETORG_ROOT, "std_samples.txt")  # the STD set

# Everything this analysis writes
OUT_ROOT  = os.path.join(HERE, "results")
CACHE_DIR = os.path.join(OUT_ROOT, "_cache")       # per-sample count caches

VERSIONS = ["nonint", "harmony"]

# ==============================================================================
# SAMPLES
# ==============================================================================
# Use the same library IDs for Fig. 1b and the ED2 protocol comparison.
_RELEASE_LIST = _ReleasePath(__file__).resolve().parents[2] / "short_read_libraries.txt"
RELEASE_SAMPLES = frozenset(_RELEASE_LIST.read_text(encoding="utf-8").split())
EXCLUDE_SAMPLES = []  # optional further exclusions
ONLY_SAMPLES    = None        # list -> restrict the run (testing)

# Library metadata corrections are already patched into samples_summary.csv
# by bd_retorg.patch_factors. Anything still wrong can be fixed here:
#   {"BD_132": {"age_week_nominal": 38.0}}
FACTOR_OVERRIDES = {}

# Depth matching: downsample every cell with more UMIs than this to exactly this
# many (multinomial on its own counts, as bd_retorg.downsample); cells below pass
# unchanged. None = raw depth. Use a separate OUT_ROOT per depth, e.g.
#   DOWNSAMPLE_TO = 3000; OUT_ROOT = os.path.join(HERE, "results_ds3000")
DOWNSAMPLE_TO   = None
DOWNSAMPLE_SEED = 42

# ==============================================================================
# JOINT EMBEDDING (recomputed from counts so the two versions share one PCA)
# ==============================================================================
MIN_CELLS_PER_GENE = 50       # gene kept if detected in >= this many joint cells
NORM_TARGET_SUM    = 1e4
N_HVG              = 3000     # same as bd_retorg JOINT_N_HVG
N_PCS              = 50
N_PCS_GRAPH        = 30       # PCs used for the kNN label smoothing
SCALE_MAX_VALUE    = 10
HARMONY_KEY        = "sample" # same as bd_retorg HARMONY_BATCH_KEY
HARMONY_MAX_ITER   = 20
SEED               = 0

# Cell-type labels: per-cell marker-score calls from the joint object
# (predicted_cell_type), corrected on each version's kNN graph: a cell whose
# label is shared by < LABEL_KNN_MIN_OWN of its k neighbours takes the
# neighbourhood majority. "marker" skips the correction (versions then share
# labels and differ only in the Harmony-corrected MOFA input).
LABEL_SOURCE_COL   = "predicted_cell_type"
LABEL_MODE         = "knn_vote"   # "knn_vote" | "marker"
LABEL_KNN_K        = 15           # = scanpy's default n_neighbors
LABEL_KNN_MIN_OWN  = 0.2          # relabel only if <= 2 of 15 neighbours agree
DROP_LABELS        = ["Unknown"]
# Optional merge of rare/near-identical labels before pseudobulking
LABEL_MERGE        = {"Microglia": "Unknown"}

# ==============================================================================
# PSEUDOBULK + MOFAcell
# ==============================================================================
MIN_CELLS_PB          = 20     # a sample x cell-type profile needs >= this many cells
MIN_SAMPLES_PER_VIEW  = 20     # a cell type becomes a MOFA view if present in >= this many samples
VIEW_MIN_MEAN_EXPR    = 0.05   # gene kept in a view if its mean log-expr across the view's samples exceeds this
VIEW_N_FEATURES       = 1000   # top-variance genes per view (equal per view so no view dominates by size)
VIEW_SCALE_FEATURES   = True   # z-score each gene within its view
MOFA_N_FACTORS        = 10
MOFA_CONVERGENCE      = "medium"
MOFA_SEED             = 1
MOFA_USE_OBS          = "union"   # samples missing a cell type are missing in that view

# ==============================================================================
# LIANA (cell-cell communication)
# ==============================================================================
LIANA_RESOURCE     = "consensus"
LIANA_EXPR_PROP    = 0.1
LIANA_MIN_CELLS    = 20
LIANA_N_PERMS      = None      # None = magnitude/specificity ranks without permutation p-values (fast)
LIANA_TOP_N        = 250       # top interactions per library for the overlap/reproducibility analysis
# LR-level MOFA (communication programmes across libraries)
LR_SCORE_KEY        = "magnitude_rank"
LR_PROP             = 0.33     # an interaction must be present in >= this share of a view's samples
LR_LRS_PER_SAMPLE   = 20
LR_LRS_PER_VIEW     = 20
LR_SAMPLES_PER_VIEW = 20
LR_MOFA_N_FACTORS   = 6

# ==============================================================================
# ASSOCIATION / VARIANCE ATTRIBUTION
# ==============================================================================
# (column in samples_summary.csv, kind). Constant columns are dropped.
COVARIATES = [
    ("experiment_date",   "categorical"),
    ("organoid_batch",    "categorical"),
    ("age_week_nominal",  "numeric"),
    ("rt_enzyme",         "categorical"),
    ("rt_enzyme_conc",    "categorical"),
    ("rnase_inhibitor",   "categorical"),
    ("condition_label",   "categorical"),
    ("cells_loaded",      "categorical"),
    ("seq_platform",      "categorical"),
    ("rt_temp",           "numeric"),
    ("rt_duration",       "numeric"),
    ("betaine_M",         "numeric"),
    ("trehalose_M",       "numeric"),
    ("tso_conc",          "numeric"),
    ("preampl_cycles",    "numeric"),
    ("cdna_size_bp",      "numeric"),
    ("cdna_conc",         "numeric"),
    ("median_counts_raw", "numeric"),   # sequencing depth per cell
    ("median_genes_raw",  "numeric"),
    ("filtered_cells",    "numeric"),
    ("median_pct_mt",     "numeric"),
]
# Covariates shown in the headline figures (order matters)
HEADLINE_COVARIATES = ["experiment_date", "organoid_batch", "age_week_nominal",
                       "rt_enzyme", "rnase_inhibitor", "condition_label",
                       "cells_loaded", "median_genes_raw", "median_pct_mt"]
# Chemistry variables tested inside an experiment day against that day's STD
CHEMISTRY_VARIABLES = ["rt_enzyme", "rt_enzyme_conc", "rnase_inhibitor",
                       "rt_temp", "rt_duration", "betaine_M", "trehalose_M",
                       "tso_conc", "cells_loaded"]
DAY_KEY   = "experiment_date"
FDR_ALPHA = 0.05

# Gene annotation for the gene-length check of each factor (None = skip)
GENE_GTF  = f"{_FLIGHTSEQ_DATA}/references/gencode.v44.annotation.gtf.gz"

# ==============================================================================
# FIGURES
# ==============================================================================
FIG_DPI     = 200
FIG_FORMATS = ["png", "pdf", "svg"]    # pdf/svg keep text editable (Illustrator)

# ==============================================================================
# RUNTIME
# ==============================================================================
N_JOBS    = 2
OVERWRITE = False

# ------------------------------------------------------------------ local overrides
# config_local.py (optional, not shipped) can redefine any name above. Paths that
# are derived from BD_RETORG_ROOT / OUT_ROOT are re-derived afterwards unless
# config_local sets them explicitly.
_DERIVED = {
    "JOINT_EMBEDDING":  lambda g: os.path.join(g["BD_RETORG_ROOT"], g["DEPTH"], "comparison",
                                               "joint", "joint_embedding.csv.gz"),
    "SAMPLES_SUMMARY":  lambda g: os.path.join(g["BD_RETORG_ROOT"], g["DEPTH"], "comparison",
                                               "samples_summary.csv"),
    "STD_SAMPLES_FILE": lambda g: os.path.join(g["BD_RETORG_ROOT"], "std_samples.txt"),
    "CACHE_DIR":        lambda g: os.path.join(g["OUT_ROOT"], "_cache"),
}
# An alternative overrides file can be named with the environment variable
# MOFALIANA_CONFIG (e.g. one file per depth: raw vs ds3000).
try:                                    # pragma: no cover
    import sys as _sys
    import importlib.util as _ilu
    _path = os.environ.get("MOFALIANA_CONFIG") or os.path.join(HERE, "config_local.py")
    if not os.path.exists(_path):
        raise ImportError(_path)
    _spec = _ilu.spec_from_file_location("config_local", _path)
    _local = _ilu.module_from_spec(_spec)
    _spec.loader.exec_module(_local)
    for _k in dir(_local):
        if not _k.startswith("_"):
            globals()[_k] = getattr(_local, _k)
    for _k, _f in _DERIVED.items():
        if not hasattr(_local, _k):
            globals()[_k] = _f(globals())
except ImportError:
    pass
