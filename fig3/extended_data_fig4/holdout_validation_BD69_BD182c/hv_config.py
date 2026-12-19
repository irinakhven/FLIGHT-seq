"""CONFIG for the hold-out validation of the all19 catalogue / atlas with BD69 and BD182c.

Every script in this folder imports CONFIG from here; change paths or parameters only here.
Any key can be overridden from the environment as HV_<KEY>=value (strings, numbers, comma lists).
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os

ALL19 = f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"
MATRIX_ROOT = f"{ALL19}/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial"
POSTPROC = f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_BD69_BD182c_BD186a_1419_20261116/samples"
ATLAS_BUNDLE = f"{_FLIGHTSEQ_DATA}/all19_atlas"

CONFIG = dict(
    # ---------------- inputs: the frozen all19 build (read only) ----------------
    IN_SAMPLES_TSV=f"{ALL19}/samples.tsv",
    MATRIX_ROOT=MATRIX_ROOT,
    CATALOGUE_GTF=f"{MATRIX_ROOT}/catalogue/organoids_pooled_3endfilt_stagefilt_joint_splice_chains.gtf",
    END_DECISIONS=f"{ALL19}/pooled/flightcollapse_063_dedup_no3p_3endfilt/end_decisions.tsv.gz",
    ATLAS_H5AD=f"{ATLAS_BUNDLE}/release/all19_final_atlas.h5ad",
    ATLAS_JSON=f"{ATLAS_BUNDLE}/release/all19_final_atlas.json",
    COUNTER=(f"{_FLIGHTSEQ_ROOT}/00_preprocessing/05_hybrid_splice_chain_matrix/"
             "isoform_matrix_builder_gencode.py"),
    END_EVALUATOR=(f"{_FLIGHTSEQ_ROOT}/00_preprocessing/04_pooled_catalogue_3end_stage_filter/"
                   "evaluate_fc_terminal_ends.py"),
    FASTA=f"{_FLIGHTSEQ_DATA}/references/GRCh38.primary_assembly.genome.fa",

    # ---------------- hold-out libraries (never used to build the catalogue or atlas) -------------
    # week / batch / condition: fill in from the sample sheet; they only label plots and tables.
    HOLDOUTS={
        "BD69": dict(age_week=28, stage="intermediate", organoid_batch="", condition="STD",
                     umi_tsv=f"{POSTPROC}/BD69/barcode/BD69_strict_barcode_umi.tsv",
                     umi_index=f"{POSTPROC}/BD69/barcode/BD69_strict_barcode_umi.tsv.fcidx.none.npz",
                     bam_dedup=f"{POSTPROC}/BD69/preprocess/BD69.dedup.untrimmed.bam",
                     cell_universe=f"{POSTPROC}/BD69/flightcollapse_063/BD69_cells.txt"),
        "BD182c": dict(age_week=32, stage="intermediate", organoid_batch="", condition="STD (pool263 standard arm)",
                       umi_tsv=f"{POSTPROC}/BD182c/barcode/BD182c_strict_barcode_umi.tsv",
                       umi_index=f"{POSTPROC}/BD182c/barcode/BD182c_strict_barcode_umi.tsv.fcidx.none.npz",
                       bam_dedup=f"{POSTPROC}/BD182c/preprocess/BD182c.dedup.untrimmed.bam",
                       cell_universe=f"{POSTPROC}/BD182c/flightcollapse_063/BD182c_cells.txt"),
    },

    # ---------------- output (new folder, never overwritten) ----------------
    OUT_ROOT=f"{ALL19}/holdout_validation_BD69_BD182c",

    # ---------------- counting: identical to the all19 per-sample runs ----------------
    COUNT_ARGS=["-t", "1", "--fuzzy", "5", "--fallback-tiers", "3p_trunc", "internal",
                "--bestmatch-bin-size", "10000", "--primary-chroms", "--isolate-contigs",
                "--allow-ism", "--mono-max-3p-diff", "1000000000"],

    # ---------------- cell QC: identical to flight_atlas/build.py (strict inequalities) ----------
    QC=dict(min_umis=500, max_umis=50_000, min_chains=200, max_chains=10_000),

    # ---------------- comparators ----------------
    EARLY_ANCHORS=["BD174a", "BD180c", "BD201c"],
    ADULT_ANCHORS=["BD132", "BD176c", "BD209c"],
    # in-sample intermediates used as leave-one-sample-out (LOSO) mapping comparators
    LOSO_SAMPLES=["BD70", "BD117c", "BD154", "BD206a"],
    # libraries that are not independent organoid samples (excluded from comparator pools)
    NOT_INDEPENDENT=["BD180c_ribodepleted"],

    # ---------------- 3'-end re-scoring (definitions imported from evaluate_fc_terminal_ends.py) ----
    END_MATCH_BP=10,          # a holdout read end counts for a decided end within this distance
    END_MIN_MOL=5,            # same minimum as the evaluator
    END_WORKERS=6,
    CONTIGS=[f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"],

    # ---------------- atlas projection ----------------
    KNN=31,                   # same k and 1/(d+1e-3) weights as the atlas label transfer
    SEED=0,
    UMAP_KEY="X_umap_release",

    # ---------------- detection / timecourse ----------------
    DETECT_MIN_UMI=2,
    EXPR_BINS=[0, 0.1, 0.3, 1, 3, 10, 1e9],       # mean CPM in the other in-sample intermediates
    GENE_MIN_CPM=10, MATURATION_N_GENES=150,
    ISO_MIN_GENE_UMI=50, ISO_MIN_DELTA=0.10, ISO_GENE_STABLE_LOG2FC=0.58,
)


def _coerce(old, new):
    if isinstance(old, bool):
        return new.lower() in {"1", "true", "yes"}
    if isinstance(old, int):
        return int(new)
    if isinstance(old, float):
        return float(new)
    if isinstance(old, list):
        return [x for x in new.split(",") if x]
    return new


for _k, _v in list(CONFIG.items()):
    if f"HV_{_k}" in os.environ and not isinstance(_v, dict):
        CONFIG[_k] = _coerce(_v, os.environ[f"HV_{_k}"])

PATHS = dict(
    samples=f"{CONFIG['OUT_ROOT']}/samples",                 # per-holdout matrices (count stage)
    libs=f"{CONFIG['OUT_ROOT']}/libraries",                 # QC + pseudobulk for all 21 libraries
    ends=f"{CONFIG['OUT_ROOT']}/ends",
    project=f"{CONFIG['OUT_ROOT']}/projection",
    timecourse=f"{CONFIG['OUT_ROOT']}/timecourse",
    figure=f"{CONFIG['OUT_ROOT']}/figure",
)


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["holdouts"]:          # for the bash driver: one tab-separated line per hold-out
        for s, h in CONFIG["HOLDOUTS"].items():
            print("\t".join([s, h["umi_tsv"], h["bam_dedup"], h["umi_index"], h["cell_universe"]]))
    elif sys.argv[1:2] == ["get"]:
        v = CONFIG[sys.argv[2]] if sys.argv[2] in CONFIG else PATHS[sys.argv[2]]
        print(" ".join(map(str, v)) if isinstance(v, list) else v)
    else:
        import json
        print(json.dumps(dict(CONFIG=CONFIG, PATHS=PATHS), indent=1, default=str))
