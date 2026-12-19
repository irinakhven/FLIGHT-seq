"""
Long-read retinal-organoid timecourse at gene AND isoform level -- pooled hybrid splice-chain matrices.

Question: which isoforms change their usage across organoid age while the
expression of their gene stays flat?

Input (one sample group per run, LR_GROUP = std11 | std13 | std19):
  reads of the group pooled -> FlightCollapse 0.6.3 -> hybrid GENCODE v49 + FlightCollapse
  catalogue collapsed to splice chains -> per-sample UMI-corrected chain counts (all barcodes).
  prefilter_hybrid.py has already called cells (notebook QC) and written
  <GROUP_DIR>/filtered/<sample>/{counts.npz, cells.txt, isoforms.txt, reason_counts.tsv.gz}.

Design (sample-level, not pseudotime):
  1. load     per sample: chain x cell counts of the QC cells; the gene matrix is the sum of a
              gene's chains (no separate gene count matrix exists for these runs)
  2. cluster  pooled gene matrix, Harmony by sample, leiden + UMAP for display; cell types are
              the labels of hybrid_chain_std13_vs_all19_comparison.ipynb (prior gene-based std13
              annotation + kNN transfer, all19_celltype_labels.tsv.gz) by exact barcode; cells
              without a usable label get a distance-weighted kNN label in this run's Harmony space
  3. pseudobulk  per sample x unit (All_cells, each cell type, lineage groups); samples with
              test=False (BD180c_ribodepleted: same cDNA as BD180c) are embedded but not tested
  4. test     gene level : quasi-Poisson GLM  counts ~ week (offset log lib size)
              isoform    : limma-trend on the empirical logit of within-gene usage ~ week
              dispersion squeezed across features (limma-style empirical Bayes),
              leave-one-sample-out sign check, same-week noise floor
  5. report   tables, figures, summary.md
  6. sensitivity  drop / keep each middle-week sample, sample positions on the w20 -> w38 axis

Everything is set in CONFIG below. Run:   LR_GROUP=std13 python lr_isoform_timecourse.py
Stages are cached under OUT_DIR/cache; recompute one by listing it in FORCE_STAGES.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import sys
import json
import time

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from scipy import special, stats

# =============================================================================
# CONFIG
# =============================================================================
GROUP = os.environ.get("LR_GROUP", "std13")          # std11 | std13 | std19
ROOT = f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled"
GROUP_DIR = os.path.join(ROOT, GROUP)
FILTERED_DIR = os.path.join(GROUP_DIR, "filtered")     # prefilter_hybrid.py output
OUT_DIR = os.path.join(GROUP_DIR, "results")
ANNOTATION = os.path.join(ROOT, "annotation", f"{GROUP}_isoform_annotation.tsv.gz")   # build_isoform_annotation.py
# cell-type labels from hybrid_chain_std13_vs_all19_comparison.ipynb (run 19a9f8e5b8)
LABELS = (f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/fc_atlas_pipeline/"
          "hybrid_chain_std13_vs_all19_comparison/19a9f8e5b8/tables/all19_celltype_labels.tsv.gz")
LABEL_MIN_CONFIDENCE = 0.60        # kNN-transferred labels below this -> Low_confidence
LABEL_KNN_K = 31                   # as the notebook (distance-weighted vote)
LABEL_RENAME = {"Precursors": "Photoreceptor_precursors", "Progenitors": "Retinal_progenitors"}

# sample -> week, stage, batch, chemistry (samples.tsv of the pooled runs: age_week, stage,
# organoid_batch, condition). test=False: in the embedding, not in the pseudobulk tests.
ALL_SAMPLES = {
    "BD174a":              dict(week=20, stage="early", batch="LU-36", chem="STD"),
    "BD180c":              dict(week=20, stage="early", batch="LU-37", chem="STD"),
    "BD180c_ribodepleted": dict(week=20, stage="early", batch="LU-37", chem="STD + ribosomal depletion (same cDNA as BD180c)", test=False),
    "BD201c":              dict(week=21, stage="early", batch="LU-38", chem="STD"),
    "BD67":                dict(week=26, stage="intermediate", batch="LU-31", chem="2x Maxima + SEQURNA 1.5 U/ul + 1.5M betaine"),
    "BD14":                dict(week=27, stage="intermediate", batch="LU-29", chem="STD + Takara RI"),
    "BD166b":              dict(week=28, stage="intermediate", batch="LU-35", chem="STD"),
    "BD206a":              dict(week=28, stage="intermediate", batch="LU-37", chem="STD"),
    "BD207a":              dict(week=28, stage="intermediate", batch="LU-37", chem="SuperScript V"),
    "BD208a":              dict(week=28, stage="intermediate", batch="LU-37", chem="SuperScript V + 2.5% PEG"),
    "BD70":                dict(week=28, stage="intermediate", batch="LU-31", chem="std RT-PCR + SSRTIV + SEQURNA 1.0 U/ul"),
    "BD45_FS_ctrl":        dict(week=29, stage="intermediate", batch="LU-30", chem="STD + Takara RI"),
    "BD46":                dict(week=29, stage="intermediate", batch="LU-30", chem="STD"),
    "BD117c":              dict(week=31, stage="intermediate", batch="LU-33", chem="STD"),
    "BD154":               dict(week=32, stage="intermediate", batch="LU-34", chem="STD"),
    "BD132":               dict(week=38, stage="adult", batch="batch-W38-A", chem="STD"),
    "BD176c":              dict(week=38, stage="adult", batch="LU-34", chem="STD"),
    "BD178b":              dict(week=38, stage="adult", batch="LU-34", chem="STD (+2.5% PEG, by mistake instead of 5%)"),
    "BD209c":              dict(week=38, stage="adult", batch="LU-35", chem="STD"),
}
GROUP_SAMPLES = {
    "std11": ["BD174a", "BD180c", "BD201c", "BD166b", "BD206a", "BD70", "BD117c", "BD154",
              "BD132", "BD176c", "BD209c"],
    "std13": ["BD174a", "BD180c", "BD201c", "BD14", "BD166b", "BD206a", "BD45_FS_ctrl", "BD46",
              "BD117c", "BD154", "BD132", "BD176c", "BD209c"],
    "std19": list(ALL_SAMPLES),
}
SAMPLES = {s: ALL_SAMPLES[s] for s in GROUP_SAMPLES[GROUP]}
TEST_SAMPLES = [s for s in SAMPLES if SAMPLES[s].get("test", True)]

# every stage runs in order and reuses its cache when present; list here the
# stages to recompute ("load" only rebuilds samples whose cache is missing
# unless listed)
FORCE_STAGES = []

# --- cell QC: done by prefilter_hybrid.py (notebook QC); pct_mt is only reported
MAX_PCT_MT = 100

# --- clustering / annotation
N_HVG = 2000
N_PCS = 30
N_NEIGHBORS = 15
LEIDEN_RES = 1.0
USE_HARMONY = True
HARMONY_KEY = "sample"
SEED = 0
# Cell types are called per CLUSTER from the cluster-mean expression of these
# panels (each gene min-max scaled across clusters, panel = mean of its genes).
# The bd_retorg short-read panels (RHO/OPN1*-heavy) under-call mature rods and
# cones in this data, so the panels below are tuned to what the long-read gene
# matrix detects; the short-read panel call is still reported per cell
# (column cell_call_sr_panels) for comparison.
ANNOT_PANELS = {
    "Rod_photoreceptors":       ["GNAT1", "NR2E3", "NRL", "RHO", "GNGT1", "CNGB1", "PDE6G"],
    "Cone_photoreceptors":      ["ARR3", "GNAT2", "PDE6H", "GNGT2", "GUCA1C", "OPN1SW", "OPN1LW"],
    "Photoreceptor_precursors": ["NEUROD4", "NEUROD1", "CRX", "PRDM1"],   # OTX2 left out: shared with bipolars
    "Muller_glia":              ["RLBP1", "SLC1A3", "HES1", "SOX2", "SFRP2", "WIF1", "DKK3", "CLU"],
    "Retinal_progenitors":      ["HES6", "ASCL1", "DLL3", "SOX2", "PAX6", "MKI67", "TOP2A"],
    "Amacrine_cells":           ["TFAP2A", "TFAP2B", "GAD1", "GAD2", "SLC32A1", "ELAVL4"],
    "Bipolar_cells":            ["VSX1", "VSX2", "CA10", "GRIK1", "PRKCA", "TRPM1", "CABP5"],
    "Horizontal_cells":         ["ONECUT1", "ONECUT2", "LHX1"],
    "Retinal_ganglion_cells":   ["POU4F2", "POU4F1", "RBPMS", "SNCG", "NEFL"],
    "RPE_cells":                ["PMEL", "TYRP1", "MITF", "DCT", "RPE65", "BEST1"],
    "Ciliary_margin":           ["COL9A1", "WNT2B", "ZIC1", "DAPL1", "MSX1", "OTX1"],
    "Astrocyte_like":           ["PLP1", "S100B", "GFAP", "PAX2"],
    "Stressed":                 ["DDIT3", "GADD45A", "CDKN1A", "SQSTM1", "TRIB3", "ATF3"],
}
MIN_PANEL_GENES = 2
LOW_QUALITY_UMI_FRAC = 0.25        # cluster median UMI below this x global median -> Low_quality
RUN_SCRUBLET = True                # per-sample doublet scores (scanpy.pp.scrublet)
REMOVE_PREDICTED_DOUBLETS = True   # drop cells scrublet calls doublets
DOUBLET_CLUSTER_FRAC = 0.30        # cluster with more predicted doublets than this -> Doublet_like
DOUBLET_SCORE_FOLD = 1.8           # ... or cluster median scrublet score >= this x global median
DOUBLET_UMI_FOLD = 2.0             #     AND cluster median UMI >= this x global median
EXCLUDE_LABELS = ["Low_quality", "Doublet_like", "Stressed", "Low_confidence"]   # never pseudobulked
CLUSTER_LABEL_OVERRIDES = {}       # e.g. {"7": "Muller_glia"}; cluster ids change when samples change
UNKNOWN_SCORE_CUTOFF = 0.1          # short-read panel call per cell: below this -> Unknown
# short-read panels, reported for comparison only (bd_retorg/config.py)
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
LINEAGE_GROUPS = {                 # same as bd_retorg/timecourse.py
    "Photoreceptor_lineage": ["Photoreceptor_precursors", "Rod_photoreceptors",
                              "Cone_photoreceptors"],
    "Progenitor_glia": ["Retinal_progenitors", "Cycling_cells", "Muller_glia"],
    "Interneurons": ["Amacrine_cells", "Horizontal_cells", "Bipolar_cells",
                     "Retinal_ganglion_cells"],
}

# --- pseudobulk units
MIN_CELLS_PER_PB = 30              # a sample enters a unit only with this many cells
MIN_SAMPLES_PER_UNIT = max(5, int(np.ceil(0.6 * len(TEST_SAMPLES))))   # 60% of the tested samples
MIN_WEEKS_PER_UNIT = 3

# --- feature filters
GENE_MIN_COUNT = 10                # in >= GENE_MIN_FRAC_SAMPLES of the unit's samples
GENE_MIN_FRAC_SAMPLES = 0.5
ISO_MIN_COUNT = 10                 # in >= ISO_MIN_FRAC_SAMPLES of the unit's samples
ISO_MIN_FRAC_SAMPLES = 0.5
ISO_MIN_MEAN_USAGE = 0.05          # mean within-gene usage across samples
DTU_MIN_GENE_TOTAL = 20            # gene isoform-sum required in EVERY sample of the unit

# --- model
WEEK_SCALE = 10.0                  # slope reported per 10 weeks
WEEK_REF = (20, 38)                # effect sizes are fitted differences between these weeks
ISO_PSEUDO = 0.5                   # empirical-logit offset: log((y+a)/(n-y+a))
DISPERSION_FLOOR = 1.0             # quasi-Poisson dispersion never below Poisson

# --- calls
FDR_ISO = 0.10
MIN_DELTA_USAGE = 0.10             # |fitted usage(w38) - usage(w20)|
GENE_FLAT_MIN_FDR = 0.10           # gene counts as flat when FDR above this ...
GENE_FLAT_MAX_ABS_LFC = 0.585      # ... and |fitted log2FC w20->w38| below this (1.5x)
GENE_CHANGE_FDR = 0.10
GENE_CHANGE_MIN_ABS_LFC = 0.585
# exploratory tier, for when n samples is too small for FDR control to call anything:
# nominal p, effect size, same sign in every leave-one-sample-out fit, and a fitted
# w20->w38 change larger than CAND_MIN_SNR x the difference between same-week samples
CAND_P = 0.01
CAND_MIN_SNR = 2.0
# bestmatch diagnostics (reported, never used to filter). The reason-count tables give,
# per sample and transcript, how many reads came from the fb_bestmatch tier. From them:
#  - bm_frac_<sample> and bestmatch_rho_week: does an isoform's bestmatch share drift with week?
#  - a whole-sample (all barcodes) usage test on the NON-bestmatch reads only; every isoform
#    gets struct_* columns and struct_replicates = same direction there with p <= STRUCT_P
BESTMATCH_DOMINATED = 0.5
STRUCT_P = 0.05

# --- sensitivity to the middle-week samples (stage 6)
# "middle" = any sample whose week is neither the first nor the last week present
RUN_SENSITIVITY = True            # drop / keep each middle-week sample (BD70, BD117c, BD154)
SENS_DESIGNS = ["drop_one_middle", "drop_one_end", "keep_one_middle"]   # drop_one_end: each w20 / w38 sample
SENS_KEEP_ONE_MIN_SAMPLES = 5      # ends (2x w20 + 2x w38) + one middle sample
SENS_WRITE_UNIT_TABLES = False     # full per-unit tables for every run (large)
AXIS_MIN_GENE_LFC = 1.0            # features used for the w20->w38 axis projection
AXIS_MIN_DUSAGE = 0.10

# --- report
N_TOP_PLOTS = 16
UNITS_FOR_PLOTS = None             # None = every tested unit

# =============================================================================
# helpers
# =============================================================================
CACHE = os.path.join(OUT_DIR, "cache")
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:7.1f}s] {msg}", flush=True)


def _stage_done(name, *paths):
    if name in FORCE_STAGES:
        return False
    return all(os.path.exists(p) for p in paths)


def sample_paths(s):
    d = os.path.join(FILTERED_DIR, s)
    return dict(counts=os.path.join(d, "counts.npz"), cells=os.path.join(d, "cells.txt"),
                isoforms=os.path.join(d, "isoforms.txt"), reason_raw=os.path.join(d, "reason_counts.tsv.gz"),
                qc=os.path.join(d, "qc.json"),
                # read by lr_trajectories.py / build_lr_page.py as in the GENCODE runs
                iso_meta=ANNOTATION,
                iso_reason=os.path.join(CACHE, f"{s}_reason_partial.tsv.gz"))


def available_samples():
    keep = []
    for s in SAMPLES:
        p = sample_paths(s)
        missing = [k for k in ("counts", "cells", "isoforms") if not os.path.exists(p[k])]
        if missing:
            log(f"  ! {s}: skipped, missing {', '.join(missing)}")
        else:
            keep.append(s)
    if not os.path.exists(ANNOTATION):
        raise FileNotFoundError(f"{ANNOTATION}: run build_isoform_annotation.py first")
    return keep


def read_lines(path):
    with open(path) as fh:
        return [l.rstrip("\n") for l in fh if l.strip()]


_ANNOT = None


def annotation():
    """chain id -> name, gene, type ... (build_isoform_annotation.py)."""
    global _ANNOT
    if _ANNOT is None:
        _ANNOT = pd.read_csv(ANNOTATION, sep="\t", low_memory=False).set_index("transcript_id")
    return _ANNOT


PARTIAL_TIERS = ["ism_suffix", "fb_3p_trunc", "fb_internal", "fb_mono_in_exon", "fb_nic", "fb_nnc",
                 "fb_exonic", "fb_bestmatch"]


# =============================================================================
# stage 1: load (cells were called by prefilter_hybrid.py)
# =============================================================================
def stage_load(samples):
    import anndata as ad
    os.makedirs(CACHE, exist_ok=True)
    A = annotation()
    rows = []
    for s in samples:
        fg = os.path.join(CACHE, f"{s}_gene.h5ad")
        fi = os.path.join(CACHE, f"{s}_iso.h5ad")
        p = sample_paths(s)
        if _stage_done("load", fg, fi, p["iso_reason"]):
            a = ad.read_h5ad(fg, backed="r")
            rows.append(dict(a.uns["qc"]))
            log(f"  {s}: cached ({a.n_obs} cells)")
            continue
        I = sp.load_npz(p["counts"]).tocsr().astype(np.float32)            # cells x chains
        cells = read_lines(p["cells"])
        iso_ids = np.array(read_lines(p["isoforms"]))
        assert I.shape == (len(cells), len(iso_ids)), f"{s}: count matrix shape mismatch"
        gene = A["associated_gene"].reindex(iso_ids).fillna("").astype(str).to_numpy()
        gene = np.where(gene == "", np.char.add("unannotated:", iso_ids.astype(str)), gene)
        codes, genes = pd.factorize(gene)
        Gm = sp.csr_matrix((np.ones(len(codes), np.float32), (np.arange(len(codes)), codes)),
                           shape=(len(codes), len(genes)))
        G = (I @ Gm).tocsr()                                               # cells x genes
        tot = np.asarray(G.sum(1)).ravel()
        ng = np.asarray((G > 0).sum(1)).ravel()
        mt = np.array([g.startswith("MT-") for g in genes])
        pct_mt = 100 * np.asarray(G[:, mt].sum(1)).ravel() / np.maximum(tot, 1)
        obs = pd.DataFrame(dict(sample=s, barcode=cells, total_counts=tot, n_genes=ng, pct_mt=pct_mt,
                                iso_counts=np.asarray(I.sum(1)).ravel(),
                                n_isoforms=np.diff(I.indptr)))
        obs.index = [f"{s}:{c}" for c in cells]
        q = json.load(open(p["qc"])) if os.path.exists(p["qc"]) else {}
        qc = dict(sample=s, week=SAMPLES[s]["week"], stage=SAMPLES[s]["stage"], batch=SAMPLES[s]["batch"],
                  chem=SAMPLES[s]["chem"], test=bool(SAMPLES[s].get("test", True)),
                  barcodes=int(q.get("raw_barcodes", len(cells))), cells=len(cells),
                  median_gene_umi=float(np.median(tot)), median_genes=float(np.median(ng)),
                  median_iso_umi=float(np.median(obs.iso_counts)),
                  median_isoforms=float(np.median(obs.n_isoforms)),
                  median_pct_mt=float(np.median(pct_mt)),
                  frac_umis_in_cells=float(q["umis_in_qc_cells"] / q["umis_all_barcodes"]) if q else np.nan)
        ag = ad.AnnData(G, obs=obs, var=pd.DataFrame(index=pd.Index(genes, name="gene")))
        ag.uns["qc"] = qc
        ag.write_h5ad(fg, compression="gzip")
        ai = ad.AnnData(I, obs=obs[["sample", "barcode"]].copy(),
                        var=pd.DataFrame(index=pd.Index(iso_ids, name="transcript_id")))
        ai.write_h5ad(fi, compression="gzip")
        # assignment tiers per chain (all barcodes): "partial" = every non-FSM, non-monoexon tier
        if os.path.exists(p["reason_raw"]):
            r = pd.read_csv(p["reason_raw"], sep="\t", index_col=0)
            part = r[[c for c in PARTIAL_TIERS if c in r.columns]].sum(1)
            pd.DataFrame(dict(fsm_exact=r.get("fsm_exact", 0), monoexon=r.get("monoexon", 0),
                              fb_bestmatch=part, total=r["total"]),
                         index=r.index.rename("transcript_id")).to_csv(p["iso_reason"], sep="\t",
                                                                      compression="gzip")
        rows.append(qc)
        log(f"  {s}: {qc['cells']} cells of {qc['barcodes']} barcodes, median "
            f"{qc['median_gene_umi']:.0f} UMI / {qc['median_genes']:.0f} genes / {qc['median_isoforms']:.0f} chains")
    qc = pd.DataFrame(rows)
    qc.to_csv(os.path.join(OUT_DIR, "qc_per_sample.csv"), index=False)
    return qc


# =============================================================================
# stage 2: pooled embedding + notebook cell-type labels
# =============================================================================
def _knn_vote(ref, ref_lab, query, classes, k):
    from sklearn.neighbors import NearestNeighbors
    k = min(k, len(ref))
    nn = NearestNeighbors(n_neighbors=k).fit(ref)
    dist, nb = nn.kneighbors(query)
    code = classes.get_indexer(ref_lab)[nb]
    w = 1.0 / (dist + 1e-3)
    votes = np.zeros((len(query), len(classes)), np.float32)
    np.add.at(votes, (np.repeat(np.arange(len(query)), k), code.ravel()), w.ravel())
    best = votes.argmax(1)
    return classes[best].to_numpy(), votes[np.arange(len(votes)), best] / np.maximum(votes.sum(1), 1e-9)


def stage_cluster(samples):
    import anndata as ad
    import scanpy as sc
    f_obs = os.path.join(OUT_DIR, "cells.csv.gz")
    if _stage_done("cluster", f_obs):
        log("  cached")
        return pd.read_csv(f_obs, index_col=0)
    adatas = [ad.read_h5ad(os.path.join(CACHE, f"{s}_gene.h5ad")) for s in samples]
    for a in adatas:
        a.uns = {}
    A = ad.concat(adatas, join="outer", fill_value=0)
    del adatas
    A.obs["week"] = A.obs["sample"].map(lambda s: SAMPLES[s]["week"]).astype(int)
    log(f"  pooled: {A.n_obs} cells x {A.n_vars} genes")
    sc.pp.filter_genes(A, min_cells=10)
    sc.pp.normalize_total(A, target_sum=1e4)
    sc.pp.log1p(A)
    sc.pp.highly_variable_genes(A, n_top_genes=N_HVG, batch_key="sample", flavor="seurat")
    sc.pp.pca(A, n_comps=N_PCS, mask_var="highly_variable", random_state=SEED)
    rep = "X_pca"
    if USE_HARMONY:
        import harmonypy
        ho = harmonypy.run_harmony(A.obsm["X_pca"], A.obs, HARMONY_KEY, random_state=SEED, verbose=False)
        Z = np.asarray(ho.Z_corr)
        A.obsm["X_pca_harmony"] = Z.T if Z.shape[0] != A.n_obs else Z
        rep = "X_pca_harmony"
    sc.pp.neighbors(A, n_neighbors=N_NEIGHBORS, use_rep=rep, random_state=SEED)
    sc.tl.leiden(A, resolution=LEIDEN_RES, key_added="cluster", random_state=SEED,
                 flavor="igraph", n_iterations=2, directed=False)
    sc.tl.umap(A, random_state=SEED)

    # --- doublets, per sample on raw gene counts (cached matrices, so the pooled object stays small)
    A.obs["doublet_score"] = 0.0
    A.obs["predicted_doublet"] = False
    if RUN_SCRUBLET:
        for s in samples:
            try:
                B = ad.read_h5ad(os.path.join(CACHE, f"{s}_gene.h5ad"))
                sc.pp.scrublet(B, random_state=SEED)
                A.obs.loc[B.obs_names, "doublet_score"] = B.obs["doublet_score"].values
                A.obs.loc[B.obs_names, "predicted_doublet"] = B.obs["predicted_doublet"].fillna(False).astype(bool).values
                del B
            except Exception as e:
                log(f"  ! scrublet failed for {s} ({e})")

    # --- labels: exact barcode from the notebook, kNN in this Harmony space for the rest
    lab = pd.read_csv(LABELS, sep="\t", index_col=0)
    lab["outlier_cell_type"] = lab["outlier_cell_type"].replace(LABEL_RENAME)
    lab = lab.reindex(A.obs_names)
    ok = lab["outlier_cell_type"].notna() & ((lab["outlier_annotation_source"] == "exact_reference") |
                                             (lab["outlier_annotation_confidence"] >= LABEL_MIN_CONFIDENCE))
    ct = lab["outlier_cell_type"].where(ok)
    conf = lab["outlier_annotation_confidence"].where(ok)
    source = np.where(lab["outlier_annotation_source"] == "exact_reference", "notebook_exact",
                      np.where(ok, "notebook_knn", ""))
    Z = np.asarray(A.obsm[rep], np.float32)
    ref = np.flatnonzero(ok.values)
    query = np.flatnonzero(~ok.values)
    if len(query):
        classes = pd.Index(ct.iloc[ref].value_counts().index)
        pl, pc = _knn_vote(Z[ref], ct.iloc[ref].values, Z[query], classes, LABEL_KNN_K)
        ct.iloc[query] = np.where(pc >= LABEL_MIN_CONFIDENCE, pl, "Low_confidence")
        conf.iloc[query] = pc
        source[query] = "knn_here"
    A.obs["cell_type_notebook"] = lab["outlier_cell_type"].fillna("").values
    A.obs["label_source"] = source
    A.obs["label_confidence"] = conf.values.astype(float)
    A.obs["cell_type"] = ct.values
    if REMOVE_PREDICTED_DOUBLETS:
        A.obs.loc[A.obs.predicted_doublet.values, "cell_type"] = "Doublet_like"
    log("  labels: " + ", ".join(f"{k} {v}" for k, v in pd.Series(source).value_counts().items()) +
        f"; doublets {int(A.obs.predicted_doublet.sum())}")

    # cluster x label table (record only)
    cl = A.obs["cluster"].astype(str)
    ct_tab = pd.crosstab(cl, A.obs["cell_type"])
    ct_tab.insert(0, "label", ct_tab.idxmax(1))
    ct_tab.insert(1, "n_cells", ct_tab.drop(columns="label").sum(1))
    ct_tab = ct_tab.join(pd.crosstab(cl, A.obs["sample"]).add_prefix("n_"))
    ct_tab.index.name = "cluster"
    ct_tab.to_csv(os.path.join(OUT_DIR, "clusters_annotation.csv"))

    obs = A.obs[["sample", "barcode", "week", "total_counts", "n_genes", "pct_mt",
                 "iso_counts", "n_isoforms", "doublet_score", "predicted_doublet", "cluster",
                 "cell_type_notebook", "label_source", "label_confidence", "cell_type"]].copy()
    obs["cell_call_sr_panels"] = obs["cell_type"]          # kept for downstream column compatibility
    obs["umap1"] = A.obsm["X_umap"][:, 0]
    obs["umap2"] = A.obsm["X_umap"][:, 1]
    obs.to_csv(f_obs, compression="gzip")
    comp = pd.crosstab(obs["sample"], obs["cell_type"])
    comp.to_csv(os.path.join(OUT_DIR, "composition_counts.csv"))
    (comp.div(comp.sum(1), axis=0).round(4)).to_csv(os.path.join(OUT_DIR, "composition_fraction.csv"))
    try:
        import matplotlib
        matplotlib.use("Agg")
        avail = set(A.var_names)
        panel = {k: [g for g in v if g in avail] for k, v in ANNOT_PANELS.items()}
        panel = {k: v for k, v in panel.items() if len(v) >= MIN_PANEL_GENES}
        B = A[~A.obs.cell_type.isin(EXCLUDE_LABELS)]
        dp = sc.pl.dotplot(B, panel, groupby="cell_type", show=False, return_fig=True, standard_scale="var")
        dp.savefig(os.path.join(OUT_DIR, "fig_celltype_marker_dotplot.png"), dpi=130, bbox_inches="tight")
    except Exception as e:  # plotting must never kill the run
        log(f"  ! dotplot failed: {e}")
    np.save(os.path.join(CACHE, "pooled_harmony_pca.npy"), Z)
    pd.Series(A.obs_names).to_csv(os.path.join(CACHE, "pooled_harmony_pca_cells.csv.gz"), index=False)
    log(f"  {A.obs.cluster.nunique()} clusters; {A.obs.cell_type.nunique()} labels")
    return obs


# =============================================================================
# stage 3: pseudobulk
# =============================================================================
def unit_definitions(obs):
    types = sorted(t for t in obs.cell_type.unique() if t not in EXCLUDE_LABELS)
    units = {"All_cells": types}
    for t in types:
        units[t] = [t]
    for g, members in LINEAGE_GROUPS.items():
        present = [m for m in members if m in types]
        if len(present) > 1:
            units[g] = present
    return units


def load_isoform_annotation(samples):
    keep = ["transcript_name", "associated_gene", "gene_id", "transcript_type", "length", "exons",
            "mane_select", "ensembl_canonical", "basic", "tsl", "source", "structural_category"]
    meta = annotation()[keep].copy()
    t = load_reason_tables(samples)
    if t is not None:
        tot, part = t
        meta["frac_bestmatch_all_samples"] = (part.sum(0) / tot.sum(0).replace(0, np.nan)).reindex(meta.index)
    return meta


def load_reason_tables(samples):
    """samples x chains: total reads and partial-chain reads (ISM / 3'-truncated / internal tiers;
    kept under the old column name fb_bestmatch so the downstream tables read the same)."""
    tot, bm = {}, {}
    for s in samples:
        p = sample_paths(s)["iso_reason"]
        if not os.path.exists(p):
            return None
        r = pd.read_csv(p, sep="\t", index_col=0)
        tot[s] = r["total"]
        bm[s] = r["fb_bestmatch"]
    return pd.DataFrame(tot).T.fillna(0), pd.DataFrame(bm).T.fillna(0)


def structural_check(samples, weeks, meta):
    """Whole-sample usage test on non-bestmatch reads, per transcript."""
    t = load_reason_tables(samples)
    if t is None:
        return None, None
    tot, bm = t
    tot, bm = tot.loc[samples], bm.loc[samples]
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = bm / tot.replace(0, np.nan)
    struct = (tot - bm).clip(lower=0)
    d, _ = isoform_level(struct, meta, weeks, samples)
    d = d.set_index("transcript_id")[["delta_usage_w20_w38", "p", "mean_usage"]]
    d.columns = ["struct_delta_usage", "struct_p", "struct_mean_usage"]
    return d, frac


def stage_pseudobulk(samples, obs):
    import anndata as ad
    f = os.path.join(CACHE, "pseudobulk.pkl")
    if _stage_done("pseudobulk", f):
        log("  cached")
        return pd.read_pickle(f)
    units = unit_definitions(obs)
    gene_pb, iso_pb, ncell = {u: {} for u in units}, {u: {} for u in units}, {}
    for s in samples:
        ag = ad.read_h5ad(os.path.join(CACHE, f"{s}_gene.h5ad"))
        ai = ad.read_h5ad(os.path.join(CACHE, f"{s}_iso.h5ad"))
        o = obs.loc[ag.obs_names]
        for u, members in units.items():
            m = o.cell_type.isin(members).values
            ncell[(u, s)] = int(m.sum())
            if m.sum() == 0:
                continue
            gene_pb[u][s] = pd.Series(np.asarray(ag.X[m].sum(0)).ravel(), index=ag.var_names)
            iso_pb[u][s] = pd.Series(np.asarray(ai.X[m].sum(0)).ravel(), index=ai.var_names)
        log(f"  {s}: pseudobulked into {len(units)} units")
    out = dict(units=units, ncell=pd.Series(ncell).unstack(fill_value=0),
               gene={u: pd.DataFrame(d).T.fillna(0) for u, d in gene_pb.items() if d},
               iso={u: pd.DataFrame(d).T.fillna(0) for u, d in iso_pb.items() if d},
               meta=load_isoform_annotation(samples))
    out["ncell"].to_csv(os.path.join(OUT_DIR, "pseudobulk_cells_per_unit.csv"))
    pd.to_pickle(out, f)
    return out


# =============================================================================
# statistics: batched quasi-GLMs with empirical-Bayes dispersion
# =============================================================================
def _batched_irls(Y, X, family, M=None, offset=None, n_iter=50, tol=1e-8):
    """Y: samples x features. X: samples x p. Returns beta (f,p), XtWX^-1 (f,p,p), fitted mean."""
    s, f = Y.shape
    p = X.shape[1]
    if family == "binomial":
        prop = np.clip(Y / np.maximum(M, 1e-12), 1e-4, 1 - 1e-4)
        eta = special.logit(prop)
    else:
        eta = np.log(np.maximum(Y, 0.5)) - offset
    beta = np.zeros((f, p))
    ridge = 1e-8 * np.eye(p)
    for _ in range(n_iter):
        if family == "binomial":
            mu_p = np.clip(special.expit(eta), 1e-10, 1 - 1e-10)
            W = M * mu_p * (1 - mu_p)
            z = eta + np.where(M > 0, (Y / np.maximum(M, 1e-12) - mu_p) / (mu_p * (1 - mu_p)), 0)
        else:
            mu = np.exp(eta + offset)
            W = mu
            z = eta + (Y - mu) / mu
        XtWX = np.einsum("sp,sf,sq->fpq", X, W, X) + ridge
        XtWz = np.einsum("sp,sf->fp", X, W * z)
        new = np.linalg.solve(XtWX, XtWz[..., None])[..., 0]
        delta = np.max(np.abs(new - beta)) if f else 0
        beta = new
        eta = X @ beta.T
        if delta < tol:
            break
    if family == "binomial":
        mu_p = np.clip(special.expit(eta), 1e-10, 1 - 1e-10)
        W = M * mu_p * (1 - mu_p)
        fitted = mu_p
        pear = np.where(W > 0, (Y - M * mu_p) ** 2 / np.maximum(W, 1e-12), 0)
    else:
        mu = np.exp(eta + offset)
        W = mu
        fitted = mu
        pear = (Y - mu) ** 2 / mu
    XtWX = np.einsum("sp,sf,sq->fpq", X, W, X) + ridge
    cov = np.linalg.inv(XtWX)
    return beta, cov, fitted, pear.sum(0)


def _trigamma_inverse(x):
    y = 0.5 + 1.0 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y = y + dif
        if np.max(-dif / y) < 1e-8:
            break
    return y


def squeeze_var(var, df, covariate=None, degree=3):
    """limma fitFDist + squeezeVar. With a covariate the prior variance follows a
    polynomial trend in it (limma's trended prior; here log mean count), so
    high- and low-count features are not shrunk toward one common value.
    Returns posterior var, prior df, prior var (per feature)."""
    x = np.asarray(var, float)
    ok = np.isfinite(x) & (x > 0)
    e = np.log(np.where(ok, x, 1.0)) - special.digamma(df / 2) + np.log(df / 2)
    if covariate is not None and ok.sum() > 50:
        c = np.asarray(covariate, float)
        coef = np.polyfit(c[ok], e[ok], degree)
        emean = np.polyval(coef, c)
    else:
        emean = np.full_like(e, e[ok].mean())
    resid = (e - emean)[ok]
    evar = np.sum(resid ** 2) / max(ok.sum() - 1, 1) - special.polygamma(1, df / 2)
    if evar > 0:
        d0 = 2 * _trigamma_inverse(evar)
        s0 = np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2))
        post = (d0 * s0 + df * x) / (d0 + df)
    else:
        d0, s0 = np.inf, np.exp(emean)
        post = s0.copy()
    return post, d0, s0


def empirical_logit(Y, M):
    return np.log((Y + ISO_PSEUDO) / (M - Y + ISO_PSEUDO))


def quasi_glm_test(Y, week, family, M=None, lib=None):
    """Slope-on-week test for every column of Y (samples x features).

    family="poisson"  : gene counts, quasi-Poisson GLM with offset log(lib size),
                        Pearson dispersion squeezed toward a trend in log mean count.
    family="binomial" : isoform usage. limma-trend on the empirical logit
                        log((y+a)/(n-y+a)): OLS on week, residual variance squeezed
                        toward a trend in log mean gene total. Chosen over a
                        quasi-binomial GLM because between-sample overdispersion of
                        usage scales with n^2, not n; in simulation (test_glm.py) the
                        quasi-binomial ran ~1.1-1.2x over its nominal FDR, this did not.
    """
    Y = np.asarray(Y, float)
    week = np.asarray(week, float)
    wc = (week - week.mean()) / WEEK_SCALE
    X = np.column_stack([np.ones_like(wc), wc])
    df_res = X.shape[0] - X.shape[1]
    if family == "binomial":
        M = np.asarray(M, float)
        y = empirical_logit(Y, M)
        XtX_inv = np.linalg.inv(X.T @ X)
        B = XtX_inv @ X.T @ y                                  # p x F
        res = y - X @ B
        phi = (res ** 2).sum(0) / df_res
        post, d0, s0 = squeeze_var(np.maximum(phi, 1e-12), df_res,
                                   covariate=np.log(M.mean(0) + 1))
        se = np.sqrt(post * XtX_inv[1, 1])
        beta0, slope = B[0], B[1]
    else:
        off = np.log(np.asarray(lib, float))[:, None] * np.ones((1, Y.shape[1]))
        beta, cov, fitted, pear = _batched_irls(Y, X, "poisson", offset=off)
        phi = pear / df_res
        post, d0, s0 = squeeze_var(np.maximum(phi, 1e-8), df_res,
                                   covariate=np.log(np.mean(Y, 0) + 1))
        post = np.maximum(post, DISPERSION_FLOOR)
        se = np.sqrt(post * cov[:, 1, 1])
        beta0, slope = beta[:, 0], beta[:, 1]
    t = slope / se
    df_tot = df_res + (d0 if np.isfinite(d0) else 1e6)
    pval = 2 * stats.t.sf(np.abs(t), df_tot)
    return dict(beta0=beta0, slope=slope, se=se, t=t, p=pval, phi_raw=phi,
                phi_post=post, prior_df=d0, week_mean=float(week.mean()))


def loo_slopes(Y, week, family, M=None, lib=None):
    """Slope with each sample left out in turn -> (features x samples)."""
    Y = np.asarray(Y, float)
    week = np.asarray(week, float)
    out = []
    for k in range(len(week)):
        keep = np.arange(len(week)) != k
        if len(np.unique(week[keep])) < 2:
            out.append(np.full(Y.shape[1], np.nan))
            continue
        wc = (week[keep] - week[keep].mean()) / WEEK_SCALE
        X = np.column_stack([np.ones_like(wc), wc])
        if family == "binomial":
            y = empirical_logit(Y[keep], np.asarray(M, float)[keep])
            b = np.linalg.lstsq(X, y, rcond=None)[0].T
        else:
            off = np.log(np.asarray(lib, float)[keep])[:, None] * np.ones((1, Y.shape[1]))
            b, *_ = _batched_irls(Y[keep], X, "poisson", offset=off)
        out.append(b[:, 1])
    return np.column_stack(out)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def spearman_cols(V, week):
    rv = stats.rankdata(V, axis=0)
    rw = stats.rankdata(week)
    rv = rv - rv.mean(0)
    rw = rw - rw.mean()
    den = np.sqrt((rv ** 2).sum(0) * (rw ** 2).sum())
    with np.errstate(invalid="ignore", divide="ignore"):
        return (rv * rw[:, None]).sum(0) / den


def same_week_noise(V, week):
    """Mean |difference| between samples sharing a week (NaN when none do)."""
    week = np.asarray(week)
    diffs = []
    for w in np.unique(week):
        idx = np.flatnonzero(week == w)
        for a in range(len(idx)):
            for b in range(a + 1, len(idx)):
                diffs.append(np.abs(V[idx[a]] - V[idx[b]]))
    return np.mean(diffs, axis=0) if diffs else np.full(V.shape[1], np.nan)


# =============================================================================
# stage 4: tests
# =============================================================================
def gene_level(counts, week, samples, label):
    lib = counts.sum(1).values
    ok = ((counts >= GENE_MIN_COUNT).sum(0) >= np.ceil(GENE_MIN_FRAC_SAMPLES * len(samples))).values
    C = counts.loc[:, ok]
    r = quasi_glm_test(C.values, week, "poisson", lib=lib)
    lcpm = np.log2(C.values / lib[:, None] * 1e6 + 1)
    span = (WEEK_REF[1] - WEEK_REF[0]) / WEEK_SCALE
    loo = loo_slopes(C.values, week, "poisson", lib=lib)
    sign = np.sign(r["slope"])[:, None]
    df = pd.DataFrame(dict(
        gene=C.columns, mean_cpm=(C.values / lib[:, None] * 1e6).mean(0),
        log2fc_w20_w38=r["slope"] * span / np.log(2),
        slope_log2_per10wk=r["slope"] / np.log(2), t=r["t"], p=r["p"],
        fdr=bh(r["p"]), rho_week=spearman_cols(lcpm, week),
        dispersion=r["phi_post"],
        loo_sign_consistent=np.all(np.sign(loo) == sign, axis=1),
        loo_min_abs_log2fc=np.nanmin(np.abs(loo), axis=1) * span / np.log(2),
        same_week_noise_log2cpm=same_week_noise(lcpm, week),
    ))
    for k, s in enumerate(samples):
        df[f"log2cpm_{s}"] = lcpm[k]
    df["level"] = label
    return df.set_index("gene")


def isoform_level(iso, meta, week, samples):
    iso = iso.loc[:, iso.columns.isin(meta.index)]
    gene_of = meta.loc[iso.columns, "associated_gene"].astype(str)
    gsum = iso.T.groupby(gene_of.values).sum().T                     # samples x genes
    M = gsum.loc[:, gene_of.values].values                            # aligned to isoforms
    Y = iso.values
    with np.errstate(invalid="ignore", divide="ignore"):
        U = np.where(M > 0, Y / M, np.nan)
    n = len(samples)
    ok = ((Y >= ISO_MIN_COUNT).sum(0) >= np.ceil(ISO_MIN_FRAC_SAMPLES * n))
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            mu_use = np.nanmean(U, 0)
    ok &= np.nan_to_num(mu_use) >= ISO_MIN_MEAN_USAGE
    ok &= (M >= DTU_MIN_GENE_TOTAL).all(0)
    # genes with >= 2 isoforms passing
    g_ok = pd.Series(ok).groupby(gene_of.values).transform("sum").values >= 2
    ok &= g_ok
    Y, M, U = Y[:, ok], M[:, ok], U[:, ok]
    cols = iso.columns[ok]
    r = quasi_glm_test(Y, week, "binomial", M=M)
    x0 = (WEEK_REF[0] - r["week_mean"]) / WEEK_SCALE
    x1 = (WEEK_REF[1] - r["week_mean"]) / WEEK_SCALE
    u0 = special.expit(r["beta0"] + r["slope"] * x0)
    u1 = special.expit(r["beta0"] + r["slope"] * x1)
    loo = loo_slopes(Y, week, "binomial", M=M)
    sign = np.sign(r["slope"])[:, None]
    m = meta.loc[cols]
    df = pd.DataFrame(dict(
        transcript_id=cols, transcript_name=m.transcript_name.values,
        gene=m.associated_gene.values, transcript_type=m.transcript_type.values,
        mane_select=m.mane_select.values, exons=m.exons.values, length=m.length.values,
        frac_bestmatch=m.get("frac_bestmatch_all_samples", pd.Series(np.nan, index=m.index)).values,
        mean_usage=U.mean(0), usage_w20_fit=u0, usage_w38_fit=u1,
        delta_usage_w20_w38=u1 - u0, logit_slope_per10wk=r["slope"], t=r["t"], p=r["p"],
        rho_week=spearman_cols(U, week), dispersion=r["phi_post"],
        loo_sign_consistent=np.all(np.sign(loo) == sign, axis=1),
        same_week_noise_usage=same_week_noise(U, week),
        mean_count=Y.mean(0), min_gene_total=M.min(0),
    ))
    df["fdr"] = bh(df.p.values)
    for k, s in enumerate(samples):
        df[f"usage_{s}"] = U[k]
    for k, s in enumerate(samples):
        df[f"count_{s}"] = Y[k]
    return df, gsum


def gene_status(row_fdr, row_lfc):
    if pd.isna(row_fdr):
        return "not_tested"
    if row_fdr > GENE_FLAT_MIN_FDR and abs(row_lfc) < GENE_FLAT_MAX_ABS_LFC:
        return "flat"
    if row_fdr <= GENE_CHANGE_FDR and abs(row_lfc) >= GENE_CHANGE_MIN_ABS_LFC:
        return "changing"
    return "ambiguous"


def stage_test(pb, include=None, out_dir=None, min_samples=None, write_units=True,
               struct_cache=None, keep_tables=False):
    """Run the gene + isoform tests for every unit.
    include: restrict to these samples (sensitivity runs); out_dir: where to write."""
    out_dir = out_dir or OUT_DIR
    min_samples = min_samples or MIN_SAMPLES_PER_UNIT
    tdir = os.path.join(out_dir, "units")
    os.makedirs(tdir, exist_ok=True)
    summ = []
    all_hits = []
    tables = {}
    ncell = pb["ncell"]
    struct_cache = {} if struct_cache is None else struct_cache
    for u in pb["units"]:
        if u not in pb["gene"]:
            continue
        samples = [s for s in ncell.columns if ncell.loc[u, s] >= MIN_CELLS_PER_PB]
        samples = [s for s in samples if s in pb["gene"][u].index and s in pb["iso"][u].index]
        if include is not None:
            samples = [s for s in samples if s in include]
        weeks = np.array([SAMPLES[s]["week"] for s in samples], float)
        if len(samples) < min_samples or len(np.unique(weeks)) < MIN_WEEKS_PER_UNIT:
            log(f"  {u}: skipped ({len(samples)} samples, {len(np.unique(weeks))} weeks)")
            summ.append(dict(unit=u, tested=False, samples=",".join(samples)))
            continue
        order = np.argsort(weeks, kind="stable")
        samples = [samples[i] for i in order]
        weeks = weeks[order]
        g = gene_level(pb["gene"][u].loc[samples], weeks, samples, "gene_matrix")
        dtu, gsum = isoform_level(pb["iso"][u].loc[samples], pb["meta"], weeks, samples)
        gi = gene_level(gsum, weeks, samples, "isoform_sum")

        # bestmatch diagnostics (reported only)
        key = tuple(samples)
        if key not in struct_cache:
            struct_cache[key] = structural_check(samples, weeks, pb["meta"])
        st, bmf = struct_cache[key]
        dtu["bestmatch_dominated"] = dtu.frac_bestmatch > BESTMATCH_DOMINATED
        if bmf is not None:
            B = bmf.reindex(columns=dtu.transcript_id).values
            for k, s_ in enumerate(samples):
                dtu[f"bm_frac_{s_}"] = B[k]
            dtu["bestmatch_rho_week"] = spearman_cols(np.nan_to_num(B, nan=0.0), weeks)
        if st is not None:
            dtu = dtu.join(st, on="transcript_id")
            dtu["struct_replicates"] = ((np.sign(dtu.struct_delta_usage) == np.sign(dtu.delta_usage_w20_w38))
                                        & (dtu.struct_p <= STRUCT_P))

        # gene status from the gene matrix (primary) and from the isoform sum (check)
        dtu["gene_log2fc"] = g.log2fc_w20_w38.reindex(dtu.gene).values
        dtu["gene_fdr"] = g.fdr.reindex(dtu.gene).values
        dtu["gene_rho_week"] = g.rho_week.reindex(dtu.gene).values
        dtu["gene_isosum_log2fc"] = gi.log2fc_w20_w38.reindex(dtu.gene).values
        dtu["gene_isosum_fdr"] = gi.fdr.reindex(dtu.gene).values
        dtu["gene_status"] = [gene_status(f, l) for f, l in zip(dtu.gene_fdr, dtu.gene_log2fc)]
        dtu["gene_status_isosum"] = [gene_status(f, l) for f, l in
                                     zip(dtu.gene_isosum_fdr, dtu.gene_isosum_log2fc)]
        dtu = dtu.reset_index(drop=True)
        big = dtu.delta_usage_w20_w38.abs() >= MIN_DELTA_USAGE
        sig = (dtu.fdr <= FDR_ISO) & big
        with np.errstate(invalid="ignore", divide="ignore"):
            dtu["snr_vs_same_week"] = dtu.delta_usage_w20_w38.abs() / dtu.same_week_noise_usage
        cand = (~sig) & (dtu.p <= CAND_P) & big & dtu.loo_sign_consistent & \
               (dtu.snr_vs_same_week.fillna(np.inf) >= CAND_MIN_SNR)
        dtu["dtu_sig"] = sig
        dtu["tier"] = np.select([sig, cand], ["fdr", "candidate"], "ns")
        moving = dtu.tier != "ns"
        dtu["class"] = np.select(
            [moving & (dtu.gene_status == "flat"), moving & (dtu.gene_status == "changing"), moving],
            ["usage_only", "usage_and_gene", "usage_gene_unclear"], "ns")
        # switches: a gene with >=1 moving isoform up and >=1 down
        sgn = dtu[moving].groupby("gene").delta_usage_w20_w38.agg(
            lambda x: bool((x > 0).any() and (x < 0).any()))
        dtu["gene_switch"] = dtu.gene.map(sgn).astype("boolean").fillna(False).astype(bool)
        order = dtu.tier.map({"fdr": 0, "candidate": 1, "ns": 2})
        dtu = dtu.assign(_o=order).sort_values(["_o", "p"]).drop(columns="_o")
        moving = dtu.tier != "ns"
        sig = dtu.tier == "fdr"

        tag = u.replace("/", "_")
        if write_units:
            g.sort_values("p").to_csv(os.path.join(tdir, f"{tag}_gene_timecourse.csv.gz"))
            gi.sort_values("p").to_csv(os.path.join(tdir, f"{tag}_gene_isoformsum_timecourse.csv.gz"))
            dtu.to_csv(os.path.join(tdir, f"{tag}_isoform_usage_timecourse.csv.gz"), index=False)
        if keep_tables:
            tables[u] = dict(gene=g, dtu=dtu)

        # one row per gene with >= 1 significant isoform
        hits = dtu[moving].copy()
        hits.insert(0, "unit", u)
        all_hits.append(hits)
        gtab = (dtu[moving].groupby("gene").agg(
            n_moving_isoforms=("transcript_id", "size"),
            any_bestmatch_dominated=("bestmatch_dominated", "any"),
            tier=("tier", lambda x: "fdr" if (x == "fdr").any() else "candidate"),
            max_abs_delta_usage=("delta_usage_w20_w38", lambda x: x.abs().max()),
            best_p=("p", "min"), best_fdr=("fdr", "min"), gene_log2fc=("gene_log2fc", "first"),
            gene_fdr=("gene_fdr", "first"), gene_status=("gene_status", "first"),
            gene_status_isosum=("gene_status_isosum", "first"),
            switch=("gene_switch", "first"),
            isoforms=("transcript_name", lambda x: ",".join(x))))
        gtab.sort_values("best_p").to_csv(os.path.join(tdir, f"{tag}_dtu_genes.csv"))

        uo = dtu["class"] == "usage_only"
        w = dtu.mean_count
        row = dict(unit=u, tested=True, samples=",".join(samples),
                   n_samples=len(samples), n_weeks=len(np.unique(weeks)),
                   cells=int(ncell.loc[u, samples].sum()),
                   genes_tested=len(g), genes_fdr10=int((g.fdr <= 0.1).sum()),
                   genes_changing=int(((g.fdr <= GENE_CHANGE_FDR) &
                                       (g.log2fc_w20_w38.abs() >= GENE_CHANGE_MIN_ABS_LFC)).sum()),
                   gene_pi0=round(min(1.0, (g.p > 0.5).mean() / 0.5), 3),
                   dtu_genes_tested=dtu.gene.nunique(), dtu_isoforms_tested=len(dtu),
                   dtu_pi0=round(min(1.0, (dtu.p > 0.5).mean() / 0.5), 3),
                   dtu_isoforms_fdr=int(sig.sum()), dtu_genes_fdr=int(dtu[sig].gene.nunique()),
                   dtu_isoforms_candidate=int((dtu.tier == "candidate").sum()),
                   usage_only_genes=int(dtu[uo].gene.nunique()),
                   usage_only_isoforms=int(uo.sum()),
                   usage_only_genes_fdr=int(dtu[uo & sig].gene.nunique()),
                   switch_genes=int(dtu[dtu.gene_switch].gene.nunique()),
                   usage_only_switch_genes=int(dtu[uo & dtu.gene_switch].gene.nunique()),
                   usage_and_gene_genes=int(dtu[dtu["class"] == "usage_and_gene"].gene.nunique()),
                   tested_bestmatch_frac_readweighted=round(float(np.nansum(dtu.frac_bestmatch * w) / w[dtu.frac_bestmatch.notna()].sum()), 3),
                   usage_only_genes_structural=int(dtu[uo & ~dtu.bestmatch_dominated].gene.nunique()),
                   usage_only_genes_struct_replicates=int(dtu[uo & dtu.get("struct_replicates", pd.Series(False, index=dtu.index)).fillna(False).astype(bool)].gene.nunique()),
                   usage_only_bestmatch_frac_median=round(float(dtu[uo].frac_bestmatch.median()), 3) if uo.any() else np.nan)
        summ.append(row)
        log(f"  {u}: {len(samples)} samples | genes {len(g)} tested, "
            f"{row['genes_changing']} changing | DTU {len(dtu)} isoforms/"
            f"{row['dtu_genes_tested']} genes, pi0 {row['dtu_pi0']}, {row['dtu_isoforms_fdr']} FDR / "
            f"{row['dtu_isoforms_candidate']} candidate isoforms, {row['usage_only_genes']} usage-only genes")
    summ = pd.DataFrame(summ)
    summ.to_csv(os.path.join(out_dir, "summary_per_unit.csv"), index=False)
    hits = pd.concat(all_hits) if all_hits else pd.DataFrame()
    hits.to_csv(os.path.join(out_dir, "dtu_hits_all_units.csv.gz"), index=False)
    if keep_tables:
        return summ, hits, tables
    return summ, hits


# =============================================================================
# stage 5: report (figures + summary.md)
# =============================================================================
BLUE_RAMP = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#104281", "#0d366b"]
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]
GREY = "#8a8985"
# weeks: blue, orange, aqua, violet, magenta, yellow -- chosen for separation over order
WEEK_PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#4a3aa7", "#e87ba4", "#eda100", "#008300", "#e34948", "#5f7f8c", "#a0785a"]
INK, INK2 = "#0b0b0b", "#52514e"


def _mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 10, "axes.labelcolor": INK2,
        "axes.edgecolor": "#c9c8c3", "xtick.color": INK2, "ytick.color": INK2,
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
        "grid.color": "#ecebe7", "grid.linewidth": 0.6, "pdf.fonttype": 42,
        "svg.fonttype": "none", "legend.frameon": False, "figure.dpi": 130,
    })
    return plt


def week_colors(weeks):
    """Distinct categorical hue per week, assigned in week order (fixed slots)."""
    uw = sorted(set(weeks))
    return {w: WEEK_PALETTE[i % len(WEEK_PALETTE)] for i, w in enumerate(uw)}


def _type_colors(obs):
    kept = [t for t in obs.cell_type.value_counts().index if t not in EXCLUDE_LABELS]
    col = {t: CAT[i] for i, t in enumerate(kept[:len(CAT) - 1])}
    for t in kept[len(CAT) - 1:]:
        col[t] = CAT[-1]                       # folded: "other types"
    for t in EXCLUDE_LABELS:
        col[t] = "#d6d5d0"
    return col, kept


def fig_overview(obs, qc):
    plt = _mpl()
    samples = [s for s in SAMPLES if s in set(obs["sample"])]
    wc = week_colors([SAMPLES[s]["week"] for s in samples])
    tcol, kept = _type_colors(obs)
    fig, ax = plt.subplots(1, 3, figsize=(17, 6.0), gridspec_kw=dict(width_ratios=[1, 1, 1.1]))
    o = obs.iloc[np.random.default_rng(0).permutation(len(obs))]
    ax[0].scatter(o.umap1, o.umap2, s=1.5, c=[wc[w] for w in o.week], linewidths=0, rasterized=True)
    for w, c in wc.items():
        who = ", ".join(s for s in samples if SAMPLES[s]["week"] == w)
        ax[0].scatter([], [], s=25, c=c, label=f"w{w} ({who})")
    ax[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2, fontsize=7)
    ax[0].set_title("UMAP, long-read gene matrix (Harmony by sample): week", loc="left")
    ax[1].scatter(o.umap1, o.umap2, s=1.5, c=[tcol.get(t, "#d6d5d0") for t in o.cell_type],
                  linewidths=0, rasterized=True)
    for t in kept[:len(CAT) - 1]:
        ax[1].scatter([], [], s=25, c=tcol[t], label=t.replace("_", " "))
    if len(kept) > len(CAT) - 1:
        ax[1].scatter([], [], s=25, c=CAT[-1], label="other types")
    ax[1].scatter([], [], s=25, c="#d6d5d0", label="excluded (low quality / doublet / stressed)")
    ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=3, fontsize=7)
    ax[1].set_title("cell type (de novo clusters + marker panels)", loc="left")
    for a in ax[:2]:
        a.set_xticks([]); a.set_yticks([]); a.grid(False)
    ok = obs[~obs.cell_type.isin(EXCLUDE_LABELS)]
    comp = pd.crosstab(ok["sample"], ok.cell_type, normalize="index").reindex(index=samples, columns=kept).fillna(0)
    bottom = np.zeros(len(samples))
    for t in kept:
        ax[2].bar(range(len(samples)), comp[t].values, bottom=bottom, color=tcol[t],
                  edgecolor="white", linewidth=1.5, width=0.72)
        bottom += comp[t].values
    ax[2].set_xticks(range(len(samples)))
    ax[2].set_xticklabels([f"{s}\nw{SAMPLES[s]['week']}" for s in samples], fontsize=8)
    ax[2].set_ylabel("fraction of kept cells")
    ax[2].set_title("composition per sample (colours as middle panel)", loc="left")
    ax[2].grid(axis="x", visible=False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_overview.png"), dpi=150)
    fig.savefig(os.path.join(OUT_DIR, "fig1_overview.pdf"))
    plt.close(fig)


def _tested_units(summ):
    tested = summ[summ.tested == True].unit.tolist()
    if UNITS_FOR_PLOTS:
        tested = [u for u in tested if u in UNITS_FOR_PLOTS]
    return tested


def _grid(n, w=4.2, h=3.8, ncol=4):
    plt = _mpl()
    nc = min(ncol, n)
    nr = int(np.ceil(n / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(w * nc, h * nr), squeeze=False)
    for k in range(n, nr * nc):
        axs.flat[k].axis("off")
    return plt, fig, axs


def fig_scatter(summ):
    tested = _tested_units(summ)
    plt, fig, axs = _grid(len(tested))
    cls_col = {"usage_only": CAT[1], "usage_and_gene": CAT[0], "usage_gene_unclear": CAT[3]}
    for k, u in enumerate(tested):
        a = axs.flat[k]
        d = pd.read_csv(os.path.join(OUT_DIR, "units", f"{u}_isoform_usage_timecourse.csv.gz"))
        d = d.loc[d.delta_usage_w20_w38.abs().groupby(d.gene).idxmax()]   # most-moving isoform per gene
        ns = d[d["class"] == "ns"]
        a.scatter(ns.gene_log2fc, ns.delta_usage_w20_w38, s=7, c="#d6d5d0", linewidths=0,
                  rasterized=True, label="n.s.")
        for c, col in cls_col.items():
            dd = d[d["class"] == c]
            if len(dd):
                f = dd.tier == "fdr"
                a.scatter(dd.gene_log2fc[~f], dd.delta_usage_w20_w38[~f], s=14, c=col,
                          edgecolors="white", linewidths=0.5,
                          label=f"{c.replace('_', ' ')} ({len(dd)} genes)")
                if f.any():
                    a.scatter(dd.gene_log2fc[f], dd.delta_usage_w20_w38[f], s=22, c=col,
                              edgecolors=INK, linewidths=0.8)
        a.axvspan(-GENE_FLAT_MAX_ABS_LFC, GENE_FLAT_MAX_ABS_LFC, color="#f0efec", zorder=0)
        a.axhline(0, color="#c9c8c3", lw=0.8)
        a.set_title(u.replace("_", " "), loc="left")
        a.set_xlabel("gene log2FC w20→w38 (gene matrix)")
        a.set_ylabel("Δ usage w20→w38, top isoform")
        a.legend(fontsize=6.5, loc="upper left")
        lim = np.nanpercentile(np.abs(d.gene_log2fc), 99.5) if len(d) else 3
        a.set_xlim(-max(lim, 1.5), max(lim, 1.5))
    fig.suptitle("Isoform usage change vs gene change. Shaded band = gene 'flat' zone; "
                 "black ring = FDR-level call, no ring = candidate tier", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_usage_vs_gene.png"), dpi=150)
    fig.savefig(os.path.join(OUT_DIR, "fig2_usage_vs_gene.pdf"))
    plt.close(fig)


def fig_pvalues(summ):
    tested = _tested_units(summ)
    plt, fig, axs = _grid(len(tested), w=3.6, h=2.8)
    bins = np.linspace(0, 1, 21)
    for k, u in enumerate(tested):
        a = axs.flat[k]
        d = pd.read_csv(os.path.join(OUT_DIR, "units", f"{u}_isoform_usage_timecourse.csv.gz"), usecols=["p"])
        g = pd.read_csv(os.path.join(OUT_DIR, "units", f"{u}_gene_timecourse.csv.gz"), usecols=["p"])
        a.hist(d.p, bins=bins, density=True, histtype="step", lw=2, color=CAT[1], label="isoform usage")
        a.hist(g.p, bins=bins, density=True, histtype="step", lw=2, color=CAT[0], label="gene")
        a.axhline(1, color=INK2, lw=0.8, ls="--")
        a.set_title(u.replace("_", " "), loc="left")
        a.set_xlabel("p (slope on week)")
        if k == 0:
            a.legend(fontsize=7)
    fig.suptitle("p-value distributions: a spike at 0 above the dashed uniform line = signal "
                 "that n=%d samples cannot resolve feature by feature" % len(summ.iloc[0].samples.split(",")),
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_pvalue_histograms.png"), dpi=150)
    plt.close(fig)


def fig_top_hits(summ, pb):
    plt = _mpl()
    from matplotlib.backends.backend_pdf import PdfPages
    pdf = PdfPages(os.path.join(OUT_DIR, "fig3_top_usage_only_hits.pdf"))
    first_png = True
    for u in _tested_units(summ):
        d = pd.read_csv(os.path.join(OUT_DIR, "units", f"{u}_isoform_usage_timecourse.csv.gz"))
        g = pd.read_csv(os.path.join(OUT_DIR, "units", f"{u}_gene_timecourse.csv.gz"), index_col=0)
        # FDR tier first, then isoforms with structural (non-bestmatch) support, then p
        hits = d[d["class"] == "usage_only"].assign(
            _t=lambda x: x.tier.map({"fdr": 0, "candidate": 1}),
            _b=lambda x: x.bestmatch_dominated.astype(int),
            _s=lambda x: (~x.get("struct_replicates", pd.Series(False, index=x.index)).fillna(False).astype(bool)).astype(int))
        hits = hits.sort_values(["_t", "_b", "_s", "p"])
        genes = list(dict.fromkeys(hits.gene))[:N_TOP_PLOTS]
        if not genes:
            continue
        samples = [c[len("usage_"):] for c in d.columns if c.startswith("usage_")
                   and not c.startswith("usage_w")]
        weeks = np.array([SAMPLES[s]["week"] for s in samples], float)
        jit = np.zeros(len(weeks))
        for w in np.unique(weeks):
            idx = np.flatnonzero(weeks == w)
            if len(idx) > 1:
                jit[idx] = np.linspace(-0.5, 0.5, len(idx))
        xs = weeks + jit
        o = np.argsort(xs)
        per_page = 4
        for p0 in range(0, len(genes), per_page):
            gg = genes[p0:p0 + per_page]
            fig, axs = plt.subplots(len(gg), 2, figsize=(11, 2.7 * len(gg)), squeeze=False,
                                    gridspec_kw=dict(width_ratios=[2.4, 1]))
            for r, gene in enumerate(gg):
                iso = d[d.gene == gene].sort_values("mean_usage", ascending=False)
                a = axs[r, 0]
                for k, (_, row) in enumerate(iso.head(4).iterrows()):
                    y = np.array([row[f"usage_{s}"] for s in samples], float)
                    lab = row.transcript_name + (" (MANE)" if row.mane_select == 1 else "")
                    if row.tier != "ns":
                        lab += f"  p={row.p:.1g}, FDR={row.fdr:.2f}"
                    lab += f"  bm={row.frac_bestmatch:.2f}"
                    if row.tier != "ns" and str(row.get("struct_replicates", False)) == "True":
                        lab += "  struct✓"
                    a.plot(xs[o], y[o], "-", color=CAT[k], lw=1.2, alpha=0.45)
                    a.scatter(xs, y, s=28, color=CAT[k], edgecolors="white", linewidths=0.8,
                              zorder=3, label=lab)
                if len(iso) > 4:
                    y = np.array([iso.iloc[4:][f"usage_{s}"].sum() for s in samples], float)
                    a.scatter(xs, y, s=18, color=GREY, zorder=2,
                              label=f"{len(iso) - 4} other tested isoforms (summed)")
                a.set_ylim(-0.03, 1.03)
                a.set_ylabel("usage within gene")
                a.set_title(f"{u.replace('_', ' ')} · {gene}", loc="left")
                a.legend(fontsize=6.3, loc="center left", bbox_to_anchor=(1.0, 0.5))
                b = axs[r, 1]
                if gene in g.index:
                    y = np.array([g.loc[gene, f"log2cpm_{s}"] for s in samples], float)
                    b.scatter(xs, y, s=28, color=INK2, edgecolors="white", linewidths=0.8)
                    b.set_title(f"gene: log2FC {g.loc[gene, 'log2fc_w20_w38']:.2f}, "
                                f"FDR {g.loc[gene, 'fdr']:.2f}", fontsize=8, loc="left")
                    mid = np.nanmean(y)
                    b.set_ylim(mid - 2, mid + 2)
                b.set_ylabel("gene log2 CPM (±2 around mean)")
                for x in (a, b):
                    x.set_xticks(sorted(set(weeks)))
                    x.set_xticklabels([f"w{int(w)}" for w in sorted(set(weeks))], fontsize=7)
            fig.tight_layout()
            pdf.savefig(fig)
            if first_png:
                fig.savefig(os.path.join(OUT_DIR, "fig3_example_hits.png"), dpi=150)
                first_png = False
            plt.close(fig)
    pdf.close()


def fig_week_facets(obs):
    """One UMAP panel per sample: that sample's cells in its week colour over all cells in grey."""
    plt = _mpl()
    samples = sorted([s for s in SAMPLES if s in set(obs["sample"])], key=lambda s: SAMPLES[s]["week"])
    wc = week_colors([SAMPLES[s]["week"] for s in samples])
    n = len(samples)
    nc = min(4, n)
    nr = int(np.ceil(n / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(4.2 * nc, 4.0 * nr), squeeze=False)
    for k, s_ in enumerate(samples):
        a = axs.flat[k]
        a.scatter(obs.umap1, obs.umap2, s=0.8, c="#e4e3de", linewidths=0, rasterized=True)
        o = obs[obs["sample"] == s_]
        a.scatter(o.umap1, o.umap2, s=1.5, c=wc[SAMPLES[s_]["week"]], linewidths=0, rasterized=True)
        a.set_title(f"{s_} · w{SAMPLES[s_]['week']} · {SAMPLES[s_]['batch']} · {len(o)} cells",
                    loc="left", fontsize=9)
        a.set_xticks([]); a.set_yticks([]); a.grid(False)
    for k in range(n, nr * nc):
        axs.flat[k].axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1b_umap_by_sample.png"), dpi=150)
    fig.savefig(os.path.join(OUT_DIR, "fig1b_umap_by_sample.pdf"))
    plt.close(fig)


# =============================================================================
# stage 6: sensitivity to the middle-week samples
# =============================================================================
def _middle_samples(samples):
    w = {s: SAMPLES[s]["week"] for s in samples}
    lo, hi = min(w.values()), max(w.values())
    return [s for s in samples if lo < w[s] < hi], [s for s in samples if w[s] in (lo, hi)]


def axis_positions(pb, summ):
    """Where does each sample sit on the w20 -> w38 axis?

    Per unit and level (gene log2CPM from the gene matrix, isoform usage), take the
    features that differ between the end weeks (|L-E| >= AXIS_MIN_GENE_LFC log2 /
    AXIS_MIN_DUSAGE), and project every sample:  t = <x-E, L-E> / |L-E|^2
    (0 = earliest week, 1 = latest). off_axis = |x - (E + t(L-E))| / |L-E| is how far
    the sample sits off the line joining the ends. The expected t for a sample is
    (week - first) / (last - first). Uses only already-computed pseudobulk tables.
    """
    rows = []
    ncell = pb["ncell"]
    all_w = [SAMPLES[s]["week"] for s in ncell.columns]
    for u in summ[summ.tested == True].unit:
        samples = [s for s in ncell.columns if ncell.loc[u, s] >= MIN_CELLS_PER_PB]
        weeks = {s: SAMPLES[s]["week"] for s in samples}
        lo, hi = min(weeks.values()), max(weeks.values())
        if lo != min(all_w) or hi != max(all_w):      # both end weeks must be present
            continue
        early = [s for s in samples if weeks[s] == lo]
        late = [s for s in samples if weeks[s] == hi]
        if not early or not late:
            continue
        C = pb["gene"][u].loc[samples]
        lib = C.sum(1)
        lc = np.log2(C.div(lib, axis=0) * 1e6 + 1)
        lc = lc.loc[:, ((C >= GENE_MIN_COUNT).sum(0) >= np.ceil(GENE_MIN_FRAC_SAMPLES * len(samples)))]
        iso = pb["iso"][u].loc[samples]
        iso = iso.loc[:, iso.columns.isin(pb["meta"].index)]
        gene_of = pb["meta"].loc[iso.columns, "associated_gene"].astype(str).values
        gs = iso.T.groupby(gene_of).sum().T
        M = gs.loc[:, gene_of].values
        ok = (M >= DTU_MIN_GENE_TOTAL).all(0) & ((iso.values >= ISO_MIN_COUNT).sum(0) >= np.ceil(ISO_MIN_FRAC_SAMPLES * len(samples)))
        U = pd.DataFrame(iso.values[:, ok] / M[:, ok], index=samples, columns=iso.columns[ok])
        for level, X, thr in (("gene", lc, AXIS_MIN_GENE_LFC), ("isoform_usage", U, AXIS_MIN_DUSAGE)):
            E = X.loc[early].mean(0)
            L = X.loc[late].mean(0)
            d = L - E
            f = d.abs() >= thr
            if f.sum() < 20:
                continue
            dv = d[f].values
            nn = float(dv @ dv)
            for s_ in samples:
                x = X.loc[s_, f].values - E[f].values
                t = float(x @ dv) / nn
                off = float(np.linalg.norm(x - t * dv) / np.sqrt(nn))
                rows.append(dict(unit=u, level=level, sample=s_, week=weeks[s_],
                                 batch=SAMPLES[s_]["batch"], n_features=int(f.sum()),
                                 position=round(t, 3),
                                 expected=round((weeks[s_] - lo) / (hi - lo), 3),
                                 off_axis=round(off, 3), is_end=s_ in early + late))
    return pd.DataFrame(rows)


def stage_sensitivity(pb, summ_full, hits_full):
    """Rerun the tests (a) without each middle-week sample and (b) with only one of them."""
    sdir = os.path.join(OUT_DIR, "sensitivity")
    os.makedirs(sdir, exist_ok=True)
    samples = [s for s in pb["ncell"].columns]
    mids, ends = _middle_samples(samples)
    log(f"  middle samples: {', '.join(mids)} | ends: {', '.join(ends)}")
    runs = []
    for design in SENS_DESIGNS:
        for m in (ends if design == "drop_one_end" else mids):
            if design in ("drop_one_middle", "drop_one_end"):
                include = [s for s in samples if s != m]
                mins = MIN_SAMPLES_PER_UNIT - 1
            else:
                include = ends + [m]
                mins = SENS_KEEP_ONE_MIN_SAMPLES
            runs.append((design, m, include, mins))
    struct_cache = {}
    all_rows, all_hits = [], []
    full_uo = hits_full[hits_full["class"] == "usage_only"]
    for design, m, include, mins in runs:
        tag = f"{design}__{m}"
        log(f"  -- {tag}: {', '.join(include)}")
        out = os.path.join(sdir, tag)
        fs, fh = os.path.join(out, "summary_per_unit.csv"), os.path.join(out, "dtu_hits_all_units.csv.gz")
        if os.path.exists(fs) and os.path.exists(fh) and "sensitivity" not in FORCE_STAGES:   # resume
            su = pd.read_csv(fs)
            try:
                hi = pd.read_csv(fh, low_memory=False)
            except pd.errors.EmptyDataError:
                hi = pd.DataFrame()
            log("     cached")
        else:
            su, hi = stage_test(pb, include=include, out_dir=out, min_samples=mins,
                                write_units=SENS_WRITE_UNIT_TABLES, struct_cache=struct_cache)
        su.insert(0, "sample_varied", m)
        su.insert(0, "design", design)
        if len(hi):
            hi.insert(0, "sample_varied", m)
            hi.insert(0, "design", design)
            all_hits.append(hi)
        # overlap of usage-only genes with the full run, per unit
        ov = []
        for u in su.unit:
            a = set(full_uo[full_uo.unit == u].gene)
            b = set(hi[(hi.unit == u) & (hi["class"] == "usage_only")].gene) if len(hi) else set()
            ov.append(dict(unit=u, usage_only_shared_with_full=len(a & b),
                           usage_only_jaccard_with_full=round(len(a & b) / max(len(a | b), 1), 3)))
        su = su.merge(pd.DataFrame(ov), on="unit", how="left")
        all_rows.append(su)
    comp = pd.concat(all_rows, ignore_index=True)
    full = summ_full.copy()
    full.insert(0, "sample_varied", "none")
    full.insert(0, "design", "full")
    comp = pd.concat([full, comp], ignore_index=True)
    comp.to_csv(os.path.join(sdir, "sensitivity_summary.csv"), index=False)
    hits = pd.concat(all_hits, ignore_index=True) if all_hits else pd.DataFrame()
    hits.to_csv(os.path.join(sdir, "sensitivity_hits_all_runs.csv.gz"), index=False)

    # stability of each full-run usage-only gene across the runs
    if len(hits):
        uo = hits[hits["class"] == "usage_only"]
        stab = (full_uo.groupby(["unit", "gene"]).agg(
            full_best_p=("p", "min"),
            bestmatch_dominated=("bestmatch_dominated", "all"),
            struct_replicates=("struct_replicates", lambda x: bool(x.fillna(False).any())))
            .reset_index())
        for design, m, _, _ in runs:
            key = set(map(tuple, uo[(uo.design == design) & (uo.sample_varied == m)][["unit", "gene"]].values))
            stab[f"{design}__{m}"] = [(u, g) in key for u, g in zip(stab.unit, stab.gene)]
        dcols = [c for c in stab.columns if c.startswith("drop_one_middle__")]
        kcols = [c for c in stab.columns if c.startswith("keep_one_middle__")]
        stab["n_drop_runs_kept"] = stab[dcols].sum(1) if dcols else 0
        stab["kept_in_all_drop_runs"] = stab[dcols].all(1) if dcols else False
        stab["n_keep_one_runs_found"] = stab[kcols].sum(1) if kcols else 0
        stab.sort_values(["unit", "n_drop_runs_kept", "n_keep_one_runs_found", "full_best_p"],
                         ascending=[True, False, False, True]).to_csv(
            os.path.join(sdir, "usage_only_stability.csv"), index=False)

    ax = axis_positions(pb, summ_full)
    ax.to_csv(os.path.join(sdir, "axis_positions.csv"), index=False)
    fig_sensitivity(comp, ax, mids)
    return comp, ax


def fig_sensitivity(comp, ax, mids):
    plt = _mpl()
    units = [u for u in comp[comp.design == "full"].unit if
             comp[(comp.design == "full") & (comp.unit == u)].tested.iloc[0] == True]
    mcol = {m: (CAT + WEEK_PALETTE)[i % (len(CAT) + len(WEEK_PALETTE))] for i, m in enumerate(mids)}
    # A: pi0 and candidate counts per unit, per run
    fig, axs = plt.subplots(2, 2, figsize=(15, 9))
    for r, design in enumerate([d for d in SENS_DESIGNS if d != "drop_one_end"][:2]):
        for c, (col, lab) in enumerate((("dtu_pi0", "isoform-usage π0 (lower = more week signal)"),
                                        ("usage_only_genes", "usage-only candidate genes"))):
            a = axs[r, c]
            y = np.arange(len(units))
            full = comp[comp.design == "full"].set_index("unit")
            a.scatter(full.loc[units, col], y, s=60, marker="|", color=INK, lw=2,
                      label="all 6 samples" if design == "drop_one_middle" else "full run")
            for k, m in enumerate(mids):
                d = comp[(comp.design == design) & (comp.sample_varied == m)].set_index("unit")
                d = d.reindex(units)
                a.scatter(d[col], y + (k - (len(mids) - 1) / 2) * 0.18, s=30, color=mcol[m],
                          edgecolors="white", linewidths=0.6,
                          label=("without " if design == "drop_one_middle" else "only ") +
                                f"{m} (w{SAMPLES[m]['week']}, {SAMPLES[m]['batch']})")
            a.set_yticks(y)
            a.set_yticklabels([u.replace("_", " ") for u in units], fontsize=8)
            a.invert_yaxis()
            a.set_xlabel(lab)
            a.set_title(("Drop one middle sample" if design == "drop_one_middle"
                         else "Ends + one middle sample") + " — " + lab.split(" (")[0], loc="left")
            if c == 1:
                a.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "sensitivity", "fig5_middle_sample_sensitivity.png"), dpi=150)
    fig.savefig(os.path.join(OUT_DIR, "sensitivity", "fig5_middle_sample_sensitivity.pdf"))
    plt.close(fig)

    # B: axis positions
    if not len(ax):
        return
    levels = ["gene", "isoform_usage"]
    us = [u for u in units if u in set(ax.unit)]
    fig, axs = plt.subplots(len(levels), len(us), figsize=(2.6 * len(us), 5.6), squeeze=False,
                            sharey=True)
    for r, lev in enumerate(levels):
        for c, u in enumerate(us):
            a = axs[r, c]
            d = ax[(ax.unit == u) & (ax.level == lev)]
            if not len(d):
                a.axis("off")
                continue
            lo, hi = d.week.min(), d.week.max()
            a.plot([lo, hi], [0, 1], color="#c9c8c3", lw=1, ls="--", zorder=0)
            for _, row in d.iterrows():
                col = mcol.get(row["sample"], GREY)
                a.scatter(row.week, row.position, s=38, color=col, edgecolors="white",
                          linewidths=0.8, zorder=3)
            a.set_title(f"{u.replace('_', ' ')}", fontsize=8, loc="left")
            a.set_xticks(sorted(d.week.unique()))
            a.set_xticklabels([f"{int(w)}" for w in sorted(d.week.unique())], fontsize=7)
            if c == 0:
                a.set_ylabel(("gene log2CPM" if lev == "gene" else "isoform usage") +
                             "\nposition on w20→w38 axis")
    handles = [plt.Line2D([], [], marker="o", ls="", color=mcol[m], label=f"{m} (w{SAMPLES[m]['week']})")
               for m in mids] + [plt.Line2D([], [], marker="o", ls="", color=GREY, label="end-week samples"),
                                 plt.Line2D([], [], ls="--", color="#c9c8c3", label="expected from week")]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), fontsize=8, frameon=False)
    fig.suptitle("Where each sample sits between the w20 and w38 profiles (0 = w20, 1 = w38)",
                 fontsize=10)
    fig.tight_layout(rect=(0, 0.06, 1, 0.96))
    fig.savefig(os.path.join(OUT_DIR, "sensitivity", "fig6_axis_positions.png"), dpi=150)
    fig.savefig(os.path.join(OUT_DIR, "sensitivity", "fig6_axis_positions.pdf"))
    plt.close(fig)


def stage_report(qc, obs, pb, summ, hits):
    fig_overview(obs, qc)
    fig_week_facets(obs)
    fig_scatter(summ)
    fig_pvalues(summ)
    fig_top_hits(summ, pb)
    L = ["# Long-read isoform timecourse — summary\n"]
    L.append(f"Group `{GROUP}`: hybrid GENCODE v49 + FlightCollapse splice chains. Samples: "
             + ", ".join(f"{s} (w{SAMPLES[s]['week']}, {SAMPLES[s]['batch']})" for s in qc["sample"]) + "\n")
    missing = [s for s in SAMPLES if s not in set(qc["sample"])]
    if missing:
        L.append(f"Not included (matrices missing): {', '.join(missing)}\n")
    L.append("## Cells\n")
    L.append(qc.to_markdown(index=False) + "\n")
    L.append("## Per unit\n")
    cols = ["unit", "n_samples", "cells", "genes_tested", "genes_changing", "gene_pi0",
            "dtu_genes_tested", "dtu_isoforms_tested", "dtu_pi0", "dtu_isoforms_fdr",
            "dtu_isoforms_candidate", "usage_only_genes", "usage_only_genes_fdr",
            "usage_only_switch_genes", "usage_only_genes_structural",
            "usage_only_genes_struct_replicates", "usage_and_gene_genes",
            "tested_bestmatch_frac_readweighted", "usage_only_bestmatch_frac_median"]
    L.append(summ[summ.tested == True][cols].to_markdown(index=False) + "\n")
    L.append("## Calls\n")
    L.append(f"- FDR tier: FDR <= {FDR_ISO} and |Δusage w{WEEK_REF[0]}→w{WEEK_REF[1]}| >= {MIN_DELTA_USAGE}\n"
             f"- candidate tier: p <= {CAND_P}, |Δusage| >= {MIN_DELTA_USAGE}, same sign in every "
             f"leave-one-sample-out fit, |Δusage| >= {CAND_MIN_SNR}x same-week sample difference\n"
             f"- gene flat: gene-matrix FDR > {GENE_FLAT_MIN_FDR} and |log2FC| < {GENE_FLAT_MAX_ABS_LFC}\n"
             f"- usage_only = (FDR or candidate tier) AND gene flat\n"
             f"- bestmatch_dominated: > {BESTMATCH_DOMINATED} of the isoform's reads came from the fb_bestmatch tier "
             f"(not structural evidence; reported, not filtered)\n"
             f"- struct_replicates: the same usage change is seen (same sign, p <= {STRUCT_P}) in a whole-sample test "
             f"on non-bestmatch reads only\n")
    if len(hits):
        top = hits[hits["class"] == "usage_only"].assign(
            _t=lambda x: x.tier.map({"fdr": 0, "candidate": 1}),
            _b=lambda x: x.bestmatch_dominated.astype(int)).sort_values(["_t", "_b", "p"])
        top = top[["unit", "tier", "gene", "transcript_name", "mane_select", "usage_w20_fit",
                   "usage_w38_fit", "p", "fdr", "gene_log2fc", "gene_fdr", "snr_vs_same_week",
                   "gene_switch", "frac_bestmatch", "struct_replicates"]].head(80)
        L.append("## Top usage-only isoforms (all units)\n")
        L.append(top.round(3).to_markdown(index=False) + "\n")
    with open(os.path.join(OUT_DIR, "summary.md"), "w") as fh:
        fh.write("\n".join(L))
    with open(os.path.join(OUT_DIR, "run_config.json"), "w") as fh:
        json.dump({k: v for k, v in globals().items() if k.isupper() and
                   isinstance(v, (int, float, str, list, dict, tuple, type(None)))},
                  fh, indent=1, default=str)


# =============================================================================
def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(CACHE, exist_ok=True)
    samples = available_samples()
    log(f"samples: {', '.join(samples)}")
    log("== load"); qc = stage_load(samples)
    log("== cluster"); obs = stage_cluster(samples)
    test = [s for s in samples if s in TEST_SAMPLES]
    if len(test) < len(samples):
        log(f"  embedded only, not tested: {', '.join(s for s in samples if s not in test)}")
    log("== pseudobulk"); pb = stage_pseudobulk(test, obs)
    log("== test"); summ, hits = stage_test(pb)
    log("== report"); stage_report(qc[qc["sample"].isin(test)], obs[obs["sample"].isin(test)], pb, summ, hits)
    if RUN_SENSITIVITY:
        log("== sensitivity"); stage_sensitivity(pb, summ, hits)
    log("done")


if __name__ == "__main__":
    main()
