"""
Long-read trajectories: the short-read DPT / Slingshot / Monocle3 lineage analysis
(bd_retorg.export_for_r + R/trajectories.R + build_r_payload_113.py), redone on the
long-read cells, with heatmaps at the level of ISOFORMS.

Stages (all CONFIG-driven, run in order, each skipped when its output exists):

  export   per lineage group: the same files bd_retorg.export_for_r writes
           (matrix.mtx.gz, counts.mtx.gz, genes.txt, cells.txt, obs.csv, pca.csv,
           umap.csv, unit.json) so R/trajectories.R runs on them unchanged, plus
           the isoform counts for the same cells (iso_counts.mtx.gz, isoforms.txt,
           isoform_meta.csv.gz). Same re-embedding, leiden 0.6, DPT rooted on the
           most central cell of the youngest week, root cluster = the leiden
           cluster richest in youngest-week cells.
  -- R, on the VM, not in this script:
           Rscript R/trajectories.R <EXPORT_DIR> --methods monocle3 --from-scratch
           Rscript R/trajectories.R <EXPORT_DIR> --methods slingshot
           (run_lr_trajectories.sh does both and checks the output)
  heatmaps for every trajectory found (DPT always; Monocle3 / Slingshot once R has
           run): isoforms ranked along the branch, two heatmaps per branch
             expr   isoform log-normalised expression, ranked with the same binned
                    F statistic as trajectories.R::lineage_degs
             usage  isoform share of its gene, ranked with a quasi-binomial
                    between-bin / within-bin F; rows carry the gene's own trend so
                    "usage moves, gene flat" is visible
           Display as build_r_payload_113.py: 120 pseudotime bins, per-row z of the
           bin means (capped at 2.5), rows ordered by where they peak, strips with
           each bin's modal week, cell type and organoid batch.
  summary  branch pseudotime vs recorded week (cell and sample level), tables, index

Run:  python lr_trajectories.py   (reads the cache of lr_isoform_timecourse.py)
"""
import os
import sys
import json
import gzip
import base64
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

# =============================================================================
# CONFIG
# =============================================================================
# the group (std11 | std13 | std19) comes from LR_GROUP, as in lr_isoform_timecourse.py; its
# GROUP_DIR holds r_export_lr[_harmony]/ and trajectories[_harmony]/, its OUT_DIR the cache
TIMECOURSE_DIR = None              # None = lr_isoform_timecourse.GROUP_DIR
RESULTS_DIR = None                 # None = lr_isoform_timecourse.OUT_DIR
# Harmony on the unit's PCA before neighbours / UMAP / leiden / DPT, and in the PCA that R's
# Slingshot reads. None = uncorrected (r_export_lr/, trajectories/); a column of obs
# ("sample" or "batch"; the same thing in the three-sample run) = corrected, written to
# r_export_lr_harmony/ and trajectories_harmony/ so the two runs sit side by side.
# lr_trajectories_harmony.py runs this script with HARMONY_KEY = "sample".
HARMONY_KEY = None

EXCLUDE_SAMPLES = []               # the seven-sample timecourse run
UNITS = {                          # bd_retorg.timecourse.LINEAGE_GROUPS
    "Photoreceptor_lineage": ["Photoreceptor_precursors", "Rod_photoreceptors", "Cone_photoreceptors"],
    "Progenitor_glia": ["Retinal_progenitors", "Cycling_cells", "Muller_glia"],
    "Interneurons": ["Amacrine_cells", "Horizontal_cells", "Bipolar_cells", "Retinal_ganglion_cells"],
}
FORCE = []                         # stages to recompute: "export", "heatmaps"

# --- export (values as bd_retorg.export_for_r / timecourse.reembed)
CELLS_PER_UNIT = 8000
MIN_CELLS = 500
EXPORT_HVG = 3000                  # genes in matrix.mtx.gz (the SR joint object carried 3000 HVGs)
REEMBED_HVG = 2000
REEMBED_PCS = 30
REEMBED_NEIGHBORS = 15
LEIDEN_RES = 0.6
N_DCS = 15
COUNTS_MIN_CELL_FRAC = 0.01        # genes in counts.mtx.gz
SEED = 0

# --- which R results to read, most independent first (as build_r_payload_113.PREFER)
PREFER = {"monocle3": ["results_fromscratch", "results"],
          "slingshot": ["results", "results_fromscratch"]}
# with Harmony: both tools on the corrected export (results/). trajectories.R --from-scratch
# --harmony corrects the PCs Slingshot uses, but Monocle3 from scratch builds its own PCA/UMAP
# (preprocess_cds + reduce_dimension) and never sees them, so its "harmony" run is uncorrected.
PREFER_HARMONY = {"monocle3": ["results"],
                  "slingshot": ["results", "results_fromscratch_harmony"]}
WEIGHT_CUTOFF = 0.5
MIN_LINEAGE_CELLS = 200
HEATMAP_BRANCHES = "all"           # "all", or N = the N branches with largest |rho_sample| per tool

# --- ranking along a branch (as trajectories.R::lineage_degs)
N_BINS_STAT = 100                  # max bins for the F statistic; B = max(5, min(this, n/20))
MIN_EXPRESSED = 0.02               # isoform non-zero in this share of branch cells
TOP_ISOFORMS = 50

# --- isoform usage
USAGE_MIN_GENE_MOLECULES = 200     # gene (isoform sum) molecules on the branch
USAGE_MIN_MEAN = 0.05
USAGE_MAX_MEAN = 0.95
USAGE_MIN_RANGE = 0.10             # max-min of the smoothed bin usage
GENE_FLAT_ABS_RHO = 0.3            # gene trend below this |rho| is flagged "gene flat"
BESTMATCH_DOMINATED = 0.5

# --- display (as build_r_payload_113)
N_BINS_SHOW = 120
Z_CAP = 2.5

TYPE_STRIP = ["#e87ba4", "#008300", "#e34948", "#eda100"]
BATCH_STRIP = ["#3d3c38", "#9a9892", "#a0785a", "#d6d4cc", "#5f7f8c"]
ROW_KEY = "* MANE Select   † >50% of the chain's reads from partial-chain tiers (ISM / 3'-truncated)"

# =============================================================================
T0 = time.time()


def set_harmony(key):
    """Switch between the uncorrected run and the Harmony run (paths + which R results)."""
    global HARMONY_KEY, EXPORT_DIR, OUT_DIR, PREFER
    HARMONY_KEY = key
    suffix = "_harmony" if key else ""
    EXPORT_DIR = os.path.join(TIMECOURSE_DIR, "r_export_lr" + suffix)     # R reads / writes here
    OUT_DIR = os.path.join(TIMECOURSE_DIR, "trajectories" + suffix)       # heatmaps + tables
    if key:
        PREFER = PREFER_HARMONY


def log(msg):
    print(f"[{time.time() - T0:7.1f}s] {msg}", flush=True)


def _tc():
    """lr_isoform_timecourse.py as a module (for SAMPLES, sample_paths, colours)."""
    import importlib.util
    here = os.path.dirname(os.path.abspath(__file__))
    p = os.path.join(here, "lr_isoform_timecourse.py")
    spec = importlib.util.spec_from_file_location("lr_isoform_timecourse", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


TC = _tc()
TIMECOURSE_DIR = TIMECOURSE_DIR or TC.GROUP_DIR
RESULTS_DIR = RESULTS_DIR or TC.OUT_DIR
set_harmony(HARMONY_KEY)


def write_mtx(M, path):
    """Matrix Market, features x cells, gzipped (as export_for_r.write_mtx)."""
    M = sp.coo_matrix(M)
    M.sum_duplicates()
    integer = np.issubdtype(M.dtype, np.integer) or np.all(np.mod(M.data, 1) == 0)
    with gzip.open(path, "wt") as fh:
        fh.write("%%MatrixMarket matrix coordinate " + ("integer" if integer else "real") + " general\n")
        fh.write(f"{M.shape[0]} {M.shape[1]} {M.nnz}\n")
        step = 500_000
        for i in range(0, M.nnz, step):
            r, c, v = M.row[i:i + step] + 1, M.col[i:i + step] + 1, M.data[i:i + step]
            if integer:
                fh.write("".join(f"{a} {b} {int(x)}\n" for a, b, x in zip(r, c, v)))
            else:
                fh.write("".join(f"{a} {b} {x:.5g}\n" for a, b, x in zip(r, c, v)))
    return M.shape, M.nnz


def read_mtx(path):
    import scipy.io
    with gzip.open(path, "rb") as fh:
        return sp.csr_matrix(scipy.io.mmread(fh))


# =============================================================================
# export
# =============================================================================
def _pick_root(A):
    """Most central cell of the youngest week (bd_retorg.timecourse.pick_root)."""
    w = A.obs["week"].to_numpy(float)
    idx = np.flatnonzero(w == np.nanmin(w))
    P = np.asarray(A.obsm["X_pca"])[idx]
    return int(idx[int(np.argmin(((P - P.mean(0)) ** 2).sum(1)))])


def _dpt(A):
    import scanpy as sc
    sc.tl.diffmap(A, n_comps=min(N_DCS, A.n_obs - 2))
    A.uns["iroot"] = _pick_root(A)
    sc.tl.dpt(A, n_dcs=min(N_DCS, A.obsm["X_diffmap"].shape[1]))
    pt = A.obs["dpt_pseudotime"].to_numpy(float)
    f = np.isfinite(pt)
    r = np.full(len(pt), np.nan)
    r[f] = np.argsort(np.argsort(pt[f])) / max(f.sum() - 1, 1)     # rank-normalised, as run_dpt
    return r


def stage_export():
    import anndata as ad
    import scanpy as sc
    os.makedirs(EXPORT_DIR, exist_ok=True)
    cells = pd.read_csv(os.path.join(RESULTS_DIR, "cells.csv.gz"), index_col=0)
    cells = cells[~cells["sample"].isin(EXCLUDE_SAMPLES)]
    samples = [s for s in TC.SAMPLES if s in set(cells["sample"])]
    todo = [u for u in UNITS if "export" in FORCE or
            not os.path.exists(os.path.join(EXPORT_DIR, u, "unit.json"))]
    if not todo:
        log("  export: cached")
        return
    def G(s, ids):                                      # read per sample, keep only the unit's cells
        return ad.read_h5ad(os.path.join(RESULTS_DIR, "cache", f"{s}_gene.h5ad"))[ids].copy()

    def I(s, ids):
        return ad.read_h5ad(os.path.join(RESULTS_DIR, "cache", f"{s}_iso.h5ad"))[ids].copy()
    meta = _isoform_meta(samples)
    infos = []
    for u in todo:
        members = UNITS[u]
        sel = cells[cells.cell_type.isin(members)]
        if len(sel) < MIN_CELLS:
            log(f"  {u}: skipped ({len(sel)} cells)")
            continue
        if len(sel) > CELLS_PER_UNIT:                      # stratified by sample, as _cap_cells
            frac = CELLS_PER_UNIT / len(sel)
            sel = sel.loc[[i for _, d in sel.groupby("sample")
                           for i in d.sample(n=max(1, round(len(d) * frac)), random_state=SEED).index]]
        gl, il = [], []
        for s in samples:
            ids = sel.index[sel["sample"] == s]
            if len(ids):
                gl.append(G(s, ids))
                il.append(I(s, ids))
        A = ad.concat(gl, join="outer", fill_value=0)
        A.obs = sel.loc[A.obs_names, ["sample", "week", "cell_type"]].copy()
        Ai = ad.concat(il, join="outer", fill_value=0)[A.obs_names]
        counts = sp.csr_matrix(A.X)
        # log-normalised, as the joint object's X
        sc.pp.normalize_total(A, target_sum=1e4)
        sc.pp.log1p(A)
        # the genes R gets as matrix.mtx.gz: HVGs, as the SR joint object carried
        sc.pp.highly_variable_genes(A, n_top_genes=EXPORT_HVG, flavor="seurat")
        exp_genes = A.var_names[A.var["highly_variable"].to_numpy(bool)]
        # re-embed on this unit alone (timecourse.reembed)
        sc.pp.highly_variable_genes(A, n_top_genes=REEMBED_HVG, flavor="seurat")
        v = A[:, A.var["highly_variable"].to_numpy(bool)].copy()
        sc.pp.scale(v, max_value=10)
        sc.tl.pca(v, n_comps=min(REEMBED_PCS, min(v.shape) - 1), svd_solver="randomized",
                  random_state=SEED)
        A.obsm["X_pca"] = np.asarray(v.obsm["X_pca"], dtype=np.float32)
        del v
        if HARMONY_KEY:
            import harmonypy
            pc_raw = A.obsm["X_pca"].copy()
            ho = harmonypy.run_harmony(pc_raw, A.obs.assign(batch=[TC.SAMPLES[x]["batch"] for x in A.obs["sample"]]),
                                       HARMONY_KEY, random_state=SEED, verbose=False)
            Z = np.asarray(ho.Z_corr)
            A.obsm["X_pca"] = np.asarray(Z.T if Z.shape[0] != A.n_obs else Z, dtype=np.float32)
        sc.pp.neighbors(A, n_neighbors=REEMBED_NEIGHBORS,
                        n_pcs=min(REEMBED_PCS, A.obsm["X_pca"].shape[1]), random_state=SEED)
        sc.tl.umap(A, random_state=SEED)
        sc.tl.leiden(A, resolution=LEIDEN_RES, key_added="leiden", flavor="igraph",
                     n_iterations=2, directed=False, random_state=SEED)
        A.obs["dpt"] = _dpt(A)
        weeks = A.obs["week"].to_numpy(float)
        w0 = np.nanmin(weeks)
        share = pd.crosstab(A.obs["leiden"], weeks == w0, normalize="index").reindex(
            columns=[True]).fillna(0.0)[True]
        root_cluster = str(share.idxmax())

        d = os.path.join(EXPORT_DIR, u)
        os.makedirs(d, exist_ok=True)
        gi = A.var_names.get_indexer(exp_genes)
        shape, nnz = write_mtx(sp.csr_matrix(A.X)[:, gi].T, os.path.join(d, "matrix.mtx.gz"))
        with open(os.path.join(d, "genes.txt"), "w") as fh:
            fh.write("\n".join(exp_genes) + "\n")
        with open(os.path.join(d, "cells.txt"), "w") as fh:
            fh.write("\n".join(A.obs_names) + "\n")
        keep = np.asarray((counts > 0).sum(0)).ravel() >= COUNTS_MIN_CELL_FRAC * A.n_obs
        write_mtx(counts[:, keep].T, os.path.join(d, "counts.mtx.gz"))
        with open(os.path.join(d, "counts_genes.txt"), "w") as fh:
            fh.write("\n".join(A.var_names[keep]) + "\n")
        obs = pd.DataFrame({
            "cell": A.obs_names, "sample": A.obs["sample"].astype(str).to_numpy(),
            "week": weeks, "stage": [{"adult": "mature"}.get(TC.SAMPLES[s]["stage"], TC.SAMPLES[s]["stage"])
                                     for s in A.obs["sample"]],
            "batch": [TC.SAMPLES[s]["batch"] for s in A.obs["sample"]],
            "cell_type": A.obs["cell_type"].astype(str).to_numpy(),
            "leiden": A.obs["leiden"].astype(str).to_numpy(), "dpt": A.obs["dpt"].to_numpy()})
        obs.to_csv(os.path.join(d, "obs.csv"), index=False)
        npc = A.obsm["X_pca"].shape[1]
        pd.DataFrame(A.obsm["X_pca"], index=A.obs_names,
                     columns=[f"PC{i + 1}" for i in range(npc)]).to_csv(os.path.join(d, "pca.csv"))
        if HARMONY_KEY:                                   # the PCA before correction, for comparison
            pd.DataFrame(pc_raw, index=A.obs_names,
                         columns=[f"PC{i + 1}" for i in range(npc)]).to_csv(os.path.join(d, "pca_uncorrected.csv"))
        pd.DataFrame(A.obsm["X_umap"], index=A.obs_names,
                     columns=["UMAP1", "UMAP2"]).to_csv(os.path.join(d, "umap.csv"))
        # isoforms: raw counts for the same cells; features seen in >= 1 cell
        Xi = sp.csr_matrix(Ai.X)
        ki = np.asarray((Xi > 0).sum(0)).ravel() >= 1
        write_mtx(Xi[:, ki].T, os.path.join(d, "iso_counts.mtx.gz"))
        iso_ids = Ai.var_names[ki]
        with open(os.path.join(d, "isoforms.txt"), "w") as fh:
            fh.write("\n".join(iso_ids) + "\n")
        meta.reindex(iso_ids).to_csv(os.path.join(d, "isoform_meta.csv.gz"))
        info = {"unit": u, "members": members, "n_cells": int(A.n_obs), "n_genes": int(len(exp_genes)),
                "n_counts_genes": int(keep.sum()), "n_isoforms": int(ki.sum()),
                "n_cells_available": int(len(sel)), "nnz": int(nnz),
                "samples": sorted(set(obs["sample"])), "excluded_samples": EXCLUDE_SAMPLES,
                "weeks": sorted(float(w) for w in np.unique(weeks)),
                "root_week": float(w0), "root_cluster": root_cluster,
                "n_clusters": int(A.obs["leiden"].nunique()), "leiden_resolution": LEIDEN_RES,
                "expression": "log1p-normalised (not counts)", "harmony": HARMONY_KEY,
                "pca": f"Harmony on {HARMONY_KEY}" if HARMONY_KEY else "uncorrected",
                "source": "long-read gene matrix (umi_corrected), cells from lr_isoform_timecourse"}
        json.dump(info, open(os.path.join(d, "unit.json"), "w"), indent=2)
        infos.append(info)
        log(f"  {u}: {A.n_obs} cells, {len(exp_genes)} genes / {int(keep.sum())} count genes / "
            f"{int(ki.sum())} isoforms; {info['n_clusters']} clusters, root = cluster {root_cluster}")
    json.dump({"units": infos, "source": "lr_trajectories.py"},
              open(os.path.join(EXPORT_DIR, "export.json"), "w"), indent=2)


def _isoform_meta(samples):
    """chain annotation (one table for the group) + share of reads from partial-chain tiers."""
    meta = TC.annotation()[["transcript_name", "associated_gene", "mane_select", "transcript_type",
                            "exons", "length"]].copy()
    reasons = []
    for s in samples:
        p = TC.sample_paths(s)["iso_reason"]
        if os.path.exists(p):
            reasons.append(pd.read_csv(p, sep="\t", usecols=["transcript_id", "fb_bestmatch", "total"]))
    if reasons:
        r = pd.concat(reasons).groupby("transcript_id").sum()
        meta["frac_bestmatch"] = (r.fb_bestmatch / r.total.replace(0, np.nan)).reindex(meta.index)
    return meta


# =============================================================================
# branch statistics
# =============================================================================
def _bins(n, B):
    return np.minimum((np.arange(n) * B) // n, B - 1)


def binned_F(X, bins, B):
    """trajectories.R::lineage_degs on a cells x features matrix already in pseudotime order."""
    n = X.shape[0]
    Ind = sp.csr_matrix((np.ones(n), (bins, np.arange(n))), shape=(B, n))
    nb = np.asarray(Ind.sum(1)).ravel()
    S = np.asarray((Ind @ X).todense()) if sp.issparse(X) else Ind @ X
    M = S / nb[:, None]                                        # bins x features
    gm = np.asarray(X.sum(0)).ravel() / n
    ss_between = ((M - gm) ** 2 * nb[:, None]).sum(0)
    X2 = X.multiply(X) if sp.issparse(X) else X ** 2
    ss_total = np.asarray(X2.sum(0)).ravel() - n * gm ** 2
    ss_within = np.maximum(ss_total - ss_between, 1e-12)
    F = (ss_between / (B - 1)) / (ss_within / (n - B))
    rho = spearman_rows(M.T)
    peak = (M.argmax(0) + 1) / B
    return dict(F=F, var_explained=ss_between / (ss_between + ss_within), rho=rho, peak=peak,
                mean=gm, bin_means=M)


def spearman_rows(M):
    """Spearman of every row of M (features x bins) with the bin index."""
    r = stats.rankdata(M, axis=1)
    x = np.arange(M.shape[1]) + 1.0
    r = r - r.mean(1, keepdims=True)
    x = x - x.mean()
    den = np.sqrt((r ** 2).sum(1) * (x ** 2).sum())
    with np.errstate(invalid="ignore", divide="ignore"):
        return (r * x).sum(1) / den


def usage_F(Yi, Ng, bins, B, chunk=1500):
    """Quasi-binomial F for isoform usage: between-bin vs within-bin Pearson dispersion.

    Yi: cells x isoforms counts; Ng: cells x isoforms counts of the isoform's gene.
    between = Pearson X2 of the bin totals around the branch-wide usage (B-1 df);
    within  = Pearson X2 of the cells around their own bin's usage (n_informative-B df).
    """
    n = Yi.shape[0]
    Ind = sp.csr_matrix((np.ones(n), (bins, np.arange(n))), shape=(B, n))
    ys = np.asarray((Ind @ Yi).todense())
    ns = np.asarray((Ind @ Ng).todense())
    p0 = ys.sum(0) / np.maximum(ns.sum(0), 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        pb = np.where(ns > 0, ys / ns, np.nan)
        v0 = p0 * (1 - p0)
        between = ((ys - ns * p0) ** 2).sum(0) / np.maximum(v0, 1e-12)
    within = np.zeros(Yi.shape[1])
    n_inf = np.asarray((Ng > 0).sum(0)).ravel()
    for a in range(0, Yi.shape[1], chunk):
        b = min(a + chunk, Yi.shape[1])
        Yd = Yi[:, a:b].toarray()
        Nd = Ng[:, a:b].toarray()
        pbin = np.nan_to_num(pb[:, a:b])[bins]
        vv = Nd * pbin * (1 - pbin)
        with np.errstate(invalid="ignore", divide="ignore"):
            within[a:b] = np.where(vv > 0, (Yd - Nd * pbin) ** 2 / np.maximum(vv, 1e-12), 0).sum(0)
    F = (between / (B - 1)) / np.maximum(within / np.maximum(n_inf - B, 1), 1e-12)
    fill = np.where(np.isnan(pb), np.nanmean(pb, 0, keepdims=True), pb)
    rho = spearman_rows(fill.T)
    return dict(F=F, rho=rho, bin_usage=pb, mean=p0, n_informative=n_inf)


def show_bins(order_len, n_show):
    edges = np.linspace(0, order_len, n_show + 1).astype(int)
    return edges


def binned_display(X, edges):
    """features x N_BINS_SHOW means (X: cells x features, pseudotime order)."""
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        b = max(b, a + 1)
        blk = X[a:b]
        out.append(np.asarray(blk.mean(0)).ravel())
    return np.stack(out, 1)


def zrows(M):
    mu = np.nanmean(M, 1, keepdims=True)
    sd = np.nanstd(M, 1, keepdims=True)
    sd[sd == 0] = 1
    return np.clip(np.nan_to_num((M - mu) / sd), -Z_CAP, Z_CAP)


def modal(values, edges):
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        b = max(b, a + 1)
        out.append(pd.Series(values[a:b]).mode().iloc[0])
    return out


# =============================================================================
# heatmaps
# =============================================================================
def load_unit(u):
    d = os.path.join(EXPORT_DIR, u)
    obs = pd.read_csv(os.path.join(d, "obs.csv"))
    X = read_mtx(os.path.join(d, "iso_counts.mtx.gz")).T.tocsr()          # cells x isoforms
    X.data = X.data.astype(np.float32)                                    # halves memory (30M+ entries)
    iso = pd.Index([l.strip() for l in open(os.path.join(d, "isoforms.txt"))])
    meta = pd.read_csv(os.path.join(d, "isoform_meta.csv.gz"), index_col=0).reindex(iso)
    G = read_mtx(os.path.join(d, "matrix.mtx.gz")).T.tocsr()              # cells x genes, log1p
    genes = pd.Index([l.strip() for l in open(os.path.join(d, "genes.txt"))])
    return d, obs, X, iso, meta, G, genes


def trajectories_for(u, d, obs):
    """(tool, source dir, lineage, pseudotime, weights) for DPT and any R results present."""
    out = [("dpt", "scanpy", "L1", obs["dpt"].to_numpy(float), np.ones(len(obs)), None)]
    for tool, subs in PREFER.items():
        for sub in subs:
            p = os.path.join(d, sub, f"{tool}_pseudotime.csv")
            if os.path.exists(p):
                pt = pd.read_csv(p).set_index("cell").reindex(obs["cell"])
                for c in [c for c in pt.columns if c.startswith("pt_")]:
                    L = c[3:]
                    dg = os.path.join(d, sub, f"{tool}_degs_{L}.csv")
                    out.append((tool, sub, L, pt[c].to_numpy(float), pt[f"w_{L}"].to_numpy(float),
                                dg if os.path.exists(dg) else None))
                break
    return out


def branch_tables(obs, X, iso, meta, pt, wt, G=None, genes=None, degs_path=None):
    on = np.isfinite(pt) & (wt >= WEIGHT_CUTOFF)
    idx = np.flatnonzero(on)
    if len(idx) < MIN_LINEAGE_CELLS:
        return None
    order = idx[np.argsort(pt[idx], kind="stable")]
    n = len(order)
    B = max(5, min(N_BINS_STAT, n // 20))
    bins = _bins(n, B)
    Y = X[order]                                                        # counts, cells x isoforms
    lib = np.asarray(Y.sum(1)).ravel()
    lib[lib == 0] = 1
    Ln = sp.csr_matrix(Y.multiply(1e4 / lib[:, None]))
    Ln.data = np.log1p(Ln.data)

    # ---- expression: every isoform expressed in >= MIN_EXPRESSED of branch cells
    det = np.asarray((Y > 0).sum(0)).ravel() >= MIN_EXPRESSED * n
    fe = binned_F(Ln[:, det], bins, B)
    ex = pd.DataFrame(dict(transcript_id=iso[det], F=fe["F"], var_explained=fe["var_explained"],
                           rho_pseudotime=fe["rho"], peak=fe["peak"], mean_expr=fe["mean"]))

    # ---- usage: isoform share of its gene (sum of that gene's isoforms)
    gene = meta["associated_gene"].astype(str).to_numpy()
    codes, genes_u = pd.factorize(gene)
    Gm = sp.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)),
                       shape=(len(codes), len(genes_u)))
    Gsum = sp.csr_matrix(Y @ Gm)                                        # cells x genes
    gtot = np.asarray(Gsum.sum(0)).ravel()
    niso = pd.Series(det).groupby(codes).transform("sum").to_numpy()
    cand = det & (gtot[codes] >= USAGE_MIN_GENE_MOLECULES) & (niso >= 2)
    ci = np.flatnonzero(cand)
    Ng = sp.csr_matrix(Gsum[:, codes[ci]])
    fu = usage_F(Y[:, ci], Ng, bins, B)
    # gene trend along the branch (gene = isoform sum, log-normalised)
    Gn = sp.csr_matrix(Gsum.multiply(1e4 / lib[:, None]))
    Gn.data = np.log1p(Gn.data)
    gstat = binned_F(Gn, bins, B)
    sm = pd.DataFrame(fu["bin_usage"]).rolling(5, center=True, min_periods=1).mean().to_numpy()
    rng = np.nanmax(sm, 0) - np.nanmin(sm, 0)
    us = pd.DataFrame(dict(
        transcript_id=iso[ci], gene=gene[ci], F=fu["F"], rho_pseudotime=fu["rho"],
        mean_usage=fu["mean"], usage_range=rng,
        gene_F=gstat["F"][codes[ci]], gene_var_explained=gstat["var_explained"][codes[ci]],
        gene_rho_pseudotime=gstat["rho"][codes[ci]], gene_molecules=gtot[codes[ci]]))
    us["gene_flat"] = us.gene_rho_pseudotime.abs() < GENE_FLAT_ABS_RHO
    us = us[(us.mean_usage >= USAGE_MIN_MEAN) & (us.mean_usage <= USAGE_MAX_MEAN) &
            (us.usage_range >= USAGE_MIN_RANGE)]
    for df in (ex, us):
        m = meta.reindex(df.transcript_id)
        df["transcript_name"] = m.transcript_name.values
        df["mane_select"] = m.mane_select.values
        df["frac_bestmatch"] = m.frac_bestmatch.values if "frac_bestmatch" in m else np.nan
        df["bestmatch_dominated"] = df.frac_bestmatch > BESTMATCH_DOMINATED
    ex = ex.sort_values("F", ascending=False).reset_index(drop=True)
    us = us.sort_values("F", ascending=False).reset_index(drop=True)
    ex.insert(1, "gene", meta.reindex(ex.transcript_id).associated_gene.values)

    # ---- display matrices, 120 bins, as build_r_payload_113.binned_z
    edges = show_bins(n, N_BINS_SHOW)
    # genes: R's own ranking for the branch when present (trajectories.R::lineage_degs on
    # the same matrix.mtx.gz), otherwise the same statistic computed here (DPT)
    Zg, gtab = None, None
    if G is not None:
        Go = G[order]
        if degs_path:
            dg = pd.read_csv(degs_path)
            dg = dg[dg.gene.isin(genes)]
            gtab = pd.DataFrame(dict(gene=dg.gene.values, F=dg.F.values,
                                     rho_pseudotime=dg.rho_pseudotime.values, peak=dg.peak.values))
        else:
            detg = np.asarray((Go > 0).sum(0)).ravel() >= MIN_EXPRESSED * n
            fg = binned_F(Go[:, detg], bins, B)
            gtab = pd.DataFrame(dict(gene=genes[detg], F=fg["F"], rho_pseudotime=fg["rho"],
                                     peak=fg["peak"])).sort_values("F", ascending=False)
        gtab = gtab.reset_index(drop=True)
        cg = genes.get_indexer(gtab.gene.head(TOP_ISOFORMS))
        Zg = zrows(binned_display(Go[:, cg], edges))
    top_e = ex.head(TOP_ISOFORMS)
    ce = iso.get_indexer(top_e.transcript_id)
    Ze = zrows(binned_display(Ln[:, ce], edges))
    top_u = us.head(TOP_ISOFORMS)
    cu = iso.get_indexer(top_u.transcript_id)
    ys = binned_display(Y[:, cu], edges) * np.diff(edges)[None, :]
    ns = binned_display(sp.csr_matrix(Gsum[:, codes[cu]]), edges) * np.diff(edges)[None, :]
    with np.errstate(invalid="ignore", divide="ignore"):
        Ub = np.where(ns > 0, ys / ns, np.nan)
    Zu = zrows(Ub)
    o_obs = obs.iloc[order]
    bt = o_obs["batch"].astype(str).to_numpy()
    purity = float(np.mean([pd.Series(bt[a:max(b, a + 1)]).value_counts(normalize=True).iloc[0]
                            for a, b in zip(edges[:-1], edges[1:])]))
    strips = dict(week=modal(o_obs["week"].to_numpy(), edges),
                  cell_type=modal(o_obs["cell_type"].astype(str).to_numpy(), edges),
                  batch=modal(o_obs["batch"].astype(str).to_numpy(), edges))
    # pseudotime vs week
    w = obs["week"].to_numpy(float)[idx]
    v = pt[idx]
    rho_cell = stats.spearmanr(v, w).statistic
    sm_ = pd.DataFrame(dict(v=v, s=obs["sample"].to_numpy()[idx], w=w)).groupby("s").agg(v=("v", "median"), w=("w", "first"))
    rho_s = stats.spearmanr(sm_.v, sm_.w).statistic if len(sm_) >= 5 else np.nan
    by_week = (pd.DataFrame(dict(w=w, r=pd.Series(v).rank(pct=True).to_numpy()))
               .groupby("w").r.median().round(3).to_dict())
    comp = pd.crosstab(o_obs["cell_type"], o_obs["sample"])
    rank_all = np.full(len(obs), -1.0)
    rank_all[order] = np.arange(n) / max(n - 1, 1)
    return dict(rank_all=rank_all, Zg=Zg, gtab=gtab, purity=purity, n=n, expr=ex, usage=us, Ze=Ze, Zu=Zu, Ue=top_e, Uu=top_u, Ub=Ub, strips=strips,
                rho_cell=rho_cell, rho_sample=rho_s, by_week=by_week, comp=comp,
                dpt_rho=stats.spearmanr(v, obs["dpt"].to_numpy(float)[idx], nan_policy="omit").statistic)


def plot_heat(Z, rows, strips, title, sub, path, kind):
    plt = TC._mpl()
    import matplotlib.colors as mcolors
    from matplotlib.patches import Patch
    weeks = sorted(set(strips["week"]))
    wc = TC.week_colors(weeks)
    # three strips, three colour families, so a strip is never read as another:
    # week = WEEK_PALETTE (blue/orange/aqua/violet...), cell type = the remaining
    # categorical hues, batch = neutral greys/browns
    types = sorted(set(strips["cell_type"]))
    tcol = {t: TYPE_STRIP[i % len(TYPE_STRIP)] for i, t in enumerate(types)}
    batches = sorted(set(strips["batch"]))
    bcol = {b: BATCH_STRIP[i % len(BATCH_STRIP)] for i, b in enumerate(batches)}
    nr = len(rows)
    h = 1.6 + 0.16 * nr
    fig = plt.figure(figsize=(13, h))
    gs = fig.add_gridspec(4, 2, height_ratios=[0.22, 0.22, 0.22, 0.16 * nr], width_ratios=[1, 0.18],
                          hspace=0.06, wspace=0.02, left=0.26, right=0.98, top=1 - 0.9 / h, bottom=0.45 / h)
    for r, (lab, vals, cmap) in enumerate((("week", strips["week"], wc),
                                          ("cell type", strips["cell_type"], tcol),
                                          ("organoid batch", strips["batch"], bcol))):
        a = fig.add_subplot(gs[r, 0])
        keys = list(cmap)
        a.imshow(np.array([[keys.index(v) for v in vals]]), aspect="auto",
                 cmap=mcolors.ListedColormap([cmap[k] for k in keys]), vmin=-0.5, vmax=len(keys) - 0.5,
                 interpolation="nearest")
        a.set_xticks([]); a.set_yticks([0]); a.set_yticklabels([lab], fontsize=7)
        a.tick_params(length=0)
        for s in a.spines.values():
            s.set_visible(False)
        a.grid(False)
        if r == 0:
            a.set_title(title, loc="left", fontsize=10)
    a = fig.add_subplot(gs[3, 0])
    cmap = mcolors.LinearSegmentedColormap.from_list(
        "div", ["#2a78d6", "#8fb8e8", "#f0efec", "#eb9a97", "#e34948"])
    a.imshow(Z, aspect="auto", cmap=cmap, vmin=-Z_CAP, vmax=Z_CAP, interpolation="nearest")
    a.set_yticks(range(nr)); a.set_yticklabels(rows, fontsize=6.5, family="monospace")
    a.set_xticks([]); a.set_xlabel("cells ordered by pseudotime  →   (" + sub + ")", fontsize=8)
    a.tick_params(length=0)
    a.grid(False)
    for s in a.spines.values():
        s.set_visible(False)
    L = fig.add_subplot(gs[:, 1])
    L.axis("off")
    hs = ([Patch(color=wc[w], label=f"w{int(w)}") for w in weeks] + [Patch(color="none", label="")] +
          [Patch(color=tcol[t], label=t.replace("_", " ")) for t in types] + [Patch(color="none", label="")] +
          [Patch(color=bcol[b], label=b) for b in batches])
    L.legend(handles=hs, loc="upper left", fontsize=6.5, frameon=False)
    L.text(0, 0.02, ("z of mean " + ("log expression" if kind in ("expr", "gene") else "usage within gene") +
                     "\nper bin, capped ±%.1f\nblue low · red high\n\n" % Z_CAP +
                     (ROW_KEY.replace("   ", "\n") if kind != "gene" else "") +
                     ("\n[gene flat] |gene ρ| < %.1f along\nthe branch; else the gene's ρ" % GENE_FLAT_ABS_RHO
                      if kind == "usage" else "")), fontsize=6.3, transform=L.transAxes, color=TC.INK2)
    fig.savefig(path, dpi=150)
    fig.savefig(path.replace(".png", ".pdf"))
    plt.close(fig)


def row_labels_expr(df):
    out = []
    for r in df.itertuples():
        tag = " †" if r.bestmatch_dominated else ""
        mane = "*" if r.mane_select == 1 else ""
        out.append(f"{r.transcript_name}{mane}{tag}")
    return out


def row_labels_usage(df):
    out = []
    for r in df.itertuples():
        tag = " †" if r.bestmatch_dominated else ""
        mane = "*" if r.mane_select == 1 else ""
        flat = "  [gene flat]" if r.gene_flat else f"  [gene ρ {r.gene_rho_pseudotime:+.2f}]"
        out.append(f"{r.transcript_name}{mane}{tag}{flat}")
    return out


def stage_heatmaps():
    os.makedirs(OUT_DIR, exist_ok=True)
    summary = []
    for u in UNITS:
        if not os.path.exists(os.path.join(EXPORT_DIR, u, "iso_counts.mtx.gz")):
            continue
        d, obs, X, iso, meta, G, genes = load_unit(u)
        trajs = trajectories_for(u, d, obs)
        log(f"  {u}: {len(obs)} cells, {X.shape[1]} isoforms; trajectories: "
            + ", ".join(sorted(set(f'{t}({s})' for t, s, *_ in trajs))))
        rows = []
        for tool, src, L, pt, wt, degs_path in trajs:
            tag = f"{u}__{tool}__{L}"
            out = os.path.join(OUT_DIR, u, tool)
            os.makedirs(out, exist_ok=True)
            if "heatmaps" not in FORCE and os.path.exists(os.path.join(out, f"{tag}_usage_ranked.csv.gz")):
                s_ = json.load(open(os.path.join(out, f"{tag}_summary.json")))
                rows.append(s_)
                continue
            res = branch_tables(obs, X, iso, meta, pt, wt, G, genes, degs_path)
            if res is None:
                continue
            res["expr"].to_csv(os.path.join(out, f"{tag}_expr_ranked.csv.gz"), index=False)
            res["usage"].to_csv(os.path.join(out, f"{tag}_usage_ranked.csv.gz"), index=False)
            # heat order: by where each row peaks
            oe = np.argsort(res["Ze"].argmax(1), kind="stable")
            ou = np.argsort(np.nan_to_num(res["Zu"]).argmax(1), kind="stable")
            le = [row_labels_expr(res["Ue"])[i] for i in oe]
            lu = [row_labels_usage(res["Uu"])[i] for i in ou]
            src_txt = {"dpt": "scanpy DPT", "monocle3": f"Monocle3, {src}",
                       "slingshot": f"Slingshot, {src}"}[tool]
            rs = res["rho_sample"]
            sub = (f"{src_txt} · {res['n']} cells · ρ week {res['rho_cell']:.2f} cell / "
                   + (f"{rs:.2f} sample" if np.isfinite(rs) else "n/a sample")
                   + f" · bins {res['purity'] * 100:.0f}% one batch")
            plot_heat(res["Ze"][oe], le, res["strips"],
                      f"{u.replace('_', ' ')} · {tool} {L} · top {len(le)} isoforms by expression change",
                      sub, os.path.join(out, f"{tag}_heatmap_isoform_expr.png"), "expr")
            plot_heat(res["Zu"][ou], lu, res["strips"],
                      f"{u.replace('_', ' ')} · {tool} {L} · top {len(lu)} isoforms by usage change",
                      sub, os.path.join(out, f"{tag}_heatmap_isoform_usage.png"), "usage")
            if res["Zg"] is not None:
                og = np.argsort(res["Zg"].argmax(1), kind="stable")
                lg = [res["gtab"].gene.iloc[i] for i in og]
                plot_heat(res["Zg"][og], lg, res["strips"],
                          f"{u.replace('_', ' ')} · {tool} {L} · top {len(lg)} genes changing along pseudotime",
                          sub, os.path.join(out, f"{tag}_heatmap_genes.png"), "gene")
                res["gtab"].to_csv(os.path.join(out, f"{tag}_genes_ranked.csv.gz"), index=False)
            # everything the page needs for this branch
            def pack(Z, o):
                return None if Z is None else base64.b64encode(
                    np.round(np.nan_to_num(Z[o]) * 50).astype(np.int8).tobytes()).decode()
            heat = dict(
                bins=int(N_BINS_SHOW), strips={k: [float(x) if k == "week" else str(x) for x in v]
                                               for k, v in res["strips"].items()},
                genes=None if res["Zg"] is None else dict(
                    rows=lg, z=pack(res["Zg"], og),
                    stats=[[r.gene, round(float(r.F), 1), round(float(r.rho_pseudotime), 2),
                            round(float(r.peak), 2)] for r in res["gtab"].head(12).itertuples()]),
                iso_expr=dict(rows=[res["Ue"].transcript_name.iloc[i] for i in oe],
                              gene=[str(res["Ue"].gene.iloc[i]) for i in oe],
                              mane=[int(res["Ue"].mane_select.iloc[i] == 1) for i in oe],
                              bm=[int(bool(res["Ue"].bestmatch_dominated.iloc[i])) for i in oe],
                              z=pack(res["Ze"], oe)),
                iso_usage=dict(rows=[res["Uu"].transcript_name.iloc[i] for i in ou],
                               gene=[str(res["Uu"].gene.iloc[i]) for i in ou],
                               mane=[int(res["Uu"].mane_select.iloc[i] == 1) for i in ou],
                               bm=[int(bool(res["Uu"].bestmatch_dominated.iloc[i])) for i in ou],
                               flat=[int(bool(res["Uu"].gene_flat.iloc[i])) for i in ou],
                               grho=[round(float(res["Uu"].gene_rho_pseudotime.iloc[i]), 2) for i in ou],
                               z=pack(res["Zu"], ou)),
                rank=base64.b64encode(np.round(res["rank_all"] * 254).astype(np.int16).tobytes()).decode())
            json.dump(heat, open(os.path.join(out, f"{tag}_heat.json"), "w"))
            s_ = dict(unit=u, tool=tool, source=src, lineage=L, n_cells=int(res["n"]),
                      rho_week_cell=round(float(res["rho_cell"]), 3),
                      rho_week_sample=None if not np.isfinite(rs) else round(float(rs), 3),
                      rho_vs_dpt=round(float(res["dpt_rho"]), 3),
                      mean_bin_batch_purity=round(res["purity"], 3),
                      median_rank_by_week=res["by_week"],
                      cell_types={k: int(v) for k, v in res["comp"].sum(1).items()},
                      isoforms_expr_tested=int(len(res["expr"])),
                      isoforms_usage_tested=int(len(res["usage"])),
                      usage_top50_gene_flat=int(res["Uu"].gene_flat.sum()),
                      usage_top50_bestmatch_dominated=int(res["Uu"].bestmatch_dominated.sum()),
                      top_usage=", ".join(res["Uu"].transcript_name.head(12).astype(str)),
                      top_expr=", ".join(res["Ue"].transcript_name.head(12).astype(str)))
            json.dump(s_, open(os.path.join(out, f"{tag}_summary.json"), "w"), indent=1)
            rows.append(s_)
            log(f"    {tool} {L}: {res['n']} cells, rho week {res['rho_cell']:.2f}/"
                f"{rs if np.isfinite(rs) else float('nan'):.2f}; usage top-50 gene-flat "
                f"{s_['usage_top50_gene_flat']}")
        summary += rows
    df = pd.DataFrame(summary)
    if len(df):
        df.drop(columns=["median_rank_by_week", "cell_types"]).to_csv(
            os.path.join(OUT_DIR, "trajectory_summary_lr.csv"), index=False)
    return df


def main():
    log(f"export -> {EXPORT_DIR}")
    stage_export()
    log(f"heatmaps -> {OUT_DIR}")
    stage_heatmaps()
    log("done")


if __name__ == "__main__":
    main()
