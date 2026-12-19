"""Photoreceptor trajectory audit: fixed roots, PAGA + DPT (with branching as a sensitivity run),
export for partitioned Monocle 3, and pre-registered inclusion criteria for every candidate path.

    LR_GROUP=std13 python pr_trajectory_audit.py              # all stages
    LR_GROUP=std13 PR_VARIANT=noLU30 python pr_trajectory_audit.py
    LR_GROUP=std13 python pr_trajectory_audit.py audit        # only some stages

Stages: build -> roots -> dpt -> export_monocle -> (pr_monocle3.R) -> audit
Writes <GROUP_DIR>/pr_audit/<variant>/:
    cells.csv                    the cell set: sample, week, batch, type, label source, root scores
    criteria.json                inclusion criteria, written before any path is scored
    roots.csv                    eligible root cells per root set, with the scores used
    graphs/<emb>_nn<k>/          umap.csv, paga_<res>.csv (connectivities), clusters_<res>.csv
                                 (cluster -> cell type / week / marker summary, annotated after the fit)
    dpt/<run>.csv                raw pseudotime, rank, dpt_groups per cell; dpt_runs.csv (root barcode,
                                 final iroot, grouptips, zero-pseudotime cell)
    monocle_export/<emb>_nn<k>/  matrix.mtx.gz, genes.txt, cells.txt, obs.csv, pca.csv, umap.csv,
                                 root_cells_<set>.txt      (read by pr_monocle3.R)
    audit/paths.csv              one row per candidate path, every criterion and the verdict
    audit/deciles.csv            first / last pseudotime decile by cell type, week, library, batch
    audit/markers.csv            marker change along each path
    audit/stability.csv          endpoint identity under alternate roots and graph settings
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

# =============================================================================
# CONFIG
# =============================================================================
GROUP = os.environ.get("LR_GROUP", "std13")
VARIANT = os.environ.get("PR_VARIANT", "all")
ROOT = os.environ.get("LR_ROOT", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled")
GROUP_DIR = os.path.join(ROOT, GROUP)
CACHE = os.path.join(GROUP_DIR, "results", "cache")             # <S>_gene.h5ad from lr_isoform_timecourse.py
CELLS = os.path.join(GROUP_DIR, "results", "cells.csv.gz")
OUT = os.path.join(GROUP_DIR, "pr_audit", VARIANT)

VARIANTS = {"all": [], "noLU30": ["BD45_FS_ctrl", "BD46"]}      # samples dropped per variant
EXCLUDE_SAMPLES = VARIANTS.get(VARIANT, [])
TYPES = ["Photoreceptor_precursors", "Cone_photoreceptors", "Rod_photoreceptors"]
HIGH_CONF = 0.8                     # notebook_exact, or a kNN label with confidence >= this
CELL_CAP = None                     # None = every high-confidence cell

# embedding (as lr_trajectories.py re-embed)
N_HVG = 2000
N_PCS = 30
EMBEDDINGS = ["uncorrected", "harmony"]
HARMONY_KEY = "sample"
NEIGHBORS = [15, 30]                # 15 = baseline
LEIDEN_RES = [0.6, 0.4]             # 0.6 = baseline
SEED = 0

# roots
ROOT_WEEK_SAMPLES = ["BD174a", "BD180c"]                          # week 20
ROOT_TYPE = "Photoreceptor_precursors"
PROGRAM = ["CRX", "OTX2", "NEUROD1"]                              # precursor program
PHOTOTRANSDUCTION = ["PDE6B", "PDE6G", "SAG", "GNGT1", "GNGT2", "CNGA1", "CNGB3",
                     "GUCA1A", "GUCA1B"]                          # disjoint from the fate markers below
ROOT_SCORE_QUANTILE = 0.75          # eligible = top quarter of the root score in the week-20 pool
ROOT_MIN_GENES_QUANTILE = 0.25      # ... and not among the lowest-count quarter of that pool
ROOT_SETS = {"both": ROOT_WEEK_SAMPLES, "BD174a": ["BD174a"], "BD180c": ["BD180c"]}

# DPT
N_DIFFMAP = 15
N_DCS = [15, 10]                    # 15 = baseline
N_BRANCHINGS = [0, 1, 2]            # 0 = baseline
MIN_GROUP_SIZE = 0.03
SUBSETS = {"precursor_cone": ["Photoreceptor_precursors", "Cone_photoreceptors"],
           "precursor_rod": ["Photoreceptor_precursors", "Rod_photoreceptors"]}

# fate markers: never used for roots
FATE_MARKERS = {"rod": ["NRL", "NR2E3", "GNAT1", "RHO"],
                "cone": ["ARR3", "GNAT2", "PDE6H"]}
EXTRA_MARKERS = {"rod": ["PDE6A", "CNGB1"], "cone": ["THRB", "RXRG", "OPN1SW", "PDE6C"]}   # reported only
FATE_TYPE = {"rod": "Rod_photoreceptors", "cone": "Cone_photoreceptors"}

# inclusion criteria (written to criteria.json before any path is scored)
CRITERIA = dict(
    decile=0.10,                    # first / last 10% of the path's cells in pseudotime order
    start_precursor_min=0.50,       # precursor share of the first decile
    endpoint_purity_min=0.80,       # share of the expected fate in the last decile
    late_week_min=31,               # "later" batch = organoid batch of a sample at week >= this
    late_batch_share_min=0.10,      # a batch counts as support with >= this share of endpoint cells
    late_batches_min=2,
    max_library_share=0.50,         # no single library supplies most endpoint cells
    marker_rho_min=0.50,            # mean Spearman of fate-marker decile means with decile order
    min_path_cells=300,
    stability_jaccard_min=0.30,     # endpoint cells shared with the matching alternate path
)
STAGES = sys.argv[1:] or ["build", "roots", "dpt", "export_monocle", "audit"]
# =============================================================================

T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


def tc_samples():
    import importlib.util
    os.environ["LR_GROUP"] = GROUP
    here = os.path.dirname(os.path.abspath(__file__))
    spec = importlib.util.spec_from_file_location("tc", os.path.join(here, "lr_isoform_timecourse.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.ALL_SAMPLES


# =============================================================================
# build
# =============================================================================
def stage_build():
    import anndata as ad
    import scanpy as sc
    os.makedirs(OUT, exist_ok=True)
    S = tc_samples()
    c = pd.read_csv(CELLS, index_col=0)
    c = c[c.cell_type.isin(TYPES) & ~c["sample"].isin(EXCLUDE_SAMPLES)]
    c = c[(c.label_source == "notebook_exact") | (c.label_confidence >= HIGH_CONF)]
    c = c[[s in S and S[s].get("test", True) for s in c["sample"]]]
    if CELL_CAP and len(c) > CELL_CAP:
        frac = CELL_CAP / len(c)
        c = c.loc[[i for _, d in c.groupby(["sample", "cell_type"])
                   for i in d.sample(n=max(1, round(len(d) * frac)), random_state=SEED).index]]
    log(f"build: {len(c):,} cells, {c['sample'].nunique()} libraries")
    parts = []
    for s in sorted(c["sample"].unique()):
        a = ad.read_h5ad(os.path.join(CACHE, f"{s}_gene.h5ad"))
        parts.append(a[c.index[c["sample"] == s]].copy())
    A = ad.concat(parts, join="outer", fill_value=0)
    A.obs = c.loc[A.obs_names, ["sample", "week", "cell_type", "label_source", "label_confidence",
                                "n_genes"]].copy()
    A.obs["batch"] = [S[s]["batch"] for s in A.obs["sample"]]
    A.obs["chem"] = [S[s]["chem"] for s in A.obs["sample"]]
    A.layers["counts"] = sp.csr_matrix(A.X)
    sc.pp.normalize_total(A, target_sum=1e4)
    sc.pp.log1p(A)
    sc.pp.highly_variable_genes(A, n_top_genes=N_HVG, flavor="seurat")
    v = A[:, A.var["highly_variable"].to_numpy(bool)].copy()
    sc.pp.scale(v, max_value=10)
    sc.tl.pca(v, n_comps=N_PCS, svd_solver="randomized", random_state=SEED)
    A.obsm["X_pca_uncorrected"] = np.asarray(v.obsm["X_pca"], dtype=np.float32)
    del v
    import harmonypy
    ho = harmonypy.run_harmony(A.obsm["X_pca_uncorrected"], A.obs, HARMONY_KEY, random_state=SEED, verbose=False)
    Z = np.asarray(ho.Z_corr)
    A.obsm["X_pca_harmony"] = np.asarray(Z.T if Z.shape[0] != A.n_obs else Z, dtype=np.float32)
    A.write_h5ad(os.path.join(OUT, "base.h5ad"), compression="gzip")
    log("build: base.h5ad written")


def load_base():
    import anndata as ad
    return ad.read_h5ad(os.path.join(OUT, "base.h5ad"))


def gene_matrix(A, genes):
    g = [x for x in genes if x in A.var_names]
    X = A[:, g].X
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    return pd.DataFrame(X, index=A.obs_names, columns=g)


def zscore_mean(A, genes):
    M = gene_matrix(A, genes)
    Z = (M - M.mean()) / M.std(ddof=0).replace(0, 1)
    return Z.mean(1), list(M.columns)


# =============================================================================
# roots
# =============================================================================
def stage_roots():
    A = load_base()
    prog, gp = zscore_mean(A, PROGRAM)
    photo, gt = zscore_mean(A, PHOTOTRANSDUCTION)
    obs = A.obs.copy()
    obs["program"] = prog.values
    obs["phototransduction"] = photo.values
    obs["root_score"] = obs["program"] - obs["phototransduction"]
    pool = obs[obs["sample"].isin(ROOT_WEEK_SAMPLES) & (obs.cell_type == ROOT_TYPE)]
    thr = pool.root_score.quantile(ROOT_SCORE_QUANTILE)
    gthr = pool.n_genes.quantile(ROOT_MIN_GENES_QUANTILE)
    obs["root_eligible"] = obs.index.isin(pool.index[(pool.root_score >= thr) & (pool.n_genes >= gthr)])
    rho_counts = stats.spearmanr(pool.root_score, pool.n_genes).statistic
    rows = []
    for name, ss in ROOT_SETS.items():
        el = obs.index[obs.root_eligible & obs["sample"].isin(ss)]
        rows += [dict(root_set=name, cell=x) for x in el]
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "roots.csv"), index=False)
    obs.to_csv(os.path.join(OUT, "cells.csv"))
    el = obs[obs.root_eligible]
    summ = dict(program_genes=gp, phototransduction_genes=gt, pool=len(pool),
                eligible=int(obs.root_eligible.sum()),
                eligible_by_sample={k: int(v) for k, v in el["sample"].astype(str).value_counts().items()},
                root_score_threshold=float(thr), min_genes_threshold=float(gthr),
                rho_root_score_vs_genes_in_pool=float(rho_counts),
                median_genes_pool=float(pool.n_genes.median()), median_genes_eligible=float(el.n_genes.median()))
    json.dump(summ, open(os.path.join(OUT, "roots_summary.json"), "w"), indent=1)
    json.dump(dict(CRITERIA=CRITERIA, FATE_MARKERS=FATE_MARKERS, EXTRA_MARKERS=EXTRA_MARKERS,
                   ROOT=dict(samples=ROOT_WEEK_SAMPLES, type=ROOT_TYPE, program=PROGRAM,
                             phototransduction=PHOTOTRANSDUCTION, score_quantile=ROOT_SCORE_QUANTILE,
                             min_genes_quantile=ROOT_MIN_GENES_QUANTILE),
                   written=time.strftime("%Y-%m-%d %H:%M:%S")),
              open(os.path.join(OUT, "criteria.json"), "w"), indent=1)
    log(f"roots: {summ['eligible']} eligible of {len(pool)} week-20 precursors "
        f"({summ['eligible_by_sample']}); rho(root score, genes) in pool {rho_counts:.2f}")


def root_cells(name):
    r = pd.read_csv(os.path.join(OUT, "roots.csv"))
    return r.cell[r.root_set == name].tolist()


def central_cell(A, cells, rep):
    """eligible cell closest to the eligible centroid in the representation the graph uses"""
    idx = A.obs_names.get_indexer(cells)
    P = np.asarray(A.obsm[rep])[idx]
    return int(idx[int(np.argmin(((P - P.mean(0)) ** 2).sum(1)))])


# =============================================================================
# graphs, PAGA, DPT
# =============================================================================
def graph(A, emb, k):
    import scanpy as sc
    A.obsm["X_pca"] = A.obsm[f"X_pca_{emb}"]
    sc.pp.neighbors(A, n_neighbors=k, n_pcs=N_PCS, use_rep="X_pca", random_state=SEED)
    return A


def cluster_table(A, key):
    obs = A.obs
    ct = pd.crosstab(obs[key], obs.cell_type, normalize="index").round(3)
    ct.columns = [f"frac_{c}" for c in ct.columns]
    wk = obs.groupby(key, observed=True).week.agg(["median", "min", "max"]).add_prefix("week_")
    lib = obs.groupby(key, observed=True)["sample"].agg(lambda s: s.value_counts(normalize=True).iloc[0]).rename("top_library_share")
    n = obs[key].value_counts().rename("n_cells")
    mk = gene_matrix(A, PROGRAM + PHOTOTRANSDUCTION[:3] + sum(FATE_MARKERS.values(), []))
    mk = mk.groupby(obs[key].values).mean().round(3).add_prefix("mean_")
    return pd.concat([n, ct, wk, lib, mk], axis=1)


def stage_dpt():
    import scanpy as sc
    A0 = load_base()
    obs_all = pd.read_csv(os.path.join(OUT, "cells.csv"), index_col=0)
    os.makedirs(os.path.join(OUT, "dpt"), exist_ok=True)
    runs = []
    for emb in EMBEDDINGS:
        for k in NEIGHBORS:
            gd = os.path.join(OUT, "graphs", f"{emb}_nn{k}")
            os.makedirs(gd, exist_ok=True)
            A = graph(A0.copy(), emb, k)
            sc.tl.umap(A, random_state=SEED)
            pd.DataFrame(A.obsm["X_umap"], index=A.obs_names, columns=["UMAP1", "UMAP2"]).to_csv(
                os.path.join(gd, "umap.csv"))
            for res in LEIDEN_RES:
                key = f"leiden_{res}"
                sc.tl.leiden(A, resolution=res, key_added=key, flavor="igraph", n_iterations=2,
                             directed=False, random_state=SEED)
                sc.tl.paga(A, groups=key)
                C = A.uns["paga"]["connectivities"].toarray()
                cats = list(A.obs[key].cat.categories)
                pd.DataFrame(C, index=cats, columns=cats).round(4).to_csv(os.path.join(gd, f"paga_{res}.csv"))
                cluster_table(A, key).to_csv(os.path.join(gd, f"clusters_{res}.csv"))
                A.obs[[key]].to_csv(os.path.join(gd, f"leiden_{res}.csv"))
            sc.tl.diffmap(A, n_comps=N_DIFFMAP)
            for rs in ROOT_SETS:
                iroot = central_cell(A, root_cells(rs), "X_pca")
                for nd in N_DCS:
                    for nb in N_BRANCHINGS:
                        name = f"{emb}_nn{k}_dcs{nd}_br{nb}_root{rs}"
                        B = A.copy()
                        B.uns["iroot"] = iroot
                        try:
                            sc.tl.dpt(B, n_dcs=nd, n_branchings=nb, min_group_size=MIN_GROUP_SIZE)
                        except Exception as e:                      # branching can fail to split
                            log(f"  {name}: failed ({e})")
                            continue
                        runs.append(save_dpt(B, name, dict(embedding=emb, neighbors=k, n_dcs=nd,
                                                           n_branchings=nb, root_set=rs, subset="all",
                                                           root_cell=A.obs_names[iroot])))
            # maturation orderings inside two subsets, baseline settings, both roots
            for sub, types in SUBSETS.items():
                if k != NEIGHBORS[0]:
                    continue
                Bs = A0[A0.obs.cell_type.isin(types)].copy()
                Bs = graph(Bs, emb, k)
                sc.tl.diffmap(Bs, n_comps=N_DIFFMAP)
                for rs in ROOT_SETS:
                    iroot = central_cell(Bs, root_cells(rs), "X_pca")
                    Bs.uns["iroot"] = iroot
                    sc.tl.dpt(Bs, n_dcs=N_DCS[0], n_branchings=0)
                    name = f"{emb}_nn{k}_dcs{N_DCS[0]}_br0_root{rs}_{sub}"
                    runs.append(save_dpt(Bs, name, dict(embedding=emb, neighbors=k, n_dcs=N_DCS[0],
                                                        n_branchings=0, root_set=rs, subset=sub,
                                                        root_cell=Bs.obs_names[iroot])))
            log(f"dpt: {emb} nn{k} done ({len(runs)} runs)")
    pd.DataFrame(runs).to_csv(os.path.join(OUT, "dpt", "dpt_runs.csv"), index=False)


def save_dpt(B, name, meta):
    pt = B.obs["dpt_pseudotime"].to_numpy(float)
    f = np.isfinite(pt)
    rank = np.full(len(pt), np.nan)
    rank[f] = stats.rankdata(pt[f]) / f.sum()
    df = pd.DataFrame(dict(pseudotime=pt, rank=rank), index=B.obs_names)
    if "dpt_groups" in B.obs:
        df["dpt_groups"] = B.obs["dpt_groups"].astype(str).values
    else:
        df["dpt_groups"] = "0"
    df.to_csv(os.path.join(OUT, "dpt", f"{name}.csv"), float_format="%.6g")
    z = B.obs_names[int(np.nanargmin(np.where(f, pt, np.inf)))]
    tips = B.uns.get("dpt_grouptips")
    meta.update(run=name, final_iroot=B.obs_names[int(B.uns["iroot"])], zero_cell=z,
                zero_sample=B.obs.loc[z, "sample"], zero_week=float(B.obs.loc[z, "week"]),
                zero_type=B.obs.loc[z, "cell_type"],
                grouptips=";".join(B.obs_names[np.asarray(t, int)].str.cat(sep=",") if np.size(t) else ""
                                   for t in tips) if tips is not None else "",
                groups=";".join(f"{g}:{n}" for g, n in df.dpt_groups.value_counts().sort_index().items()),
                n_finite=int(f.sum()))
    return meta


# =============================================================================
# Monocle 3 export
# =============================================================================
def write_mtx(M, path):
    import gzip
    M = sp.coo_matrix(M)
    with gzip.open(path, "wt", compresslevel=4) as fh:
        fh.write("%%MatrixMarket matrix coordinate real general\n")
        fh.write(f"{M.shape[0]} {M.shape[1]} {M.nnz}\n")
        step = 2_000_000
        for a in range(0, M.nnz, step):
            r, c, v = M.row[a:a + step] + 1, M.col[a:a + step] + 1, M.data[a:a + step]
            fh.write("".join(f"{x} {y} {z:.5g}\n" for x, y, z in zip(r, c, v)))


def stage_export_monocle():
    A = load_base()
    hv = A.var_names[A.var["highly_variable"].to_numpy(bool)]
    for emb in EMBEDDINGS:
        for k in NEIGHBORS:
            d = os.path.join(OUT, "monocle_export", f"{emb}_nn{k}")
            os.makedirs(d, exist_ok=True)
            um = pd.read_csv(os.path.join(OUT, "graphs", f"{emb}_nn{k}", "umap.csv"), index_col=0)
            if not os.path.exists(os.path.join(d, "matrix.mtx.gz")):
                gi = A.var_names.get_indexer(hv)
                write_mtx(sp.csr_matrix(A.X)[:, gi].T, os.path.join(d, "matrix.mtx.gz"))
                open(os.path.join(d, "genes.txt"), "w").write("\n".join(hv) + "\n")
                open(os.path.join(d, "cells.txt"), "w").write("\n".join(A.obs_names) + "\n")
            A.obs.assign(cell=A.obs_names)[["cell", "sample", "week", "batch", "cell_type"]].to_csv(
                os.path.join(d, "obs.csv"), index=False)
            pd.DataFrame(A.obsm[f"X_pca_{emb}"], index=A.obs_names,
                         columns=[f"PC{i + 1}" for i in range(N_PCS)]).to_csv(os.path.join(d, "pca.csv"),
                                                                               float_format="%.5g")
            um.reindex(A.obs_names).to_csv(os.path.join(d, "umap.csv"), float_format="%.5g")
            for rs in ROOT_SETS:
                open(os.path.join(d, f"root_cells_{rs}.txt"), "w").write("\n".join(root_cells(rs)) + "\n")
            json.dump(dict(embedding=emb, neighbors=k, group=GROUP, variant=VARIANT),
                      open(os.path.join(d, "export.json"), "w"))
            log(f"export_monocle: {d}")


# =============================================================================
# audit
# =============================================================================
def candidate_paths():
    """(source, run, path, cells in pseudotime order, pseudotime, meta) for every DPT and Monocle 3 path"""
    out = []
    R = pd.read_csv(os.path.join(OUT, "dpt", "dpt_runs.csv"))
    for _, r in R.iterrows():
        d = pd.read_csv(os.path.join(OUT, "dpt", f"{r.run}.csv"), index_col=0, dtype={"dpt_groups": str})
        d = d[np.isfinite(d.pseudotime)]
        meta = r.to_dict()
        if r.n_branchings == 0:
            out.append(("dpt", r.run, "all", d.sort_values("pseudotime"), meta))
            continue
        rg = d.loc[r.root_cell, "dpt_groups"] if r.root_cell in d.index else d.dpt_groups.mode()[0]
        for g in sorted(set(d.dpt_groups) - {rg}):
            s = d[d.dpt_groups.isin([rg, g])]
            out.append(("dpt", r.run, f"group{g}", s.sort_values("pseudotime"), meta))
        if d.dpt_groups.nunique() == 1:
            out.append(("dpt", r.run, "all", d.sort_values("pseudotime"), meta))
    mdir = os.path.join(OUT, "monocle3")
    if os.path.exists(os.path.join(mdir, "monocle_runs.csv")):
        M = pd.read_csv(os.path.join(mdir, "monocle_runs.csv"))
        for _, r in M.iterrows():
            p = os.path.join(mdir, r.run, "path_cells.csv")
            if not os.path.exists(p):
                continue
            pc = pd.read_csv(p)
            for path, s in pc.groupby("path"):
                s = s.set_index("cell").sort_values("pseudotime")
                out.append(("monocle3", r.run, path, s, r.to_dict()))
    return out


def fate_of(last):
    sh = {f: (last.cell_type == FATE_TYPE[f]).mean() for f in FATE_TYPE}
    return max(sh, key=sh.get), sh


def stage_audit():
    A = load_base()
    obs = pd.read_csv(os.path.join(OUT, "cells.csv"), index_col=0)
    crit = json.load(open(os.path.join(OUT, "criteria.json")))["CRITERIA"]
    mk = gene_matrix(A, sum(FATE_MARKERS.values(), []) + sum(EXTRA_MARKERS.values(), []))
    adir = os.path.join(OUT, "audit")
    os.makedirs(adir, exist_ok=True)
    rows, dec, mrows, ends = [], [], [], {}
    for src, run, path, s, meta in candidate_paths():
        n = len(s)
        if n < crit["min_path_cells"]:
            continue
        o = obs.reindex(s.index)
        q = max(1, int(round(crit["decile"] * n)))
        first, last = o.iloc[:q], o.iloc[-q:]
        fate, share = fate_of(last)
        key = f"{src}|{run}|{path}"
        ends[key] = set(last.index)
        for part, sub in (("first", first), ("last", last)):
            for col in ("cell_type", "week", "sample", "batch"):
                for v, f in sub[col].value_counts(normalize=True).items():
                    dec.append(dict(source=src, run=run, path=path, decile=part, variable=col, value=v,
                                    share=round(f, 4)))
        lib_share = last["sample"].value_counts(normalize=True)
        late = last[last.week >= crit["late_week_min"]]
        bsh = late.batch.value_counts() / len(last)
        late_batches = sorted(bsh.index[bsh >= crit["late_batch_share_min"]])
        # fate markers: decile means along the path
        bins = np.minimum((np.arange(n) * 10) // n, 9)
        M = mk.reindex(s.index)
        means = M.groupby(bins).mean()
        rhos = {g: stats.spearmanr(np.arange(10), means[g]).statistic for g in M.columns}
        gain = {g: float(M[g].iloc[-q:].mean() - M[g].iloc[:q].mean()) for g in M.columns}
        for g in M.columns:
            mrows.append(dict(source=src, run=run, path=path, gene=g, first=round(float(M[g].iloc[:q].mean()), 4),
                              last=round(float(M[g].iloc[-q:].mean()), 4), gain=round(gain[g], 4),
                              rho_deciles=round(float(rhos[g]), 3) if np.isfinite(rhos[g]) else None))
        core = FATE_MARKERS[fate]
        marker_ok = all(gain[g] > 0 for g in core if g in gain) and \
            np.nanmean([rhos[g] for g in core if g in rhos]) >= crit["marker_rho_min"]
        libmed = o.assign(r=np.arange(n)).groupby("sample").agg(r=("r", "median"), week=("week", "first"))
        rho_lib = stats.spearmanr(libmed.week, libmed.r).statistic if len(libmed) > 2 else np.nan
        row = dict(source=src, run=run, path=path, n_cells=n, embedding=meta.get("embedding"),
                   neighbors=meta.get("neighbors"), root_set=meta.get("root_set"),
                   subset=meta.get("subset", "all"), n_branchings=meta.get("n_branchings"),
                   n_dcs=meta.get("n_dcs"), partition=meta.get("use_partition"),
                   minimal_branch_len=meta.get("minimal_branch_len"),
                   zero_cell=s.index[0], zero_sample=o.iloc[0]["sample"], zero_week=o.iloc[0].week,
                   zero_type=o.iloc[0].cell_type,
                   start_precursor=round((first.cell_type == "Photoreceptor_precursors").mean(), 3),
                   start_week_median=first.week.median(), end_week_median=last.week.median(),
                   fate=fate, end_rod=round(share["rod"], 3), end_cone=round(share["cone"], 3),
                   end_purity=round(share[fate], 3), top_end_library=lib_share.index[0],
                   top_end_library_share=round(lib_share.iloc[0], 3), late_batches=",".join(late_batches),
                   n_late_batches=len(late_batches), marker_rho=round(float(np.nanmean([rhos[g] for g in core])), 3),
                   marker_gain_all=bool(all(gain[g] > 0 for g in core)), rho_library_median_vs_week=round(float(rho_lib), 3))
        row["pass_start"] = row["start_precursor"] >= crit["start_precursor_min"]
        row["pass_purity"] = row["end_purity"] >= crit["endpoint_purity_min"]
        row["pass_batches"] = row["n_late_batches"] >= crit["late_batches_min"]
        row["pass_library"] = row["top_end_library_share"] <= crit["max_library_share"]
        row["pass_markers"] = bool(marker_ok)
        rows.append(row)
    P = pd.DataFrame(rows)
    # stability: each baseline path against runs that change one setting (root set, neighbours,
    # n_dcs for DPT; minimal branch length or partitions for Monocle 3); the matching path in the
    # alternate run is the one sharing most endpoint cells
    VARY = {"dpt": ["root_set", "neighbors", "n_dcs"],
            "monocle3": ["root_set", "neighbors", "minimal_branch_len", "partition"]}
    BASE = dict(root_set="both", neighbors=NEIGHBORS[0], n_dcs=N_DCS[0], minimal_branch_len=10, partition=True)
    FIX = ["source", "embedding", "subset", "n_branchings"]
    def norm(x):
        if isinstance(x, (bool, np.bool_)):
            return str(bool(x))
        if isinstance(x, str) and x.upper() in ("TRUE", "FALSE"):
            return str(x.upper() == "TRUE")
        try:
            f = float(x)
            return "nan" if not np.isfinite(f) else (str(int(f)) if f == int(f) else str(f))
        except (TypeError, ValueError):
            return str(x)
    for c in ["root_set", "neighbors", "n_dcs", "minimal_branch_len", "partition", "embedding", "subset",
              "n_branchings"]:
        P[c] = P[c].map(norm)
    BASE = {k: norm(v) for k, v in BASE.items()}
    P["baseline"] = [all(r[f] == BASE[f] for f in VARY[r.source]) for _, r in P.iterrows()]
    stab = []
    for i, r in P[P.baseline].iterrows():
        e = ends[f"{r.source}|{r.run}|{r.path}"]
        for f in VARY[r.source]:
            m = np.ones(len(P), bool)
            for x in FIX + [v for v in VARY[r.source] if v != f]:
                m &= (P[x] == r[x]).to_numpy()
            m &= (P[f] != r[f]).to_numpy()
            for alt_run, A_ in P[m].groupby("run"):
                js = [(len(e & ends[f"{a.source}|{a.run}|{a.path}"]) / max(len(e | ends[f"{a.source}|{a.run}|{a.path}"]), 1),
                       a.path, a.fate) for _, a in A_.iterrows()]
                j, ap, af = max(js)
                stab.append(dict(source=r.source, run=r.run, path=r.path, varied=f, alt_run=alt_run,
                                 alt_path=ap, jaccard=round(j, 3), same_fate=af == r.fate))
    St = pd.DataFrame(stab)
    St.to_csv(os.path.join(adir, "stability.csv"), index=False)
    if len(St):
        agg = St.groupby(["source", "run", "path"]).agg(n_alt=("alt_run", "size"), min_jaccard=("jaccard", "min"),
                                                         all_same_fate=("same_fate", "all")).reset_index()
        P = P.merge(agg, on=["source", "run", "path"], how="left")
    else:
        P["n_alt"], P["min_jaccard"], P["all_same_fate"] = 0, np.nan, False
    P["pass_stability"] = P.all_same_fate.fillna(False).astype(bool) & (P.min_jaccard >= crit["stability_jaccard_min"])
    # secondary (added after the first std13 audit, reported next to the pre-registered rule): the
    # endpoint identity holds at the level of fate when every alternate run has a path of the same
    # fate that passes start, purity, batches, library and markers
    ok = P.pass_start & P.pass_purity & P.pass_batches & P.pass_library & P.pass_markers
    fate_ok = []
    for i, r in P.iterrows():
        if not r.baseline or len(St) == 0 or not ok[i]:
            fate_ok.append(np.nan)
            continue
        alts = St[(St.source == r.source) & (St.run == r.run) & (St.path == r.path)].alt_run.unique()
        fate_ok.append(all(((P.run == a) & (P.fate == r.fate) & ok).any() for a in alts) if len(alts) else np.nan)
    P["fate_stable"] = fate_ok
    P["include"] = P.baseline & P[["pass_start", "pass_purity", "pass_batches", "pass_library",
                                   "pass_markers", "pass_stability"]].all(1)
    P.to_csv(os.path.join(adir, "paths.csv"), index=False)
    pd.DataFrame(dec).to_csv(os.path.join(adir, "deciles.csv"), index=False)
    pd.DataFrame(mrows).to_csv(os.path.join(adir, "markers.csv"), index=False)
    log(f"audit: {len(P)} paths ({int(P.baseline.sum())} baseline), {int(P.include.sum())} pass every criterion")


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    for st in STAGES:
        log(f"== {st}")
        globals()[f"stage_{st}"]()
