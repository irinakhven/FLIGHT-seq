"""Payload for "Deciphering isoform usage in retinal organoid lineages" (std13, Harmony by sample).

    LR_GROUP=std13 python build_lineage_page_data.py

Selected lineages:
  rod, cone        Monocle 3 paths from the photoreceptor audit (pr_audit/all, read from pr_page.json)
  photoreceptors   DPT over all high-confidence photoreceptors (same source)
  glia             Monocle 3 path L4 of the std13 Progenitor_glia run on the Harmony export (lr_trajectories.py,
                   pr_monocle-free run of the timecourse page): the only glia path whose Muller-glia markers rise
                   and whose endpoint is not one batch. A DPT from week-20 progenitors (NEW_SKIPPED below) ended in
                   the LU-30 week-29 batch with Muller markers falling, so it is not shown.
  bipolar          new DPT: bipolar-cell maturation within the class, rooted on week-20 bipolar cells with the
                   lowest GRM6 / TRPM1 / CABP5 score, checked with held-out markers (PRKCA, PCP2, ISL1, VSX1)
Writes pr_audit/all/page/lineages.json (+ lineages_summary.csv).
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import importlib.util
import json
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

# =============================================================================
# CONFIG
# =============================================================================
GROUP = os.environ.get("LR_GROUP", "std13")
ROOT = os.environ.get("LR_ROOT", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled")
CODE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(ROOT, GROUP, "pr_audit", "all")
PR_PAGE = os.path.join(D, "page", "pr_page.json")
OUT = os.path.join(D, "page", "lineages.json")
FROM_PR = [  # (key, label, run|tool|L in pr_page.json, expected fate)
    ("rod", "Rod photoreceptors · Monocle 3", "harmony|monocle3|L6", "Rod_photoreceptors"),
    ("cone", "Cone photoreceptors · Monocle 3", "harmony|monocle3|L9", "Cone_photoreceptors"),
    ("pr_dpt", "All photoreceptors · DPT", "harmony|dpt|L1", None),
]
FROM_UNIT = {  # key: (label, unit, tool, lineage, held-out markers, expected fate)
    "glia": ("Progenitors → Müller glia · Monocle 3", "Progenitor_glia", "monocle3", "L4",
             ["CLU", "SLC1A3", "CRYM", "DKK3", "RLBP1", "GLUL"], "Muller_glia"),
}
UNIT_PAGE = os.path.join(ROOT, "page", f"{GROUP}.json")          # build_pooled_page.py payload
NEW_SKIPPED = {
    "glia": dict(label="Progenitors → Müller glia · DPT", types=["Retinal_progenitors", "Muller_glia"],
                 root_type="Retinal_progenitors", up=["SFRP2", "FGF19", "CCND1", "HES5"], down=["RLBP1", "GLUL"],
                 heldout=["CLU", "SLC1A3", "CRYM", "DKK3"], fate="Muller_glia"),
}
NEW = {
    "bipolar": dict(label="Bipolar-cell maturation · DPT", types=["Bipolar_cells"], root_type="Bipolar_cells",
                    up=[], down=["GRM6", "TRPM1", "CABP5"], heldout=["PRKCA", "PCP2", "ISL1", "VSX1"],
                    fate="Bipolar_cells"),
}
HIGH_CONF = 0.8
ROOT_SAMPLES = ["BD174a", "BD180c"]
ROOT_SCORE_Q, ROOT_GENES_Q = 0.75, 0.25
N_HVG, N_PCS, K, N_DC = 2000, 30, 15, 15
ISO_MIN_CELLS = 30
DECILE = 0.10
LATE_WEEK = 31
EXAMPLE_PATHS = ["harmony|monocle3|L6", "harmony|monocle3|L9", "harmony|dpt|L1"]
SEED = 0
# =============================================================================


def load_bp():
    spec = importlib.util.spec_from_file_location("bp", os.path.join(CODE, "build_pr_page_data.py"))
    bp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bp)
    return bp


def zmean(A, genes):
    g = [x for x in genes if x in A.var_names]
    if not g:
        return np.zeros(A.n_obs)
    X = A[:, g].X
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    Z = (X - X.mean(0)) / np.where(X.std(0) > 0, X.std(0), 1)
    return Z.mean(1)


def path_summary(obs, order, heldout, fate, gene_df):
    n = len(order)
    q = max(1, int(round(DECILE * n)))
    o = obs.iloc[order]
    first, last = o.iloc[:q], o.iloc[-q:]
    comp = lambda d: {k: round(float(v), 3) for k, v in d.cell_type.value_counts(normalize=True).items()}
    wk = lambda d: {str(int(k)): round(float(v), 3) for k, v in d.week.value_counts(normalize=True).sort_index().items()}
    lib = last["sample"].value_counts(normalize=True)
    late = last[last.week >= LATE_WEEK].batch.value_counts() / len(last)
    bins = np.minimum((np.arange(n) * 10) // n, 9)
    M = gene_df.iloc[order]
    mk = {}
    for g in M.columns:
        means = M[g].groupby(bins).mean().values
        mk[g] = dict(first=round(float(M[g].iloc[:q].mean()), 3), last=round(float(M[g].iloc[-q:].mean()), 3),
                     rho=round(float(stats.spearmanr(np.arange(10), means).statistic), 3), deciles=[round(float(x), 3) for x in means])
    lm = o.assign(r=np.arange(n)).groupby("sample").agg(r=("r", "median"), w=("week", "first"))
    return dict(n=n, first=comp(first), last=comp(last), first_week=wk(first), last_week=wk(last),
                end_fate_share=round(float((last.cell_type == fate).mean()), 3) if fate else None,
                top_end_library=str(lib.index[0]), top_end_library_share=round(float(lib.iloc[0]), 3),
                late_batches=sorted(late.index[late >= 0.10].astype(str).tolist()),
                rho_library_median_vs_week=round(float(stats.spearmanr(lm.w, lm.r).statistic), 3),
                zero=dict(sample=str(o.iloc[0]["sample"]), week=float(o.iloc[0].week), type=str(o.iloc[0].cell_type)),
                markers=mk)


def main():
    import anndata as ad
    import scanpy as sc
    import harmonypy
    bp = load_bp()
    L = bp.load_traj()
    TC = L.TC
    PRP = json.load(open(PR_PAGE))
    allc = pd.read_csv(os.path.join(TC.OUT_DIR, "cells.csv.gz"), index_col=0)
    gu = pd.read_csv(os.path.join(TC.OUT_DIR, "umap_uncorrected_all_cells.csv"), index_col=0).reindex(allc.index)
    allc["batch"] = [TC.SAMPLES[s]["batch"] for s in allc["sample"]]
    weeks = sorted(allc.week.unique())
    types = sorted(allc.cell_type.unique())
    batches = sorted(allc.batch.astype(str).unique())
    samples = sorted(allc["sample"].unique(), key=lambda s: (TC.SAMPLES[s]["week"], s))
    G = dict(n=int(len(allc)), x_h=bp.q16(allc.umap1), y_h=bp.q16(allc.umap2), x_u=bp.q16(gu.umap1), y_u=bp.q16(gu.umap2),
             week=bp.b64(np.array([weeks.index(w) for w in allc.week], np.uint8)),
             ct=bp.b64(np.array([types.index(t) for t in allc.cell_type], np.uint8)),
             batch=bp.b64(np.array([batches.index(str(b)) for b in allc.batch], np.uint8)),
             sample=bp.b64(np.array([samples.index(s) for s in allc["sample"]], np.uint8)),
             weeks=[float(w) for w in weeks], cellTypes=types, batches=batches, samples=samples)
    lineages, order_keys, rows = {}, [], []

    # ---- photoreceptor lineages from the audit page
    pr_cells = pd.read_csv(os.path.join(D, "cells.csv"), index_col=0)
    base_names = pd.Index(ad.read_h5ad(os.path.join(D, "base.h5ad"), backed="r").obs_names)
    gidx_pr = allc.index.get_indexer(base_names)
    for key, label, pk, fate in FROM_PR:
        run, tool, Lb = pk.split("|")
        b = PRP["runs"][run]["units"]["Photoreceptors"]["tools"][tool]["branches"][Lb]
        rank = np.frombuffer(bp.base64.b64decode(b["heat"]["rank"]), np.int16)
        on = np.flatnonzero(rank >= 0)
        pu_idx = np.frombuffer(bp.base64.b64decode(b["pathUmap"]["idx"]), np.int32)
        pos = {c: j for j, c in enumerate(pu_idx)}
        px = np.frombuffer(bp.base64.b64decode(b["pathUmap"]["x"]), np.int16)
        py = np.frombuffer(bp.base64.b64decode(b["pathUmap"]["y"]), np.int16)
        sel = [pos[c] for c in on]
        a = b.get("audit") or {}
        lineages[key] = dict(label=label, source=pk, method="Monocle 3" if tool == "monocle3" else "DPT",
                             gidx=bp.b64(gidx_pr[on].astype(np.int32)), rank=bp.b64(rank[on]),
                             px=bp.b64(px[sel]), py=bp.b64(py[sel]), heat={k: v for k, v in b["heat"].items() if k != "rank"},
                             n_cells=b["n_cells"], rho_cell=b["rho_cell"], rho_sample=b["rho_sample"], purity=b["purity"],
                             byWeek=b["byWeek"], usage_flat=b["usage_flat"], audit=a)
        order_keys.append(key)
        log_ = f"{key}: {b['n_cells']} cells"
        print(log_, flush=True)

    # ---- lineages from the timecourse page (lr_trajectories.py, Harmony export)
    UP = json.load(open(UNIT_PAGE))
    for key, (label, unit, tool, Lb, held, fate) in FROM_UNIT.items():
        b = UP["runs"]["harmony"]["units"][unit]["tools"][tool]["branches"][Lb]
        ed = os.path.join(ROOT, GROUP, "r_export_lr_harmony", unit)
        uobs = pd.read_csv(os.path.join(ed, "obs.csv"))
        rank = np.frombuffer(bp.base64.b64decode(b["heat"]["rank"]), np.int16)
        on = np.flatnonzero(rank >= 0)
        cells_on = uobs.cell.values[on]
        pca = pd.read_csv(os.path.join(ed, "pca.csv"), index_col=0).reindex(cells_on).to_numpy()
        A = ad.AnnData(np.zeros((len(on), 1), np.float32))
        A.obsm["X_pca"] = pca
        sc.pp.neighbors(A, n_neighbors=K, use_rep="X_pca", random_state=SEED)
        sc.tl.umap(A, random_state=SEED)
        parts = []
        for s in uobs["sample"].unique():
            g = ad.read_h5ad(os.path.join(TC.OUT_DIR, "cache", f"{s}_gene.h5ad"))
            parts.append(g[[c for c in cells_on if c.startswith(s + ":")]].copy())
        Gg = ad.concat(parts)[cells_on]
        sc.pp.normalize_total(Gg, target_sum=1e4)
        sc.pp.log1p(Gg)
        mk = pd.DataFrame(Gg[:, held].X.toarray(), index=cells_on, columns=held)
        o_obs = allc.reindex(cells_on)[["sample", "week", "cell_type", "batch"]]
        order = np.argsort(rank[on])
        summ = path_summary(o_obs, order, held, fate, mk)
        summ.update(heldout=held, root=dict(rule="Monocle 3 root node at the Leiden cluster with most week-20 cells"))
        lineages[key] = dict(label=label, source=f"timecourse|harmony|{unit}|{tool}|{Lb}", method="Monocle 3",
                             gidx=bp.b64(allc.index.get_indexer(cells_on).astype(np.int32)), rank=bp.b64(rank[on]),
                             px=bp.q16(A.obsm["X_umap"][:, 0]), py=bp.q16(A.obsm["X_umap"][:, 1]),
                             heat={k: v for k, v in b["heat"].items() if k != "rank"},
                             n_cells=b["n_cells"], rho_cell=b["rho_cell"], rho_sample=b["rho_sample"], purity=b["purity"],
                             byWeek=b["byWeek"], usage_flat=b["usage_flat"], summary=summ)
        order_keys.append(key)
        print(f"{key}: {len(on)} cells, end {summ['last']}, markers {[(g, m['rho']) for g, m in summ['markers'].items()]}", flush=True)

    # ---- new lineages
    for key, C in NEW.items():
        c = allc[allc.cell_type.isin(C["types"]) & ((allc.label_source == "notebook_exact") | (allc.label_confidence >= HIGH_CONF))]
        ss = sorted(c["sample"].unique())
        parts = [ad.read_h5ad(os.path.join(TC.OUT_DIR, "cache", f"{s}_gene.h5ad"))[c.index[c["sample"] == s]].copy() for s in ss]
        A = ad.concat(parts, join="outer", fill_value=0)
        A.obs = c.loc[A.obs_names, ["sample", "week", "cell_type", "batch", "n_genes"]].copy()
        sc.pp.normalize_total(A, target_sum=1e4)
        sc.pp.log1p(A)
        sc.pp.highly_variable_genes(A, n_top_genes=N_HVG, flavor="seurat")
        v = A[:, A.var.highly_variable.to_numpy(bool)].copy()
        sc.pp.scale(v, max_value=10)
        sc.tl.pca(v, n_comps=N_PCS, svd_solver="randomized", random_state=SEED)
        ho = harmonypy.run_harmony(np.asarray(v.obsm["X_pca"]), A.obs, "sample", random_state=SEED, verbose=False)
        Z = np.asarray(ho.Z_corr)
        A.obsm["X_pca"] = np.asarray(Z.T if Z.shape[0] != A.n_obs else Z, dtype=np.float32)
        del v
        sc.pp.neighbors(A, n_neighbors=K, n_pcs=N_PCS, use_rep="X_pca", random_state=SEED)
        sc.tl.umap(A, random_state=SEED)
        sc.tl.diffmap(A, n_comps=N_DC)
        score = zmean(A, C["up"]) - zmean(A, C["down"])
        pool = np.flatnonzero(A.obs["sample"].isin(ROOT_SAMPLES).to_numpy() & (A.obs.cell_type == C["root_type"]).to_numpy())
        el = pool[(score[pool] >= np.quantile(score[pool], ROOT_SCORE_Q)) &
                  (A.obs.n_genes.to_numpy()[pool] >= np.quantile(A.obs.n_genes.to_numpy()[pool], ROOT_GENES_Q))]
        P_ = A.obsm["X_pca"][el]
        iroot = int(el[np.argmin(((P_ - P_.mean(0)) ** 2).sum(1))])
        A.uns["iroot"] = iroot
        sc.tl.dpt(A, n_dcs=N_DC)
        pt = A.obs.dpt_pseudotime.to_numpy(float)
        A.obs["dpt"] = stats.rankdata(np.nan_to_num(pt, nan=np.inf)) / len(pt)
        # isoform counts for these cells; rare isoforms pooled per gene (as build_pr_page_data.py)
        I = ad.concat([ad.read_h5ad(os.path.join(TC.OUT_DIR, "cache", f"{s}_iso.h5ad"))[A.obs_names[A.obs["sample"] == s]].copy()
                       for s in ss], join="outer", fill_value=0)[A.obs_names]
        X = sp.csr_matrix(I.X).astype(np.float32)
        iso = pd.Index(I.var_names)
        del I
        meta = L._isoform_meta(ss).reindex(iso)
        det = np.asarray((X > 0).sum(0)).ravel()
        keep = det >= ISO_MIN_CELLS
        ga = meta.associated_gene.astype(str).to_numpy()
        rare = np.flatnonzero(~keep)
        codes, ug = pd.factorize(ga[rare])
        R = sp.csr_matrix((np.ones(len(rare)), (rare, codes)), shape=(X.shape[1], len(ug)), dtype=np.float32)
        rid = pd.Index([f"RARE_{g}" for g in ug])
        rmeta = pd.DataFrame(dict(transcript_name=[f"{g} (rare chains)" for g in ug], associated_gene=list(ug), mane_select=0,
                                  transcript_type="aggregate", exons=np.nan, length=np.nan, frac_bestmatch=np.nan), index=rid)
        X = sp.hstack([X[:, np.flatnonzero(keep)], sp.csr_matrix(X @ R)]).tocsr()
        iso = iso[keep].append(rid)
        meta = pd.concat([meta[keep], rmeta])
        Gx = A.copy()
        sc.pp.highly_variable_genes(Gx, n_top_genes=3000, flavor="seurat")
        genes = Gx.var_names[Gx.var.highly_variable.to_numpy(bool)]
        Gm = sp.csr_matrix(Gx[:, genes].X)
        del Gx
        res = L.branch_tables(A.obs, X, iso, meta, pt, np.isfinite(pt).astype(float), Gm, genes, None)
        oe = np.argsort(res["Ze"].argmax(1), kind="stable")
        ou = np.argsort(np.nan_to_num(res["Zu"]).argmax(1), kind="stable")
        og = np.argsort(res["Zg"].argmax(1), kind="stable")
        pack = lambda Zm, o: bp.b64(np.round(np.nan_to_num(Zm[o]) * 50).astype(np.int8))
        heat = dict(bins=int(L.N_BINS_SHOW),
                    strips={k: [float(x) if k == "week" else str(x) for x in vv] for k, vv in res["strips"].items()},
                    genes=dict(rows=[res["gtab"].gene.iloc[i] for i in og], z=pack(res["Zg"], og)),
                    iso_expr=dict(rows=[str(res["Ue"].transcript_name.iloc[i]) for i in oe], gene=[str(res["Ue"].gene.iloc[i]) for i in oe],
                                  mane=[int(res["Ue"].mane_select.iloc[i] == 1) for i in oe],
                                  bm=[int(bool(res["Ue"].bestmatch_dominated.iloc[i])) for i in oe], z=pack(res["Ze"], oe)),
                    iso_usage=dict(rows=[str(res["Uu"].transcript_name.iloc[i]) for i in ou], gene=[str(res["Uu"].gene.iloc[i]) for i in ou],
                                   mane=[int(res["Uu"].mane_select.iloc[i] == 1) for i in ou],
                                   bm=[int(bool(res["Uu"].bestmatch_dominated.iloc[i])) for i in ou],
                                   flat=[int(bool(res["Uu"].gene_flat.iloc[i])) for i in ou],
                                   grho=[round(float(res["Uu"].gene_rho_pseudotime.iloc[i]), 2) for i in ou], z=pack(res["Zu"], ou)))
        on = np.flatnonzero(res["rank_all"] >= 0)
        rk = np.round(res["rank_all"][on] * 254).astype(np.int16)
        gidx = allc.index.get_indexer(A.obs_names[on])
        order = on[np.argsort(res["rank_all"][on])]
        mk = pd.DataFrame(A[:, [g for g in C["heldout"] + C["down"] + C["up"] if g in A.var_names]].X.toarray(),
                          index=A.obs_names, columns=[g for g in C["heldout"] + C["down"] + C["up"] if g in A.var_names])
        summ = path_summary(A.obs, order, C["heldout"], C["fate"], mk)
        summ.update(root=dict(pool=int(len(pool)), eligible=int(len(el)), cell=A.obs_names[iroot],
                              eligible_by_sample=A.obs["sample"].iloc[el].value_counts().to_dict()),
                    heldout=C["heldout"], root_markers=dict(up=C["up"], down=C["down"]))
        lineages[key] = dict(label=C["label"], source=f"harmony|dpt|{key}", method="DPT",
                             gidx=bp.b64(gidx.astype(np.int32)), rank=bp.b64(rk),
                             px=bp.q16(A.obsm["X_umap"][on, 0]), py=bp.q16(A.obsm["X_umap"][on, 1]), heat=heat,
                             n_cells=int(res["n"]), rho_cell=float(res["rho_cell"]),
                             rho_sample=None if not np.isfinite(res["rho_sample"]) else float(res["rho_sample"]),
                             purity=round(res["purity"], 3), byWeek=[[float(k), vv] for k, vv in sorted(res["by_week"].items())],
                             usage_flat=int(res["Uu"].gene_flat.sum()), summary=summ)
        order_keys.append(key)
        print(f"{key}: {res['n']} cells, rho {res['rho_cell']:.2f}/{res['rho_sample']:.2f}, end {summ['last']}, "
              f"top lib {summ['top_end_library_share']}, markers {[(g, m['rho']) for g, m in summ['markers'].items()]}", flush=True)
    # photoreceptor summaries in the same shape, from the audit's decile tables
    dec = pd.read_csv(os.path.join(D, "audit", "deciles.csv"))
    mkd = pd.read_csv(os.path.join(D, "audit", "markers.csv"))
    for key, label, pk, fate in FROM_PR:
        a = lineages[key]["audit"]
        run, tool, Lb = pk.split("|")
        arun = PRP["runs"][run]["units"]["Photoreceptors"]["tools"][tool]["branches"][Lb]["auditRun"]
        apath = PRP["runs"][run]["units"]["Photoreceptors"]["tools"][tool]["branches"][Lb]["auditPath"]
        dd = dec[(dec.run == arun) & (dec.path == apath)]
        pick = lambda part, var: {str(k if var != "week" else int(float(k))): round(float(v), 3)
                                  for k, v in dd[(dd.decile == part) & (dd.variable == var)].set_index("value").share.items()}
        mm = mkd[(mkd.run == arun) & (mkd.path == apath)]
        lineages[key]["summary"] = dict(n=a.get("n_cells"), first=pick("first", "cell_type"), last=pick("last", "cell_type"),
                                        first_week=pick("first", "week"), last_week=pick("last", "week"),
                                        end_fate_share=a.get("end_purity"), top_end_library=a.get("top_end_library"),
                                        top_end_library_share=a.get("top_end_library_share"),
                                        late_batches=str(a.get("late_batches") or "").split(","),
                                        rho_library_median_vs_week=a.get("rho_library_median_vs_week"),
                                        zero=dict(sample=a.get("zero_sample"), week=a.get("zero_week"), type=a.get("zero_type")),
                                        markers={r.gene: dict(first=r["first"], last=r["last"], rho=r.rho_deciles) for _, r in mm.iterrows()},
                                        checks={k: a.get(k) for k in ["pass_start", "pass_purity", "pass_batches", "pass_library",
                                                                      "pass_markers", "pass_stability", "fate_stable"]})
    # gene examples: the photoreceptor page's data, restricted to the selected paths
    ex = {}
    for g in PRP["exampleOrder"]:
        E = dict(PRP["examples"][g])
        E["paths"] = {k: v for k, v in E["paths"].items() if k in EXAMPLE_PATHS}
        ex[g] = E
    calls = pd.read_csv(os.path.join(TC.OUT_DIR, "summary_per_unit.csv"))
    calls = calls[calls.tested == True]
    pairs = pd.read_csv(os.path.join(ROOT, "comparison", "pairwise_replication.csv"))
    payload = dict(group=GROUP, global_=G, lineages=lineages, order=order_keys,
                   pathKeys={k: v[2] for k, v in zip([x[0] for x in FROM_PR], FROM_PR)},
                   examples=ex, exampleOrder=PRP["exampleOrder"], examplePaths=EXAMPLE_PATHS,
                   samples=PRP["samples"],
                   calls=calls[["unit", "n_samples", "cells", "genes_changing", "dtu_isoforms_tested", "dtu_pi0",
                                "dtu_isoforms_fdr", "dtu_isoforms_candidate", "usage_only_genes", "switch_genes"]].to_dict("records"),
                   pairs=pairs[pairs.unit == "Photoreceptor_lineage"].to_dict("records"))
    json.dump(payload, open(OUT, "w"), separators=(",", ":"),
              default=lambda o: o.item() if hasattr(o, "item") else (None if o != o else str(o)))
    print(f"-> {OUT} ({os.path.getsize(OUT) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
