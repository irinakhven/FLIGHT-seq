"""Payload for the photoreceptor-trajectory page (std13): every baseline path of the audit with its
isoform heatmaps, three UMAP views, audit verdicts, gene examples and IGV-like isoform tracks.

    LR_GROUP=std13 PR_VARIANT=all python build_pr_page_data.py

Reads pr_audit/<variant>/ (pr_trajectory_audit.py, pr_monocle3.R), results/cache/<S>_{gene,iso}.h5ad,
results/cells.csv.gz (Harmony UMAP of all cells), results/umap_uncorrected_all_cells.csv
(global_umap_uncorrected.py), the GENCODE v49 exon/CDS subset. Writes pr_audit/<variant>/page/pr_page.json.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import base64
import gzip
import importlib.util
import json
import os
import re
import sys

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
GENCODE_GTF = os.environ.get("GENCODE_GTF", f"{_FLIGHTSEQ_DATA}/oranoids_matrices/gencode.v49.tx_exon_cds.gtf.gz")
CODE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(ROOT, GROUP, "pr_audit", VARIANT)
OUT = os.path.join(D, "page", "pr_page.json")
RUNS = {"harmony": "harmony_nn15_partT_len10_rootboth", "uncorrected": "uncorrected_nn15_partT_len10_rootboth"}
DPT_RUNS = {"L1": ("all", "all photoreceptors"), "L2": ("precursor_cone", "precursors + cones"),
            "L3": ("precursor_rod", "precursors + rods")}
ISO_MIN_CELLS = 30                  # isoforms detected in fewer cells are pooled per gene
EXPORT_HVG = 3000                   # genes for the gene heatmap (as lr_trajectories.py)
PATH_UMAP_K = 15
EXAMPLES = ["ATP1B2", "GNB5", "SNAP25", "REEP6", "FDX2"]   # requested + known switches
N_EXTRA_EXAMPLES = 5               # plus the genes most often in the top-50 usage rows of the rod / cone paths
EXTRA_FROM = {"harmony": ["L5", "L6", "L7", "L9"]}   # passing-five rod / cone paths searched for switches
EXAMPLE_BINS = 10
EXAMPLE_MAX_ISO = 5
CHAIN_GTF = os.environ.get("CHAIN_GTF", os.path.join(ROOT + "_package", "example_chains.gtf"))
# ^ chains of the example genes cut from the pooled joint_splice_chains.gtf (grep '"SC_(GENE|...)_');
#   when present, every example chain is drawn with its own exons (exact), else with its GENCODE model
SEED = 0
# =============================================================================


def log(*a):
    print(*a, flush=True)


def b64(a):
    return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()


def q16(v):
    v = np.asarray(v, float)
    lo, hi = np.nanmin(v), np.nanmax(v)
    return b64(np.round((v - lo) / max(hi - lo, 1e-9) * 32000 - 16000).astype(np.int16))


class LazyCols:
    """columns idx of a cells x genes matrix, never materialised (cells x isoforms would not fit)"""
    def __init__(self, M, idx):
        self.M, self.idx = sp.csr_matrix(M), np.asarray(idx)
        self.shape = (self.M.shape[0], len(self.idx))


HELPERS = """
def _rmul(Ind, Ng):
    if hasattr(Ng, "idx"):
        return np.asarray((Ind @ Ng.M).todense())[:, Ng.idx]
    return np.asarray((Ind @ Ng).todense())
def _npos(Ng):
    if hasattr(Ng, "idx"):
        return np.asarray((Ng.M > 0).sum(0)).ravel()[Ng.idx]
    return np.asarray((Ng > 0).sum(0)).ravel()
def _cols(Ng, a, b):
    if hasattr(Ng, "idx"):
        return Ng.M[:, Ng.idx[a:b]].toarray()
    return Ng[:, a:b].toarray()
"""


def load_traj():
    """lr_trajectories.py, with the gene-count matrix of usage_F kept lazy (memory)"""
    os.environ["LR_GROUP"] = GROUP
    src = open(os.path.join(CODE, "lr_trajectories.py")).read()
    reps = [("ns = np.asarray((Ind @ Ng).todense())", "ns = _rmul(Ind, Ng)"),
            ("n_inf = np.asarray((Ng > 0).sum(0)).ravel()", "n_inf = _npos(Ng)"),
            ("Nd = Ng[:, a:b].toarray()", "Nd = _cols(Ng, a, b)"),
            ("Ng = sp.csr_matrix(Gsum[:, codes[ci]])", "Ng = LazyCols(Gsum, codes[ci])")]
    for a, b in reps:
        assert a in src, a
        src = src.replace(a, b)
    import types
    L = types.ModuleType("lr_traj")
    L.__file__ = os.path.join(CODE, "lr_trajectories.py")
    L.LazyCols = LazyCols
    exec(compile(src + HELPERS, L.__file__, "exec"), L.__dict__)
    return L


def gencode_exons(enst_ids):
    want = {e.split(".")[0] for e in enst_ids if isinstance(e, str)}
    ex, cds = {}, {}
    with gzip.open(GENCODE_GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] not in ("exon", "CDS"):
                continue
            m = re.search(r'transcript_id "(ENST\d+)', f[8])
            if not m or m.group(1) not in want:
                continue
            (ex if f[2] == "exon" else cds).setdefault(m.group(1), []).append([int(f[3]), int(f[4])])
            if m.group(1) not in ex and f[2] == "CDS":
                pass
    chrom = {}
    return {k: sorted(v) for k, v in ex.items()}, {k: sorted(v) for k, v in cds.items()}


def apply_chain_gtf(examples, path):
    """exact chain exons from the pooled chain GTF; CDS kept only where it lies inside the chain's exons"""
    ex = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            m = re.search(r'transcript_id "([^"]+)"', f[8])
            if m:
                ex.setdefault(m.group(1), []).append([int(f[3]), int(f[4])])
    n = 0
    for E in examples.values():
        for tid, tr in zip(E["ids"], E["tracks"]):
            if tid not in ex:
                continue
            e = sorted(ex[tid])
            tr["exons"], tr["exact"] = e, True
            if tr.get("cds"):
                tr["cds"] = [c for c in tr["cds"] if any(a <= c[0] and c[1] <= b for a, b in e)] or None
            if tr["novel"]:
                tr["cds"] = None
            n += 1
    return n


def main():
    import anndata as ad
    import scanpy as sc
    L = load_traj()
    TC = L.TC
    cells = pd.read_csv(os.path.join(D, "cells.csv"), index_col=0)
    P = pd.read_csv(os.path.join(D, "audit", "paths.csv"))
    base = ad.read_h5ad(os.path.join(D, "base.h5ad"))
    samples = sorted(cells["sample"].unique(), key=lambda s: TC.SAMPLES[s]["week"])
    # gene matrix for the gene heatmap: log-normalised, EXPORT_HVG HVGs
    G = base.copy()
    sc.pp.highly_variable_genes(G, n_top_genes=EXPORT_HVG, flavor="seurat")
    genes = G.var_names[G.var.highly_variable.to_numpy(bool)]
    Gm = sp.csr_matrix(G[:, genes].X)
    del G
    # isoform counts for the same cells
    parts = []
    for s in samples:
        a = ad.read_h5ad(os.path.join(TC.OUT_DIR, "cache", f"{s}_iso.h5ad"))
        parts.append(a[cells.index[cells["sample"] == s]].copy())
    I = ad.concat(parts, join="outer", fill_value=0)[base.obs_names]
    X = sp.csr_matrix(I.X).astype(np.float32)
    iso = pd.Index(I.var_names)
    del I, parts
    meta = L._isoform_meta(samples)
    meta = meta.reindex(iso)
    # memory: keep isoforms seen in >= ISO_MIN_CELLS cells; the rest of each gene goes into one
    # "<gene> (rare chains)" column so gene totals (usage denominators) stay exact
    det = np.asarray((X > 0).sum(0)).ravel()
    keep = det >= ISO_MIN_CELLS
    gene_all = meta.associated_gene.astype(str).to_numpy()
    rare = np.flatnonzero(~keep)
    codes, ug = pd.factorize(gene_all[rare])
    R = sp.csr_matrix((np.ones(len(rare)), (rare, codes)), shape=(X.shape[1], len(ug)), dtype=np.float32)
    Xr = sp.csr_matrix(X @ R)
    rid = pd.Index([f"RARE_{g}" for g in ug])
    rmeta = pd.DataFrame(dict(transcript_name=[f"{g} (rare chains)" for g in ug], associated_gene=list(ug),
                              mane_select=0, transcript_type="aggregate", exons=np.nan, length=np.nan,
                              frac_bestmatch=np.nan), index=rid)
    X = sp.hstack([X[:, np.flatnonzero(keep)], Xr]).tocsr()
    iso = iso[keep].append(rid)
    meta = pd.concat([meta[keep], rmeta])
    log(f"isoforms kept {int(keep.sum()):,} + {len(ug):,} rare aggregates (of {len(keep):,})")
    log(f"cells {base.n_obs:,}, isoforms {len(iso):,}, genes {len(genes)}")
    obs0 = cells.reindex(base.obs_names)[["sample", "week", "cell_type", "batch"]].copy()

    # global views
    allc = pd.read_csv(os.path.join(TC.OUT_DIR, "cells.csv.gz"), index_col=0)
    gu = pd.read_csv(os.path.join(TC.OUT_DIR, "umap_uncorrected_all_cells.csv"), index_col=0).reindex(allc.index)
    gidx = allc.index.get_indexer(base.obs_names)
    types_all = sorted(allc.cell_type.unique())
    globalv = dict(n=int(len(allc)), x_h=q16(allc.umap1), y_h=q16(allc.umap2), x_u=q16(gu.umap1), y_u=q16(gu.umap2),
                   ct=b64(np.array([types_all.index(t) for t in allc.cell_type], np.uint8)), cellTypes=types_all,
                   idx=b64(gidx.astype(np.int32)))

    weeks = sorted(obs0.week.unique())
    types = sorted(obs0.cell_type.unique())
    batches = sorted(obs0.batch.astype(str).unique())
    runs = {}
    path_cells_all = {}
    for run, mrun in RUNS.items():
        emb = run
        um = pd.read_csv(os.path.join(D, "graphs", f"{emb}_nn15", "umap.csv"), index_col=0).reindex(base.obs_names)
        dpt_base = pd.read_csv(os.path.join(D, "dpt", f"{emb}_nn15_dcs15_br0_rootboth.csv"), index_col=0).reindex(base.obs_names)
        obs = obs0.copy()
        obs["dpt"] = dpt_base["rank"].values
        U = dict(n_cells=int(len(obs)), weeks=[float(w) for w in weeks], cellTypes=types, batches=batches,
                 samples=samples, root_cluster=None,
                 scatter=dict(x=q16(um.UMAP1), y=q16(um.UMAP2),
                              week=b64(np.array([weeks.index(w) for w in obs.week], np.uint8)),
                              ct=b64(np.array([types.index(t) for t in obs.cell_type], np.uint8)),
                              batch=b64(np.array([batches.index(str(b)) for b in obs.batch], np.uint8)),
                              sample=b64(np.array([samples.index(s) for s in obs["sample"]], np.uint8))),
                 tools={})
        trajs = []
        for Lb, (sub, lab) in DPT_RUNS.items():
            name = f"{emb}_nn15_dcs15_br0_rootboth" + ("" if sub == "all" else f"_{sub}")
            d = pd.read_csv(os.path.join(D, "dpt", f"{name}.csv"), index_col=0).reindex(base.obs_names)
            pt = d.pseudotime.to_numpy(float)
            trajs.append(("dpt", Lb, pt, np.isfinite(pt).astype(float), name, "all" if sub == "all" else "all", lab))
        pc = pd.read_csv(os.path.join(D, "monocle3", mrun, "path_cells.csv"))
        for path, s in pc.groupby("path"):
            pt = pd.Series(s.pseudotime.values, index=s.cell.values).reindex(base.obs_names).to_numpy(float)
            trajs.append(("monocle3", "L" + path.split("_L")[1], pt, np.isfinite(pt).astype(float), mrun, path, path))
        for tool, Lb, pt, wt, arun, apath, label in trajs:
            res = L.branch_tables(obs, X, iso, meta, pt, wt, Gm, genes, None)
            if res is None:
                continue
            oe = np.argsort(res["Ze"].argmax(1), kind="stable")
            ou = np.argsort(np.nan_to_num(res["Zu"]).argmax(1), kind="stable")
            og = np.argsort(res["Zg"].argmax(1), kind="stable")

            def pack(Z, o):
                return b64(np.round(np.nan_to_num(Z[o]) * 50).astype(np.int8))
            heat = dict(
                bins=int(L.N_BINS_SHOW),
                strips={k: [float(x) if k == "week" else str(x) for x in v] for k, v in res["strips"].items()},
                genes=dict(rows=[res["gtab"].gene.iloc[i] for i in og], z=pack(res["Zg"], og)),
                iso_expr=dict(rows=[str(res["Ue"].transcript_name.iloc[i]) for i in oe],
                              gene=[str(res["Ue"].gene.iloc[i]) for i in oe],
                              mane=[int(res["Ue"].mane_select.iloc[i] == 1) for i in oe],
                              bm=[int(bool(res["Ue"].bestmatch_dominated.iloc[i])) for i in oe], z=pack(res["Ze"], oe)),
                iso_usage=dict(rows=[str(res["Uu"].transcript_name.iloc[i]) for i in ou],
                               gene=[str(res["Uu"].gene.iloc[i]) for i in ou],
                               mane=[int(res["Uu"].mane_select.iloc[i] == 1) for i in ou],
                               bm=[int(bool(res["Uu"].bestmatch_dominated.iloc[i])) for i in ou],
                               flat=[int(bool(res["Uu"].gene_flat.iloc[i])) for i in ou],
                               grho=[round(float(res["Uu"].gene_rho_pseudotime.iloc[i]), 2) for i in ou],
                               z=pack(res["Zu"], ou)),
                rank=b64(np.round(res["rank_all"] * 254).astype(np.int16)))
            # path-only UMAP on the run's PCA
            on = np.flatnonzero(res["rank_all"] >= 0)
            A = ad.AnnData(np.zeros((len(on), 1), np.float32))
            A.obsm["X_pca"] = np.asarray(base.obsm[f"X_pca_{emb}"])[on]
            sc.pp.neighbors(A, n_neighbors=PATH_UMAP_K, use_rep="X_pca", random_state=SEED)
            sc.tl.umap(A, random_state=SEED)
            a = P[(P.run == arun) & (P.path == apath)]
            a = a.iloc[0].to_dict() if len(a) else {}
            keep = ["n_cells", "fate", "end_purity", "end_rod", "end_cone", "start_precursor", "n_late_batches",
                    "late_batches", "top_end_library", "top_end_library_share", "marker_rho", "rho_library_median_vs_week",
                    "zero_sample", "zero_week", "zero_type", "min_jaccard", "pass_start", "pass_purity", "pass_batches",
                    "pass_library", "pass_markers", "pass_stability", "fate_stable", "include", "baseline"]
            audit = {k: (None if (isinstance(a.get(k), float) and not np.isfinite(a.get(k))) else
                         (bool(a[k]) if isinstance(a.get(k), (bool, np.bool_)) else a.get(k))) for k in keep}
            U["tools"].setdefault(tool, dict(source="scanpy" if tool == "dpt" else "results", lineages={}, order=[], branches={}))
            U["tools"][tool]["branches"][Lb] = dict(
                n_cells=int(res["n"]), rho_cell=float(res["rho_cell"]),
                rho_sample=None if not np.isfinite(res["rho_sample"]) else float(res["rho_sample"]),
                rho_dpt=float(res["dpt_rho"]), purity=round(res["purity"], 3),
                byWeek=[[float(k), v] for k, v in sorted(res["by_week"].items())],
                cellTypes={k: int(v) for k, v in res["comp"].sum(1).items()},
                usage_flat=int(res["Uu"].gene_flat.sum()), usage_bm=int(res["Uu"].bestmatch_dominated.sum()),
                heat=heat, label=label, audit=audit, auditRun=arun, auditPath=apath,
                pathUmap=dict(idx=b64(on.astype(np.int32)), x=q16(A.obsm["X_umap"][:, 0]), y=q16(A.obsm["X_umap"][:, 1])))
            U["tools"][tool]["order"].append(Lb)
            path_cells_all[(run, tool, Lb)] = (on, res["rank_all"][on])
            log(f"  {run} {tool} {Lb} ({label}): {res['n']} cells, rho {res['rho_cell']:.2f}")
        for t in U["tools"].values():
            t["order"] = sorted(t["order"], key=lambda x: int(x[1:]))
        runs[run] = dict(units={"Photoreceptors": U}, rDone=True)

    # ---------------- gene examples: isoform shares along every path, in EXAMPLE_BINS equal-count bins
    gene_of = meta.associated_gene.astype(str)
    extra = []
    for run, Ls in EXTRA_FROM.items():
        for Lb in Ls:
            hu = runs[run]["units"]["Photoreceptors"]["tools"]["monocle3"]["branches"].get(Lb)
            if hu:
                extra += [g for g, fl in zip(hu["heat"]["iso_usage"]["gene"], hu["heat"]["iso_usage"]["flat"])]
    cnt = pd.Series(extra).value_counts()
    # prefer genes moving on several rod and cone paths with GENCODE-named isoforms
    cand = [g for g in cnt.index if g not in EXAMPLES and not g.startswith("novelGene")]
    ex_genes = EXAMPLES + cand[:N_EXTRA_EXAMPLES]
    examples = {}
    for g in ex_genes:
        cols = np.flatnonzero(gene_of.values == g)
        if not len(cols):
            continue
        Xg = X[:, cols].toarray()
        tot = Xg.sum(0)
        top = np.argsort(-tot)[:EXAMPLE_MAX_ISO]
        names = [str(meta.transcript_name.iloc[cols[i]]) for i in top]
        ids = [iso[cols[i]] for i in top]
        E = dict(isoforms=names, ids=ids, paths={})
        for (run, tool, Lb), (on, r) in path_cells_all.items():
            o = on[np.argsort(r)]
            bins = np.minimum((np.arange(len(o)) * EXAMPLE_BINS) // len(o), EXAMPLE_BINS - 1)
            sub = Xg[o]
            gsum = pd.Series(sub.sum(1)).groupby(bins).sum().values
            shares = [[round(float(v), 4) if gsum[b] > 0 else None for b, v in
                       enumerate(pd.Series(sub[:, i]).groupby(bins).sum().values / np.maximum(gsum, 1))] for i in top]
            E["paths"][f"{run}|{tool}|{Lb}"] = dict(shares=shares, reads=[int(x) for x in gsum])
        examples[g] = E
    # structures: GENCODE v49 exons for GENCODE-backed chains; novel chains drawn with their nearest model
    ann = TC.annotation()
    need = set()
    for g, E in examples.items():
        for t in E["ids"]:
            r = ann.loc[t] if t in ann.index else None
            if r is not None and isinstance(r.get("gencode_enst"), str):
                need.add(r["gencode_enst"])
            nm = str(r["transcript_name"]) if r is not None else ""
            m = re.search(r"near ([\w.-]+-\d+)\)", nm)
            if m:
                hits = ann.index[ann.transcript_name == m.group(1)]
                if len(hits) and isinstance(ann.loc[hits[0], "gencode_enst"], str):
                    need.add(ann.loc[hits[0], "gencode_enst"])
    exons, cds = gencode_exons(need)
    for g, E in examples.items():
        tr = []
        for t in E["ids"]:
            r = ann.loc[t] if t in ann.index else None
            nm = str(r["transcript_name"]) if r is not None else t
            enst = r.get("gencode_enst") if r is not None else None
            novel = not re.fullmatch(r"[\w.-]+-\d+( \[\w+\])?", nm) or not isinstance(enst, str)
            ref = enst
            if novel:
                m = re.search(r"near ([\w.-]+-\d+)\)", nm)
                hits = ann.index[ann.transcript_name == m.group(1)] if m else []
                ref = ann.loc[hits[0], "gencode_enst"] if len(hits) else None
            k = ref.split(".")[0] if isinstance(ref, str) else None
            tr.append(dict(name=nm, novel=bool(novel), ref=ref if isinstance(ref, str) else None,
                           category=None if r is None else str(r.get("structural_category")),
                           mane=bool(r is not None and r.get("mane_select") == 1),
                           exons=exons.get(k), cds=cds.get(k)))
        E["tracks"] = tr
        sub = ann[ann.associated_gene == g]
        E["strand"] = None
    # strand from GENCODE ordering: + if the first exon of any model has the smallest start
    gtf_strand = {}
    with gzip.open(GENCODE_GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "exon":
                continue
            m = re.search(r'gene_name "([^"]+)"', f[8])
            if m and m.group(1) in examples and m.group(1) not in gtf_strand:
                gtf_strand[m.group(1)] = (f[6], f[0])
    for g, E in examples.items():
        E["strand"], E["chrom"] = gtf_strand.get(g, ("+", "?"))

    if os.path.exists(CHAIN_GTF):
        log(f"exact chain structures for {apply_chain_gtf(examples, CHAIN_GTF)} example chains")
    payload = dict(group=GROUP, variant=VARIANT, runs=runs, global_=globalv,
                   samples=[dict(id=s, week=TC.SAMPLES[s]["week"], batch=TC.SAMPLES[s]["batch"],
                                 chem=TC.SAMPLES[s]["chem"], std=TC.SAMPLES[s]["chem"] == "STD",
                                 cells=int((cells["sample"] == s).sum()),
                                 eligible=int((cells["sample"] == s).values[cells.root_eligible.values].sum()))
                            for s in samples],
                   examples=examples, exampleOrder=list(examples),
                   roots=json.load(open(os.path.join(D, "roots_summary.json"))),
                   criteria=json.load(open(os.path.join(D, "criteria.json"))),
                   audit=P[P.baseline].replace({np.nan: None}).to_dict("records"),
                   monocleRuns=pd.read_csv(os.path.join(D, "monocle3", "monocle_runs.csv")).replace({np.nan: None}).to_dict("records"),
                   dptRuns=pd.read_csv(os.path.join(D, "dpt", "dpt_runs.csv")).replace({np.nan: None}).to_dict("records"),
                   defaultRun="harmony")
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(payload, open(OUT, "w"), separators=(",", ":"), default=lambda o: o.item() if hasattr(o, "item") else str(o))
    log(f"-> {OUT} ({os.path.getsize(OUT) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
