"""Uncorrected vs Harmony trajectories, pooled LR runs (one grouping at a time).

    LR_GROUP=std13 python compare_harmony.py   (after lr_trajectories.py and lr_trajectories_harmony.py)

Writes <OUT_DIR>/comparison.json (read by build_lr_page_harmony.py) and comparison tables.

Per lineage group and tool:
  mixing      share of each cell's K nearest neighbours (PCA) that come from its own sample,
              before and after Harmony; "random" = what perfect mixing would give (sum of p_s^2)
  calendar    Spearman rho of pseudotime with week, median pseudotime rank per week,
              batch purity of pseudotime bins
  agreement   Spearman rho between the uncorrected and the Harmony pseudotime (same cells)
  hits        overlap of the top-N usage / expression isoforms of the branch
  within      the batch-free check: every sample on its own, cells ordered by the branch
              pseudotime, WITHIN_BINS equal-count bins; Spearman of each top usage isoform's
              share with the bin order. An isoform "replicates within samples" when its
              within-sample rho has the branch's sign in every sample with enough reads.
Example genes (EXAMPLES) get their within-sample binned usage and expression for the page.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import json
import os

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import gzip
from scipy import stats

# =============================================================================
# CONFIG
# =============================================================================
GROUP = os.environ.get("LR_GROUP", "std13")
ROOT = os.path.join(f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled", GROUP)
RUNS = {"uncorrected": dict(export="r_export_lr", traj="trajectories"),
        "harmony": dict(export="r_export_lr_harmony", traj="trajectories_harmony")}
OUT_DIR = os.path.join(ROOT, "trajectories_harmony", "comparison")
UNITS = ["Photoreceptor_lineage", "Progenitor_glia", "Interneurons"]
TOOLS = ["dpt", "slingshot", "monocle3"]
K = 15                          # neighbours for the mixing score
TOP_N = 50                      # heatmap rows compared between runs
WITHIN_BINS = 8                 # equal-count pseudotime bins inside one sample
WITHIN_MIN_GENE_READS = 20      # gene reads per bin for a within-sample usage point
WITHIN_MIN_BINS = 5             # bins with enough reads for a within-sample rho
REPLICATE_RHO = 0.3             # |within-sample rho| that counts as a trend
N_PERM = 20                     # pseudotime shuffles within each sample -> chance level of "replicated"
EXAMPLES = {"GNB5": ("GNB5-202", "GNB5-201"), "SNAP25": ("SNAP25-202", "SNAP25-201"),
            "REEP6": ("REEP6-201", "REEP6-202"), "FDX2": ("FDX2-202", "FDX2-203")}
# the same biological branch in both runs (checked by cell-type composition): (unit, tool,
# lineage uncorrected, lineage Harmony, label). Compared directly, and used for the example genes.
# Slingshot / Monocle3 lineages are numbered by each fit: add their pairs here after the R step,
# from the branch tables (cell-type make-up), e.g. ("Photoreceptor_lineage", "slingshot", "L2", "L3", "...").
MATCHED = [("Photoreceptor_lineage", "dpt", "L1", "L1", "DPT · all photoreceptors"),
           ("Progenitor_glia", "dpt", "L1", "L1", "DPT · progenitors and glia"),
           ("Interneurons", "dpt", "L1", "L1", "DPT · interneurons")]
AUTO_MATCH_UNITS = ["Photoreceptor_lineage"]   # also pair Slingshot / Monocle3 branches here by shared cells
AUTO_MATCH_TOOLS = ["slingshot", "monocle3"]
AUTO_MIN_JACCARD = 0.5                         # mutual best match, cells on both branches / cells on either
WEEKS_ORDER = None              # samples by week; filled from the exported cells
# =============================================================================


def read_mtx(p):
    with gzip.open(p) as fh:
        return sp.csr_matrix(scipy.io.mmread(fh))


def load(run, u):
    d = os.path.join(ROOT, RUNS[run]["export"], u)
    obs = pd.read_csv(os.path.join(d, "obs.csv"))
    pca = pd.read_csv(os.path.join(d, "pca.csv"), index_col=0).reindex(obs.cell).to_numpy()
    um = pd.read_csv(os.path.join(d, "umap.csv"), index_col=0).reindex(obs.cell).to_numpy()
    return d, obs, pca, um


def mixing(pca, samples, k=K):
    from sklearn.neighbors import NearestNeighbors
    nn = NearestNeighbors(n_neighbors=k + 1).fit(pca)
    _, ind = nn.kneighbors(pca)
    same = (samples[ind[:, 1:]] == samples[:, None]).mean(1)
    p = pd.Series(samples).value_counts(normalize=True)
    return same, float((p ** 2).sum())


def branch_pt(run, u, tool, L, obs):
    """(pseudotime, on-branch mask) for one branch, as lr_trajectories.trajectories_for."""
    d = os.path.join(ROOT, RUNS[run]["export"], u)
    if tool == "dpt":
        pt = obs["dpt"].to_numpy(float)
        return pt, np.isfinite(pt)
    s = summary(run, u, tool, L)
    if s is None:
        return None, None
    p = os.path.join(d, s["source"], f"{tool}_pseudotime.csv")
    t = pd.read_csv(p).set_index("cell").reindex(obs["cell"])
    pt = t[f"pt_{L}"].to_numpy(float)
    return pt, np.isfinite(pt) & (t[f"w_{L}"].to_numpy(float) >= 0.5)


def summary(run, u, tool, L):
    p = os.path.join(ROOT, RUNS[run]["traj"], u, tool, f"{u}__{tool}__{L}_summary.json")
    return json.load(open(p)) if os.path.exists(p) else None


def branches(run, u, tool):
    d = os.path.join(ROOT, RUNS[run]["traj"], u, tool)
    if not os.path.isdir(d):
        return []
    return sorted({f.split("__")[2].split("_")[0] for f in os.listdir(d) if f.endswith("_summary.json")},
                  key=lambda L: int(L[1:]))


def ranked(run, u, tool, L, kind):
    p = os.path.join(ROOT, RUNS[run]["traj"], u, tool, f"{u}__{tool}__{L}_{kind}_ranked.csv.gz")
    return pd.read_csv(p) if os.path.exists(p) else None


_WS_CACHE = {}


def _ws_arrays(obs, X, meta, on, tids):
    """Per sample: dense isoform counts and gene totals for the transcripts (cached, so the
    within-sample shuffles only reorder cells)."""
    key = (id(X), on.tobytes(), tuple(tids))
    if key in _WS_CACHE:
        return _WS_CACHE[key]
    gene = meta["associated_gene"].astype(str).to_numpy()
    tix = meta.index.get_indexer(tids)
    keep = [(t, j) for t, j in zip(tids, tix) if j >= 0]
    genes_u = sorted({gene[j] for _, j in keep})
    gmat = {}
    res = {}
    smp = obs["sample"].to_numpy()
    for s in WEEKS_ORDER:
        idx = np.flatnonzero(on & (smp == s))
        if len(idx) < WITHIN_BINS * 10:
            continue
        Y = X[idx]
        for g in genes_u:
            gmat[g] = np.flatnonzero(gene == g)
        G = {g: np.asarray(Y[:, gmat[g]].sum(1)).ravel() for g in genes_u}
        A = Y[:, [j for _, j in keep]].toarray().astype(float)
        B = np.column_stack([G[gene[j]] for _, j in keep]).astype(float)
        res[s] = (idx, A, B)
    out = ([t for t, _ in keep], res)
    _WS_CACHE[key] = out
    return out


def within_sample(obs, X, meta, pt, on, tids):
    """Per sample: binned usage of each transcript along pt; rho with bin order."""
    names, res = _ws_arrays(obs, X, meta, on, tids)
    out = {}
    bins = np.arange(WITHIN_BINS)
    for s, (idx, A, B) in res.items():
        o = np.argsort(pt[idx], kind="stable")
        edges = np.linspace(0, len(idx), WITHIN_BINS + 1).round().astype(int)[:-1]
        a = np.add.reduceat(A[o], edges, axis=0)            # bins x transcripts
        b = np.add.reduceat(B[o], edges, axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            u = np.where(b > 0, a / b, np.nan)
        ok = b >= WITHIN_MIN_GENE_READS
        rows = {}
        for k, t in enumerate(names):
            m = ok[:, k]
            rho = np.nan
            if m.sum() >= WITHIN_MIN_BINS and np.nanstd(u[m, k]) > 0:
                rho = stats.spearmanr(bins[m], u[m, k]).statistic
            rows[t] = dict(usage=u[:, k], ok=m, rho=rho)
        out[s] = rows
    return out


def replicated(ws, tids, signs):
    """(isoforms with a within-sample rho in >= 2 samples, of those: same sign as the branch and
    |rho| >= REPLICATE_RHO in every such sample)."""
    tested = rep_n = 0
    for t, sign in zip(tids, signs):
        rhos = [ws[s][t]["rho"] for s in ws if t in ws[s]]
        rhos = [r for r in rhos if np.isfinite(r)]
        if len(rhos) >= 2:
            tested += 1
            rep_n += all(np.sign(r) == sign and abs(r) >= REPLICATE_RHO for r in rhos)
    return tested, int(rep_n)


def example_curves(obs, X, meta, lib, pt, on, gene_name, a, b):
    """Per sample, WITHIN_BINS bins: share of isoform b among the gene; gene log-norm."""
    names = meta["transcript_name"].to_numpy()
    gene = meta["associated_gene"].astype(str).to_numpy()
    ia = int(np.flatnonzero(names == a)[0]); ib = int(np.flatnonzero(names == b)[0])
    gcols = np.flatnonzero(gene == gene_name)
    # rank of every on-branch cell along the branch (0..1), so samples share one axis
    idx_all = np.flatnonzero(on)
    r = np.full(len(pt), np.nan)
    r[idx_all[np.argsort(pt[idx_all], kind="stable")]] = np.linspace(0, 1, len(idx_all))
    res = {}
    for s in WEEKS_ORDER:
        idx = np.flatnonzero(on & (obs["sample"].to_numpy() == s))
        if len(idx) < WITHIN_BINS * 10:
            continue
        idx = idx[np.argsort(pt[idx], kind="stable")]
        edges = np.linspace(0, len(idx), WITHIN_BINS + 1).round().astype(int)
        Y = X[idx]
        ya = Y[:, ia].toarray().ravel(); yb = Y[:, ib].toarray().ravel()
        yg = np.asarray(Y[:, gcols].sum(1)).ravel(); L = lib[idx]
        pts = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            sl = slice(lo, hi)
            g = yg[sl].sum()
            pts.append(dict(x=round(float(np.median(r[idx][sl])), 4),
                            share_b=None if g < WITHIN_MIN_GENE_READS else round(float(yb[sl].sum() / g), 4),
                            share_a=None if g < WITHIN_MIN_GENE_READS else round(float(ya[sl].sum() / g), 4),
                            gene=round(float(np.log1p(1e4 * g / L[sl].sum())), 4), reads=int(g)))
        res[s] = pts
    return res


def auto_matches():
    """Pair each uncorrected Slingshot / Monocle3 branch with the Harmony branch sharing most of its cells
    (mutual best, Jaccard >= AUTO_MIN_JACCARD); label it by its cell-type make-up."""
    out = []
    for u in AUTO_MATCH_UNITS:
        _, o0, _, _ = load("uncorrected", u); _, o1, _, _ = load("harmony", u)
        ct = o1.cell_type.astype(str).to_numpy()
        for tool in AUTO_MATCH_TOOLS:
            A = {L: branch_pt("uncorrected", u, tool, L, o0)[1] for L in branches("uncorrected", u, tool)}
            Bh = {L: branch_pt("harmony", u, tool, L, o1)[1] for L in branches("harmony", u, tool)}
            A = {k: v for k, v in A.items() if v is not None}; Bh = {k: v for k, v in Bh.items() if v is not None}
            if not A or not Bh:
                continue
            J = pd.DataFrame({h: {a: (A[a] & Bh[h]).sum() / max((A[a] | Bh[h]).sum(), 1) for a in A} for h in Bh})
            for a in J.index:
                h = J.loc[a].idxmax()
                if J.loc[a, h] < AUTO_MIN_JACCARD or J[h].idxmax() != a:
                    continue
                on = A[a] & Bh[h]
                comp = pd.Series(ct[on]).value_counts(normalize=True)
                desc = ", ".join(f"{k.replace('_photoreceptors', '').replace('_', ' ').replace('Photoreceptor ', '').lower()} "
                                 f"{v * 100:.0f}%" for k, v in comp.head(2).items())
                name = {"slingshot": "Slingshot", "monocle3": "Monocle3"}[tool]
                out.append((u, tool, a, h, f"{name} {a}/{h} · {desc}"))
                print("auto-matched", u, tool, a, "->", h, round(float(J.loc[a, h]), 2), desc)
    return out


def main():
    global WEEKS_ORDER
    os.makedirs(OUT_DIR, exist_ok=True)
    o = load("uncorrected", UNITS[0])[1]
    WEEKS_ORDER = list(o.groupby("sample").week.first().sort_values(kind="stable").index)
    out = dict(units={}, examples={}, config=dict(K=K, TOP_N=TOP_N, WITHIN_BINS=WITHIN_BINS,
                                                  WITHIN_MIN_GENE_READS=WITHIN_MIN_GENE_READS,
                                                  REPLICATE_RHO=REPLICATE_RHO))
    rows = []
    for u in UNITS:
        _, obs0, pca0, um0 = load("uncorrected", u)
        dh, obs1, pca1, um1 = load("harmony", u)
        assert (obs0.cell.to_numpy() == obs1.cell.to_numpy()).all(), "cells differ between runs"
        smp = obs1["sample"].to_numpy()
        m0, rnd = mixing(pca0, smp)
        m1, _ = mixing(pca1, smp)
        ct = obs1.cell_type.to_numpy()
        mix = dict(random=rnd, before=float(m0.mean()), after=float(m1.mean()),
                   by_type={t: dict(n=int((ct == t).sum()), before=float(m0[ct == t].mean()),
                                    after=float(m1[ct == t].mean())) for t in sorted(set(ct))})
        X = read_mtx(os.path.join(dh, "iso_counts.mtx.gz")).T.tocsr()
        iso = pd.Index([l.strip() for l in open(os.path.join(dh, "isoforms.txt"))])
        meta = pd.read_csv(os.path.join(dh, "isoform_meta.csv.gz"), index_col=0).reindex(iso)
        U = dict(n=int(len(obs1)), mixing=mix, tools={})
        for tool in TOOLS:
            Ls = sorted(set(branches("uncorrected", u, tool)) | set(branches("harmony", u, tool)),
                        key=lambda L: int(L[1:]))
            T = {}
            for run, obs in (("uncorrected", obs0), ("harmony", obs1)):
                for L in branches(run, u, tool):
                    s = summary(run, u, tool, L)
                    pt, on = branch_pt(run, u, tool, L, obs)
                    usage = ranked(run, u, tool, L, "usage")
                    e = dict(n=s["n_cells"], rho=s["rho_week_cell"], purity=s["mean_bin_batch_purity"],
                             byWeek=s["median_rank_by_week"], flat=s["usage_top50_gene_flat"],
                             bm=s["usage_top50_bestmatch_dominated"], source=s["source"],
                             types=s["cell_types"])
                    # within-sample replication of the branch's top usage isoforms
                    if usage is not None and pt is not None:
                        top = usage.head(TOP_N)
                        tids, signs = list(top.transcript_id), np.sign(top.rho_pseudotime.to_numpy())
                        tested, rep_n = replicated(within_sample(obs, X, meta, pt, on, tids), tids, signs)
                        e["within_tested"], e["within_replicated"] = tested, rep_n
                        if tested:
                            rng = np.random.default_rng(0)
                            null = []
                            smp = obs["sample"].to_numpy()
                            for _ in range(N_PERM):
                                ptp = pt.copy()
                                for s_ in np.unique(smp):
                                    ii = np.flatnonzero(on & (smp == s_))
                                    ptp[ii] = rng.permutation(pt[ii])
                                null.append(replicated(within_sample(obs, X, meta, ptp, on, tids), tids, signs)[1])
                            e["within_null_mean"] = float(np.mean(null))
                            e["within_null_max"] = int(np.max(null))
                    T.setdefault(L, {})[run] = e
                    rows.append(dict(unit=u, tool=tool, lineage=L, run=run, **{k: v for k, v in e.items()
                                                                               if not isinstance(v, dict)}))
            # agreement between runs for DPT (same cells, one branch each)
            if tool == "dpt" and "L1" in T and len(T["L1"]) == 2:
                p0 = obs0["dpt"].to_numpy(float); p1 = obs1["dpt"].to_numpy(float)
                f = np.isfinite(p0) & np.isfinite(p1)
                T["L1"]["agreement"] = float(stats.spearmanr(p0[f], p1[f]).statistic)
                for kind in ("usage", "expr"):
                    a = ranked("uncorrected", u, tool, "L1", kind); b = ranked("harmony", u, tool, "L1", kind)
                    if a is not None and b is not None:
                        sa, sb = set(a.transcript_id.head(TOP_N)), set(b.transcript_id.head(TOP_N))
                        mm = a.merge(b, on="transcript_id", suffixes=("_u", "_h"))
                        T["L1"][f"overlap_{kind}"] = len(sa & sb)
                        T["L1"][f"rho_F_{kind}"] = float(stats.spearmanr(mm.F_u, mm.F_h).statistic)
                        T["L1"][f"rho_trend_{kind}"] = float(stats.spearmanr(
                            mm.rho_pseudotime_u, mm.rho_pseudotime_h).statistic)
                        both = a.head(TOP_N)[a.head(TOP_N).transcript_id.isin(sb)]
                        T["L1"][f"shared_{kind}"] = list(both.get("transcript_name", both.transcript_id).astype(str))
            if T:
                U["tools"][tool] = T
        out["units"][u] = U
        print(u, "mixing", round(mix["before"], 3), "->", round(mix["after"], 3), "random", round(rnd, 3))
    # matched branches: agreement of the two pseudotimes on shared cells, overlap of top rows
    out["matched"] = []
    matched = MATCHED + auto_matches()
    for u, tool, Lu, Lh, label in matched:
        su, sh = summary("uncorrected", u, tool, Lu), summary("harmony", u, tool, Lh)
        if su is None or sh is None:
            continue
        _, o0, _, _ = load("uncorrected", u); _, o1, _, _ = load("harmony", u)
        p0, on0 = branch_pt("uncorrected", u, tool, Lu, o0)
        p1, on1 = branch_pt("harmony", u, tool, Lh, o1)
        both = on0 & on1
        m = dict(label=label, unit=u, tool=tool, L=dict(uncorrected=Lu, harmony=Lh),
                 runs={r: out["units"][u]["tools"][tool][L][r] for r, L in (("uncorrected", Lu), ("harmony", Lh))},
                 shared_cells=int(both.sum()),
                 agreement=float(stats.spearmanr(p0[both], p1[both]).statistic) if both.sum() > 10 else None)
        for kind in ("usage", "expr"):
            a = ranked("uncorrected", u, tool, Lu, kind); b = ranked("harmony", u, tool, Lh, kind)
            if a is not None and b is not None:
                m[f"overlap_{kind}"] = len(set(a.transcript_id.head(TOP_N)) & set(b.transcript_id.head(TOP_N)))
        out["matched"].append(m)
        print("matched", label, m["shared_cells"], m.get("agreement"), m.get("overlap_usage"))
    # examples, on the matched branches
    for u, tool, Lu, Lh, label in matched:
        for run in RUNS:
            L = Lu if run == "uncorrected" else Lh
            d, obs, _, _ = load(run, u)
            if summary(run, u, tool, L) is None:
                continue
            X = read_mtx(os.path.join(d, "iso_counts.mtx.gz")).T.tocsr()
            iso = pd.Index([l.strip() for l in open(os.path.join(d, "isoforms.txt"))])
            meta = pd.read_csv(os.path.join(d, "isoform_meta.csv.gz"), index_col=0).reindex(iso)
            lib = np.asarray(X.sum(1)).ravel().astype(float); lib[lib == 0] = 1
            pt, on = branch_pt(run, u, tool, L, obs)
            for g, (a, b) in EXAMPLES.items():
                out["examples"].setdefault(label, {}).setdefault(g, {})[run] = example_curves(
                    obs, X, meta, lib, pt, on, g, a, b)
    pd.DataFrame(rows).to_csv(os.path.join(OUT_DIR, "comparison_branches.csv"), index=False)

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (float, np.floating)):
            return None if not np.isfinite(o) else round(float(o), 4)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, np.bool_):
            return bool(o)
        return o
    json.dump(clean(out), open(os.path.join(OUT_DIR, "comparison.json"), "w"), separators=(",", ":"))
    print("->", OUT_DIR)


if __name__ == "__main__":
    main()
