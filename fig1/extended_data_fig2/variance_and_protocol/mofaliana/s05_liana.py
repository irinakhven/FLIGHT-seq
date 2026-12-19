"""
Step 5 - LIANA cell-cell communication per library, then across libraries.

Per library (cells of the joint object, version-specific labels, uncorrected
log-normalised expression) LIANA's consensus rank aggregate is run over the
consensus ligand-receptor resource. Across libraries:

  a) LR-MOFA: each sender&receiver pair is a view, interactions are features,
     libraries are samples (LIANA+ lrs_to_views -> MOFA). Communication
     programmes are then associated with the same covariates as in step 4.
  b) Reproducibility: overlap (Jaccard) of each library's top-N interactions
     with every other library, grouped by how the pair relates
     (STD replicates on the same day / condition vs STD on the same day /
     same week, other day / different week).
  c) Core interactions: how often each interaction is in a library's top-N,
     overall and per week.

    python -m mofaliana.s05_liana              # both versions
    python -m mofaliana.s05_liana nonint
"""
import os
import sys
import itertools
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc

from . import io, stats, plots
from .s04_mofacell import read_r2
import config as C


def run_sample(sample, cells, version, genes, out):
    if os.path.exists(out) and not C.OVERWRITE:
        return pd.read_csv(out)
    import liana as li
    X, bc, _, tot = io.read_cache_on(sample, genes, with_totals=True)
    from .s02_embed import _lognorm
    _, Xl = _lognorm(X, tot)
    lab = cells.reindex([f"{sample}:{b}" for b in bc])[f"label_{version}"].values
    a = ad.AnnData(X=Xl.astype(np.float32), obs=pd.DataFrame({"ct": lab}, index=bc),
                   var=pd.DataFrame(index=genes))
    vc = a.obs["ct"].value_counts()
    keep = [c for c in vc[vc >= C.LIANA_MIN_CELLS].index if c not in (C.DROP_LABELS or [])]
    a = a[a.obs["ct"].isin(keep)].copy()
    if a.obs["ct"].nunique() < 2:
        return pd.DataFrame()
    kw = dict(groupby="ct", resource_name=C.LIANA_RESOURCE, expr_prop=C.LIANA_EXPR_PROP,
              min_cells=C.LIANA_MIN_CELLS, use_raw=False, verbose=False, seed=C.SEED)
    if C.LIANA_N_PERMS:
        kw["n_perms"] = C.LIANA_N_PERMS
    else:
        kw["n_perms"] = None
    li.mt.rank_aggregate(a, **kw)
    res = a.uns["liana_res"].copy()
    res.insert(0, "sample", sample)
    res.to_csv(out, index=False, compression="gzip")
    return res


def _key(df):
    return df["source"] + "|" + df["target"] + "|" + df["ligand_complex"] + "^" + df["receptor_complex"]


def reproducibility(res, md):
    """Pairwise overlap of libraries' top-N interactions.

    jaccard         top-N sets as they are
    jaccard_shared  both libraries restricted to the sender&receiver pairs they
                    share before taking the top-N, so a difference in which cell
                    types are present (composition) does not count as a
                    difference in communication
    """
    res = res.assign(key=_key(res), pair=res["source"] + "|" + res["target"])
    by = {s: g.sort_values("magnitude_rank") for s, g in res.groupby("sample")}
    pairs = {s: set(g["pair"]) for s, g in by.items()}
    top = {s: set(g["key"].head(C.LIANA_TOP_N)) for s, g in by.items()}
    md = md.reindex(list(by))
    rows = []
    for a, b in itertools.combinations(sorted(by), 2):
        ja = len(top[a] & top[b]) / max(1, len(top[a] | top[b]))
        shared = pairs[a] & pairs[b]
        ta = set(by[a].loc[by[a]["pair"].isin(shared), "key"].head(C.LIANA_TOP_N))
        tb = set(by[b].loc[by[b]["pair"].isin(shared), "key"].head(C.LIANA_TOP_N))
        js = len(ta & tb) / max(1, len(ta | tb))
        da, db = md.loc[a, C.DAY_KEY], md.loc[b, C.DAY_KEY]
        wa, wb = md.loc[a, "age_week_nominal"], md.loc[b, "age_week_nominal"]
        sa, sb = bool(md.loc[a, "is_std"]), bool(md.loc[b, "is_std"])
        if da == db:
            rel = "same day: STD vs STD" if (sa and sb) else (
                "same day: condition vs STD" if (sa or sb) else "same day: condition vs condition")
        elif wa == wb:
            rel = "same week, other day"
        else:
            rel = "different week"
        rows.append(dict(a=a, b=b, jaccard=ja, jaccard_shared=js, n_shared_pairs=len(shared),
                         relation=rel, abs_week_diff=abs(wa - wb),
                         same_batch=md.loc[a, "organoid_batch"] == md.loc[b, "organoid_batch"]))
    return pd.DataFrame(rows)


def core_interactions(res, md):
    rows = []
    n = res["sample"].nunique()
    tops = []
    for s, g in res.groupby("sample"):
        g = g.sort_values("magnitude_rank").head(C.LIANA_TOP_N).copy()
        g["key"] = _key(g)
        g["week"] = md.loc[s, "age_week_nominal"] if s in md.index else np.nan
        tops.append(g[["sample", "key", "week", "source", "target", "ligand_complex",
                       "receptor_complex"]])
    t = pd.concat(tops)
    freq = t.groupby(["key", "source", "target", "ligand_complex", "receptor_complex"])["sample"] \
        .nunique().rename("n_libraries").reset_index()
    freq["share_libraries"] = freq["n_libraries"] / n
    wk = t.groupby(["key", "week"])["sample"].nunique().unstack(fill_value=0)
    nweek = t.groupby("week")["sample"].nunique()
    wk = (wk / nweek).add_prefix("share_w")
    return freq.merge(wk, left_on="key", right_index=True).sort_values(
        "n_libraries", ascending=False)


def lr_mofa(res, md, vdir, version):
    import liana as li
    import muon as mu
    samples = sorted(res["sample"].unique())
    obs = md.reindex(samples).copy()
    obs["sample"] = samples
    obs.index = samples
    keep = [c for c, _ in C.COVARIATES if c in obs]
    obs = obs[["sample"] + keep].astype(str)
    holder = ad.AnnData(X=np.zeros((len(samples), 1), dtype=np.float32), obs=obs)
    holder.uns["liana_res"] = res
    mdata = li.multi.lrs_to_views(holder, score_key=C.LR_SCORE_KEY,
                                  inverse_fun=lambda x: 1 - x, obs_keys=None,
                                  lr_prop=C.LR_PROP, lrs_per_sample=C.LR_LRS_PER_SAMPLE,
                                  lrs_per_view=C.LR_LRS_PER_VIEW,
                                  samples_per_view=C.LR_SAMPLES_PER_VIEW,
                                  min_variance=0, lr_fill=0, verbose=False)
    views = list(mdata.mod)
    io.log(f"[{version}] LR-MOFA: {len(views)} sender&receiver views")
    outfile = os.path.join(vdir, "lr_mofa_model.hdf5")
    mu.tl.mofa(mdata, use_obs="union", use_var=None, n_factors=C.LR_MOFA_N_FACTORS,
               convergence_mode=C.MOFA_CONVERGENCE, seed=C.MOFA_SEED, outfile=outfile,
               scale_views=False, quiet=True)
    fac = [f"Factor{i+1}" for i in range(mdata.obsm["X_mofa"].shape[1])]
    scores = pd.DataFrame(mdata.obsm["X_mofa"], index=mdata.obs_names, columns=fac)
    scores.to_csv(os.path.join(vdir, "lr_factor_scores.csv"))
    r2 = read_r2(outfile, views)
    r2.columns = fac[: r2.shape[1]]
    r2.to_csv(os.path.join(vdir, "lr_r2_per_view_factor.csv"))
    LF = pd.DataFrame(mdata.varm["LFs"], index=mdata.var_names, columns=fac)
    LF.to_csv(os.path.join(vdir, "lr_loadings.csv.gz"))
    assoc = stats.association(scores, md)
    assoc.to_csv(os.path.join(vdir, "lr_association.csv"), index=False)
    dd = stats.day_decomposition(scores, md)
    dd.to_csv(os.path.join(vdir, "lr_day_decomposition.csv"), index=False)
    wdc = stats.within_day_condition(scores, md).merge(dd[["factor", "within_day"]], on="factor")
    wdc.to_csv(os.path.join(vdir, "lr_within_day_condition.csv"), index=False)
    chem = r2.mul((wdc.set_index("factor")["within_day"] *
                   wdc.set_index("factor")["condition_share"]).reindex(r2.columns), axis=1).sum(1)
    pd.DataFrame({"r2_total": r2.sum(1), "chemistry_within_day": chem}).to_csv(
        os.path.join(vdir, "lr_view_summary.csv"))
    contr = stats.within_day_contrasts(scores, md)
    contr.to_csv(os.path.join(vdir, "lr_within_day_contrasts.csv"), index=False)
    stats.contrast_summary(contr).to_csv(os.path.join(vdir, "lr_contrast_summary.csv"), index=False)
    # top interactions per factor
    top = []
    for f in fac:
        s = LF[f].dropna()
        for k in s.abs().sort_values(ascending=False).index[:25]:
            top.append(dict(factor=f, feature=k, loading=s[k]))
    pd.DataFrame(top).to_csv(os.path.join(vdir, "lr_top_loadings.csv"), index=False)
    fdir = io.version_dir(version, "liana", "figures")
    T = f"LR-MOFA ({version})"
    hc = [c for c in C.HEADLINE_COVARIATES if c in set(assoc["covariate"])]
    A = assoc.pivot(index="covariate", columns="factor", values="stat").reindex(hc)[fac] * 100
    plots.heatmap(A, os.path.join(fdir, "lr_association_stat"),
                  f"{T}: % factor variance tracked by covariate",
                  cbar_label="chance-corrected eta^2 / R^2 (%)")
    rv = r2.mean(0)
    plots.heatmap(pd.DataFrame({"mean R2 over views (%)": rv * 100}).T,
                  os.path.join(fdir, "lr_r2_mean"), f"{T}: mean % variance per factor")
    if len(contr):
        plots.contrast_strip(contr, os.path.join(fdir, "lr_within_day_contrasts"),
                             f"{T}: chemistry vs replicate noise (same day)", factors=fac)
    return scores, assoc, dd


def plot_repro(rep, path, title, metric="jaccard"):
    import matplotlib.pyplot as plt
    order = ["same day: STD vs STD", "same day: condition vs STD",
             "same day: condition vs condition", "same week, other day", "different week"]
    order = [o for o in order if o in set(rep["relation"])]
    fig, ax = plt.subplots(figsize=(3.6, 2.6))
    data = [rep.loc[rep["relation"] == o, metric].values for o in order]
    ax.boxplot(data, vert=False, showfliers=False, widths=0.6)
    rng = np.random.default_rng(0)
    for i, d in enumerate(data):
        sub = d if len(d) < 400 else rng.choice(d, 400, replace=False)
        ax.scatter(sub, i + 1 + rng.uniform(-0.18, 0.18, len(sub)), s=3, alpha=0.4, lw=0,
                   color="#4a6fa5")
    ax.set_yticks(range(1, len(order) + 1))
    ax.set_yticklabels([f"{o} (n={len(d)})" for o, d in zip(order, data)])
    ax.set_xlabel(f"Jaccard overlap of top-{C.LIANA_TOP_N} interactions"
                  + (" (shared cell-type pairs)" if metric == "jaccard_shared" else ""))
    ax.set_title(title, loc="left")
    plots.save(fig, path)


def run_version(version):
    vdir = io.version_dir(version, "liana")
    pdir = io.version_dir(version, "liana", "per_sample")
    edir = io.out_dir("_embedding")
    cells = pd.read_csv(os.path.join(edir, "cells.csv.gz"),
                        usecols=["cell", "label_nonint", "label_harmony"]).set_index("cell")
    genes = pd.Index(pd.read_csv(os.path.join(edir, "genes.txt"), header=None)[0].astype(str).values)
    md = io.load_metadata()
    samples = [s for s in io.sample_list(md) if os.path.exists(io.cache_path(s))]
    io.log(f"[{version}] LIANA on {len(samples)} libraries")
    parts = []
    for i, s in enumerate(samples, 1):
        r = run_sample(s, cells, version, genes, os.path.join(pdir, f"{s}.csv.gz"))
        if len(r):
            parts.append(r)
        if i % 10 == 0:
            io.log(f"  {i}/{len(samples)}")
    res = pd.concat(parts, ignore_index=True)
    rep = reproducibility(res, md)
    rep.to_csv(os.path.join(vdir, "reproducibility_pairs.csv"), index=False)
    pd.concat({m: rep.groupby("relation")[m].describe() for m in ("jaccard", "jaccard_shared")}
              ).to_csv(os.path.join(vdir, "reproducibility_summary.csv"))
    core = core_interactions(res, md)
    core.to_csv(os.path.join(vdir, "core_interactions.csv"), index=False)
    plot_repro(rep, os.path.join(vdir, "figures", "reproducibility_jaccard"),
               f"LIANA ({version}): top-interaction overlap")
    plot_repro(rep, os.path.join(vdir, "figures", "reproducibility_jaccard_shared"),
               f"LIANA ({version}): overlap within shared cell-type pairs", "jaccard_shared")
    lr_mofa(res, md, vdir, version)
    io.log(f"[{version}] LIANA done -> {vdir}")


def main(versions=None):
    for v in versions or C.VERSIONS:
        run_version(v)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
