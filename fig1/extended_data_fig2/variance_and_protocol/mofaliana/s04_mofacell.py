"""
Step 4 - MOFAcell: multicellular factor analysis across the 113 libraries.

Each cell type is a MOFA view; samples are libraries; features are the
cell type's most variable genes (pseudobulk). A factor is a coordinated
multicellular programme: a pattern of library-to-library variation that may be
shared by several cell types or private to one. Then:

  r2_per_view_factor.csv     % of each cell type's variance captured by each factor
  association.csv            factor x covariate (eta^2 / R^2, p, FDR)
  attribution.csv            cell type x covariate: % variance attributable via the factors
  day_decomposition.csv      per factor: between vs within experiment day
  within_day_contrasts.csv   each library minus its day's STD, per factor
  contrast_summary.csv       conditions vs STD-replicate noise floor, per factor
  variable_effects.csv       which chemistry variable moves which factor, vs noise floor
  top_loadings.csv           top genes per factor per view
  figures/                   png + editable pdf/svg

    python -m mofaliana.s04_mofacell              # both versions
    python -m mofaliana.s04_mofacell harmony
"""
import os
import sys
import h5py
import numpy as np
import pandas as pd
import anndata as ad
import mudata as mdmod
import muon as mu

from . import io, stats, plots
import config as C


def build_views(pb):
    pb = pb[pb.obs["n_cells"].astype(int) >= C.MIN_CELLS_PB].copy()
    counts = pb.obs["cell_type"].value_counts()
    views = sorted(counts[counts >= C.MIN_SAMPLES_PER_VIEW].index)
    mods, info = {}, []
    for ct in views:
        a = pb[pb.obs["cell_type"] == ct]
        X = pd.DataFrame(np.asarray(a.X), index=a.obs["sample"].values, columns=a.var_names)
        X = X.loc[:, X.mean() > C.VIEW_MIN_MEAN_EXPR]
        top = X.var().sort_values(ascending=False).index[: C.VIEW_N_FEATURES]
        X = X[top]
        if C.VIEW_SCALE_FEATURES:
            X = (X - X.mean()) / X.std(ddof=1).replace(0, 1)
        m = ad.AnnData(X=X.values.astype(np.float32),
                       obs=pd.DataFrame(index=X.index),
                       var=pd.DataFrame(index=[f"{ct}:{g}" for g in X.columns]))
        m.var["gene"] = list(X.columns)
        mods[ct] = m
        info.append(dict(view=ct, n_samples=X.shape[0], n_features=X.shape[1]))
    return mdmod.MuData(mods), pd.DataFrame(info)


def read_r2(path, views):
    with h5py.File(path, "r") as f:
        g = f["variance_explained"]["r2_per_factor"]
        key = list(g.keys())[0]
        r2 = np.asarray(g[key])              # views x factors
        vnames = [v.decode() if isinstance(v, bytes) else v for v in f["views"]["views"][:]]
    r2 = pd.DataFrame(r2, index=vnames)
    if r2.values.max() > 1.5:                # mofapy2 may store percentages
        r2 = r2 / 100.0
    return r2.reindex(views)


def run_version(version):
    vdir = io.version_dir(version, "mofacell")
    fdir = io.version_dir(version, "mofacell", "figures")
    md = io.load_metadata()
    pb = ad.read_h5ad(os.path.join(io.version_dir(version), f"pb_{version}.h5ad"))
    mdata, info = build_views(pb)
    info.to_csv(os.path.join(vdir, "views.csv"), index=False)
    io.log(f"[{version}] MOFAcell: {len(info)} views, {mdata.n_obs} samples")

    outfile = os.path.join(vdir, "mofa_model.hdf5")
    mu.tl.mofa(mdata, use_obs=C.MOFA_USE_OBS, use_var=None, n_factors=C.MOFA_N_FACTORS,
               convergence_mode=C.MOFA_CONVERGENCE, seed=C.MOFA_SEED, outfile=outfile,
               scale_views=False, quiet=True)
    fac = [f"Factor{i+1}" for i in range(mdata.obsm["X_mofa"].shape[1])]
    scores = pd.DataFrame(mdata.obsm["X_mofa"], index=mdata.obs_names, columns=fac)
    scores.to_csv(os.path.join(vdir, "factor_scores.csv"))

    views = list(info["view"])
    r2 = read_r2(outfile, views)
    r2.columns = fac[: r2.shape[1]]
    r2.to_csv(os.path.join(vdir, "r2_per_view_factor.csv"))

    # loadings
    LF = pd.DataFrame(mdata.varm["LFs"], index=mdata.var_names, columns=fac)
    LF["view"] = [v.split(":", 1)[0] for v in LF.index]
    LF["gene"] = [v.split(":", 1)[1] for v in LF.index]
    LF.to_csv(os.path.join(vdir, "loadings.csv.gz"))
    top = []
    for f in fac:
        for v, g in LF.groupby("view"):
            gg = g.reindex(g[f].abs().sort_values(ascending=False).index)[:15]
            for _, r in gg.iterrows():
                top.append(dict(factor=f, view=v, gene=r["gene"], loading=r[f]))
    pd.DataFrame(top).to_csv(os.path.join(vdir, "top_loadings.csv"), index=False)
    # genes shared across views per factor (multicellular signature)
    shared = (LF.melt(id_vars=["view", "gene"], value_vars=fac, var_name="factor", value_name="w")
              .assign(absw=lambda d: d["w"].abs())
              .groupby(["factor", "gene"])
              .agg(sum_abs=("absw", "sum"), mean_w=("w", "mean"), n_views=("view", "nunique"))
              .reset_index().sort_values(["factor", "sum_abs"], ascending=[True, False]))
    shared.groupby("factor").head(40).to_csv(os.path.join(vdir, "multicellular_signatures.csv"),
                                             index=False)

    # gene-length signature of each factor: Spearman(loading, log10 span / intron fraction)
    if getattr(C, "GENE_GTF", None) and os.path.exists(C.GENE_GTF):
        from scipy.stats import spearmanr
        from .genefeatures import gene_features
        gf = gene_features()
        rows = []
        for f in fac:
            for v, g in LF.groupby("view"):
                x = g.set_index("gene")[f]
                j = gf.reindex(x.index)
                ok = j["span_bp"].notna()
                if ok.sum() < 50:
                    continue
                r1 = spearmanr(x[ok], np.log10(j.loc[ok, "span_bp"]))[0]
                r2_ = spearmanr(x[ok], j.loc[ok, "intron_fraction"])[0]
                rows.append(dict(factor=f, view=v, rho_log_span=r1, rho_intron_fraction=r2_,
                                 n_genes=int(ok.sum())))
        gl = pd.DataFrame(rows)
        gl.to_csv(os.path.join(vdir, "loading_vs_gene_length.csv"), index=False)
        plots.heatmap(gl.pivot(index="view", columns="factor", values="rho_log_span")[fac],
                      os.path.join(fdir, "loading_vs_gene_length"),
                      f"MOFAcell ({version}): loading vs log10 gene span (Spearman)",
                      cmap=plots.DIV, center=0, fmt="{:.2f}", cbar_label="Spearman rho")

    # associations etc.
    assoc = stats.association(scores, md)
    assoc.to_csv(os.path.join(vdir, "association.csv"), index=False)
    att = stats.attribution(r2, assoc)
    att.to_csv(os.path.join(vdir, "attribution.csv"))
    dd = stats.day_decomposition(scores, md)
    dd.to_csv(os.path.join(vdir, "day_decomposition.csv"), index=False)
    wdc = stats.within_day_condition(scores, md).merge(
        dd[["factor", "within_day"]], on="factor")
    wdc.to_csv(os.path.join(vdir, "within_day_condition.csv"), index=False)
    # % of each cell type's variance explained by chemistry with the day held fixed
    chem = r2.mul((wdc.set_index("factor")["within_day"] *
                   wdc.set_index("factor")["condition_share"]).reindex(r2.columns), axis=1).sum(1)
    contr = stats.within_day_contrasts(scores, md)
    contr.to_csv(os.path.join(vdir, "within_day_contrasts.csv"), index=False)
    cs = stats.contrast_summary(contr)
    cs.to_csv(os.path.join(vdir, "contrast_summary.csv"), index=False)
    ve = stats.variable_effects(contr)
    ve.to_csv(os.path.join(vdir, "variable_effects.csv"), index=False)

    # whole-model numbers: variance of each view captured, and the share of the
    # captured variance that sits between days
    r2_view = r2.sum(1)
    ddi = dd.set_index("factor")
    w_between = (r2.mul(ddi["between_day"].reindex(r2.columns), axis=1).sum(1) / r2_view)
    w_between_adj = (r2.mul(ddi["between_day_adj"].reindex(r2.columns), axis=1).sum(1) / r2_view)
    summary = pd.DataFrame({"r2_total": r2_view, "share_between_day": w_between,
                            "share_between_day_adj": w_between_adj,
                            "chemistry_within_day": chem,
                            "chemistry_share_of_captured": chem / r2_view})
    summary.to_csv(os.path.join(vdir, "view_summary.csv"))

    # ---------------- figures
    T = f"MOFAcell ({version})"
    plots.heatmap(r2 * 100, os.path.join(fdir, "r2_per_view_factor"), f"{T}: % variance per view",
                  cbar_label="% variance explained")
    plots.r2_bars(r2_view, os.path.join(fdir, "r2_total_per_view"), f"{T}: variance captured")
    hc = [c for c in C.HEADLINE_COVARIATES if c in set(assoc["covariate"])]
    A = assoc.pivot(index="covariate", columns="factor", values="stat").reindex(hc)[fac] * 100
    plots.heatmap(A, os.path.join(fdir, "association_stat"),
                  f"{T}: % factor variance tracked by covariate",
                  cbar_label="chance-corrected eta^2 / R^2 (%)")
    Q = -np.log10(assoc.pivot(index="covariate", columns="factor", values="fdr").reindex(hc)[fac])
    plots.heatmap(Q, os.path.join(fdir, "association_fdr"), f"{T}: -log10 FDR",
                  fmt="{:.1f}", cbar_label="-log10 FDR")
    plots.stacked_attribution(att, os.path.join(fdir, "attribution"),
                              f"{T}: variance attributable per cell type")
    for cov in ("experiment_date", "age_week_nominal", "rt_enzyme", "organoid_batch"):
        if cov in md.columns:
            plots.factor_scatter(scores, md, "Factor1", "Factor2", cov,
                                 os.path.join(fdir, f"scores_F1F2_by_{cov}"), f"{T}")
    plots.day_bars(dd, r2, os.path.join(fdir, "day_decomposition"),
                   f"{T}: factor variance between vs within experiment days")
    if len(contr):
        plots.contrast_strip(contr, os.path.join(fdir, "within_day_contrasts"),
                             f"{T}: chemistry vs replicate noise (same day)", factors=fac)
    io.write_json({
        "views": views, "n_samples": int(mdata.n_obs),
        "r2_total_per_view": r2_view.round(4).to_dict(),
        "mean_share_between_day": float(w_between.mean()),
        "mean_share_between_day_adj": float(w_between_adj.mean()),
        "top_covariate_per_factor": assoc.sort_values("stat", ascending=False)
            .groupby("factor").head(1).set_index("factor")[["covariate", "stat", "fdr"]]
            .to_dict("index"),
    }, os.path.join(vdir, "summary.json"))
    io.log(f"[{version}] MOFAcell done -> {vdir}")


def main(versions=None):
    for v in versions or C.VERSIONS:
        run_version(v)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
