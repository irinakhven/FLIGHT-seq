"""
Step 6 - side-by-side summary of the two versions and paper-candidate figures.

Writes results/REPORT.md, results/comparison/*.csv and results/figures/*.
"""
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from . import io, plots
import config as C

SKIP_FOR_LABEL = {"condition_label", "experiment_date"}   # too many levels to name a factor


def _read(v, *p, **kw):
    f = os.path.join(C.OUT_ROOT, v, *p)
    return pd.read_csv(f, **kw) if os.path.exists(f) else None


def factor_table(v, prefix="", sub="mofacell"):
    assoc = _read(v, sub, f"{prefix}association.csv")
    dd = _read(v, sub, f"{prefix}day_decomposition.csv")
    r2 = _read(v, sub, f"{prefix}r2_per_view_factor.csv", index_col=0)
    cs = _read(v, sub, f"{prefix}contrast_summary.csv")
    sig = _read(v, sub, "multicellular_signatures.csv") if not prefix else None
    if assoc is None:
        return None
    rows = []
    for f in r2.columns:
        a = assoc[(assoc["factor"] == f) & (assoc["fdr"] < C.FDR_ALPHA)].sort_values("stat", ascending=False)
        named = a[~a["covariate"].isin(SKIP_FOR_LABEL)].head(3)
        d = dd.set_index("factor").loc[f]
        row = dict(version=v, factor=f, mean_r2_pct=100 * r2[f].mean(),
                   top_views=", ".join(r2[f].sort_values(ascending=False).index[:3]),
                   between_day=d["between_day"], between_day_adj=d.get("between_day_adj", np.nan),
                   top_covariates="; ".join(f"{r.covariate} {100*r.stat:.0f}%" for r in named.itertuples()))
        if cs is not None and f in set(cs["factor"]):
            c = cs.set_index("factor").loc[f]
            row.update(chem_vs_replicate_fdr=c["fdr"],
                       chem_median_abs_delta_sd=c["median_abs_delta_condition"],
                       replicate_median_abs_delta_sd=c["median_abs_delta_std_replicate"])
        if sig is not None:
            g = sig[sig["factor"] == f].head(10)
            row["top_genes"] = ", ".join(g["gene"])
        rows.append(row)
    return pd.DataFrame(rows)


def md_table(df, floatfmt=2):
    df = df.copy()
    for c in df.columns:
        if pd.api.types.is_float_dtype(df[c]):
            df[c] = df[c].map(lambda x: "" if pd.isna(x) else f"{x:.{floatfmt}f}")
    cols = list(df.columns)
    out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(out)


def composite(out):
    """Paper-candidate panel: both versions, MOFAcell + LIANA."""
    vs = [v for v in C.VERSIONS if _read(v, "mofacell", "attribution.csv") is not None]
    covs = ["experiment_date", "organoid_batch", "age_week_nominal", "rt_enzyme",
            "rnase_inhibitor", "cells_loaded", "median_genes_raw"]
    fig = plt.figure(figsize=(7.2, 2.2 * len(vs) + 2.4))
    gs = fig.add_gridspec(len(vs) + 1, 3, width_ratios=[1.25, 1, 1], hspace=0.9, wspace=0.6)
    for i, v in enumerate(vs):
        att = _read(v, "mofacell", "attribution.csv", index_col=0)
        att = att[[c for c in covs if c in att.columns]] * 100
        ax = fig.add_subplot(gs[i, 0])
        im = ax.imshow(att.values, cmap="Blues", vmin=0, vmax=max(1, np.nanmax(att.values)), aspect="auto")
        ax.set_yticks(range(len(att))); ax.set_yticklabels([x.replace("_", " ") for x in att.index], fontsize=6)
        ax.set_xticks(range(att.shape[1])); ax.set_xticklabels(att.columns, rotation=60, ha="right", fontsize=6)
        for (r, c), val in np.ndenumerate(att.values):
            ax.text(c, r, f"{val:.0f}", ha="center", va="center", fontsize=5,
                    color="white" if val > 0.6 * np.nanmax(att.values) else "black")
        ax.set_title(f"{v}: % cell-type variance via factors", loc="left", fontsize=7)
        # between/within day
        dd = _read(v, "mofacell", "day_decomposition.csv").set_index("factor")
        r2 = _read(v, "mofacell", "r2_per_view_factor.csv", index_col=0)
        tot = r2.mean(0) * 100
        ax = fig.add_subplot(gs[i, 1])
        x = np.arange(len(tot))
        ax.bar(x, tot * dd.loc[tot.index, "between_day"], color="#4a6fa5", label="between days")
        ax.bar(x, tot * dd.loc[tot.index, "within_day"], bottom=tot * dd.loc[tot.index, "between_day"],
               color="#e0a458", label="within day")
        ax.set_xticks(x); ax.set_xticklabels([f.replace("Factor", "F") for f in tot.index], fontsize=6)
        ax.set_ylabel("mean % var / view", fontsize=6)
        ax.set_title(f"{v}: factors by day", loc="left", fontsize=7)
        if i == 0:
            ax.legend(frameon=False, fontsize=5)
        # contrasts
        ct = _read(v, "mofacell", "within_day_contrasts.csv")
        ax = fig.add_subplot(gs[i, 2])
        rng = np.random.default_rng(0)
        for j, f in enumerate(tot.index):
            g = ct[ct["factor"] == f]
            for kind, col, off in (("STD_replicate", "#9a9a9a", -0.18), ("condition", "#c0392b", 0.18)):
                y = g.loc[g["kind"] == kind, "delta_sd"].abs().values
                ax.scatter(j + off + rng.uniform(-0.08, 0.08, len(y)), y, s=2, color=col, lw=0)
        ax.set_xticks(x); ax.set_xticklabels([f.replace("Factor", "F") for f in tot.index], fontsize=6)
        ax.set_ylabel("|Δ vs same-day STD| (SD)", fontsize=6)
        ax.set_title(f"{v}: chemistry (red) vs replicates (grey)", loc="left", fontsize=7)
    # LIANA reproducibility, both versions
    order = ["same day: STD vs STD", "same day: condition vs STD", "same week, other day", "different week"]
    for k, metric in enumerate(("jaccard", "jaccard_shared")):
        ax = fig.add_subplot(gs[len(vs), k])
        for i, v in enumerate(vs):
            rep = _read(v, "liana", "reproducibility_pairs.csv")
            if rep is None or metric not in rep:
                continue
            med = [rep.loc[rep["relation"] == o, metric].median() for o in order]
            q1 = [rep.loc[rep["relation"] == o, metric].quantile(.25) for o in order]
            q3 = [rep.loc[rep["relation"] == o, metric].quantile(.75) for o in order]
            y = np.arange(len(order)) + (i - 0.5) * 0.3
            ax.errorbar(med, y, xerr=[np.subtract(med, q1), np.subtract(q3, med)], fmt="o", ms=3,
                        lw=0.8, label=v, color=["#4a6fa5", "#c0392b"][i % 2])
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(order if k == 0 else [], fontsize=6)
        ax.set_xlabel("Jaccard, top interactions" + (" (shared pairs)" if k else ""), fontsize=6)
        ax.set_title("LIANA: CCC overlap between libraries", loc="left", fontsize=7)
        ax.legend(frameon=False, fontsize=5)
    # LR-MOFA: communication factors between vs within day (first version)
    v = vs[0]
    dd = _read(v, "liana", "lr_day_decomposition.csv")
    r2 = _read(v, "liana", "lr_r2_per_view_factor.csv", index_col=0)
    if dd is not None and r2 is not None:
        dd = dd.set_index("factor")
        tot = r2.mean(0) * 100
        ax = fig.add_subplot(gs[len(vs), 2])
        x = np.arange(len(tot))
        ax.bar(x, tot * dd.loc[tot.index, "between_day"], color="#4a6fa5")
        ax.bar(x, tot * dd.loc[tot.index, "within_day"], bottom=tot * dd.loc[tot.index, "between_day"],
               color="#e0a458")
        ax.set_xticks(x); ax.set_xticklabels([f.replace("Factor", "F") for f in tot.index], fontsize=6)
        ax.set_ylabel("mean % var / view", fontsize=6)
        ax.set_title(f"LR-MOFA ({v}): factors by day", loc="left", fontsize=7)
    plots.save(fig, os.path.join(out, "figures", "candidate_panel_mofacell_liana"))


def main():
    out = io.out_dir()
    cmp_dir = io.out_dir("comparison")
    lines = ["# MOFAcell + LIANA on 113 short-read FLIGHT-seq libraries", "",
             "Generated by `python -m mofaliana.s06_report`. Numbers only; see FINDINGS.md "
             "for the interpretation.", ""]
    emb = os.path.join(C.OUT_ROOT, "_embedding", "embedding_summary.json")
    if os.path.exists(emb):
        import json
        e = json.load(open(emb))
        lines += ["## Embedding and labels", "",
                  f"- {e['n_cells']:,} cells, {e['n_genes']:,} genes, {e['n_hvg']} HVGs; "
                  f"50 PCs capture {100*e['pca_var_ratio_total']:.1f}% of scaled variance",
                  f"- labels agree with the per-cell marker calls for {100*e['agree_nonint_marker']:.1f}% "
                  f"(nonint) and {100*e['agree_harmony_marker']:.1f}% (harmony) of cells; "
                  f"nonint vs harmony labels agree for {100*e['agree_nonint_harmony']:.1f}%", ""]

    vs_rows, att_rows, ft = [], [], []
    for v in C.VERSIONS:
        s = _read(v, "mofacell", "view_summary.csv", index_col=0)
        if s is None:
            continue
        s = s.assign(version=v)
        vs_rows.append(s)
        a = _read(v, "mofacell", "attribution.csv", index_col=0)
        att_rows.append(a.assign(version=v))
        t = factor_table(v)
        if t is not None:
            ft.append(t)
    if vs_rows:
        vsum = pd.concat(vs_rows).reset_index().rename(columns={"index": "view"})
        vsum.to_csv(os.path.join(cmp_dir, "view_summary_both.csv"), index=False)
        wide = vsum.pivot(index="view", columns="version",
                          values=["r2_total", "share_between_day_adj", "chemistry_within_day"])
        wide.columns = [f"{a}_{b}" for a, b in wide.columns]
        lines += ["## MOFAcell: variance captured per cell type and share between experiment days", "",
                  "share_between_day_adj = R2-weighted, chance-corrected share of the factors' "
                  "library-to-library variance that lies between experiment days. "
                  "chemistry_within_day = % of the cell type's variance explained by the "
                  "condition after centring every factor on its day (error term = replicate "
                  "libraries of the same condition on the same day).", "",
                  md_table((wide * 100).round(1).reset_index()), ""]
        att = pd.concat(att_rows)
        att.to_csv(os.path.join(cmp_dir, "attribution_both.csv"))
        hc = [c for c in C.HEADLINE_COVARIATES if c in att.columns]
        for v in C.VERSIONS:
            a = att[att["version"] == v][hc] * 100
            if len(a):
                lines += [f"### Attribution ({v}): % of each cell type's variance tracked by each "
                          "covariate through the factors (overlapping, not additive)", "",
                          md_table(a.round(1).reset_index().rename(columns={"index": "view"})), ""]
    if ft:
        ft = pd.concat(ft)
        ft.to_csv(os.path.join(cmp_dir, "factor_annotation_both.csv"), index=False)
        for v in C.VERSIONS:
            t = ft[ft["version"] == v].drop(columns="version")
            if len(t):
                lines += [f"## MOFAcell factors ({v})", "",
                          "chem_vs_replicate_fdr: are condition libraries further from their "
                          "same-day STD than STD replicates are from each other (one-sided Mann-Whitney)?",
                          "", md_table(t), ""]
    for v in C.VERSIONS:
        rep = _read(v, "liana", "reproducibility_pairs.csv")
        if rep is None:
            continue
        cols = [c for c in ("jaccard", "jaccard_shared") if c in rep]
        r = rep.groupby("relation")[cols].agg(["median", "count"]).round(3)
        r.columns = [f"{a}_{b}" for a, b in r.columns]
        lines += [f"## LIANA ({v}): overlap of top-{C.LIANA_TOP_N} interactions between libraries", "",
                  md_table(r.reset_index()), ""]
        lt = factor_table(v, prefix="lr_", sub="liana")
        if lt is not None:
            lt.to_csv(os.path.join(cmp_dir, f"lr_factor_annotation_{v}.csv"), index=False)
            lines += [f"### LR-MOFA factors ({v})", "", md_table(lt.drop(columns="version")), ""]
    try:
        composite(out)
        lines += ["## Figures", "", "- `figures/candidate_panel_mofacell_liana.{png,pdf,svg}`",
                  "- per version: `<version>/mofacell/figures/`, `<version>/liana/figures/`", ""]
    except Exception as exc:                                      # report still written
        lines += [f"(composite figure failed: {exc!r})", ""]
    open(os.path.join(out, "REPORT.md"), "w").write("\n".join(lines))
    io.log(f"wrote {os.path.join(out, 'REPORT.md')}")


if __name__ == "__main__":
    main()
