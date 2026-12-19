"""Factor-covariate association, variance attribution, within-day contrasts."""
import numpy as np
import pandas as pd
from scipy import stats as ss

import config as C


def _bh(p):
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.sum():
        q = p[ok]
        o = np.argsort(q)
        r = q[o] * ok.sum() / (np.arange(ok.sum()) + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        tmp = np.empty_like(r)
        tmp[o] = np.minimum(r, 1)
        out[ok] = tmp
    return out


def _clean_cat(x):
    s = pd.Series(x).astype(object)
    s = s.where(~s.isin(["", "nan", "None", "-"]) & s.notna())
    return s


def eta_squared(values, groups):
    """(eta^2, ANOVA p, n, n_levels) for a numeric vector against a categorical one."""
    df = pd.DataFrame({"v": values, "g": _clean_cat(groups).values}).dropna()
    if df["g"].nunique() < 2 or len(df) < 4:
        return np.nan, np.nan, len(df), df["g"].nunique()
    grand = df["v"].mean()
    ss_t = ((df["v"] - grand) ** 2).sum()
    ss_b = df.groupby("g")["v"].apply(lambda x: len(x) * (x.mean() - grand) ** 2).sum()
    grp = [g["v"].values for _, g in df.groupby("g") if len(g)]
    try:
        p = ss.f_oneway(*grp).pvalue if all(len(g) > 0 for g in grp) else np.nan
    except Exception:
        p = np.nan
    eta = ss_b / ss_t if ss_t > 0 else np.nan
    return eta, p, len(df), df["g"].nunique()


def adjust(stat, n, k, kind):
    """Chance-corrected effect size.

    categorical: epsilon^2 = (SS_b - (k-1) MS_w) / SS_t  (eta^2 grows with the
                 number of levels - 18 days or 47 condition labels on 113
                 libraries would otherwise look large by construction)
    numeric:     adjusted R^2 with one predictor
    """
    if not np.isfinite(stat) or n is None or n < 4:
        return np.nan
    if kind == "categorical":
        if k < 2 or n - k <= 0:
            return np.nan
        e = 1 - (1 - stat) * (n - 1) / (n - k)
    else:
        e = 1 - (1 - stat) * (n - 1) / (n - 2)
    return max(0.0, e)


def r_squared(values, covariate):
    df = pd.DataFrame({"v": values, "c": pd.to_numeric(pd.Series(covariate), errors="coerce").values}).dropna()
    if len(df) < 4 or df["c"].nunique() < 2:
        return np.nan, np.nan, len(df), df["c"].nunique()
    r, p = ss.pearsonr(df["v"], df["c"])
    rho, p_s = ss.spearmanr(df["v"], df["c"])
    return r ** 2, p_s, len(df), df["c"].nunique()


def usable_covariates(md, covariates=None):
    out = []
    for col, kind in (covariates or C.COVARIATES):
        if col not in md.columns:
            continue
        x = md[col]
        if kind == "numeric":
            x = pd.to_numeric(x, errors="coerce")
            if x.nunique(dropna=True) < 2:
                continue
        else:
            if _clean_cat(x).nunique(dropna=True) < 2:
                continue
        out.append((col, kind))
    return out


def association(scores, md, covariates=None):
    """Long table: one row per factor x covariate.

    stat_raw = eta^2 (categorical) or R^2 (numeric); stat = its chance-corrected
    version (see adjust), which is what the attribution and figures use.
    """
    md = md.reindex(scores.index)
    rows = []
    for col, kind in usable_covariates(md, covariates):
        for f in scores.columns:
            v = scores[f].values
            ok = ~np.isnan(v)
            if kind == "numeric":
                st, p, n, k = r_squared(v[ok], md[col].values[ok])
            else:
                st, p, n, k = eta_squared(v[ok], md[col].values[ok])
            rows.append(dict(factor=f, covariate=col, kind=kind, stat_raw=st,
                             stat=adjust(st, n, k, kind), p=p, n=n, n_levels=k))
    df = pd.DataFrame(rows)
    df["fdr"] = _bh(df["p"].values)
    return df


def attribution(r2, assoc):
    """views x covariates: sum_f R2(view, f) * stat(f, covariate).

    R2 is the share of a view's variance captured by each factor; stat is the
    share of that factor's sample-level variance tracked by the covariate. The
    product is the share of the view's variance attributable to the covariate
    *through the factors*. Collinear covariates (experiment day contains the
    organoid batch, the age and the day's processing) overlap, so rows are not
    additive across covariates.
    """
    A = assoc.pivot(index="factor", columns="covariate", values="stat").reindex(r2.columns).fillna(0)
    return r2 @ A


def day_decomposition(scores, md, day_key=None):
    """Per factor: share of sample-score variance between vs within experiment days."""
    day_key = day_key or C.DAY_KEY
    rows = []
    for f in scores.columns:
        eta, p, n, k = eta_squared(scores[f].values, md.reindex(scores.index)[day_key].values)
        rows.append(dict(factor=f, between_day=eta, within_day=1 - eta if eta == eta else np.nan,
                         between_day_adj=adjust(eta, n, k, "categorical"),
                         p=p, n=n, n_days=k))
    return pd.DataFrame(rows)


def _norm_val(x):
    if pd.isna(x):
        return "NA"
    try:
        return f"{float(x):g}"
    except (TypeError, ValueError):
        return str(x).strip()


def within_day_contrasts(scores, md, day_key=None, chem=None):
    """Each library minus the mean of its day's STD libraries, per factor.

    STD libraries are contrasted leave-one-out against the other STDs of the
    same day: that is the replicate noise floor. Non-STD libraries record
    which chemistry variables differ from the day's STD.
    """
    day_key = day_key or C.DAY_KEY
    chem = chem or C.CHEMISTRY_VARIABLES
    md = md.reindex(scores.index)
    rows = []
    for day, g in md.groupby(day_key):
        std = g.index[g["is_std"]]
        if len(std) == 0:
            continue
        ref = {c: pd.Series([_norm_val(x) for x in g.loc[std, c]]).mode().iloc[0]
               for c in chem if c in g}
        for s in g.index:
            if s in std:
                others = [x for x in std if x != s]
                if not others:
                    continue
                kind, changed = "STD_replicate", ""
                base = scores.loc[others].mean()
            else:
                kind = "condition"
                changed = ";".join(c for c in chem if c in g and _norm_val(g.loc[s, c]) != ref[c])
                base = scores.loc[std].mean()
            d = scores.loc[s] - base
            for f, val in d.items():
                rows.append(dict(sample=s, day=day, kind=kind, changed=changed,
                                 condition=md.loc[s].get("condition_label", ""),
                                 factor=f, delta=val))
    out = pd.DataFrame(rows)
    if len(out):
        sdv = scores.std()
        out["delta_sd"] = out["delta"] / out["factor"].map(sdv)
    return out


def contrast_summary(contr):
    """Per factor: |delta| of conditions vs STD replicates (Mann-Whitney)."""
    rows = []
    for f, g in contr.groupby("factor"):
        a = g.loc[g["kind"] == "condition", "delta_sd"].abs()
        b = g.loc[g["kind"] == "STD_replicate", "delta_sd"].abs()
        p = ss.mannwhitneyu(a, b, alternative="greater").pvalue if len(a) > 2 and len(b) > 2 else np.nan
        rows.append(dict(factor=f, median_abs_delta_condition=a.median(),
                         median_abs_delta_std_replicate=b.median(),
                         n_condition=len(a), n_std=len(b), p_condition_gt_replicate=p))
    df = pd.DataFrame(rows)
    df["fdr"] = _bh(df["p_condition_gt_replicate"].values)
    return df


def variable_effects(contr):
    """Median |delta| (in factor SDs) per chemistry variable changed, per factor."""
    c = contr[contr["kind"] == "condition"].copy()
    c = c.assign(variable=c["changed"].str.split(";")).explode("variable")
    c = c[c["variable"].fillna("") != ""]
    rep = contr[contr["kind"] == "STD_replicate"].groupby("factor")["delta_sd"].apply(
        lambda x: x.abs().median())
    out = (c.groupby(["variable", "factor"])["delta_sd"]
           .agg(median_abs=lambda x: x.abs().median(), n="size").reset_index())
    out["replicate_floor"] = out["factor"].map(rep)
    out["ratio_to_floor"] = out["median_abs"] / out["replicate_floor"]
    return out


def within_day_condition(scores, md, day_key=None, cond_key="condition_label"):
    """Per factor: how much of the WITHIN-day variance the condition explains.

    Scores are centred on their day mean; the day x condition groups are then
    compared with an ANOVA whose error term is the spread between replicate
    libraries of the same condition on the same day (a/b/c triplicates).
    condition_share = chance-corrected epsilon^2 with df = n_groups - n_days.
    """
    day_key = day_key or C.DAY_KEY
    md = md.reindex(scores.index)
    day = md[day_key].astype(str)
    grp = day + "|" + md[cond_key].astype(str)
    rows = []
    for f in scores.columns:
        y = scores[f] - scores[f].groupby(day).transform("mean")
        ss_t = (y ** 2).sum()
        gm = y.groupby(grp).transform("mean")
        ss_b = (gm ** 2).sum()
        ss_w = ss_t - ss_b
        n, k, d = len(y), grp.nunique(), day.nunique()
        df_b, df_w = k - d, n - k
        ms_w = ss_w / df_w if df_w > 0 else np.nan
        eps = (ss_b - df_b * ms_w) / ss_t if ss_t > 0 else np.nan
        F = (ss_b / df_b) / ms_w if df_b > 0 and ms_w > 0 else np.nan
        p = ss.f.sf(F, df_b, df_w) if np.isfinite(F) else np.nan
        rows.append(dict(factor=f, condition_share_raw=ss_b / ss_t if ss_t > 0 else np.nan,
                         condition_share=max(0.0, eps) if eps == eps else np.nan,
                         F=F, df_condition=df_b, df_replicate=df_w, p=p))
    out = pd.DataFrame(rows)
    out["fdr"] = _bh(out["p"].values)
    return out
