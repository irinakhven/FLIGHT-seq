"""Figure helpers. Vector outputs keep text as text (Illustrator-editable)."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import config as C

plt.rcParams.update({
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
})

SEQ = "Blues"
DIV = "RdBu_r"


def save(fig, path_noext):
    os.makedirs(os.path.dirname(path_noext), exist_ok=True)
    for ext in C.FIG_FORMATS:
        fig.savefig(f"{path_noext}.{ext}", dpi=C.FIG_DPI, bbox_inches="tight")
    plt.close(fig)


def heatmap(df, path, title="", cmap=SEQ, vmin=None, vmax=None, fmt="{:.0f}",
            annot=True, cbar_label="", figsize=None, center=None):
    df = df.astype(float)
    h, w = df.shape
    figsize = figsize or (0.42 * w + 2.2, 0.32 * h + 1.3)
    fig, ax = plt.subplots(figsize=figsize)
    if center is not None:
        lim = np.nanmax(np.abs(df.values)) if vmax is None else vmax
        vmin, vmax = -lim, lim
    im = ax.imshow(df.values, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    ax.set_xticks(range(w)); ax.set_xticklabels(df.columns, rotation=60, ha="right")
    ax.set_yticks(range(h)); ax.set_yticklabels(df.index)
    if annot:
        hi = np.nanmax(df.values) if vmax is None else vmax
        for i in range(h):
            for j in range(w):
                v = df.values[i, j]
                if np.isfinite(v):
                    ax.text(j, i, fmt.format(v), ha="center", va="center", fontsize=6,
                            color="white" if (hi and abs(v) > 0.6 * abs(hi)) else "black")
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.02)
    cb.set_label(cbar_label)
    ax.set_title(title, loc="left")
    save(fig, path)


def stacked_attribution(att, path, title="", covs=None):
    """Horizontal bars: per view, % variance attributable to each headline covariate."""
    covs = [c for c in (covs or C.HEADLINE_COVARIATES) if c in att.columns]
    d = att[covs] * 100
    fig, ax = plt.subplots(figsize=(0.55 * len(covs) + 2.6, 0.28 * len(d) + 1.2))
    im = ax.imshow(d.values, cmap=SEQ, aspect="auto", vmin=0)
    ax.set_xticks(range(len(covs))); ax.set_xticklabels(covs, rotation=60, ha="right")
    ax.set_yticks(range(len(d))); ax.set_yticklabels(d.index)
    for i in range(d.shape[0]):
        for j in range(d.shape[1]):
            ax.text(j, i, f"{d.values[i, j]:.0f}", ha="center", va="center", fontsize=6,
                    color="white" if d.values[i, j] > 0.6 * np.nanmax(d.values) else "black")
    for s in ax.spines.values():
        s.set_visible(False)
    fig.colorbar(im, ax=ax, shrink=0.6, pad=0.02).set_label("% of view variance (via factors)")
    ax.set_title(title, loc="left")
    save(fig, path)


def factor_scatter(scores, md, fx, fy, color_by, path, title=""):
    md = md.reindex(scores.index)
    c = md[color_by]
    fig, ax = plt.subplots(figsize=(3.6, 3.0))
    num = pd.api.types.is_numeric_dtype(c)
    if num:
        sc = ax.scatter(scores[fx], scores[fy], c=c, cmap="viridis", s=14, lw=0)
        fig.colorbar(sc, ax=ax, shrink=0.7).set_label(color_by)
    else:
        levels = list(pd.Series(c.astype(str)).value_counts().index)
        cmap = plt.get_cmap("tab20")
        for i, l in enumerate(levels):
            m = c.astype(str).values == l
            ax.scatter(scores.loc[m, fx], scores.loc[m, fy], s=14, lw=0,
                       color=cmap(i % 20), label=l)
        if len(levels) <= 20:
            ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=6)
    ax.set_xlabel(fx); ax.set_ylabel(fy); ax.set_title(title, loc="left")
    save(fig, path)


def contrast_strip(contr, path, title="", factors=None):
    """|delta| in factor SDs: STD replicates vs condition libraries, per factor."""
    factors = factors or sorted(contr["factor"].unique(), key=lambda x: int(str(x).split("_")[-1])
                                if str(x).split("_")[-1].isdigit() else 0)
    fig, ax = plt.subplots(figsize=(0.55 * len(factors) + 1.5, 2.6))
    rng = np.random.default_rng(0)
    for i, f in enumerate(factors):
        g = contr[contr["factor"] == f]
        for k, (kind, col, off) in enumerate((("STD_replicate", "#9a9a9a", -0.17),
                                              ("condition", "#c0392b", 0.17))):
            y = g.loc[g["kind"] == kind, "delta_sd"].abs().values
            x = i + off + rng.uniform(-0.07, 0.07, len(y))
            ax.scatter(x, y, s=6, color=col, lw=0, alpha=0.8,
                       label=(kind.replace("_", " ") if i == 0 else None))
            if len(y):
                ax.plot([i + off - 0.12, i + off + 0.12], [np.median(y)] * 2, color="black", lw=1)
    ax.set_xticks(range(len(factors))); ax.set_xticklabels(factors, rotation=45, ha="right")
    ax.set_ylabel("|score - same-day STD| (factor SD)")
    ax.legend(frameon=False, fontsize=6)
    ax.set_title(title, loc="left")
    save(fig, path)


def r2_bars(r2_total, path, title=""):
    d = r2_total.sort_values() * 100
    fig, ax = plt.subplots(figsize=(3.0, 0.24 * len(d) + 0.8))
    ax.barh(d.index, d.values, color="#4a6fa5")
    ax.set_xlabel("% variance explained (all factors)")
    ax.set_title(title, loc="left")
    save(fig, path)


def day_bars(dd, r2, path, title=""):
    """Per factor: mean % variance explained across views, split between/within day."""
    d = dd.set_index("factor").reindex(r2.columns)
    tot = r2.mean(0) * 100
    b = tot * d["between_day"]
    w = tot * d["within_day"]
    x = np.arange(len(tot))
    fig, ax = plt.subplots(figsize=(0.45 * len(tot) + 1.6, 2.4))
    ax.bar(x, b, color="#4a6fa5", label="between experiment days")
    ax.bar(x, w, bottom=b, color="#e0a458", label="within day (chemistry + replicate)")
    ax.set_xticks(x); ax.set_xticklabels(tot.index, rotation=45, ha="right")
    ax.set_ylabel("mean % variance per view")
    ax.legend(frameon=False, fontsize=6)
    ax.set_title(title, loc="left")
    save(fig, path)
