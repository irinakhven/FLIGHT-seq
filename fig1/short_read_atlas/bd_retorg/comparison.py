"""Cross-sample comparison figures and tables for one depth level."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from . import config as C
from . import downsample as ds


# ------------------------------------------------------------------ colouring

def factor_colors(values, kind):
    """Map a factor's values to colours; returns (colour list, legend handles)."""
    from matplotlib.lines import Line2D

    vals = pd.Series(values)
    if kind == "numeric":
        v = pd.to_numeric(vals, errors="coerce")
        if v.notna().sum() == 0:
            return ["#bdc3c7"] * len(vals), []
        norm = plt.Normalize(v.min(), v.max())
        cmap = plt.cm.viridis
        colors = [cmap(norm(x)) if pd.notna(x) else "#dddddd" for x in v]
        return colors, []
    levels = sorted(vals.astype(str).unique())
    cmap = plt.cm.tab20 if len(levels) > 10 else plt.cm.tab10
    lut = {lv: cmap(i % cmap.N) for i, lv in enumerate(levels)}
    handles = [Line2D([0], [0], marker="o", linestyle="", color=lut[lv], label=lv)
               for lv in levels]
    return [lut[str(x)] for x in vals], handles


# ------------------------------------------------------------ saturation plot

def plot_saturation_curves(curves_df, out_dir, summary_df=None,
                           group_map=None, group_name="group"):
    fig, axes = plt.subplots(1, 2, figsize=(15, 6))
    fig.suptitle("Library Complexity Saturation Curves\n"
                 "(at each target, only cells with raw counts >= target contribute)",
                 fontsize=13, fontweight="bold")

    samples = sorted(curves_df["sample"].unique())
    if group_map:
        groups = sorted({str(group_map.get(s, "unknown")) for s in samples})
        cmap = plt.cm.tab20 if len(groups) > 10 else plt.cm.tab10
        lut = {g: cmap(i % cmap.N) for i, g in enumerate(groups)}
        style = {s: lut[str(group_map.get(s, "unknown"))] for s in samples}
    else:
        cmap = plt.cm.tab20
        style = {s: cmap(i % cmap.N) for i, s in enumerate(samples)}

    ax = axes[0]
    for s in samples:
        sub = curves_df[curves_df["sample"] == s].dropna(subset=["median_genes"])
        ax.plot(sub["target"], sub["median_genes"], marker="o", markersize=4,
                linewidth=1.4, color=style[s], alpha=0.85)
        if summary_df is not None and s in set(summary_df.get("sample", [])):
            row = summary_df.loc[summary_df["sample"] == s].iloc[0]
            d, g = row.get("median_counts_raw"), row.get("median_genes_raw")
            if pd.notna(d) and pd.notna(g):
                ax.plot(d, g, marker="*", markersize=12, color=style[s],
                        markeredgecolor="black", markeredgewidth=0.4, zorder=10)
    ax.set_xscale("log")
    ax.set_xlabel("Downsampling Target (UMIs/cell, log scale)")
    ax.set_ylabel("Median Genes/Cell (eligible cells only)")
    ax.set_title("Saturation Curves   * = sample's actual raw median depth")
    ax.grid(True, alpha=0.3)

    ax = axes[1]
    for s in samples:
        sub = curves_df[curves_df["sample"] == s]
        ax.plot(sub["target"], sub["pct_cells_eligible"], marker="o", markersize=4,
                linewidth=1.4, color=style[s], alpha=0.85)
    ax.axhline(50, color="gray", linestyle="--", alpha=0.5, linewidth=1)
    ax.axhline(10, color="red", linestyle="--", alpha=0.5, linewidth=1)
    ax.set_xscale("log")
    ax.set_xlabel("Downsampling Target (UMIs/cell, log scale)")
    ax.set_ylabel("% Cells Eligible (raw counts >= target)")
    ax.set_title("Cells Contributing at Each Target")
    ax.set_ylim(-2, 102)
    ax.grid(True, alpha=0.3)

    if group_map:
        from matplotlib.lines import Line2D
        handles = [Line2D([0], [0], color=c, lw=2, label=g) for g, c in lut.items()]
        fig.legend(handles=handles, loc="lower center", ncol=min(len(handles), 8),
                   fontsize=8, frameon=False, title=group_name,
                   bbox_to_anchor=(0.5, -0.08))

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"saturation_curves.{C.FIGURE_FORMAT}"),
                dpi=C.FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------- QC bar figures

def plot_qc_metrics(summary_df, out_dir, group_map=None, group_name="group",
                    depth_label="raw"):
    df = summary_df.copy().sort_values("sample")
    samples = df["sample"].tolist()
    x = np.arange(len(samples))
    if group_map:
        colors, handles = factor_colors([group_map.get(s, "unknown") for s in samples],
                                        "categorical")
    else:
        colors, handles = ["#4C72B0"] * len(samples), []

    panels = [
        ("filtered_cells",      "Cells (post-filter)",        None),
        ("filtered_genes",      "Genes (post-filter)",        None),
        ("median_genes_raw",    "Median genes / cell",        None),
        ("median_counts_raw",   "Median counts / cell",       None),
        ("median_pct_mt",       "Median %MT",                 C.MAX_PCT_MT),
        ("median_pct_ribo",     "Median %ribosomal",          None),
        ("n_hvg",               "Highly variable genes",      None),
        ("n_clusters",          f"Leiden clusters (res={C.LEIDEN_RESOLUTION})", None),
        ("pct_cells_above_target", "% cells at/above depth target", C.MIN_ELIGIBLE_PCT),
    ]
    panels = [(c, t, h) for c, t, h in panels if c in df.columns]

    ncols = 3
    nrows = int(np.ceil(len(panels) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(6.5 * ncols, 3.6 * nrows))
    axes = np.atleast_1d(axes).ravel()
    fig.suptitle(f"QC metrics across samples  (depth = {depth_label})",
                 fontsize=15, fontweight="bold")

    for ax, (col, title, hline) in zip(axes, panels):
        ax.bar(x, pd.to_numeric(df[col], errors="coerce"), color=colors, alpha=0.9)
        if hline is not None:
            ax.axhline(hline, color="red", linestyle="--", alpha=0.6, linewidth=1)
        ax.set_xticks(x)
        ax.set_xticklabels(samples, rotation=90, fontsize=5)
        ax.set_title(title, fontsize=10)
        ax.grid(True, axis="y", alpha=0.3)
        ax.spines[["top", "right"]].set_visible(False)
    for j in range(len(panels), len(axes)):
        axes[j].axis("off")

    if handles:
        fig.legend(handles=handles, loc="lower center", ncol=min(len(handles), 8),
                   fontsize=8, frameon=False, title=group_name,
                   bbox_to_anchor=(0.5, -0.03))
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"qc_metrics_comparison.{C.FIGURE_FORMAT}"),
                dpi=C.FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


def plot_qc_by_factor(summary_df, factor_table, factors, out_dir, depth_label="raw"):
    """Box/strip of each QC metric split by each informative factor."""
    metrics = [(c, s) for c, s, _ in C.SUMMARY_METRICS if c in summary_df.columns]
    df = summary_df.set_index("sample")

    for fname, kind in factors.items():
        if fname not in factor_table.columns:
            continue
        vals = factor_table[fname].reindex(df.index)
        if kind == "numeric":
            vals = pd.to_numeric(vals, errors="coerce")
            if vals.notna().sum() < 3:
                continue
        else:
            vals = vals.astype(str)
            if vals.nunique() < 2:
                continue

        ncols = 4
        nrows = int(np.ceil(len(metrics) / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(4.6 * ncols, 3.4 * nrows))
        axes = np.atleast_1d(axes).ravel()
        fig.suptitle(f"QC metrics vs {fname}  (depth = {depth_label})",
                     fontsize=14, fontweight="bold")

        for ax, (col, short) in zip(axes, metrics):
            y = pd.to_numeric(df[col], errors="coerce")
            if kind == "numeric":
                ax.scatter(vals, y, s=22, color="#4C72B0", alpha=0.8, edgecolor="none")
                ok = vals.notna() & y.notna()
                if ok.sum() > 2:
                    r = np.corrcoef(vals[ok], y[ok])[0, 1]
                    ax.set_title(f"{short}   r={r:.2f}", fontsize=10)
                else:
                    ax.set_title(short, fontsize=10)
            else:
                levels = sorted(vals.dropna().unique())
                data = [y[vals == lv].dropna().values for lv in levels]
                data = [d for d in data if len(d)]
                if data:
                    ax.boxplot(data, showfliers=False)
                    for i, d in enumerate(data, start=1):
                        ax.scatter(np.full(len(d), i) + (np.random.rand(len(d)) - .5) * .15,
                                   d, s=14, color="black", alpha=0.6, zorder=5)
                ax.set_xticks(range(1, len(levels) + 1))
                ax.set_xticklabels(levels, rotation=45, ha="right", fontsize=6)
                ax.set_title(short, fontsize=10)
            ax.grid(True, axis="y", alpha=0.3)
            ax.spines[["top", "right"]].set_visible(False)
        for j in range(len(metrics), len(axes)):
            axes[j].axis("off")

        plt.tight_layout()
        sub = os.path.join(out_dir, "qc_by_factor")
        os.makedirs(sub, exist_ok=True)
        plt.savefig(os.path.join(sub, f"qc_by_{fname}.{C.FIGURE_FORMAT}"),
                    dpi=C.FIGURE_DPI, bbox_inches="tight")
        plt.close(fig)


def plot_cell_type_composition(celltype_counts, out_dir, depth_label="raw"):
    """`celltype_counts` maps sample -> value_counts of predicted_cell_type.

    Counts rather than whole AnnDatas, so nothing large has to stay resident
    for the length of a depth.
    """
    rows = []
    for sample, counts in (celltype_counts or {}).items():
        if counts is None or len(counts) == 0:
            continue
        share = counts / counts.sum() * 100
        for ct, pct in share.items():
            rows.append({"sample": sample, "cell_type": str(ct), "percentage": float(pct)})
    if not rows:
        return None
    df = pd.DataFrame(rows)
    pivot = df.pivot(index="sample", columns="cell_type", values="percentage").fillna(0)

    fig, ax = plt.subplots(figsize=(max(10, 0.22 * len(pivot)), 8))
    pivot.plot(kind="bar", stacked=True, ax=ax, colormap="tab20", width=0.9)
    ax.set_xlabel("Sample"); ax.set_ylabel("% of cells")
    ax.set_title(f"Cell type composition across samples  (depth = {depth_label})")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
    plt.xticks(rotation=90, fontsize=6)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"cell_type_comparison.{C.FIGURE_FORMAT}"),
                dpi=C.FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)
    df.to_csv(os.path.join(out_dir, "cell_type_composition.csv"), index=False)
    return pivot


def build_comparison(all_results, celltype_counts, saturation_curves, comparison_dir,
                     factor_table=None, factors=None, depth_label="raw",
                     group_factor="organoid_batch"):
    """Saturation curves, QC panels, factor splits, composition, summary CSV."""
    os.makedirs(comparison_dir, exist_ok=True)
    summary = pd.DataFrame([{k: v for k, v in r.items() if not k.startswith("_")}
                            for r in all_results])
    if summary.empty:
        return summary

    group_map = None
    if factor_table is not None and group_factor in factor_table.columns:
        group_map = {s: factor_table[group_factor].get(s, "unknown")
                     for s in summary["sample"]}

    # saturation curves (computed per sample during the run)
    if saturation_curves:
        curves_df = pd.concat(saturation_curves, ignore_index=True)
        curves_df.to_csv(os.path.join(comparison_dir, "saturation_curves.csv"), index=False)
        plot_saturation_curves(curves_df, comparison_dir, summary_df=summary,
                               group_map=group_map, group_name=group_factor)

    plot_qc_metrics(summary, comparison_dir, group_map=group_map,
                    group_name=group_factor, depth_label=depth_label)
    if factor_table is not None and factors:
        plot_qc_by_factor(summary, factor_table, factors, comparison_dir,
                          depth_label=depth_label)
    plot_cell_type_composition(celltype_counts, comparison_dir, depth_label=depth_label)

    if factor_table is not None:
        summary = summary.merge(factor_table.reset_index(),
                                left_on="sample", right_on="sample_id", how="left")
    summary.to_csv(os.path.join(comparison_dir, "samples_summary.csv"), index=False)
    return summary
