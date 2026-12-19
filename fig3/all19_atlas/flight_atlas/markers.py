"""Fixed diagonal marker panels and expression views on the released UMAP."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy import sparse

from .build import CLUSTER_NAMES, NON_MARKER_LABELS, RELEASE
from .events import MARKERS as CURATED_GENES
from .palettes import CELL_COLORS, CELL_NAMES, ISOFORM_CLUSTER_COLORS, category_swatches


MARKER_FILE = RELEASE / "fixed_markers.tsv"
CELL_TYPE_ORDER = [key for key in CELL_NAMES if key not in NON_MARKER_LABELS]


def gene_counts(atlas):
    gene = atlas.var.associated_gene.astype(str).to_numpy()
    levels, idx = np.unique(gene, return_inverse=True)
    projection = sparse.csr_matrix((np.ones(atlas.n_vars, dtype=np.float32),
                                    (np.arange(atlas.n_vars), idx)),
                                   shape=(atlas.n_vars, len(levels)))
    return (atlas.layers["counts"] @ projection).tocsr(), pd.Index(levels, name="feature")


def log_expression(counts, library):
    x = counts.multiply((1e4 / np.maximum(library, 1))[:, None]).tocsr()
    np.log1p(x.data, out=x.data)
    return x


def group_expression(atlas, *, group_key, level="isoform", cohort="all19"):
    if level == "gene":
        counts, ids = gene_counts(atlas)
        x = log_expression(counts, atlas.obs.total_counts_retained.to_numpy(dtype=np.float32))
    elif level == "isoform":
        ids, x = atlas.var_names, atlas.X.tocsr()
    else:
        raise ValueError("level must be gene or isoform")
    order = CELL_TYPE_ORDER if group_key == "cell_type" else list(CLUSTER_NAMES.values())
    labels = atlas.obs[group_key].astype(str)
    keep = cohort_mask(atlas, cohort) & labels.isin(order).to_numpy()
    rows = np.flatnonzero(keep)
    index = pd.Index(order).get_indexer(labels.iloc[rows])
    n_cells = np.bincount(index, minlength=len(order))
    membership = sparse.csr_matrix((np.ones(len(rows), dtype=np.float32), (index, rows)),
                                    shape=(len(order), atlas.n_obs))
    sums = (membership @ x).toarray()
    detected = x.copy()
    detected.data.fill(1)
    pct = (membership @ detected).toarray()
    means = np.divide(sums, n_cells[:, None], out=np.full_like(sums, np.nan), where=n_cells[:, None] > 0)
    pct = np.divide(pct, n_cells[:, None], out=np.full_like(pct, np.nan), where=n_cells[:, None] > 0)
    return (pd.DataFrame(means.T, index=ids, columns=order),
            pd.DataFrame(pct.T, index=ids, columns=order))


def cohort_mask(atlas, cohort):
    if cohort == "all19":
        return np.ones(atlas.n_obs, dtype=bool)
    if cohort in {"std13", "chemistry_exact_std"}:
        key = "in_std13" if cohort == "std13" else cohort
        return atlas.obs[key].to_numpy(dtype=bool)
    raise ValueError("cohort must be all19, std13, or chemistry_exact_std")


def display_name(atlas, feature):
    return str(atlas.var.at[feature, "transcript_name"]) if feature in atlas.var_names else str(feature)


def discover_fixed_markers(atlas, path=MARKER_FILE, n_per_group=2):
    """Freeze genuinely highest-in-target features and their display order."""
    rows = []
    for group_key in ("cell_type", "isoform_cluster"):
        for level in ("gene", "isoform"):
            means, pct = group_expression(atlas, group_key=group_key, level=level)
            for target in means.columns:
                next_best = means.drop(columns=target).max(axis=1)
                margin = means[target] - next_best
                # Strict top group and detection cutoff preserve a real diagonal.
                candidates = pd.DataFrame({"margin": margin, "mean": means[target], "fraction": pct[target]})
                candidates = candidates.loc[(candidates.margin > .01) & (candidates.fraction >= .10)].copy()
                if level == "gene":
                    candidates = candidates.loc[~candidates.index.str.startswith("novel_locus:")]
                    candidates["curated"] = candidates.index.isin(CURATED_GENES.get(target, []))
                    candidates["gene"] = candidates.index
                else:
                    candidates["curated"] = False
                    candidates["gene"] = atlas.var.loc[candidates.index, "associated_gene"]
                chosen = (candidates.sort_values(["curated", "margin", "mean"], ascending=False, kind="stable")
                          .drop_duplicates("gene").head(n_per_group))
                for feature, marker in chosen.iterrows():
                    rows.append(dict(group_key=group_key, level=level, target=target, feature=feature,
                                     display=display_name(atlas, feature) if level == "isoform" else feature,
                                     gene=marker.gene, mean_log_expression=marker["mean"],
                                     fraction_detected=marker.fraction, margin_to_next_group=marker.margin,
                                     curated=bool(marker.curated)))
    panel = pd.DataFrame(rows)
    path.parent.mkdir(parents=True, exist_ok=True)
    panel.to_csv(path, sep="\t", index=False)
    return panel


def resolve_isoforms(atlas, identifiers):
    """Accept stable chain IDs or unambiguous catalogue display names."""
    names = atlas.var.transcript_name.astype(str)
    resolved = []
    for identifier in identifiers:
        if identifier in atlas.var_names:
            resolved.append(identifier)
            continue
        hits = names.index[names.eq(identifier)]
        if len(hits) != 1:
            raise ValueError(f"{identifier!r} has {len(hits)} matching chains. Use a stable chain ID.")
        resolved.append(hits[0])
    return list(dict.fromkeys(resolved))


def plot_marker_dotplot(atlas, *, group_key="cell_type", level="isoform", features=None,
                        panel=None, cohort="all19"):
    """Color shows relative mean expression per marker; size shows cell detection."""
    means, pct = group_expression(atlas, group_key=group_key, level=level, cohort=cohort)
    if features is None:
        panel = pd.read_csv(MARKER_FILE, sep="\t") if panel is None else panel
        selected = panel.loc[panel.group_key.eq(group_key) & panel.level.eq(level)].copy()
    else:
        features = resolve_isoforms(atlas, features) if level == "isoform" else list(dict.fromkeys(features))
        if not features:
            raise ValueError("Provide at least one marker")
        missing = pd.Index(features).difference(means.index)
        if len(missing):
            raise KeyError(f"Missing markers: {', '.join(missing)}")
        observed = means.loc[features]
        target = observed.idxmax(axis=1).where(observed.max(axis=1).gt(0))
        selected = pd.DataFrame({"feature": features, "target": target.to_numpy()})
        selected["display"] = [display_name(atlas, f) if level == "isoform" else f for f in features]
        selected["order"] = selected.target.map({group: i for i, group in enumerate(means.columns)})
        selected = selected.sort_values("order", kind="stable")
    if selected.empty:
        raise ValueError("No supported markers for this panel")
    rows = means.loc[selected.feature]
    fractions = pct.loc[selected.feature]
    relative = rows.div(rows.max(axis=1).where(lambda value: value > 0), axis=0)
    fig, ax = plt.subplots(figsize=(max(9, .47 * len(rows.columns) + 3.5),
                                   max(5, .26 * len(rows) + 3)), layout="constrained")
    x, y = np.meshgrid(np.arange(len(rows.columns)), np.arange(len(rows)))
    dots = ax.scatter(x.ravel(), y.ravel(), s=(130 * fractions.fillna(0)).to_numpy().ravel(),
                      c=relative.to_numpy().ravel(), cmap="magma_r", vmin=0, vmax=1, linewidths=0)
    # A ring indicates the nominated target even when the std13 view changes the peak.
    target_index = rows.columns.get_indexer(selected.target)
    has_target = target_index >= 0
    ax.scatter(target_index[has_target], np.flatnonzero(has_target), s=145, facecolors="none",
               edgecolors="#aab4c2", linewidths=.65)
    ax.set_xticks(np.arange(len(rows.columns)), [CELL_NAMES.get(x, x) for x in rows.columns],
                  rotation=50, ha="right", fontsize=8)
    display = selected.display.astype(str)
    duplicate = display.duplicated(keep=False)
    display = display.where(~duplicate, display + " · " + selected.feature.str[-6:])
    ax.set_yticks(np.arange(len(rows)), display, fontsize=8)
    ax.set(ylim=(len(rows) - .45, -.55), xlim=(-.55, len(rows.columns) - .45))
    ax.set_title(f"{level.capitalize()} markers · {group_key.replace('_', ' ')} · {cohort}", pad=15)
    category_swatches(ax, rows.columns, CELL_COLORS if group_key == "cell_type" else ISOFORM_CLUSTER_COLORS)
    fig.colorbar(dots, ax=ax, shrink=.7, label="Mean log1p(CP10k), relative to row maximum")
    handles = [Line2D([], [], ls="", marker="o", color="#544a62", markersize=np.sqrt(130 * p),
                      label=f"{p:.0%}") for p in (.25, .50, .75)]
    ax.legend(handles=handles, title="Cells detected", loc="upper left", bbox_to_anchor=(1.02, 1.1),
              frameon=False, fontsize=8, title_fontsize=8)
    scores = selected.assign(displayed_peak=rows.idxmax(axis=1).where(rows.max(axis=1).gt(0)).to_numpy())
    return fig, scores, rows, fractions


def plot_atlas_umaps(atlas, cohort="all19"):
    """Use the same released coordinates for the distinct annotation layers."""
    mask = cohort_mask(atlas, cohort)
    xy = atlas.obsm["X_umap_release"][mask]
    fig, axes = plt.subplots(1, 3, figsize=(17, 6), layout="constrained")
    stage_colors = {20: "#473678", 21: "#5679b4", 26: "#389ab1", 27: "#49a38c",
                    28: "#a6a040", 29: "#d49a39", 31: "#e07945", 32: "#d75647", 38: "#ad263c"}
    for ax, key, title in zip(axes, ("cell_type", "isoform_cluster", "week"),
                              ("Revised cell types", "Named isoform clusters · Leiden 0.8", "Organoid culture week")):
        labels = atlas.obs.loc[mask, key]
        order = list(CELL_NAMES) if key == "cell_type" else (
            list(CLUSTER_NAMES.values()) if key == "isoform_cluster" else sorted(labels.unique())
        )
        palette = {"cell_type": CELL_COLORS, "isoform_cluster": ISOFORM_CLUSTER_COLORS, "week": stage_colors}[key]
        for label in sorted(order, key=lambda label: label != "Unresolved"):
            subset = labels.eq(label).to_numpy()
            if not subset.any():
                continue
            ax.scatter(*xy[subset].T, s=3.7 if label == "RGC-like" else 2.3,
                       color=palette[label], label=CELL_NAMES.get(label, label), linewidths=0)
        ax.set(title=title, xticks=[], yticks=[], aspect="equal")
        ax.spines[:].set_visible(False)
        handles, names = ax.get_legend_handles_labels()
        entries = dict(zip(names, handles))
        names = [CELL_NAMES.get(label, label) for label in order if CELL_NAMES.get(label, label) in entries]
        ax.legend([entries[label] for label in names], names,
                  loc="upper center", bbox_to_anchor=(.5, -.015), ncol=3 if key == "week" else 2,
                  fontsize=7.5, markerscale=2, frameon=False)
    return fig


def plot_embedding_comparison(atlas, cohort="all19"):
    """Show the same cells before and after library integration."""
    mask = cohort_mask(atlas, cohort)
    metadata = atlas.obs.loc[mask, ["sample", "week"]]
    order = atlas.obs[["sample", "week"]].drop_duplicates().sort_values(["week", "sample"])
    palette = [
        "#43266b", "#4a54a0", "#177eac", "#8095d1", "#246b76", "#498966", "#77992f",
        "#a59129", "#b57448", "#866453", "#cf9c39", "#b87a17", "#d66431", "#b44255",
        "#b92c28", "#ed8540", "#831c44", "#ce523c", "#e9a34e",
    ]
    fig, axes = plt.subplots(1, 2, figsize=(12, 6), layout="constrained")
    for ax, key, title in zip(axes, ("X_umap_unintegrated", "X_umap_integrated"),
                              ("PCA-based UMAP", "Harmony-based UMAP")):
        xy = atlas.obsm[key][mask]
        for i, row in enumerate(order.itertuples(index=False)):
            cells = metadata["sample"].eq(row.sample).to_numpy()
            if not cells.any():
                continue
            ax.scatter(*xy[cells].T, s=2, color=palette[i], label=f"{row.sample} · w{row.week}",
                       linewidths=0)
        ax.set(title=title, xticks=[], yticks=[], aspect="equal")
        ax.spines[:].set_visible(False)
    axes[1].legend(loc="upper center", bbox_to_anchor=(.5, -.015), ncol=3,
                   fontsize=7.5, markerscale=2, frameon=False)
    return fig
