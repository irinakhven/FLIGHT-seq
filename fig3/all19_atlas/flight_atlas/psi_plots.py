"""PSI visualization and library-matched marker screening."""

import h5py
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from anndata.io import sparse_dataset
from scipy import sparse


from .palettes import CELL_COLORS, CELL_NAMES, ISOFORM_CLUSTER_COLORS, category_swatches


PSI_CMAP = plt.get_cmap("RdYlBu_r").with_extremes(bad="#dedede")


def plot_event_umap(embedding, labels, cell_usage, title, min_umis=2, show_cells=None,
                    fraction_name="PSI", colorbar_label="PSI (inclusion fraction)", umi_label="informative UMIs",
                    coverage_title="Event coverage", right_panel=None):
    """Draw the historical labels / PSI / coverage view on one fixed embedding."""
    if not labels.index.equals(cell_usage.index):
        raise ValueError("The revised labels and per-cell event data must share cell IDs and order")
    xy = np.asarray(embedding)
    if xy.shape != (len(labels), 2) or not np.isfinite(xy).all():
        raise ValueError("Expected an aligned, finite 2D atlas UMAP")
    if min_umis < 1:
        raise ValueError("PSI requires at least one informative UMI")
    shown = np.ones(len(labels), dtype=bool) if show_cells is None else np.asarray(show_cells, dtype=bool)
    if shown.shape != (len(labels),) or not shown.any():
        raise ValueError("The UMAP cell filter must select at least one aligned cell")
    category = labels["analysis_cell_type"].astype(str).to_numpy()[shown]
    n_umi = cell_usage["informative"].to_numpy()[shown]
    psi = cell_usage["psi"].to_numpy()[shown]
    measured = n_umi >= min_umis
    xy_full, xy = xy, xy[shown]
    fig, axes = plt.subplots(1, 3, figsize=(15, 6), layout="constrained")
    categories = list(dict.fromkeys([*CELL_NAMES, *sorted(set(category))]))
    colors = plt.get_cmap("tab20").colors
    handles = []
    for k, label in enumerate(categories):
        mask = category == label
        if mask.any():
            color = CELL_COLORS.get(label, colors[k % len(colors)])
            handles.append(Line2D([], [], marker="o", ls="", color=color, markersize=5,
                                  label=CELL_NAMES.get(label, label)))
    # Draw unresolved background first so provisional rare cells remain visible.
    for k, label in sorted(enumerate(categories), key=lambda item: item[1] != "Unresolved"):
        mask = category == label
        if mask.any():
            axes[0].scatter(*xy[mask].T, s=5 if label == "RGC-like" else 2.5,
                            c=[CELL_COLORS.get(label, colors[k % len(colors)])],
                            linewidths=0)
    axes[0].legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.015),
                   ncol=2, fontsize=7.5, frameon=False)
    axes[0].set_title("Revised cell types")
    axes[1].scatter(*xy[~measured].T, s=2, color="#dedede", linewidths=0)
    values = axes[1].scatter(*xy[measured].T, s=5, c=psi[measured], cmap=PSI_CMAP,
                             vmin=0, vmax=1, linewidths=0)
    bar = fig.colorbar(values, ax=axes[1], location="bottom", shrink=0.72, pad=0.04, ticks=[0, .5, 1])
    bar.set_label(colorbar_label)
    axes[1].set_title(f"{title}\nPer-cell {fraction_name} · ≥{min_umis} {umi_label}")

    if right_panel is not None:
        right_panel(fig, axes[2], xy, shown)
    else:
        low_label = "1 UMI" if min_umis == 2 else f"1–{min_umis - 1} UMIs"
        coverage = [(n_umi == 0, "#dedede", "0 UMIs"),
                    ((n_umi > 0) & ~measured, "#8ba6bd", low_label),
                    (measured, "#213f5b", f"≥{min_umis} UMIs")]
        for mask, color, label in coverage:
            if mask.any():
                axes[2].scatter(*xy[mask].T, s=4 if color != "#dedede" else 2, color=color,
                                linewidths=0, label=f"{label} ({mask.sum():,})")
        axes[2].set_title(f"{coverage_title} · {measured.sum():,} cells plotted in {fraction_name}")
        axes[2].legend(loc="upper center", bbox_to_anchor=(0.5, -0.015),
                       fontsize=8, markerscale=2, frameon=False)
    lo, hi = xy_full.min(axis=0), xy_full.max(axis=0)
    pad = 0.035 * (hi - lo)
    for ax in axes:
        ax.set(xlim=(lo[0] - pad[0], hi[0] + pad[0]), ylim=(lo[1] - pad[1], hi[1] + pad[1]),
               xticks=[], yticks=[], aspect="equal")
        ax.spines[:].set_visible(False)
    return fig


def _psi_by_library(groups, inclusion, exclusion, event_cols, types, min_umis, std13_only):
    keep = groups["library_is_independent_of_bd180c"] & groups["analysis_cell_type"].isin(types)
    if std13_only:
        keep &= groups["in_std13"]
    selected = groups.loc[keep]
    libraries = pd.Index(selected["sample"].unique())
    rows = selected.index.to_numpy()
    inc = inclusion[rows][:, event_cols].toarray()
    total = inc + exclusion[rows][:, event_cols].toarray()
    lib_psi = np.full((len(libraries), len(types), len(event_cols)), np.nan, dtype=np.float32)
    psi = np.divide(inc, total, out=np.full(inc.shape, np.nan, dtype=np.float32),
                    where=total >= min_umis)
    lib_psi[libraries.get_indexer(selected["sample"]),
            pd.Index(types).get_indexer(selected["analysis_cell_type"])] = psi
    batches = selected.drop_duplicates("sample").set_index("sample").loc[libraries, "batch"]
    return lib_psi, batches


def screen_markers(events, groups, inclusion, exclusion, types, *, event_type="SE",
                   min_umis=20, min_libraries=4, min_batches=3, min_other_types=3,
                   min_delta=0.20, min_consistency=0.80, std13_only=False):
    """Rank candidate inclusion/exclusion markers using within-library ΔPSI."""
    event_cols = np.flatnonzero(events["event_type"].eq(event_type)) if event_type else np.arange(len(events))
    lib_psi, batches = _psi_by_library(
        groups, inclusion, exclusion, event_cols, types, min_umis, std13_only
    )
    measured = np.isfinite(lib_psi)
    type_totals = np.nansum(lib_psi, axis=1)
    type_counts = measured.sum(axis=1)
    candidates = []
    for i, label in enumerate(types):
        target = lib_psi[:, i]
        n_other = type_counts - measured[:, i]
        other = np.divide(type_totals - np.nan_to_num(target), n_other,
                          out=np.full_like(target, np.nan), where=n_other >= min_other_types)
        delta = target - other
        paired = np.isfinite(delta)
        n_paired = paired.sum(axis=0)
        support = np.flatnonzero(n_paired >= min_libraries)
        if not len(support):
            continue
        d = delta[:, support]
        effect = np.nanmedian(d, axis=0)
        same_direction = ((d * np.sign(effect)) > 0).sum(axis=0) / n_paired[support]
        n_batches = np.sum([
            paired[batches.to_numpy() == batch][:, support].any(axis=0)
            for batch in batches.unique()
        ], axis=0)
        keep = (np.abs(effect) >= min_delta) & (same_direction >= min_consistency) & (n_batches >= min_batches)
        if keep.any():
            support = support[keep]
            sub = events.iloc[event_cols[support]][["gene", "event_type", "coordinates"]].reset_index()
            sub = sub.assign(
                target=label, direction=np.where(effect[keep] > 0, "higher PSI", "lower PSI"),
                median_delta_psi=effect[keep], paired_libraries=n_paired[support],
                paired_batches=n_batches[keep], direction_fraction=same_direction[keep],
            )
            candidates.append(sub)
    columns = ["event_id", "gene", "event_type", "coordinates", "target", "direction",
               "median_delta_psi", "paired_libraries", "paired_batches", "direction_fraction"]
    ranking = (pd.concat(candidates, ignore_index=True).sort_values(
        ["paired_batches", "median_delta_psi"], key=np.abs, ascending=False
    ) if candidates else pd.DataFrame(columns=columns))
    return ranking, event_cols, lib_psi, batches.index


def _psi_mesh(ax, values):
    """Render a heatmap with individually editable vector tiles."""
    data = np.ma.masked_invalid(np.asarray(values, dtype=float))
    rows, cols = data.shape
    mesh = ax.pcolormesh(np.arange(cols + 1) - .5, np.arange(rows + 1) - .5, data,
                         cmap=PSI_CMAP, vmin=0, vmax=1, shading="flat", antialiased=False)
    ax.set(xlim=(-.5, cols - .5), ylim=(rows - .5, -.5))
    return mesh


def plot_marker_heatmap(ranking, events, event_cols, lib_psi, types, min_libraries=4, per_type=3):
    """Plot median library PSI, with low-coverage entries masked."""
    if ranking.empty:
        return None, pd.DataFrame(), pd.DataFrame()
    selected = ranking.drop_duplicates(["target", "gene"]).groupby("target", sort=False).head(per_type).copy()
    selected["target_order"] = selected.target.map({label: i for i, label in enumerate(types)})
    top = selected.sort_values("target_order", kind="stable").drop_duplicates("event_id")
    values = lib_psi[:, :, events.index[event_cols].get_indexer(top.event_id)]
    n_measured = np.isfinite(values).sum(axis=0).T
    medians = np.full(n_measured.shape, np.nan)
    for i, j in zip(*np.where(n_measured >= min_libraries)):
        medians[i, j] = np.nanmedian(values[:, j, i])
    ids = pd.Index(top.event_id, name="event_id")
    psi_table = pd.DataFrame(medians, index=ids, columns=types)
    coverage_table = pd.DataFrame(n_measured, index=ids, columns=types)
    pretty_types = [CELL_NAMES.get(label, label) for label in types]
    fig, ax = plt.subplots(figsize=(max(8, 0.55 * len(types) + 3), max(4, .29 * len(top) + 2.8)),
                           layout="constrained")
    image = _psi_mesh(ax, medians)
    labels = top.gene + " · " + top.event_type
    repeated = labels.duplicated(keep=False)
    sequence = labels.groupby(labels).cumcount().add(1).astype(str)
    labels = labels.where(~repeated, labels + " #" + sequence)
    ax.set_yticks(np.arange(len(top)), labels, fontsize=8)
    ax.set_xticks(np.arange(len(types)), pretty_types, rotation=45, ha="right", fontsize=8)
    ax.scatter(pd.Index(types).get_indexer(selected.target), ids.get_indexer(selected.event_id),
               s=34, facecolors="none", edgecolors="black", linewidths=.8)
    category_swatches(ax, types, CELL_COLORS | ISOFORM_CLUSTER_COLORS)
    ax.set_title(f"Candidate AS markers · median library PSI\nGrey: fewer than {min_libraries} covered libraries · circle: target group", pad=15)
    fig.colorbar(image, ax=ax, label="PSI", shrink=.75)
    return fig, psi_table, coverage_table


def plot_event_library_heatmap(usage, types, min_umis=20, std13_only=False, title="Selected event"):
    """Show PSI for the selected event in each individual library and cell type."""
    keep = usage.library_is_independent_of_bd180c & usage.analysis_cell_type.isin(types)
    if std13_only:
        keep &= usage.in_std13
    covered = usage.loc[keep].sort_values(["week", "sample"]).copy()
    if covered.empty:
        return None
    covered.loc[covered.informative < min_umis, "psi"] = np.nan
    libraries = covered.drop_duplicates("sample").set_index("sample")
    values = (covered.pivot(index="sample", columns="analysis_cell_type", values="psi")
              .reindex(index=libraries.index, columns=types))
    fig, ax = plt.subplots(figsize=(max(10, .57 * len(types) + 3),
                                    max(4, .31 * len(libraries) + 1.8)), layout="constrained")
    img = _psi_mesh(ax, values)
    ax.set_yticks(np.arange(len(libraries)), [f"{name} · w{week}" for name, week in libraries.week.items()],
                  fontsize=8)
    ax.set_xticks(np.arange(len(types)), [CELL_NAMES.get(x, x) for x in types],
                  rotation=35, ha="right", fontsize=8)
    category_swatches(ax, types, CELL_COLORS)
    ax.set_title(f"{title} across libraries\nGrey: fewer than {min_umis} informative UMIs", pad=15)
    fig.colorbar(img, ax=ax, label="PSI", shrink=.8)
    return fig


def subtype_counts(atlas_path, labels, chain_ids, events, parent):
    """Aggregate named Leiden groups, optionally within one revised cell type."""
    cells = (labels if parent is None else labels.loc[labels["analysis_cell_type"].eq(parent)]).copy()
    if cells.empty:
        raise ValueError(f"No cells with revised label {parent!r}")
    cells["analysis_cell_type"] = "Leiden " + cells["leiden_integrated"].astype(str)
    keys = ["sample", "batch", "analysis_cell_type", "in_std13", "library_is_independent_of_bd180c"]
    grouped = cells.groupby(keys, observed=True, sort=True)
    ids = grouped.ngroup().to_numpy()
    groups = grouped.size().rename("n_cells").reset_index()
    rows = labels.index.get_indexer(cells.index)
    arm_members = [events[f"{arm}_chains"].str.split(",") for arm in ("inclusion", "exclusion")]
    needed = pd.Index(pd.unique(np.concatenate([np.concatenate(m.to_numpy()) for m in arm_members])))
    columns = chain_ids.get_indexer(needed)
    if (columns < 0).any():
        raise ValueError("An event arm refers to a chain absent from the atlas")
    bulk = sparse.csr_matrix((len(groups), len(needed)), dtype=np.int64)
    with h5py.File(atlas_path, "r") as handle:
        raw = sparse_dataset(handle["layers/counts"])
        for start in range(0, len(labels), 2048):
            stop = min(start + 2048, len(labels))
            take = (rows >= start) & (rows < stop)
            if take.any():
                assignment = sparse.csr_matrix(
                    (np.ones(take.sum(), dtype=np.int64), (ids[take], np.arange(take.sum()))),
                    shape=(len(groups), take.sum()),
                )
                bulk += assignment @ raw[start:stop][rows[take] - start][:, columns].astype(np.int64)
    counts = []
    for members in arm_members:
        ix = needed.get_indexer(np.concatenate(members.to_numpy()))
        repeated = np.repeat(np.arange(len(events)), members.str.len())
        projector = sparse.csr_matrix((np.ones(len(ix), dtype=np.int64), (ix, repeated)),
                                      shape=(len(needed), len(events)))
        counts.append((bulk @ projector).tocsc())
    return groups, *counts


def plot_chosen_heatmap(events, types, lib_psi, min_libraries, group_label):
    """Use the marker-panel scale and swatches for a fixed list of events."""
    n_measured = np.isfinite(lib_psi).sum(axis=0).T
    medians = np.full(n_measured.shape, np.nan)
    for i, j in zip(*np.where(n_measured >= min_libraries)):
        medians[i, j] = np.nanmedian(lib_psi[:, j, i])
    fig, ax = plt.subplots(figsize=(max(7, .55 * len(types) + 3), max(3.2, .38 * len(events) + 2.5)),
                           layout="constrained")
    mesh = _psi_mesh(ax, medians)
    ax.set_xticks(np.arange(len(types)), [CELL_NAMES.get(x, x) for x in types],
                  rotation=45, ha="right", fontsize=8)
    labels = events.gene + " · " + events.event_type + " [" + events.rank_in_class.astype(str) + "]"
    ax.set_yticks(np.arange(len(events)), labels, fontsize=8)
    category_swatches(ax, types, CELL_COLORS | ISOFORM_CLUSTER_COLORS)
    ax.set_title(f"Selected AS events · {group_label}\nMedian library PSI · grey: fewer than {min_libraries} covered libraries",
                 pad=15)
    fig.colorbar(mesh, ax=ax, label="PSI", shrink=.75)
    return (fig, pd.DataFrame(medians, index=events.index, columns=types),
            pd.DataFrame(n_measured, index=events.index, columns=types))
