"""Notebook-facing API for all19 event counts, PSI and structure views."""

from dataclasses import dataclass
from pathlib import Path

import anndata as ad
from anndata.io import sparse_dataset
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse

from .build import ATLAS_FILE, BUNDLE, CLUSTER_NAMES
from .markers import CELL_TYPE_ORDER, cohort_mask
from .palettes import CELL_COLORS, CELL_NAMES
from .psi_plots import (
    _psi_by_library, plot_chosen_heatmap, plot_event_library_heatmap, plot_event_umap, plot_marker_heatmap,
    screen_markers, subtype_counts,
)
from .structures import plot_event_structure


RESULTS = BUNDLE / "results"
ATP1B3 = "SE|ATP1B3|ENSG00000069849|chr3|+|141916020|141916554|141916574|141921976"
DEFAULT_TYPES = ("Precursors", "Muller_glia", "Rod_photoreceptors", "Cone_photoreceptors")
EVENT_CLASS_ALIASES = {"AS3": "A3SS", "AS5": "A5SS"}


@dataclass
class SplicingAtlas:
    atlas: ad.AnnData
    events: pd.DataFrame
    groups: pd.DataFrame
    inclusion: sparse.csc_matrix
    exclusion: sparse.csc_matrix
    results: Path

    def close(self):
        self.atlas.file.close()


def load_splicing_atlas(atlas_path=ATLAS_FILE, results=RESULTS):
    results = Path(results)
    atlas = ad.read_h5ad(atlas_path, backed="r")
    try:
        events = pd.read_csv(results / "events.tsv.gz", sep="\t").set_index("event_id", verify_integrity=True)
        groups = pd.read_csv(results / "pseudobulk_groups.tsv", sep="\t").set_index("group_id", verify_integrity=True)
        inc, exc = [sparse.load_npz(results / f"{arm}_umi.npz").tocsc()
                    for arm in ("inclusion", "exclusion")]
        if inc.shape != exc.shape or inc.shape != (len(groups), len(events)):
            raise ValueError("The splicing cache axes do not match its metadata")
        groups = groups.sort_index()
        if not np.array_equal(groups.index, np.arange(len(groups))):
            raise ValueError("Splicing pseudobulk rows have invalid group IDs")
        counts = atlas.obs.groupby(["sample", "analysis_cell_type"], observed=True).size()
        expected = groups.set_index(["sample", "analysis_cell_type"]).n_cells
        if len(counts) != len(expected) or not counts.reindex(expected.index).eq(expected).all():
            raise ValueError("Splicing counts must be rebuilt after any change to the released per-cell labels")
    except Exception:
        atlas.file.close()
        raise
    return SplicingAtlas(atlas, events, groups, inc, exc, results)


def list_gene_events(data, gene):
    subset = data.events.loc[data.events.gene.eq(gene)].copy()
    subset["smaller_arm_umi"] = subset[["inclusion_umi", "exclusion_umi"]].min(axis=1)
    return subset.sort_values("smaller_arm_umi", ascending=False, kind="stable")


def event_choices(data, gene):
    """List stable IDs with their zero-based rank within each event class."""
    events = list_gene_events(data, gene)
    return events.assign(rank_in_class=events.groupby("event_type", sort=False).cumcount())


def _selected_groups(values, order, selected):
    present = set(values)
    available = [group for group in order if group in present]
    if selected is None or (isinstance(selected, str) and selected == "all"):
        return available
    requested = [selected] if isinstance(selected, str) else list(selected)
    invalid = set(requested).difference(available)
    if not requested or invalid or len(set(requested)) != len(requested):
        raise ValueError(f"Choose distinct groups from {available}. Unavailable: {sorted(invalid)}")
    return requested


def _event_inputs(data, event_id, cohort):
    event = data.events.loc[event_id]
    j = data.events.index.get_loc(event_id)
    groups = data.groups.assign(inclusion=data.inclusion[:, j].toarray().ravel(),
                                exclusion=data.exclusion[:, j].toarray().ravel())
    groups["informative"] = groups.inclusion + groups.exclusion
    groups["psi"] = groups.inclusion / groups.informative.where(groups.informative.gt(0))
    arm_chains = [event[f"{arm}_chains"].split(",") for arm in ("inclusion", "exclusion")]
    chains = pd.Index([chain for arm in arm_chains for chain in arm])
    cols = data.atlas.var_names.get_indexer(chains)
    if (cols < 0).any() or not chains.is_unique:
        raise ValueError("Expected two disjoint event arms on retained atlas models")
    n_inclusion = len(arm_chains[0])
    cells = np.zeros((data.atlas.n_obs, 2), dtype=np.int64)
    totals = np.zeros(len(cols), dtype=np.int64)
    show = cohort_mask(data.atlas, cohort)
    with h5py.File(data.atlas.filename, "r") as handle:
        raw = sparse_dataset(handle["layers/counts"])
        for start in range(0, data.atlas.n_obs, 2048):
            stop = min(start + 2048, data.atlas.n_obs)
            block = raw[start:stop][:, cols].astype(np.int64)
            cells[start:stop, 0] = np.asarray(block[:, : n_inclusion].sum(axis=1)).ravel()
            cells[start:stop, 1] = np.asarray(block[:, n_inclusion :].sum(axis=1)).ravel()
            totals += np.asarray(block[show[start:stop]].sum(axis=0)).ravel()
    if not np.array_equal(cells.sum(axis=0), groups[["inclusion", "exclusion"]].sum().to_numpy()):
        raise ValueError("Per-cell event totals and released pseudobulk counts disagree")
    usage = pd.DataFrame(cells, index=data.atlas.obs_names, columns=["inclusion", "exclusion"])
    usage["informative"] = usage.inclusion + usage.exclusion
    usage["psi"] = usage.inclusion / usage.informative.where(usage.informative.gt(0))
    return event, groups, usage, pd.Series(totals, index=chains), show


def _pick_groups(groups, cohort):
    if cohort == "std13":
        return groups.loc[groups.in_std13]
    if cohort == "chemistry_exact_std":
        return groups.loc[groups.chemistry.eq("STD")]
    if cohort == "all19":
        return groups
    raise ValueError("Unknown cohort")


def plot_selected_event(data, event_id, *, cohort="all19", min_cell_umi=2,
                        min_group_umi=20, cell_types=DEFAULT_TYPES, per_arm=2):
    event, groups, usage, chain_counts, show = _event_inputs(data, event_id, cohort)
    umap = plot_event_umap(data.atlas.obsm["X_umap_release"], data.atlas.obs, usage,
                           f"{event.gene} · {event.event_type}", min_umis=min_cell_umi, show_cells=show)
    structures, transcripts = plot_event_structure(data.atlas, event, chain_counts, per_arm=per_arm)
    groups = _pick_groups(groups, cohort)
    names = _selected_groups(groups.analysis_cell_type, CELL_NAMES, cell_types)
    lib = plot_event_library_heatmap(groups, names, min_umis=min_group_umi,
                                     title=f"{event.gene} · {event.event_type}")
    return (umap, structures, lib), transcripts, groups


def chosen_event_heatmap(data, selections, *, cohort="all19", group_by="cell_type",
                         selected_groups=None, parent=None, min_umis=20, min_libraries=4,
                         min_subtype_cells=10):
    """Plot user-ordered events and groups with a coverage count per tile."""
    if min(min_umis, min_libraries, min_subtype_cells) < 1:
        raise ValueError("Coverage thresholds must be at least one")
    rows = []
    for selection in selections:
        if isinstance(selection, str):
            event = data.events.loc[selection]
            row = event_choices(data, event.gene).loc[selection]
        else:
            gene, kind, rank = selection
            kind = EVENT_CLASS_ALIASES.get(kind, kind)
            choices = event_choices(data, gene)
            choices = choices.loc[choices.event_type.eq(kind) & choices.rank_in_class.eq(rank)]
            if choices.empty:
                options = event_choices(data, gene).event_type.value_counts().to_dict()
                raise ValueError(f"No event {selection!r}. Available event counts for {gene}: {options}")
            row = choices.iloc[0]
        rows.append(row)
    if not rows:
        raise ValueError("Select at least one event")
    events = pd.DataFrame(rows).rename_axis("event_id")
    if not events.index.is_unique:
        raise ValueError("Each selected event must be distinct")
    if group_by == "cell_type":
        if parent is not None:
            raise ValueError("Use parent only with group_by='isoform_cluster'")
        groups, inc, exc = data.groups, data.inclusion, data.exclusion
        columns = data.events.index.get_indexer(events.index)
        order, label = CELL_NAMES, "revised cell types"
    elif group_by == "isoform_cluster":
        labels = data.atlas.obs.rename(columns={"independent_library": "library_is_independent_of_bd180c"})
        labels = labels.assign(leiden_integrated=labels.leiden_release)
        groups, inc, exc = subtype_counts(data.atlas.filename, labels, data.atlas.var_names, events, parent)
        groups["analysis_cell_type"] = groups.analysis_cell_type.str.removeprefix("Leiden ").map(CLUSTER_NAMES)
        design = labels.drop_duplicates("sample").set_index("sample")
        groups["chemistry"] = groups["sample"].map(design.chemistry)
        columns = np.arange(len(events))
        order = CLUSTER_NAMES.values()
        label = "isoform clusters" if parent is None else f"isoform clusters within {CELL_NAMES.get(parent, parent)}"
    else:
        raise ValueError("group_by must be 'cell_type' or 'isoform_cluster'")
    groups = _pick_groups(groups, cohort)
    names = _selected_groups(groups.analysis_cell_type, order, selected_groups)
    if not names:
        raise ValueError(f"No groups in {cohort} for this selection")
    if group_by == "isoform_cluster":
        groups = groups.loc[groups.n_cells.ge(min_subtype_cells)]
    psi, _ = _psi_by_library(groups, inc, exc, columns, names, min_umis, False)
    fig, medians, coverage = plot_chosen_heatmap(events, names, psi, min_libraries, label)
    return fig, events, medians, coverage


def splicing_markers(data, *, cohort="all19", event_type="SE", parent=None, per_type=2):
    events = data.events if event_type is None else data.events.loc[data.events.event_type.eq(event_type)]
    if parent is None:
        events = data.events
        groups, inc, exc = data.groups, data.inclusion, data.exclusion
        names = CELL_TYPE_ORDER
        min_other = 3
    else:
        labels = data.atlas.obs.rename(columns={"independent_library": "library_is_independent_of_bd180c"})
        # Use released, stable numeric IDs even if an audited embedding is available.
        labels = labels.assign(leiden_integrated=labels.leiden_release)
        groups, inc, exc = subtype_counts(data.atlas.filename, labels, data.atlas.var_names, events, parent)
        groups["analysis_cell_type"] = groups.analysis_cell_type.str.removeprefix("Leiden ").map(CLUSTER_NAMES)
        groups = groups.loc[groups.n_cells.ge(10)]
        names = [name for name in CLUSTER_NAMES.values() if name in set(groups.analysis_cell_type)]
        min_other, event_type = 1, None
        if cohort == "chemistry_exact_std":
            design = data.atlas.obs.drop_duplicates("sample").set_index("sample")
            groups["chemistry"] = design.loc[groups["sample"], "chemistry"].to_numpy()
    groups = _pick_groups(groups, cohort)
    markers, cols, psi, _ = screen_markers(events, groups, inc, exc, names, event_type=event_type,
                                           min_other_types=min_other)
    figure, psi_table, coverage = plot_marker_heatmap(markers, events, cols, psi, names, per_type=per_type)
    return figure, markers, psi_table, coverage


def atp1b3_paired_junctions(data, cohort="all19"):
    table = pd.read_csv(data.results / "atp1b3_exact_junction_usage.tsv", sep="\t")
    selected = table.loc[table["sample"].ne("BD180c_ribodepleted") &
                         table.analysis_cell_type.isin(DEFAULT_TYPES[:2]) & table.informative_umi.ge(20)]
    cohort_samples = set(data.atlas.obs.loc[cohort_mask(data.atlas, cohort), "sample"])
    selected = selected.loc[selected["sample"].isin(cohort_samples)]
    pairs = selected.pivot(index="sample", columns="analysis_cell_type", values="psi")
    pairs = pairs.reindex(columns=list(DEFAULT_TYPES[:2])).dropna()
    fig, ax = plt.subplots(figsize=(5, 3.8), layout="constrained")
    for row in pairs.to_numpy():
        ax.plot([0, 1], row, color="#838b93", alpha=.4, lw=.9)
    for i, label in enumerate(DEFAULT_TYPES[:2]):
        ax.scatter(np.full(len(pairs), i), pairs[label], color=CELL_COLORS[label], s=18, alpha=.7)
    ax.set(xticks=[0, 1], xticklabels=[CELL_NAMES[key] for key in DEFAULT_TYPES[:2]],
           ylabel="Direct-junction PSI", ylim=(-.04, 1.04),
           title=f"ATP1B3 cassette · {len(pairs)} paired libraries")
    return fig, pairs
