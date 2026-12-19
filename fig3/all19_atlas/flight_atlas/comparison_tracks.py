"""Reviewed plotting functions from hybrid_chain_std13_vs_all19_comparison, cell 30."""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

from pathlib import Path
import pickle

from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd

from .build import CLUSTER_NAMES
from .comparison_data import original_plot_paths
from .palettes import CELL_COLORS, ISOFORM_CLUSTER_COLORS, category_swatches

original_plot_paths()
import atlas_plots as apl

_plain_native_track = apl.gp.plot_isoform_track
_REFERENCE_READY = False


def _load_reference_structures():
    global GENCODE_V49_STRUCTURES, GENCODE_V49_BY_GENE, _REFERENCE_READY
    if _REFERENCE_READY:
        return
    path = Path(f"{_FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf.exoncache.pkl")
    with path.open("rb") as handle:
        GENCODE_V49_STRUCTURES = pickle.load(handle)["structures"]
    GENCODE_V49_BY_GENE = {}
    for tid, data in GENCODE_V49_STRUCTURES.items():
        key = (str(data.get("gene_id", "")).split(".")[0], str(data.get("chrom", "")),
               str(data.get("strand", "")))
        GENCODE_V49_BY_GENE.setdefault(key, []).append(tid)
    _REFERENCE_READY = True


NATIVE_FIGURE_SETTINGS = {
    "N_TOP_ISOFORMS": 5,
    "EXPRESSION": "log_normalized",
    "PANEL_IN": 3.2,
    "BG_ALPHA": 0.18,
    "FG_ALPHA": 0.90,
    "VMAX_QUANTILE": 0.99,
    "TRACK_SHOW_OTHER_RETAINED": True,
    "TRACK_MAX_OTHER_ROWS": 5,
    "TRACK_SHOW_UNDETECTED": False,
    "TRACK_ROW_HEIGHT_IN": 0.32,
}


NOVEL_SPLICE_COLOR = "#7b2cbf"


NOVEL_END_COLOR = "#d81b60"


def _terminal_exon_and_coordinate(exons, strand, end_name):
    """Return the terminal exon and genomic coordinate for a biological 5' or 3' end."""
    exons = sorted((int(a), int(b)) for a, b in exons)
    if end_name == "5prime":
        exon = exons[0] if strand == "+" else exons[-1]
        coordinate = exon[0] if strand == "+" else exon[1]
    else:
        exon = exons[-1] if strand == "+" else exons[0]
        coordinate = exon[1] if strand == "+" else exon[0]
    return exon, coordinate


def _native_novelty(native_record, gene_id):
    """Novel junctions and terminal segments relative to all GENCODE v49 gene isoforms."""
    chromosome = str(native_record["chrom"])
    strand = str(native_record["strand"])
    reference_key = (str(gene_id).split(".")[0], chromosome, strand)
    # exoncache.pkl stores exon starts in 0-based BED convention while exon ends are the
    # same numerical coordinate as the 1-based inclusive GTF end.  Convert starts back to
    # GTF coordinates before comparing them with the FlightCollapse native GTF.
    reference_records = [
        {
            **GENCODE_V49_STRUCTURES[tid],
            "exons": [
                (int(start) + 1, int(end))
                for start, end in GENCODE_V49_STRUCTURES[tid].get("exons", [])
            ],
        }
        for tid in GENCODE_V49_BY_GENE.get(reference_key, [])
        if GENCODE_V49_STRUCTURES[tid].get("exons")
    ]
    if not reference_records:
        return {"novel_junctions": [], "novel_ends": []}

    known_junctions = set()
    for reference_record in reference_records:
        reference_exons = sorted(reference_record["exons"])
        known_junctions.update(
            (int(left[1]), int(right[0]))
            for left, right in zip(reference_exons[:-1], reference_exons[1:])
        )

    native_exons = sorted(native_record["exons"])
    native_junctions = [
        (int(left[1]), int(right[0]))
        for left, right in zip(native_exons[:-1], native_exons[1:])
    ]
    novel_junctions = [
        junction for junction in native_junctions if junction not in known_junctions
    ]

    novel_ends = []
    for end_name in ("5prime", "3prime"):
        native_terminal_exon, native_coordinate = _terminal_exon_and_coordinate(
            native_exons, strand, end_name
        )
        reference_terminals = [
            _terminal_exon_and_coordinate(record["exons"], strand, end_name)
            for record in reference_records
        ]
        known_coordinates = {coordinate for _, coordinate in reference_terminals}
        if native_coordinate in known_coordinates:
            continue

        # Prefer a known end whose terminal exon overlaps the native terminal exon.  The
        # outlined interval then shows the altered terminal segment itself.  If no such
        # v49 exon exists, outline a short cap at the native end rather than the full exon.
        overlapping = [
            (exon, coordinate)
            for exon, coordinate in reference_terminals
            if max(exon[0], native_terminal_exon[0])
            <= min(exon[1], native_terminal_exon[1])
        ]
        candidates = overlapping or reference_terminals
        _, nearest_coordinate = min(
            candidates, key=lambda item: abs(item[1] - native_coordinate)
        )
        lo = max(
            native_terminal_exon[0], min(native_coordinate, nearest_coordinate)
        )
        hi = min(
            native_terminal_exon[1], max(native_coordinate, nearest_coordinate)
        )
        if hi <= lo:
            exon_length = native_terminal_exon[1] - native_terminal_exon[0] + 1
            cap = max(10, min(200, int(round(0.20 * exon_length))))
            if native_coordinate == native_terminal_exon[0]:
                lo, hi = native_coordinate, min(native_terminal_exon[1], native_coordinate + cap)
            else:
                lo, hi = max(native_terminal_exon[0], native_coordinate - cap), native_coordinate
        novel_ends.append(
            {
                "end": "5′" if end_name == "5prime" else "3′",
                "interval": (int(lo), int(hi)),
                "coordinate": int(native_coordinate),
            }
        )
    return {"novel_junctions": novel_junctions, "novel_ends": novel_ends}


def plot_native_track_with_v49_novelty(
    fig, subplot_spec, gtf, rows, title=None, highlight=None,
    highlight_color="#eda100",
):
    axis = _plain_native_track(
        fig, subplot_spec, gtf, rows, title=title, highlight=highlight,
        highlight_color=highlight_color,
    )
    _load_reference_structures()
    native_structures = {}
    for gene_id in rows["gene_id"].dropna().astype(str).unique():
        native_structures.update(apl.gp.load_gene_structures(gtf, gene_id))
    visible_rows = rows.loc[
        rows["transcript_id"].astype(str).isin(native_structures)
    ].reset_index(drop=True)
    if visible_rows.empty:
        return axis

    visible_records = [
        native_structures[str(transcript_id)]
        for transcript_id in visible_rows["transcript_id"]
    ]
    genomic_axis, compressed_axis, _ = apl.gp._compressed_axis(visible_records)
    span = float(compressed_axis[-1]) if compressed_axis[-1] > 0 else 1.0

    def compressed(coordinate):
        return float(np.interp(coordinate, genomic_axis, compressed_axis))

    saw_junction = False
    saw_end = False
    for row_number, row in visible_rows.iterrows():
        transcript_id = str(row["transcript_id"])
        gene_id = str(row["gene_id"])
        novelty = _native_novelty(native_structures[transcript_id], gene_id)
        for left, right in novelty["novel_junctions"]:
            axis.plot(
                (compressed(left) + compressed(right)) / 2,
                row_number,
                marker="*", markersize=9, markerfacecolor=NOVEL_SPLICE_COLOR,
                markeredgecolor="white", markeredgewidth=0.55, zorder=9,
            )
            saw_junction = True
        for novel_end in novelty["novel_ends"]:
            left, right = novel_end["interval"]
            x0, x1 = compressed(left), compressed(right)
            minimum_width = 0.004 * span
            if x1 - x0 < minimum_width:
                centre = (x0 + x1) / 2
                x0, x1 = centre - minimum_width / 2, centre + minimum_width / 2
            axis.add_patch(
                Rectangle(
                    (x0, row_number - 0.34), x1 - x0, 0.68,
                    facecolor="none", edgecolor=NOVEL_END_COLOR,
                    linewidth=1.6, linestyle="-", zorder=8,
                )
            )
            axis.text(
                (x0 + x1) / 2, row_number - 0.38, novel_end["end"],
                ha="center", va="bottom", fontsize=6.5,
                fontweight="bold", color=NOVEL_END_COLOR, zorder=10,
            )
            saw_end = True

    legend_handles = []
    if saw_junction:
        legend_handles.append(
            Line2D(
                [0], [0], marker="*", linestyle="", markersize=9,
                markerfacecolor=NOVEL_SPLICE_COLOR, markeredgecolor="white",
                label="junction absent from GENCODE v49",
            )
        )
    if saw_end:
        legend_handles.append(
            Patch(
                facecolor="none", edgecolor=NOVEL_END_COLOR, linewidth=1.6,
                label="novel 5′/3′ end vs GENCODE v49",
            )
        )
    if legend_handles:
        axis.legend(
            handles=legend_handles, loc="upper right", bbox_to_anchor=(1.0, 1.24),
            frameon=False, fontsize=7.5, handlelength=1.5, ncol=len(legend_handles),
        )
    return axis


def _natural_cluster_order(values):
    def key(value):
        text = str(value)
        try:
            return (0, float(text), text)
        except ValueError:
            return (1, np.inf, text)
    return sorted(pd.unique(pd.Series(values).astype(str)), key=key)


def _usage_by_annotation(iso_ad, top, others, annotation, order):
    features = list(top) + list(others)
    matrix = apl.counts_cols(iso_ad, features)
    frame = pd.DataFrame(matrix, columns=features)
    frame["annotation"] = annotation.astype(str).to_numpy()
    aggregate = frame.groupby("annotation", observed=True)[features].sum()
    order = [str(value) for value in order if str(value) in aggregate.index]
    aggregate = aggregate.reindex(order)
    total = aggregate.sum(axis=1).replace(0, np.nan)
    usage = aggregate[list(top)].div(total, axis=0)
    usage["other"] = (
        aggregate[list(others)].sum(axis=1).div(total)
        if len(others) else 0.0
    )
    return usage.fillna(0), aggregate.sum(axis=1)


def _draw_usage_stack(ax, iso_ad, top, others, names, annotation, order, title):
    usage, totals = _usage_by_annotation(
        iso_ad, top, others, annotation, order
    )
    x = np.arange(len(usage))
    bottom = np.zeros(len(usage), dtype=float)
    for isoform_rank, transcript_id in enumerate(top):
        values = usage[transcript_id].to_numpy()
        ax.bar(
            x, values, bottom=bottom, width=0.82,
            color=apl.gp.isoform_color(isoform_rank), edgecolor="white",
            linewidth=0.45, label=names[transcript_id],
        )
        bottom += values
    if len(others):
        ax.bar(
            x, usage["other"].to_numpy(), bottom=bottom, width=0.82,
            color=apl.gp.TRACK_OTHER_COLOR, edgecolor="white", linewidth=0.45,
            label="other isoforms",
        )
    ax.set_xticks(x)
    ax.set_xticklabels(usage.index, rotation=55, ha="right", fontsize=7)
    ax.set_ylim(0, 1)
    ax.set_ylabel("within-gene isoform usage", fontsize=8)
    colors = CELL_COLORS if annotation.name == "cell_type" else ISOFORM_CLUSTER_COLORS
    category_swatches(ax, usage.index, colors)
    ax.set_title(title, fontsize=9, loc="left", color=apl.MUTED, pad=11)
    ax.grid(axis="y", color="#e6e9eb", linewidth=0.7)
    ax.set_axisbelow(True)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)


def _draw_stage_expression(ax, iso_ad, top, names):
    stage_order = [
        stage for stage in apl.GROUP_ORDER
        if stage in set(iso_ad.obs["group"].astype(str))
    ]
    sample_design = (
        iso_ad.obs[["sample", "group"]]
        .astype(str)
        .drop_duplicates("sample")
        .set_index("sample")
    )
    samples_by_stage = {
        stage: sample_design.index[sample_design["group"].eq(stage)].tolist()
        for stage in stage_order
    }
    sample_labels = iso_ad.obs["sample"].astype(str).to_numpy()
    x_stage = np.arange(len(stage_order), dtype=float)
    short_name_counts = pd.Series(
        [str(names[transcript_id]) for transcript_id in top]
    ).value_counts()

    for isoform_rank, transcript_id in enumerate(top):
        colour = apl.gp.isoform_color(isoform_rank)
        legend_label = str(names[transcript_id])
        if short_name_counts.get(legend_label, 0) > 1:
            legend_label = (
                f"{legend_label} · {str(transcript_id).split('|')[0]}"
            )
        values = apl.feature_values(
            iso_ad, transcript_id, NATIVE_FIGURE_SETTINGS["EXPRESSION"]
        )
        sample_means = (
            pd.DataFrame({"sample": sample_labels, "expression": values})
            .groupby("sample", observed=True)["expression"]
            .mean()
        )
        stage_means = []
        for stage_index, stage in enumerate(stage_order):
            stage_samples = [
                sample for sample in samples_by_stage[stage]
                if sample in sample_means.index
            ]
            individual = sample_means.reindex(stage_samples).dropna().to_numpy()
            if len(individual):
                jitter = (
                    np.linspace(-0.11, 0.11, len(individual))
                    if len(individual) > 1 else np.array([0.0])
                )
                ax.scatter(
                    stage_index + jitter, individual, s=17,
                    facecolor=colour, edgecolor="white", linewidth=0.45,
                    alpha=0.52, zorder=3,
                )
                stage_means.append(float(np.mean(individual)))
            else:
                stage_means.append(np.nan)
        ax.plot(
            x_stage, stage_means, color=colour, marker="o", markersize=6.5,
            linewidth=2.0, markeredgecolor="white", markeredgewidth=0.8,
            label=legend_label, zorder=4,
        )

    ax.set_xticks(x_stage)
    ax.set_xticklabels(stage_order, fontsize=8)
    ax.set_ylabel("mean log-normalized\nexpression / cell", fontsize=8)
    ax.set_title(
        "developmental expression\nlarge connected points = stage mean; small points = samples",
        fontsize=9, loc="left", color=apl.MUTED,
    )
    ax.grid(axis="y", color="#e6e9eb", linewidth=0.7)
    ax.set_axisbelow(True)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.legend(
        frameon=False, fontsize=6.8, loc="upper left", bbox_to_anchor=(1.0, 1.0),
        borderaxespad=0.2, handlelength=1.5,
    )


GENE_EXPRESSION_FILTER_CACHE = {}


def _gene_log_expression_from_isoforms(iso_ad, gene):
    """Per-cell log1p(CP10k) after summing every retained isoform of `gene`."""
    cache_key = (id(iso_ad), str(gene))
    if cache_key in GENE_EXPRESSION_FILTER_CACHE:
        return GENE_EXPRESSION_FILTER_CACHE[cache_key]
    gene_isoforms = iso_ad.var_names[
        iso_ad.var["associated_gene"].astype(str).eq(str(gene))
    ]
    if not len(gene_isoforms):
        raise KeyError(f"no retained isoforms annotated to {gene!r}")
    gene_counts = apl.counts_cols(iso_ad, list(gene_isoforms)).sum(axis=1)
    if "total_counts_retained" in iso_ad.obs.columns:
        library = pd.to_numeric(
            iso_ad.obs["total_counts_retained"], errors="coerce"
        ).fillna(0).to_numpy()
    else:
        library = np.asarray(iso_ad.layers["counts"].sum(axis=1)).ravel()
    expression = np.log1p(
        1e4 * np.asarray(gene_counts).ravel() / np.maximum(library, 1)
    )
    GENE_EXPRESSION_FILTER_CACHE[cache_key] = expression
    return expression


def _filter_annotation_order(
    iso_ad, gene, annotation, order, minimum_mean_expression
):
    order = [str(value) for value in order]
    if minimum_mean_expression is None:
        return order, None
    frame = pd.DataFrame(
        {
            "annotation": annotation.astype(str).to_numpy(),
            "gene_expression": _gene_log_expression_from_isoforms(iso_ad, gene),
        }
    )
    means = frame.groupby("annotation", observed=True)["gene_expression"].mean()
    retained = [
        value for value in order
        if means.get(value, -np.inf) >= float(minimum_mean_expression)
    ]
    return retained, means


def plot_celltype_cluster_stage_panels(
    ax, iso_ad, top, others, names, palettes,
    celltype_min_mean_expression=None,
    cluster_min_mean_expression=None,
):
    """Three coordinated summaries in the row formerly used by per-sample usage."""
    figure = ax.figure
    subplot_spec = ax.get_subplotspec()
    ax.remove()
    grid = subplot_spec.subgridspec(
        1, 3, width_ratios=(1.15, 1.0, 1.2), wspace=0.42
    )
    celltype_axis = figure.add_subplot(grid[0, 0])
    cluster_axis = figure.add_subplot(grid[0, 1])
    stage_axis = figure.add_subplot(grid[0, 2])

    celltype_order = [
        cell_type for cell_type in palettes["ct_order"]
        if cell_type in set(iso_ad.obs["cell_type"].astype(str))
    ]
    gene = str(iso_ad.var.at[top[0], "associated_gene"])
    celltype_order, _ = _filter_annotation_order(
        iso_ad, gene, iso_ad.obs["cell_type"], celltype_order,
        celltype_min_mean_expression,
    )
    if celltype_order:
        threshold_note = (
            ""
            if celltype_min_mean_expression is None
            else f"\nmean gene expression ≥ {celltype_min_mean_expression:g}"
        )
        _draw_usage_stack(
            celltype_axis, iso_ad, top, others, names,
            iso_ad.obs["cell_type"], celltype_order,
            "isoform usage per cell type" + threshold_note,
        )
    else:
        celltype_axis.axis("off")
        celltype_axis.text(
            0.5, 0.5,
            f"No cell type has mean {gene} expression ≥ "
            f"{celltype_min_mean_expression:g}",
            ha="center", va="center", transform=celltype_axis.transAxes,
            fontsize=9, color=apl.MUTED, wrap=True,
        )

    cluster_candidates = [
        "isoform_cluster", "leiden_integrated", "leiden_unintegrated", "leiden"
    ]
    cluster_key = next(
        (key for key in cluster_candidates if key in iso_ad.obs.columns), None
    )
    if cluster_key is None:
        cluster_axis.axis("off")
        cluster_axis.text(
            0.5, 0.5, "No isoform-space Leiden labels", ha="center", va="center",
            transform=cluster_axis.transAxes, fontsize=9, color=apl.MUTED,
        )
    else:
        cluster_order = (list(CLUSTER_NAMES.values()) if cluster_key == "isoform_cluster"
                         else _natural_cluster_order(iso_ad.obs[cluster_key]))
        cluster_order, _ = _filter_annotation_order(
            iso_ad, gene, iso_ad.obs[cluster_key], cluster_order,
            cluster_min_mean_expression,
        )
        if cluster_order:
            threshold_note = (
                ""
                if cluster_min_mean_expression is None
                else f"; mean gene expression ≥ {cluster_min_mean_expression:g}"
            )
            _draw_usage_stack(
                cluster_axis, iso_ad, top, others, names,
                iso_ad.obs[cluster_key], cluster_order,
                f"isoform usage per subcluster\n{cluster_key}{threshold_note}",
            )
        else:
            cluster_axis.axis("off")
            cluster_axis.text(
                0.5, 0.5,
                f"No {cluster_key} subcluster has mean {gene} expression ≥ "
                f"{cluster_min_mean_expression:g}",
                ha="center", va="center", transform=cluster_axis.transAxes,
                fontsize=9, color=apl.MUTED, wrap=True,
            )

    _draw_stage_expression(stage_axis, iso_ad, top, names)
    return celltype_axis, cluster_axis, stage_axis
