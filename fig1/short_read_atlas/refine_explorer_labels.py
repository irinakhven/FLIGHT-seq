#!/usr/bin/env python3
"""
Refine the explorer's cell-type labels and give the cell types their own
palette — without rerunning the joint analysis.

Three independent label stages, each off or on from CONFIG:
    apply_refinement              the older cluster-level rod/cone rule (off,
                                  superseded by the per-cell one below)
    apply_photoreceptor_percell   rescue rods and cones from the per-cell
                                  Photoreceptor_precursors calls (on)
    apply_rgc_review              the all19 marker review of
                                  Retinal_ganglion_cells (on)

Each touches one source label and leaves the rest alone, so they compose.

The RGC review exists because retinal organoids make very few RGCs, so a
panel-score RGC call is a claim to check rather than a result. It needs the
det_<GENE> raw-UMI columns that rescore_joint_celltypes.py writes, and it
touches no other cell type.

The embedding, clustering, cell subsample and marker layer are left exactly as
they are. Only the label-dependent parts of each dataset are recomputed:
    cell_fields.predicted_cell_type   drawn cells' labels
    factors / sample_values           cell-type levels, per-sample dominant type
    detail[*].dominant_cell_type      tooltip / rail
    composition                       counts + mean score per sample x type
    markers                           per sample x type aggregates (heatmap)
Every one of those is counted over all joint cells, like make_artifact does.

Inputs per run (joint dir):
    joint_embedding.csv.gz     cell id, sample, predicted_cell_type, max_score, leiden_*
    cell_type_scores.csv.gz    from rescore_joint_celltypes.py: score_<panel> and,
                               for the RGC review, det_<GENE> per cell
    marker_expression.npz      for the heatmap aggregates

Both input tables must come from the same joint objects as the page. Run
rescore_joint_celltypes.py only after the rebuild has finished writing
joint_embedding.csv.gz, or the scores describe a different set of cells and
this script stops with "N cells have no scores".

    cd data/BD_SR_analysis && python refine_explorer_labels.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import re
import sys
import json
import argparse
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bd_retorg.make_artifact import (b64, stratified_positions,   # noqa: E402
                                     composition_payload, marker_payload)

# ---------------------------------------------------------------- CONFIG ----
CONFIG = {
    # data is read from the existing page; the page code (palette, batch/week
    # composition views) comes from the template, which holds one placeholder
    # line: <script>window.__DATA__ = __DATA__;</script>
    "html_in":  f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/embedding_explorer_combined.html",
    "page_template": f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/explorer_page_template.html",
    "html_out": f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/embedding_explorer_combined_v3.html",
    "summary_dir": f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/celltype_refinement",
    # page dataset key -> joint dir (same four runs as rebuild_explorer.sh)
    "runs": {
        "raw|all":       f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/raw/comparison/joint",
        "raw|sheet2":    f"{_FLIGHTSEQ_DATA}/BD_SR_analysis_std/raw/comparison/joint",
        "ds3000|all":    f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/ds3000/comparison/joint",
        "ds3000|sheet2": f"{_FLIGHTSEQ_DATA}/BD_SR_analysis_std/ds3000/comparison/joint",
    },
    "scores_name": "cell_type_scores.csv.gz",
    # must match the build (rebuild_explorer.sh: --max-cells 60000, seed 0)
    "max_cells": 60_000,
    "max_marker_cells": 25_000,
    "seed": 0,

    # ---- photoreceptor refinement (cluster level)
    # False keeps the joint step's own labels and only applies the new type
    # order + palette (composition and heatmap are recounted in that order)
    "apply_refinement": False,
    "annotation_version": "photoreceptor_rod_cone_refinement_v2",
    "cluster_key": "leiden_uncorrected",
    "rod_col": "score_Rod_photoreceptors",
    "cone_col": "score_Cone_photoreceptors",
    "score_min": 0.10,          # PHOTORECEPTOR_SCORE_MIN
    "dominance": 1.5,           # PHOTORECEPTOR_DOMINANCE
    # a cluster is eligible when its majority label is one of these
    "eligible_labels": ["Photoreceptor_precursors", "Retinal_progenitors"],
    # "eligible_cells": in a refined cluster, relabel only cells currently
    #                   carrying an eligible label (other types keep theirs)
    # "whole_cluster":  relabel every cell of a refined cluster
    "relabel_scope": "eligible_cells",
    "rod_label": "Rod_photoreceptors",
    "cone_label": "Cone_photoreceptors",

    # ---- cell-type order and colours (lineage order, rainbow)
    # The fixed cell-type palette, in the order it was specified. Light mode is
    # the given hex exactly - these are matplotlib named colours and the point
    # is that a figure made elsewhere matches the explorer.
    #
    # Dark mode cannot be the same list: the page's dark background is #131210,
    # and against it darkmagenta, saddlebrown and above all black are at or
    # below 2.6:1 - black is 1.12:1, which is an invisible category rather than
    # a dark one. So each colour that falls under 4.5:1 is blended toward white
    # by the least amount that clears it, which keeps the hue and the family
    # relationships; nine move, by 1-9% for most and 20-36% for the three dark
    # ones. Five are already fine and are byte-identical to the light value.
    # Black is the exception that has to invert rather than lift: in dark mode
    # it is white, which is still the maximum-contrast category and still reads
    # as "this one is special".
    #
    # Two mappings worth stating because the names differ from the source list:
    #   Other glia (teal)  -> Microglia, the only non-Muller glia these panels
    #                         detect, so it is what "other glia" means here
    #   Unknown (dimgray)  -> not in the source list. It means no panel cleared
    #                         UNKNOWN_SCORE_CUTOFF, which is a different claim
    #                         from Unresolved, so it gets its own grey rather
    #                         than sharing silver.
    # Vascular_provisional is carried as a placeholder so the palette stays
    # aligned with the long-read scheme it came from; no panel produces it here.
    # Retinal_ganglion_cells shares black with RGC_like_provisional: it only
    # appears when the review is switched off, so the two are never both present
    # and the colour says "the same cells, reviewed or not".
    "ct_order": ["Photoreceptor_precursors", "Retinal_progenitors",
                 "Cycling_cells", "Rod_photoreceptors", "Cone_photoreceptors",
                 "Bipolar_cells", "Amacrine_cells", "Horizontal_cells",
                 "Muller_glia", "Microglia", "RPE_cells",
                 "Vascular_provisional", "Retinal_ganglion_cells",
                 "RGC_like_provisional", "Unresolved", "Unknown"],
    #             precurs   progen    cycling   rods      cones     bipolar
    "ct_light": ["#9370db", "#8b008b", "#c71585", "#2e8b57", "#ff6347", "#ff8c00",
                 # amacrine  horizont  muller    microglia rpe       vascular
                 "#ffd700", "#808000", "#4169e1", "#008080", "#8b4513", "#708090",
                 # rgc       rgc-like  unresolv  unknown
                 "#000000", "#000000", "#c0c0c0", "#696969"],
    "ct_dark":  ["#9370db", "#b55cb5", "#d2449d", "#328d5a", "#ff6347", "#ff8c00",
                 "#ffd700", "#818103", "#5276e4", "#178b8b", "#a7724c", "#708090",
                 "#ffffff", "#ffffff", "#c0c0c0", "#7e7e7e"],
    "fallback_light": "#b8b2a6",
    "fallback_dark": "#8a857c",
    # drop a type that no cell carries any more, so the review does not leave
    # an empty Retinal_ganglion_cells slice in the legend and the barplot
    "drop_empty_levels": True,

    # ---- retinal ganglion cell review (all19 rule, on raw UMIs)
    # Retinal organoids make very few RGCs, so an inherited RGC call is treated
    # as a claim to be checked rather than a result. Every cell labelled
    # Retinal_ganglion_cells must show an anchor and a second independent RGC
    # gene, and must not look amacrine, or it becomes Unresolved. Cells of
    # every other type keep their label untouched.
    #
    # Detection is "at least one raw UMI", read from the det_<GENE> columns that
    # rescore_joint_celltypes.py writes. A gene absent from the matrix is
    # dropped from its set and reported - it never counts as undetected.
    # ---- photoreceptor precursor step (per-cell, from the long-read branch)
    # The short-read labels are already per-cell marker predictions - argmax of
    # the sc.tl.score_genes panels with the 0.10 cutoff - so step 1 of the
    # long-read recipe is already in place here (verified: the stored labels
    # reproduce that argmax for 100.00% of cells). Only step 2 is new.
    #
    # Cells predicted Photoreceptor_precursors are re-examined against their own
    # rod and cone module scores. The 1.5x boost says a precursor call has to be
    # clearly better than the mature-type call to survive, not merely higher:
    # precursor panels (CRX, OTX2, NEUROD1, RCVRN, AIPL1) stay on in committed
    # photoreceptors, so argmax over-calls precursors for cells that have
    # already differentiated. Nothing outside Photoreceptor_precursors is
    # touched - Retinal_progenitors included.
    "apply_photoreceptor_percell": True,
    "photoreceptor_percell": {
        "version": "photoreceptor_precursor_rescue_percell",
        "source_label": "Photoreceptor_precursors",
        "rod_label": "Rod_photoreceptors",
        "cone_label": "Cone_photoreceptors",
        "score_min": 0.10,      # a module score below this is not evidence
        "boost": 1.5,           # boost * R must exceed P, not just equal it
        # exact rod-cone ties go to rods (rod takes R >= C, cone takes C > R)
    },

    "apply_rgc_review": True,
    "rgc_review": {
        "version": "rgc_marker_review_all19",
        "target_label": "Retinal_ganglion_cells",
        "kept_label": "RGC_like_provisional",
        "failed_label": "Unresolved",
        # at least one of these must be detected
        "anchors": ["RBPMS", "POU4F1", "POU4F2", "POU4F3"],
        # anchors + these form the combined set; the anchor counts toward it
        "support": ["SLC17A6", "SNCG"],
        "min_support": 2,
        # a cell showing this many amacrine genes is not kept
        "amacrine": ["TFAP2A", "TFAP2B", "GAD1", "GAD2", "SLC6A9"],
        "max_amacrine": 1,              # "fewer than two"
    },
}
# `Unresolved` and `RGC_like_provisional` sit in ct_order above; everything the
# review can produce must be there or it falls back to the neutral grey.
# ---------------------------------------------------------------------------

DATA_RE = re.compile(r"^<script>window\.__DATA__ = (.*);</script>$")


def read_page(path):
    lines = open(path, encoding="utf-8").read().split("\n")
    for i, ln in enumerate(lines):
        if ln.startswith("<script>window.__DATA__ = "):
            m = DATA_RE.match(ln.rstrip())
            return lines, i, json.loads(m.group(1))
    raise RuntimeError(f"{path}: no embedded data line")


def write_page(path, template, data):
    lines = open(template, encoding="utf-8").read().split("\n")
    marks = [k for k, ln in enumerate(lines)
             if ln.strip() == "<script>window.__DATA__ = __DATA__;</script>"]
    if len(marks) != 1:
        raise RuntimeError(f"{template}: expected one __DATA__ placeholder line")
    lines[marks[0]] = ("<script>window.__DATA__ = "
                       + json.dumps(data, separators=(", ", ": ")) + ";</script>")
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))
    os.replace(tmp, path)


def load_cells(joint_dir, samples, cfg):
    keep = {"cell", "sample", "predicted_cell_type", "max_score",
            "leiden_uncorrected", "leiden_harmony"}
    cells = pd.read_csv(os.path.join(joint_dir, "joint_embedding.csv.gz"),
                        usecols=lambda c: c in keep, index_col="cell",
                        low_memory=False)
    cells = cells[cells["sample"].astype(str).isin(set(samples))]
    sc = pd.read_csv(os.path.join(joint_dir, cfg["scores_name"]), index_col=0,
                     low_memory=False)
    score_cols = [c for c in sc.columns if c.startswith("score_")]
    # det_<GENE>: raw-UMI detection for the RGC review. Older score files do not
    # have them; the review says what to rerun if they are needed and absent.
    det_cols = [c for c in sc.columns if c.startswith("det_")]
    missing = cells.index.difference(sc.index)
    if len(missing):
        raise RuntimeError(
            f"{joint_dir}: {len(missing):,} of {len(cells):,} cells have no "
            f"scores. {cfg['scores_name']} was written from a different set of "
            f"cells than joint_embedding.csv.gz — rerun "
            f"rescore_joint_celltypes.py now that the joint objects are final.")
    cells = cells.join(sc[score_cols + det_cols])
    return cells, score_cols


def refine_photoreceptor_labels(cells, cfg):
    """Cluster-level rod/cone refinement of a per-cell labelling.

    Same rule as the matched-H5AD version: a cluster whose (majority) label is a
    precursor/progenitor type becomes Rods when its mean rod score clears
    score_min and dominates the cone score by `dominance`, Cones likewise.
    Clusters with any other majority label are untouched.
    """
    key, rod_col, cone_col = cfg["cluster_key"], cfg["rod_col"], cfg["cone_col"]
    for c in (key, rod_col, cone_col, "predicted_cell_type"):
        if c not in cells.columns:
            raise RuntimeError(f"Cannot refine photoreceptors; missing column {c}")
    lab = cells["predicted_cell_type"].astype(str)
    cl = cells[key].astype(str)
    eligible = set(cfg["eligible_labels"])
    g = cells.assign(_lab=lab, _cl=cl).groupby("_cl", observed=True)
    summary = pd.DataFrame({
        "n_cells": g.size(),
        "current_label": g["_lab"].agg(lambda x: x.value_counts().index[0]),
        "majority_frac": g["_lab"].agg(lambda x: x.value_counts(normalize=True).iloc[0]),
        "eligible_frac": g["_lab"].agg(lambda x: x.isin(eligible).mean()),
        "rod_score": g[rod_col].mean(),
        "cone_score": g[cone_col].mean(),
    })
    summary["refined_label"] = summary["current_label"]
    for cluster, row in summary.iterrows():
        if row.current_label not in eligible:
            continue
        rod, cone = float(row.rod_score), float(row.cone_score)
        if rod >= cfg["score_min"] and rod >= cfg["dominance"] * max(cone, 0.0):
            summary.loc[cluster, "refined_label"] = cfg["rod_label"]
        elif cone >= cfg["score_min"] and cone >= cfg["dominance"] * max(rod, 0.0):
            summary.loc[cluster, "refined_label"] = cfg["cone_label"]

    changed = summary[summary["refined_label"] != summary["current_label"]]
    target = cl.map(changed["refined_label"].to_dict())
    hit = target.notna()
    if cfg["relabel_scope"] == "eligible_cells":
        hit &= lab.isin(eligible)
    new = lab.where(~hit, target)
    # the "max_score" of a relabelled cell becomes its score for the new panel,
    # so the composition sheet's Score view stays meaningful
    ms = cells["max_score"].astype(float).copy()
    for t, col in ((cfg["rod_label"], rod_col), (cfg["cone_label"], cone_col)):
        m = hit & (new == t)
        ms[m] = cells.loc[m, col].astype(float)
    summary["cells_relabelled"] = (pd.Series(hit.values, index=cl.values)
                                   .groupby(level=0).sum()
                                   .reindex(summary.index).fillna(0).astype(int))
    summary.index.name = key
    summary = summary.sort_index(key=lambda i: i.map(lambda x: int(x) if x.isdigit() else 1e9))
    return new, ms, summary


def refine_photoreceptors_percell(cells, cfg):
    """Rescue rods and cones from the per-cell Photoreceptor_precursors calls.

    Precursor markers (CRX, OTX2, NEUROD1, RCVRN, AIPL1) do not switch off when
    a photoreceptor commits, so a plain argmax over the panels calls a committed
    rod a precursor whenever the precursor score edges ahead. This re-examines
    only the cells argmax called precursors, against their own rod and cone
    module scores:

        Rod  if R >= score_min and boost * R > P and R >= C
        Cone if C >= score_min and boost * C > P and C >  R
        else stay Photoreceptor_precursors

    Exact rod/cone ties go to rods. Every other label, Retinal_progenitors
    included, is returned untouched.

    The comparisons are plain float, with no tolerance, because the point is to
    reproduce the long-read run's labels rather than to improve on them - and
    boost * R > P is representation-dependent at the boundary (1.5 * 0.20 is
    0.30000000000000004, which clears 0.30; 1.5 * 0.50 is exactly 0.75, which
    does not). Adding an epsilon here would move cells the reference did not.

    Returns the new labels, the updated max_score (a relabelled cell carries its
    new panel's score, so the composition sheet's Score view keeps meaning), a
    summary, and the per-cell record of the cells that were considered.
    """
    pc = cfg["photoreceptor_percell"]
    need = [f"score_{pc[k]}" for k in ("source_label", "rod_label", "cone_label")]
    miss = [c for c in need if c not in cells.columns]
    if miss:
        raise RuntimeError(
            f"the photoreceptor step needs the module scores {miss} and they are "
            f"not in cell_type_scores.csv.gz. Rerun rescore_joint_celltypes.py, "
            f"or set apply_photoreceptor_percell to False.")

    lab = cells["predicted_cell_type"].astype(str)
    src = (lab == pc["source_label"]).to_numpy()
    P = cells[f"score_{pc['source_label']}"].astype(float).to_numpy()
    R = cells[f"score_{pc['rod_label']}"].astype(float).to_numpy()
    C = cells[f"score_{pc['cone_label']}"].astype(float).to_numpy()
    b, lo = float(pc["boost"]), float(pc["score_min"])

    to_rod = src & (R >= lo) & (b * R > P) & (R >= C)
    to_cone = src & (C >= lo) & (b * C > P) & (C > R)

    new = lab.copy()
    new[to_rod] = pc["rod_label"]
    new[to_cone] = pc["cone_label"]

    ms = cells["max_score"].astype(float).to_numpy().copy()
    ms[to_rod] = R[to_rod]
    ms[to_cone] = C[to_cone]

    n = int(src.sum())
    summary = pd.DataFrame([
        ("considered (per-cell precursor calls)", n),
        (f"-> {pc['rod_label']}", int(to_rod.sum())),
        (f"-> {pc['cone_label']}", int(to_cone.sum())),
        (f"stayed {pc['source_label']}", n - int(to_rod.sum()) - int(to_cone.sum())),
        ("held back: no module score clears the cutoff",
         int((src & (R < lo) & (C < lo)).sum())),
        ("held back: precursor score still dominates",
         int((src & ((R >= lo) | (C >= lo)) & ~(b * R > P) & ~(b * C > P)).sum())),
    ], columns=["outcome", "n_cells"]).set_index("outcome")
    summary["share_of_considered"] = (summary["n_cells"] / n) if n else np.nan

    per_cell = pd.DataFrame({
        "sample": cells["sample"].astype(str),
        "label_percell": lab,
        "label_refined": new,
        "score_precursor": P,
        "score_rod": R,
        "score_cone": C,
        "moved": np.where(to_rod, "rod", np.where(to_cone, "cone", "")),
    }, index=cells.index)[src]

    return new, pd.Series(ms, index=cells.index), summary, per_cell


def review_rgc_calls(cells, cfg):
    """The all19 RGC review, applied to whatever is labelled Retinal_ganglion_cells.

    Organoids make very few RGCs, so the panel-score call is treated as a claim
    to check. A cell keeps an RGC identity only if it shows an anchor, a second
    independent RGC gene, and no competing amacrine signature; otherwise it goes
    to Unresolved. Cells of every other type are returned untouched - this is a
    review of one label, not a relabelling of the dataset.

    Genes absent from the matrix are dropped from their set and reported. That
    makes the rule weaker, never falsely negative: a missing anchor cannot cause
    a cell to fail for "no anchor detected".
    """
    rc = cfg["rgc_review"]
    lab = cells["predicted_cell_type"].astype(str)
    is_target = lab == rc["target_label"]

    def cols(genes):
        return [f"det_{g}" for g in genes if f"det_{g}" in cells.columns]

    anchor_cols = cols(rc["anchors"])
    support_cols = cols(list(rc["anchors"]) + list(rc["support"]))
    amacrine_cols = cols(rc["amacrine"])
    missing = [g for g in list(rc["anchors"]) + list(rc["support"])
               + list(rc["amacrine"]) if f"det_{g}" not in cells.columns]

    if not anchor_cols or not support_cols:
        raise RuntimeError(
            "the RGC review needs raw-UMI detection columns (det_<GENE>) and "
            "none are present in cell_type_scores.csv.gz. Rerun "
            "rescore_joint_celltypes.py - its current version writes them - or "
            "set apply_rgc_review to False.")

    n_anchor = cells[anchor_cols].to_numpy(np.int16).sum(1)
    n_support = cells[support_cols].to_numpy(np.int16).sum(1)
    n_amacrine = cells[amacrine_cols].to_numpy(np.int16).sum(1) if amacrine_cols \
        else np.zeros(len(cells), np.int16)

    has_anchor = n_anchor >= 1
    has_support = n_support >= rc["min_support"]
    not_amacrine = n_amacrine <= rc["max_amacrine"]
    keeps = is_target.to_numpy() & has_anchor & has_support & not_amacrine

    new = lab.where(~is_target, rc["failed_label"])
    new = new.mask(pd.Series(keeps, index=cells.index), rc["kept_label"])

    t = int(is_target.sum())
    # why each reviewed cell failed, counted on the target cells only
    tgt = is_target.to_numpy()
    summary = pd.DataFrame([
        ("reviewed", t),
        ("kept as " + rc["kept_label"], int(keeps.sum())),
        ("-> " + rc["failed_label"], t - int(keeps.sum())),
        ("failed: no anchor detected", int((tgt & ~has_anchor).sum())),
        (f"failed: fewer than {rc['min_support']} of the combined set",
         int((tgt & has_anchor & ~has_support).sum())),
        (f"failed: {rc['max_amacrine'] + 1}+ amacrine genes",
         int((tgt & has_anchor & has_support & ~not_amacrine).sum())),
    ], columns=["outcome", "n_cells"]).set_index("outcome")
    summary["share_of_reviewed"] = (summary["n_cells"] / t) if t else np.nan

    # the per-cell record the handoff asks to preserve
    per_cell = pd.DataFrame({
        "sample": cells["sample"].astype(str),
        "original_label": lab,
        "revised_label": new,
        "source": "panel_score",
        "max_score": cells["max_score"].astype(float),
        "n_anchor": n_anchor,
        "n_combined": n_support,
        "n_amacrine": n_amacrine,
        "review": np.where(~tgt, "not_reviewed",
                           np.where(keeps, "kept", "unresolved")),
    }, index=cells.index)
    for c in cols(list(rc["anchors"]) + list(rc["support"]) + list(rc["amacrine"])):
        per_cell[c] = cells[c].to_numpy(np.uint8)
    per_cell = per_cell[tgt]

    return new, summary, per_cell, missing


def canonical_levels(old_levels, new_labels, cfg, counts=None):
    present = set(old_levels) | set(new_labels)
    if counts is not None and cfg.get("drop_empty_levels"):
        # a type the review emptied out would otherwise survive via old_levels
        # and show as a zero-height bar with a legend entry
        present = {t for t in present if counts.get(t, 0) > 0}
    order = [t for t in cfg["ct_order"] if t in present]
    extra = sorted(t for t in present if t not in order)
    if "Unknown" in order:                      # unknown always last
        order.remove("Unknown")
        return order + extra + ["Unknown"]
    return order + extra


def reorder_markers(m, levels):
    """Labels unchanged: keep the page's marker layer byte for byte and only
    permute the per (sample x type) aggregates into the new type order."""
    import base64
    old = m["types"]
    if set(old) != set(levels):
        raise RuntimeError("type set changed; recompute the marker layer instead")
    perm = [old.index(t) for t in levels]
    S, T, G = len(m["agg_n"]) // len(old), len(old), len(m["genes"])
    out = dict(m)
    out["types"] = list(levels)
    out["agg_n"] = np.asarray(m["agg_n"]).reshape(S, T)[:, perm].reshape(-1).tolist()
    for k in ("agg_mean", "agg_pct"):
        a = np.frombuffer(base64.b64decode(m[k]), np.uint8).reshape(S, T, G)
        out[k] = b64(a[:, perm, :].reshape(-1), np.uint8)
    return out


def patch_dataset(d, joint_dir, cfg):
    samples = d["samples"]
    cells, _ = load_cells(joint_dir, samples, cfg)
    if len(cells) != d["n_cells_total"]:
        raise RuntimeError(f"{joint_dir}: {len(cells):,} cells, page says "
                           f"{d['n_cells_total']:,}")
    keep_pos = stratified_positions(cells, cfg["max_cells"], cfg["seed"])
    if len(keep_pos) != d["n_cells"]:
        raise RuntimeError("subsample does not reproduce the page's drawn cells")

    old = d["cell_fields"]["predicted_cell_type"]
    old_codes = np.frombuffer(__import__("base64").b64decode(old["codes"]), np.uint16)
    stored = cells["predicted_cell_type"].astype(str).to_numpy()[keep_pos]
    if "ct_light" not in d and not (np.array(old["levels"])[old_codes] == stored).all():
        raise RuntimeError("drawn cells do not line up with joint_embedding.csv.gz")

    if cfg["apply_refinement"] and cfg.get("apply_photoreceptor_percell"):
        raise RuntimeError(
            "apply_refinement (the older cluster-level rod/cone rule) and "
            "apply_photoreceptor_percell are two different answers to the same "
            "question; switch one off.")

    if cfg["apply_refinement"]:
        new, max_score, summary = refine_photoreceptor_labels(cells, cfg)
    else:
        new = cells["predicted_cell_type"].astype(str)
        max_score, summary = cells["max_score"].astype(float), None
    cells = cells.assign(predicted_cell_type=new.values, max_score=max_score.values)

    # The precursor step runs on the per-cell calls and before the RGC review.
    # The two do not interact - one reads Photoreceptor_precursors, the other
    # Retinal_ganglion_cells - but this is the order the long-read branch used.
    pr = None
    if cfg.get("apply_photoreceptor_percell"):
        new, max_score, pr_summary, pr_cells = refine_photoreceptors_percell(cells, cfg)
        cells = cells.assign(predicted_cell_type=new.values,
                             max_score=max_score.values)
        pr = dict(summary=pr_summary, per_cell=pr_cells)

    # The RGC review runs after the photoreceptor stage and on its output, so
    # the two compose in one pass instead of fighting over the same column.
    rgc = None
    if cfg.get("apply_rgc_review"):
        new, rgc_summary, rgc_cells, rgc_missing = review_rgc_calls(cells, cfg)
        cells = cells.assign(predicted_cell_type=new.values)
        rgc = dict(summary=rgc_summary, per_cell=rgc_cells, missing=rgc_missing)

    # labels moved, so the marker layer cannot simply be permuted
    labels_changed = bool(cfg["apply_refinement"]) or pr is not None or (
        rgc is not None and int(rgc["summary"].loc["reviewed", "n_cells"]) > 0)

    counts = new.value_counts().to_dict()
    levels = canonical_levels(old["levels"], new.unique(), cfg, counts)
    li = {t: i for i, t in enumerate(levels)}

    # drawn cells
    codes = new.iloc[keep_pos].map(li).to_numpy(np.uint16)
    d["cell_fields"]["predicted_cell_type"] = dict(kind="categorical",
                                                   codes=b64(codes, np.uint16),
                                                   levels=levels)
    # per-sample dominant type
    dom = (cells.groupby("sample", observed=True)["predicted_cell_type"]
           .agg(lambda x: x.value_counts().index[0]))
    for f in d["factors"]:
        if f["key"] == "predicted_cell_type":
            f["levels"] = levels
    if "predicted_cell_type" in d["sample_values"]:
        d["sample_values"]["predicted_cell_type"] = [
            li.get(dom.get(s), 65535) for s in samples]
    for s in samples:
        if s in d["detail"] and s in dom.index:
            d["detail"][s]["dominant_cell_type"] = dom[s]

    # composition and heatmap aggregates, counted over every joint cell
    d["composition"] = composition_payload(cells, samples, levels)
    if labels_changed or not d.get("markers"):
        mk = marker_payload(joint_dir, cells, keep_pos, samples, levels,
                            max_marker_cells=cfg["max_marker_cells"],
                            seed=cfg["seed"])
    else:
        mk = reorder_markers(d["markers"], levels)
    if mk is not None:
        d["markers"] = mk

    colour = lambda pal, fb: [pal[cfg["ct_order"].index(t)]
                              if t in cfg["ct_order"] else fb for t in levels]
    d["ct_light"] = colour(cfg["ct_light"], cfg["fallback_light"])
    d["ct_dark"] = colour(cfg["ct_dark"], cfg["fallback_dark"])

    before = pd.Series(stored).value_counts()
    ann, notes = {}, []
    if summary is not None:
        n_changed = int(summary["cells_relabelled"].sum())
        ann.update(
            version=cfg["annotation_version"], cluster_key=cfg["cluster_key"],
            score_min=cfg["score_min"], dominance=cfg["dominance"],
            relabel_scope=cfg["relabel_scope"], cells_relabelled=n_changed,
            clusters_refined=[str(c) for c in
                              summary.index[summary.refined_label != summary.current_label]])
        notes.append(f"{cfg['annotation_version']} — precursor/progenitor "
                     f"{cfg['cluster_key'].replace('_', ' ')} clusters whose mean "
                     f"rod or cone score clears {cfg['score_min']:g} and "
                     f"outweighs the other {cfg['dominance']:g}× were relabelled "
                     f"Rods/Cones ({n_changed:,} cells).")
    if pr is not None:
        pc = cfg["photoreceptor_percell"]
        s = pr["summary"]["n_cells"]
        considered = int(s.loc["considered (per-cell precursor calls)"])
        nr = int(s.loc[f"-> {pc['rod_label']}"])
        nc = int(s.loc[f"-> {pc['cone_label']}"])
        ann["photoreceptor_percell"] = dict(
            version=pc["version"], considered=considered, to_rod=nr, to_cone=nc,
            stayed=considered - nr - nc, score_min=pc["score_min"],
            boost=pc["boost"])
        notes.append(
            f"{pc['version']} — precursor markers stay on in committed "
            f"photoreceptors, so a plain argmax over-calls precursors. Each of "
            f"the {considered:,} cells called {pc['source_label']} was "
            f"re-examined against its own rod and cone module scores, and "
            f"becomes a rod or cone when that score clears {pc['score_min']:g} "
            f"and beats the precursor score by {pc['boost']:g}×: "
            f"{nr:,} to rods, {nc:,} to cones, {considered - nr - nc:,} "
            f"unchanged. No other label is affected.")
    if rgc is not None:
        rc = cfg["rgc_review"]
        s = rgc["summary"]["n_cells"]
        reviewed = int(s.loc["reviewed"])
        kept = int(s.loc["kept as " + rc["kept_label"]])
        ann["rgc_review"] = dict(
            version=rc["version"], reviewed=reviewed, kept=kept,
            unresolved=reviewed - kept,
            anchors=[g for g in rc["anchors"] if g not in rgc["missing"]],
            support=[g for g in rc["support"] if g not in rgc["missing"]],
            amacrine=[g for g in rc["amacrine"] if g not in rgc["missing"]],
            panel_missing=rgc["missing"],
            min_support=rc["min_support"], max_amacrine=rc["max_amacrine"])
        notes.append(
            f"{rc['version']} — organoids make very few RGCs, so each of the "
            f"{reviewed:,} cells the marker panels called "
            f"{rc['target_label']} was rechecked on raw UMIs: it keeps an RGC "
            f"identity only with an anchor gene, {rc['min_support']}+ of the "
            f"combined RGC set, and at most {rc['max_amacrine']} amacrine gene. "
            f"{kept:,} passed and are shown as {rc['kept_label']}; the other "
            f"{reviewed - kept:,} are {rc['failed_label']}. Other cell types "
            f"are untouched."
            + (f" Not in this assay: {', '.join(rgc['missing'])}."
               if rgc["missing"] else ""))
    if not ann:
        d.pop("annotation", None)
    else:
        ann["note"] = "Labels: " + " ".join(notes)
        d["annotation"] = ann
    return summary, before, rgc, pr


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--html-in", default=None)
    p.add_argument("--html-out", default=None)
    p.add_argument("--page-template", default=None)
    p.add_argument("--score-min", type=float, default=None)
    p.add_argument("--dominance", type=float, default=None)
    p.add_argument("--scope", choices=["eligible_cells", "whole_cluster"], default=None)
    p.add_argument("--refine", action="store_true",
                   help="apply the rod/cone refinement (default: keep the "
                        "original labels, new palette and order only)")
    p.add_argument("--no-rgc-review", action="store_true",
                   help="leave the Retinal_ganglion_cells calls as the marker "
                        "panels made them")
    p.add_argument("--no-photoreceptor-step", action="store_true",
                   help="leave the Photoreceptor_precursors calls as the marker "
                        "panels made them")
    a = p.parse_args()
    cfg = dict(CONFIG)
    for k, v in (("html_in", a.html_in), ("html_out", a.html_out),
                 ("page_template", a.page_template),
                 ("score_min", a.score_min), ("dominance", a.dominance),
                 ("relabel_scope", a.scope),
                 ("apply_rgc_review", False if a.no_rgc_review else None),
                 ("apply_photoreceptor_percell",
                  False if a.no_photoreceptor_step else None),
                 ("apply_refinement", True if a.refine else None)):
        if v is not None:
            cfg[k] = v

    _, _, data = read_page(cfg["html_in"])
    if "ct_light" in next(iter(data["datasets"].values())):
        print("  note: input page is already refined; refining again from the "
              "joint tables (labels are recomputed from scratch, not stacked)")
    if (cfg["apply_refinement"] or cfg.get("apply_rgc_review")
            or cfg.get("apply_photoreceptor_percell")):
        os.makedirs(cfg["summary_dir"], exist_ok=True)
    for key, joint_dir in cfg["runs"].items():
        if key not in data["datasets"]:
            print(f"  {key}: not in the page, skipped")
            continue
        print(f"\n=== {key}  <- {joint_dir}")
        summary, before, rgc, pr = patch_dataset(data["datasets"][key], joint_dir, cfg)
        tag = key.replace("|", "_")
        if pr is not None:
            pr["summary"].to_csv(os.path.join(cfg["summary_dir"],
                                              f"photoreceptor_percell_{tag}.csv"))
            dst = os.path.join(cfg["summary_dir"],
                               f"photoreceptor_percell_cells_{tag}.csv.gz")
            pr["per_cell"].to_csv(dst, compression="gzip", float_format="%.5g")
            # both label columns per sample, so the change can be read by library
            bysample = (pr["per_cell"].groupby("sample")["label_refined"]
                        .value_counts().unstack(fill_value=0))
            bysample.to_csv(os.path.join(
                cfg["summary_dir"], f"photoreceptor_percell_by_sample_{tag}.csv"))
            print("  photoreceptor precursor step:")
            print(pr["summary"].to_string(
                formatters={"n_cells": lambda v: f"{v:,}",
                            "share_of_considered": lambda v: f"{v:6.1%}"}))
            print(f"    per-cell record: {dst}")
        if summary is not None:
            summary.to_csv(os.path.join(cfg["summary_dir"],
                                        f"cluster_refinement_{tag}.csv"))
            print(summary.to_string(float_format=lambda x: f"{x:.3f}"))
        if rgc is not None:
            rgc["summary"].to_csv(os.path.join(cfg["summary_dir"],
                                               f"rgc_review_{tag}.csv"))
            dst = os.path.join(cfg["summary_dir"], f"rgc_review_cells_{tag}.csv.gz")
            rgc["per_cell"].to_csv(dst, compression="gzip", float_format="%.5g")
            print("  RGC review:")
            print(rgc["summary"].to_string(
                formatters={"n_cells": lambda v: f"{v:,}",
                            "share_of_reviewed": lambda v: f"{v:6.1%}"}))
            if rgc["missing"]:
                print(f"    panel genes absent from this assay: "
                      f"{', '.join(rgc['missing'])}")
            print(f"    per-cell record: {dst}")
        comp = data["datasets"][key]["composition"]
        tot = np.array(comp["counts"]).sum(0)
        print("  composition:")
        for t, n in zip(comp["types"], tot):
            print(f"    {t:26s} {n:8,d}  {100*n/tot.sum():5.1f}%")
    write_page(cfg["html_out"], cfg["page_template"], data)
    print(f"\nwrote {cfg['html_out']}")


if __name__ == "__main__":
    main()
