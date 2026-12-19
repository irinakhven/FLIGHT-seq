#!/usr/bin/env python3
"""Create the six-layer assignment comparison notebook from the maintained base notebook."""

from __future__ import annotations

import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
BASE = HERE / "assignment_mode_atlas_comparison.ipynb"
OUT = HERE / "assignment_mode_structural_rescue_comparison.ipynb"


def source(cell: dict) -> str:
    return "".join(cell["source"])


def set_source(cell: dict, text: str) -> None:
    cell["source"] = text.splitlines(keepends=True)


def find_cell(nb: dict, needle: str, kind: str | None = None) -> dict:
    matches = [c for c in nb["cells"]
               if (kind is None or c["cell_type"] == kind) and needle in source(c)]
    if len(matches) != 1:
        raise RuntimeError(f"expected one notebook cell containing {needle!r}, found {len(matches)}")
    return matches[0]


if not BASE.is_file():
    raise SystemExit(f"base notebook is missing: {BASE}")
nb = json.loads(BASE.read_text())

set_source(nb["cells"][0], """# Assignment strategy comparison — GENCODE and hybrid splice-chain atlases

This is the extended, six-layer version of `assignment_mode_atlas_comparison.ipynb`. It preserves
the original notebook and compares the same **31,583 atlas cells** across:

1. **GENCODE + bestmatch**
2. **GENCODE strict FSM**
3. **Hybrid-chain + bestmatch**
4. **Hybrid-chain strict FSM**
5. **Hybrid-chain FSM + 5′-truncated suffix ISM**
6. **Hybrid-chain FSM + ISM + 3′-truncated/internal contiguous-chain rescue**

The last two modes recover only splice-chain-compatible partial molecules. NIC, NNC, mono-in-exon,
exonic-overlap and historical bestmatch rescue remain disabled in those matrices. All hybrid displays
use gene-aware catalogue names such as `ARR3|ENST00000307959.9`, `ARR3|NIC_1`, and `ARR3|NNC_1`, while
stable `SC_*` chain IDs remain the internal feature keys.
""")

config = find_cell(nb, "VARIANTS = {", "code")
s = source(config)
s = s.replace('OUT = FC_DIR / "assignment_mode_comparison"',
              'OUT = FC_DIR / "assignment_mode_structural_rescue_comparison"')
anchor = """}
PAIRS = [("gencode_bestmatch", "gencode_strict"), ("hybrid_bestmatch", "hybrid_strict")]
"""
replacement = """}
VARIANTS.update({
    "hybrid_fsm_ism": {
        "label": "Hybrid chain FSM + 5′ ISM", "catalogue": "joint splice chains",
        "mode": "fsm+ism",
        "matrix_dir": ROOT / "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism" / "matrix_atlas_cells",
        "prefix": "organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_joint_atlas_cells",
        "report": ROOT / "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism" / "matrix" / "organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_joint_assignment_report.tsv",
    },
    "hybrid_fsm_ism_partial": {
        "label": "Hybrid chain FSM + ISM + partial rescue", "catalogue": "joint splice chains",
        "mode": "fsm+ism+3p/internal",
        "matrix_dir": ROOT / "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial" / "matrix_atlas_cells",
        "prefix": "organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint_atlas_cells",
        "report": ROOT / "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial" / "matrix" / "organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint_assignment_report.tsv",
    },
})
PAIRS = [
    ("gencode_bestmatch", "gencode_strict"),
    ("hybrid_bestmatch", "hybrid_strict"),
    ("hybrid_bestmatch", "hybrid_fsm_ism"),
    ("hybrid_bestmatch", "hybrid_fsm_ism_partial"),
]
HYBRID_LADDER = ["hybrid_strict", "hybrid_fsm_ism", "hybrid_fsm_ism_partial", "hybrid_bestmatch"]
"""
if anchor not in s:
    raise RuntimeError("base VARIANTS/PAIRS block changed")
set_source(config, s.replace(anchor, replacement))

preflight = find_cell(nb, "Strict comparison inputs are not complete", "code")
set_source(preflight, source(preflight).replace(
    "Strict comparison inputs are not complete. Run:",
    "One or more assignment-comparison inputs are not complete. Missing artifacts:"))

load = find_cell(nb, "cmp.LAYER_COLORS.update", "code")
s = source(load).replace(
    '"hybrid_bestmatch": "#1baf7a", "hybrid_strict": "#8bd8bc",',
    '"hybrid_bestmatch": "#d95f5f", "hybrid_strict": "#355f8d",\n'
    '    "hybrid_fsm_ism": "#6c5ce7", "hybrid_fsm_ism_partial": "#e69f00",')
set_source(load, s)

accounting = find_cell(nb, 'metrics = ["admitted"', "code")
s = source(accounting).replace(
    'metrics = ["admitted", "assigned", "splice_match", "best_match", "fsm_exact", "monoexon", "unassigned", "molecules"]',
    'metrics = ["admitted", "assigned", "splice_match", "best_match", "fsm_exact", "ism_suffix", "monoexon", "fb_3p_trunc", "fb_internal", "unassigned", "molecules"]')
set_source(accounting, s)

umi = find_cell(nb, "pair_rows = []", "code")
set_source(umi, """FEAT = cmp.feature_summary(gene_ad, ATL)
display(FEAT.round(3))
FEAT.to_csv(TAB / "feature_summary.tsv", sep="\\t")

def counts(a):
    X = a.layers["counts"] if "counts" in a.layers else a.X
    return X.tocsr() if sparse.issparse(X) else sparse.csr_matrix(X)

pair_rows = []
fig, axes = plt.subplots(1, len(PAIRS), figsize=(5 * len(PAIRS), 4), constrained_layout=True)
for ax, (baseline, target) in zip(np.atleast_1d(axes), PAIRS):
    xb, xt = counts(ATL[baseline]), counts(ATL[target])
    ub, ut = np.asarray(xb.sum(1)).ravel(), np.asarray(xt.sum(1)).ravel()
    common = ATL[baseline].var_names.intersection(ATL[target].var_names)
    comparison = f"{baseline}_to_{target}"
    pair_rows.append({
        "comparison": comparison, "catalogue": VARIANTS[baseline]["catalogue"],
        "baseline": baseline, "target": target,
        "baseline_isoforms": ATL[baseline].n_vars, "target_isoforms": ATL[target].n_vars,
        "common_isoforms": len(common), "baseline_umis": int(ub.sum()), "target_umis": int(ut.sum()),
        "target_share_of_baseline_umis": float(ut.sum() / max(ub.sum(), 1)),
        "median_cell_target_share": float(np.median(ut / np.maximum(ub, 1))),
    })
    ax.hexbin(np.log1p(ub), np.log1p(ut), gridsize=55, mincnt=1, bins="log", cmap="viridis")
    lim = max(ax.get_xlim()[1], ax.get_ylim()[1]); ax.plot([0, lim], [0, lim], "--", color="#555", lw=1)
    ax.set(xlabel=f"log1p UMIs: {VARIANTS[baseline]['label']}",
           ylabel=f"log1p UMIs: {VARIANTS[target]['label']}",
           title=f"{VARIANTS[baseline]['label']} → {VARIANTS[target]['label']}")
PAIR_SUMMARY = pd.DataFrame(pair_rows).set_index("comparison")
display(PAIR_SUMMARY.round(3)); PAIR_SUMMARY.to_csv(TAB / "assignment_pair_umi_summary.tsv", sep="\\t")
save(fig, "per_cell_umis_assignment_pairs"); plt.show()
""")

retention = find_cell(nb, "DEPTH_RETENTION = {}", "code")
prefix = source(retention).split("# Where signal is lost:", 1)[0]
set_source(retention, prefix + """# Per-cell UMI recovery relative to each pair's baseline.
DEPTH_RETENTION = {}
for baseline, target in PAIRS:
    ub = np.asarray(counts(ATL[baseline]).sum(1)).ravel()
    ut = np.asarray(counts(ATL[target]).sum(1)).ravel()
    frac = ut / np.maximum(ub, 1)
    d = pd.DataFrame({"sample": gene_ad.obs["sample"].astype(str).to_numpy(),
                      "cell_type": gene_ad.obs["cell_type"].astype(str).to_numpy(),
                      "target_share": frac})
    by_sample = d.groupby("sample")["target_share"].agg(["median", "mean", "std", "count"])
    by_celltype = d.groupby("cell_type")["target_share"].agg(["median", "mean", "std", "count"])
    DEPTH_RETENTION[(baseline, target)] = {"sample": by_sample, "cell_type": by_celltype}
    by_sample.to_csv(TAB / f"umi_share_by_sample_{target}_vs_{baseline}.tsv", sep="\\t")
    by_celltype.to_csv(TAB / f"umi_share_by_celltype_{target}_vs_{baseline}.tsv", sep="\\t")
    print(f"{VARIANTS[target]['label']} / {VARIANTS[baseline]['label']} UMI share by sample")
    display(by_sample.round(3))
""")

marker_md = find_cell(nb, "## 11 · Isoform-cluster markers", "markdown")
set_source(marker_md, source(marker_md).replace(
    "## 11 · Isoform-cluster markers and strict retention",
    "## 11 · Isoform-cluster markers and assignment-mode retention").replace(
    "whether a\nmarker remains a marker under strict assignment",
    "whether a marker remains a marker under each stricter or structurally rescued assignment mode"))

verdict = find_cell(nb, "# Strict-minus-bestmatch deltas", "code")
s = source(verdict)
before, rest = s.split("# Strict-minus-bestmatch deltas.", 1)
_, after = rest.split("labels = gene_ad.obs", 1)
delta = """# Pairwise target-minus-baseline deltas. Desired directions are explicit;
# this remains a diagnostic table rather than a composite score.
desired = {
    "knn_celltype_purity": "higher", "knn_sample_entropy": "higher",
    "celltype_silhouette": "higher", "sample_silhouette": "lower",
    "max_abs_pc_depth_spearman": "lower", "ari_celltype": "higher",
    "sample_driven_clusters": "lower",
}
delta_rows = []
for baseline, target in PAIRS:
    comparison = f"{baseline}_to_{target}"
    for metric, direction in desired.items():
        b, t = float(VERDICT.at[baseline, metric]), float(VERDICT.at[target, metric])
        change = t - b
        delta_rows.append({"comparison": comparison, "catalogue": VARIANTS[baseline]["catalogue"],
                           "baseline": baseline, "target": target, "metric": metric,
                           "baseline_value": b, "target_value": t, "target_minus_baseline": change,
                           "desired": direction,
                           "favors_target": change > 0 if direction == "higher" else change < 0})
PAIR_DELTA = pd.DataFrame(delta_rows).set_index(["comparison", "metric"])
display(PAIR_DELTA.round(4)); PAIR_DELTA.to_csv(TAB / "paired_assignment_deltas.tsv", sep="\\t")
print("Favorable diagnostics by comparison (descriptive, not a formal composite score):")
display(PAIR_DELTA.groupby(level=0)["favors_target"].agg(["sum", "count"]))

labels = gene_ad.obs"""
set_source(verdict, before + delta + after)

OUT.write_text(json.dumps(nb, indent=1))
print(OUT)
