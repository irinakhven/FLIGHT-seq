#!/usr/bin/env python3
"""Extended Data Fig. 6f. Screen cassette exons and draw the seven cell-type comparisons.

The default fig3f screen is shared with Fig. 3f. The optional ed6f_printed
setting preserves the earlier sensitivity analysis. Use --help for inputs.
"""
import argparse
import os
import sys
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs

HERE = Path(__file__).resolve().parent
DATA = Path(os.environ.get("FLIGHTSEQ_DATA", HERE.parents[1] / "data"))

# ----------------------------------------------------------------------------------------------- CONFIG
CONFIG = {
    "atlas_results": None,
    "data": DATA,
    "out_dir": Path("results/ED6f"),
    "rules": "fig3f",
    "plot_only": False,
    "types": ["Progenitors", "Precursors", "Rod_photoreceptors", "Cone_photoreceptors", "Amacrine_cells",
              "Horizontal_cells", "Muller_glia"],
    "min_umis": 20, "min_pairs": 4, "min_abs_dpsi": 0.2, "min_same_sign": 0.8, "min_batches": 3,
    "rule_sets": {
        "ed6f_printed": {"min_other_types": 1, "min_cells_group": 20},
        "fig3f": {"min_other_types": 3, "min_cells_group": 0},
    },
    "png_dpi": 300,
}

RC = {  # figure style used for the whole ED6
    "axes.labelsize": 8.0, "axes.linewidth": 0.6, "axes.spines.right": False, "axes.spines.top": False,
    "axes.titlelocation": "left", "axes.titlesize": 8.0, "font.family": ["sans-serif"], "font.size": 8.0,
    "legend.fontsize": 7.0, "legend.frameon": False, "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": "standard", "savefig.dpi": 400.0, "xtick.labelsize": 7.0, "xtick.major.size": 3.0,
    "xtick.major.width": 0.6, "ytick.labelsize": 7.0, "ytick.major.size": 3.0, "ytick.major.width": 0.6,
}
MM = 1 / 25.4
LAB = {"Progenitors": "Prog.", "Precursors": "PP", "Rod_photoreceptors": "Rods", "Cone_photoreceptors": "Cones",
       "Amacrine_cells": "AC", "Horizontal_cells": "HC", "Muller_glia": "MG"}
UP, DN, META = "#c0392b", "#2c7fb8", "#6b6b6b"


# ----------------------------------------------------------------------------------------------- screen
def from_atlas(root):
    """Rebuild the two SE count matrices using the retained all19 chains."""
    import h5py
    from scipy import sparse
    from anndata.io import read_elem
    sys.path.insert(0, str(HERE.parent / "all19_atlas"))
    from flight_atlas.events import pseudobulk

    atlas = root / "atlases/all19/all19_final_atlas.h5ad"
    with h5py.File(atlas) as f:
        obs = read_elem(f["obs"])
        var = read_elem(f["var"])
    obs["library_is_independent_of_bd180c"] = obs.independent_library
    groups, bulk = pseudobulk(atlas, obs, len(var))
    groups = groups.reset_index()
    events = pd.read_csv(root / "figure3/panel_data/cassette_screen.tsv.gz", sep="\t")
    if not events.event_id.is_unique or not events.event_id.str.startswith("SE|").all():
        raise ValueError("Expected a unique set of SE event identifiers")
    events["event_type"] = "SE"
    events["coordinates"] = events.event_id.str.rsplit("|", n=4).str[-4:].str.join(",")
    matrices = []
    for arm in ("inclusion", "exclusion"):
        members = events[arm + "_chains"].str.split(",").explode()
        ids = var.index.get_indexer(members)
        if (ids < 0).any():
            raise ValueError(f"Unknown {arm} chains in event catalogue")
        sources = members.map(var.source.astype(str))
        events[arm + "_sources"] = sources.groupby(level=0).agg(lambda s: ",".join(sorted(set(s))))
        membership = sparse.csr_matrix(
            (np.ones(len(ids), dtype=np.int64), (ids, members.index)),
            shape=(len(var), len(events)),
        )
        matrices.append((bulk @ membership).tocsc())
    return events, groups, matrices[0], matrices[1]


def load(cfg):
    """Accept the compact reviewer data or the four native atlas result files."""
    if cfg["atlas_results"] is None:
        return from_atlas(Path(cfg["data"]))
    from scipy import sparse
    R = Path(cfg["atlas_results"])
    events = pd.read_csv(R / "events.tsv.gz", sep="\t")
    groups = pd.read_csv(R / "pseudobulk_groups.tsv", sep="\t")
    assert (groups.group_id.to_numpy() == np.arange(len(groups))).all()   # rows of the UMI matrices = group_id
    INC = sparse.load_npz(R / "inclusion_umi.npz").tocsc(); EXC = sparse.load_npz(R / "exclusion_umi.npz").tocsc()
    if INC.shape != EXC.shape or INC.shape != (len(groups), len(events)):
        raise ValueError("Group and event tables must match the two UMI matrices")
    return events, groups, INC, EXC


def screen(events, groups, INC, EXC, cfg, min_other_types, min_cells_group):
    TYPES = cfg["types"]
    se_cols = np.flatnonzero(events.event_type.eq("SE"))
    g = groups[groups.library_is_independent_of_bd180c & groups.analysis_cell_type.isin(TYPES) & (groups.n_cells >= min_cells_group)]
    libs = pd.Index(sorted(g["sample"].unique()))
    inc = INC[g.group_id.to_numpy()][:, se_cols].toarray().astype(np.float32)
    tot = inc + EXC[g.group_id.to_numpy()][:, se_cols].toarray()
    psi = np.divide(inc, tot, out=np.full(inc.shape, np.nan, np.float32), where=tot >= cfg["min_umis"])
    T = np.full((len(libs), len(TYPES), len(se_cols)), np.nan, np.float32)          # library x type x exon
    T[libs.get_indexer(g["sample"]), pd.Index(TYPES).get_indexer(g.analysis_cell_type)] = psi
    batch = g.drop_duplicates("sample").set_index("sample").loc[libs, "batch"].to_numpy()
    meas = np.isfinite(T); tsum = np.nansum(T, 1); tcnt = meas.sum(1)
    rows = []
    for i, lab in enumerate(TYPES):
        tgt = T[:, i]; n_o = tcnt - meas[:, i]
        oth = np.divide(tsum - np.nan_to_num(tgt), n_o, out=np.full_like(tgt, np.nan), where=n_o >= min_other_types)
        d = tgt - oth; pr = np.isfinite(d); npair = pr.sum(0)
        sup = np.flatnonzero(npair >= cfg["min_pairs"])
        eff = np.nanmedian(d[:, sup], 0)
        same = ((d[:, sup] * np.sign(eff)) > 0).sum(0) / npair[sup]
        nb = np.sum([pr[batch == b][:, sup].any(0) for b in np.unique(batch)], 0)
        k = (np.abs(eff) >= cfg["min_abs_dpsi"]) & (same >= cfg["min_same_sign"]) & (nb >= cfg["min_batches"])
        for j, e, s, b, n in zip(sup[k], eff[k], same[k], nb[k], npair[sup][k]):
            rows.append(dict(target=lab, event_id=events.event_id.iloc[se_cols[j]], gene=events.gene.iloc[se_cols[j]],
                             dpsi=float(e), same_sign=float(s), batches=int(b), paired=int(n)))
    S = pd.DataFrame(rows)
    return S.join(events.set_index("event_id")[["coordinates", "inclusion_sources", "exclusion_sources"]], on="event_id")


def bar_counts(S, cfg):
    T7 = cfg["types"]
    return pd.DataFrame({"lower": S[S.dpsi < 0].target.value_counts().reindex(T7).fillna(0).astype(int),
                         "higher": S[S.dpsi > 0].target.value_counts().reindex(T7).fillna(0).astype(int)})


def exon_intervals(hits):
    """Count central exon intervals independently of the two outer splice sites."""
    ids = hits.event_id.drop_duplicates().reset_index(drop=True)
    # event_models records (left_end, middle_start, middle_end, right_start).
    parts = ids.str.rsplit("|", n=6, expand=True)
    intervals = pd.DataFrame({
        "chrom": parts[1], "strand": parts[2], "start_0based": parts[4].astype(int),
        "end_exclusive": parts[5].astype(int), "event_id": ids,
    })
    return intervals.groupby(["chrom", "strand", "start_0based", "end_exclusive"], as_index=False).agg(
        n_events=("event_id", "size"), event_ids=("event_id", lambda x: ";".join(sorted(x)))
    )


# ----------------------------------------------------------------------------------------------- drawing
def canvas():
    """The ED6 page (183 x 247 mm) and the grid cell panel f sat in."""
    fig = plt.figure(figsize=(183 * MM, 247 * MM))
    G = gs.GridSpec(4, 12, figure=fig, height_ratios=[46, 30, 92, 28], hspace=0.42, wspace=1.3,
                    left=0.06, right=0.985, top=0.975, bottom=0.025)
    sub = G[2, :].subgridspec(2, 12, height_ratios=[1, 1], hspace=0.55, wspace=1.3)
    return fig, sub[1, 9:12]


def draw_panel_f(fig, slot, S, cfg, letter="f"):
    ax = fig.add_subplot(slot)
    T7 = cfg["types"]; bc = bar_counts(S, cfg); up, dn = bc.higher, bc.lower
    yy = np.arange(len(T7))[::-1]
    ax.barh(yy, up.values, color=UP, height=0.7, lw=0); ax.barh(yy, -dn.values, color=DN, height=0.7, lw=0)
    for y_, u_, d_ in zip(yy, up.values, dn.values):
        ax.text(u_ + 10, y_, f"{int(u_)}", va="center", fontsize=7); ax.text(-d_ - 10, y_, f"{int(d_)}", va="center", ha="right", fontsize=7)
    ax.axvline(0, color="k", lw=0.6); ax.set_yticks(yy); ax.set_yticklabels([LAB[c] for c in T7]); ax.tick_params(axis="y", length=0)
    ax.set_xlim(-620, 420); ax.set_xticks([-400, 0, 400]); ax.set_xticklabels(["400", "0", "400"])
    ax.set_xlabel("Cassette exons")
    ax.set_title(f"{S.event_id.nunique()} cell-type-specific exons", loc="left", x=-0.3)
    y0, y1 = ax.get_ylim(); ax.set_ylim(y0, y1 + 1.2)
    ax.text(-30, y1 + 0.55, "lower", color=DN, ha="right", va="center", fontsize=7)
    ax.text(30, y1 + 0.55, "higher", color=UP, ha="left", va="center", fontsize=7)
    if letter:
        ax.text(-0.42, 1.0, letter, transform=ax.transAxes, fontweight="bold", fontsize=plt.rcParams["font.size"] + 1, va="bottom", ha="left")
    return ax


# ----------------------------------------------------------------------------------------------- main
def main(cfg=CONFIG):
    out = Path(cfg["out_dir"]); out.mkdir(parents=True, exist_ok=True)
    if cfg["plot_only"] and cfg["rules"] != "fig3f":
        raise ValueError("The included hit table covers the release screen only.")
    if not cfg["plot_only"]:
        inputs = load(cfg)
    res, summ = {}, {}
    rules = cfg["rules"]
    names = ("fig3f", "ed6f_printed") if rules == "both" else (rules,)
    for name in names:
        rs = cfg["rule_sets"][name]
        if cfg["plot_only"]:
            S = pd.read_csv(HERE / "cassette_exon_hits_fig3f.csv.gz", float_precision="round_trip")
        else:
            S = screen(*inputs, cfg, **rs)
        res[name] = S
        S.to_csv(out / f"cassette_exon_hits_{name}.csv", index=False)
        bc = bar_counts(S, cfg); bc.to_csv(out / f"panel_f_counts_{name}.csv")
        intervals = exon_intervals(S)
        shared = intervals[intervals.n_events > 1]
        shared.to_csv(out / f"shared_exon_intervals_{name}.tsv", sep="\t", index=False)
        summ[name] = dict(rules=rs, unique_events=int(S.event_id.nunique()),
                          distinct_exon_intervals=len(intervals), shared_intervals=len(shared),
                          event_x_target_hits=len(S), per_target=bc.to_dict("index"))
    if rules == "both":
        a, b = res["ed6f_printed"], res["fig3f"]
        ka, kb = set(zip(a.target, a.event_id)), set(zip(b.target, b.event_id))
        summ["overlap"] = dict(hits_in_both=len(ka & kb), only_ed6f_printed=len(ka - kb), only_fig3f=len(kb - ka))
    plt.rcParams.update(RC)
    for name in names:
        fig, slot = canvas(); ax = draw_panel_f(fig, slot, res[name], cfg)
        fig.canvas.draw(); bb = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.dpi_scale_trans.inverted()).padded(0.04)
        fig.savefig(out / f"EDFig6f_cassette_exons_{name}.pdf", bbox_inches=bb)
        fig.savefig(out / f"EDFig6f_cassette_exons_{name}.png", bbox_inches=bb, dpi=cfg["png_dpi"]); plt.close(fig)
    (out / "summary_panel_f.json").write_text(json.dumps(summ, indent=1) + "\n")
    print(json.dumps(summ, indent=1))
    return res


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Recompute and draw the ED6f cassette-exon screen.")
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--data", type=Path, default=DATA, help="Reviewer package root (default FLIGHTSEQ_DATA)")
    inputs.add_argument("--plot-only", action="store_true", help="Draw the release panel from the included hit table")
    inputs.add_argument("--atlas-results", type=Path, help="Native all19 event tables and UMI matrices")
    parser.add_argument("--out", type=Path, default=CONFIG["out_dir"], help="Output directory")
    parser.add_argument("--rules", choices=["fig3f", "ed6f_printed", "both"], default=CONFIG["rules"],
                        help="fig3f is the release screen. ed6f_printed is the earlier comparison.")
    args = parser.parse_args()
    if args.plot_only and args.rules != "fig3f":
        parser.error("--plot-only uses the release screen. Omit --rules or use --rules fig3f.")
    main(dict(CONFIG, data=args.data, atlas_results=args.atlas_results, out_dir=args.out,
              rules=args.rules, plot_only=args.plot_only))
