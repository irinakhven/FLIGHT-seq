#!/usr/bin/env python3
"""
junction_novelty_summary.py
===========================

Why do longer reads not give more complete GENCODE chain matches? Junction-level
answer from data that already exist: each library's own flightcollapse 0.6.3 run
writes a table of every junction seen in its molecules (<sample>.junctions.tsv.gz:
reads, molecules, GENCODE annotation, motif, short-read support, keep/reject) and a
QC json (spliced molecules, reads with a rejected junction). Combined with the
chain cubes of read_catalogue_compare_scan.py.

Per library
  k             junction occurrences per spliced molecule (sum n_reads / spliced)
  p_*           share of junction occurrences that are NOT in GENCODE, split into
                short-read supported | canonical, >= min_mols molecules, no short reads |
                canonical, < min_mols | non-/semi-canonical (no short reads)
  recurrence    share of non-GENCODE junction occurrences whose junction is also seen
                in >= 1 "reference" FLIGHT-seq library (CONFIG reference_runs; the
                library itself excluded)
  obs_novel     share of spliced reads with >= 1 junction absent from GENCODE v49
                (chain scan, 5-bp snapping)
  p_eff         per-junction rate that explains obs_novel given k:
                obs = 1 - (1 - p_eff)^k
  decomposition for each focus library: reference reads-with-novel-junction rate ->
                + more junctions per read (k_lib, p_ref) -> + per-junction rate (observed)

Outputs (OUTDIR/): junction_novelty_by_library.tsv, junction_novelty_by_exons.tsv,
                   fig_junction_novelty.{png,pdf,svg}

CONFIG-driven, no argparse:  python junction_novelty_summary.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import read_ambiguity_scan as _RAS
import read_catalogue_compare_scan as _RCC
import fig_protocol_comparison_v2 as F


# =============================================================================
BASE = f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity"
CONFIG = {
    "native_fc": _RCC.CONFIG["native_fc"],          # sample -> (gtf, models.tsv); dir holds junctions/qc
    "catcmp_results": f"{BASE}/results_catalogue_v2",
    "outdir": f"{BASE}/summary_junction_novelty",
    "focus_run": "PB601",                           # the batch being explained
    "reference_runs": ["", "PB457", "PB556", "PB562", "PB573"],   # earlier FLIGHT-seq runs
    "exclude": [],                                  # libraries to leave out (nuclei are dropped anyway)
    "min_mols": 5,
    "batch_colors": {"FLIGHT-seq": "#2a78d6", "FLIGHT-seq PB601": "#00a888", "10x": "#eb6834"},
    "display_names": F.CONFIG["display_names"],
    "font": F.CONFIG["font"],
    "dpi": 300,
}
# =============================================================================

INK, INK2, MUTED, GRID, AXIS, SURF = F.INK, F.INK2, F.MUTED, F.GRID, F.AXIS, F.SURF
JCLS = [
    ("p_sr",          "short-read supported",                 "#184f95"),
    ("p_canon_rep",   "canonical, reproducible (no short reads)", "#6da7ec"),
    ("p_canon_low",   "canonical, < 5 molecules",            "#eda100"),
    ("p_noncanon",    "non-canonical",                        "#55544f"),
]
EXON_BINS = ["2", "3-5", "6-10", "11+"]


def junction_paths(sample, cfg):
    gtf = cfg["native_fc"].get(sample, (None,))[0]
    if not gtf:
        return None, None
    stem = gtf[:-4]
    return stem + ".junctions.tsv.gz", stem + ".qc.json"


def batch_of(meta, cfg):
    g = meta["group"]
    if g == "FLIGHT-seq" and meta.get("run", "") == cfg["focus_run"]:
        return f"FLIGHT-seq {cfg['focus_run']}"
    return g


# ----------------------------------------------------------------------------
def load(cfg):
    roster = [m for m in _RAS.CONFIG["samples"] if m["material"] == "cells"
              and m["sample"] not in cfg["exclude"]]
    tables, rows = {}, []
    for m in roster:
        s = m["sample"]
        jp, qp = junction_paths(s, cfg)
        if not jp or not Path(jp).exists():
            print(f"  [skip] {s}: no junction table")
            continue
        q = json.load(open(qp))["read_accounting"]
        d = pd.read_csv(jp, sep="\t", usecols=[
            "contig", "strand", "donor", "acceptor", "n_reads", "n_mols", "annotated",
            "motif_class", "sr_found", "keep", "intron_len"])
        w, J, S = d.n_reads, d.n_reads.sum(), q["spliced"]
        nov = ~d.annotated
        canon = d.motif_class.eq("canonical")
        sr = d.sr_found.astype(bool)
        r = {"sample": s, "group": m["group"], "run": m.get("run", ""), "batch": batch_of(m, cfg),
             "spliced": S, "k": J / S, "p_novel": w[nov].sum() / J,
             "p_sr": w[nov & sr].sum() / J,
             "p_canon_rep": w[nov & ~sr & canon & (d.n_mols >= cfg["min_mols"])].sum() / J,
             "p_canon_low": w[nov & ~sr & canon & (d.n_mols < cfg["min_mols"])].sum() / J,
             "p_noncanon": w[nov & ~sr & ~canon].sum() / J,
             "reads_with_rejected_junction": q["reads_with_rejected_junction"] / S}
        dn = d[nov]
        tables[s] = (dn.contig + ":" + dn.strand + ":" + dn.donor.astype(str) + "-"
                     + dn.acceptor.astype(str)).values, dn.n_reads.values
        rows.append(r)
    D = pd.DataFrame(rows)
    # recurrence in reference FLIGHT-seq libraries
    ref = [s for s in D["sample"] if D.set_index("sample").loc[s, "group"] == "FLIGHT-seq"
           and D.set_index("sample").loc[s, "run"] in cfg["reference_runs"]]
    cnt = Counter()
    for s in ref:
        cnt.update(set(tables[s][0]))
    rec = {}
    for s, (keys, w) in tables.items():
        own = 1 if s in ref else 0
        seen = np.fromiter((cnt[k] - own > 0 for k in keys), bool, len(keys))
        rec[s] = w[seen].sum() / w.sum() if w.sum() else np.nan
    D["recurrence_in_reference"] = D["sample"].map(rec)
    # chain-scan observations
    bye = []
    for i, s in D["sample"].items():
        p = Path(cfg["catcmp_results"]) / s
        c = pd.read_csv(p / f"{s}.catcmp_chain_cube.tsv.gz", sep="\t", dtype=str,
                        keep_default_na=False)
        n = c.n_reads.astype(int)
        D.loc[i, "obs_novel"] = n[c.junc_gencode == "novel"].sum() / n.sum()
        D.loc[i, "obs_not_in_gencode"] = n[c.chains_gencode == "0"].sum() / n.sum()
        a = pd.read_csv(p / f"{s}.catcmp_accounting.tsv", sep="\t").set_index("key")["count"]
        D.loc[i, "read_len_mean"] = a["len_sum_query"] / a["admitted"]
        for eb in EXON_BINS:
            mm = c.read_exons == eb
            t = n[mm].sum()
            bye.append({"sample": s, "batch": D.loc[i, "batch"], "read_exons": eb,
                        "share_of_spliced": t / n.sum(),
                        "frac_novel_junction": n[mm & (c.junc_gencode == "novel")].sum() / t
                        if t else np.nan})
    D["p_eff"] = 1 - (1 - D.obs_novel) ** (1 / D.k)
    refD = D[D["sample"].isin(ref)]
    p_ref, k_ref = refD.p_eff.median(), refD.k.median()
    obs_ref = refD.obs_novel.median()
    D["pred_from_k_only"] = 1 - (1 - p_ref) ** D.k
    D["excess_vs_ref"] = D.obs_novel - obs_ref
    D["excess_from_k"] = D.pred_from_k_only - obs_ref
    D["excess_from_rate"] = D.obs_novel - D.pred_from_k_only
    return D, pd.DataFrame(bye), dict(p_ref=p_ref, k_ref=k_ref, obs_ref=obs_ref, ref=ref)


# ----------------------------------------------------------------------------
def name(s, cfg):
    return cfg["display_names"].get(s, s)


def panel_k(ax, D, cfg):
    for b, col in cfg["batch_colors"].items():
        d = D[D.batch == b]
        ax.scatter(d.read_len_mean / 1000, d.k, s=34, color=col, edgecolor=SURF, linewidth=1.2,
                   zorder=3, label=f"{b} (n={len(d)})")
    ax.grid(color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.set_xlabel("mean read length (kb)", fontsize=8)
    ax.set_ylabel("junctions per spliced molecule", fontsize=8)
    ax.set_title("Longer reads cross more junctions", loc="left", fontsize=9, color=INK, pad=6)
    ax.legend(frameon=False, fontsize=6.8, loc="upper left", labelcolor=INK2, handletextpad=.2)


def panel_classes(ax, D, cfg):
    order = []
    for b in cfg["batch_colors"]:
        order += list(D[D.batch == b].sort_values("read_len_mean", ascending=False)["sample"])
    y, ypos = 0.0, {}
    prev = None
    for s in order:
        b = D.set_index("sample").loc[s, "batch"]
        if prev is not None and b != prev:
            y -= .6
        ypos[s] = y
        y -= 1
        prev = b
    C = D.set_index("sample")
    for s, yy in ypos.items():
        x = 0.0
        for k, _, col in JCLS:
            w = C.loc[s, k]
            ax.add_patch(plt.Rectangle((x, yy - .34), max(w - .00005, 0), .68, fc=col, ec="none"))
            x += w
        ax.text(x + .0004, yy, f"{x:.1%}", va="center", fontsize=6.3, color=INK2)
    ax.set_yticks(list(ypos.values()))
    ax.set_yticklabels([name(s, cfg) for s in ypos], fontsize=6.8, color=INK2)
    ax.set_ylim(min(ypos.values()) - .7, max(ypos.values()) + .7)
    ax.set_xlim(0, C.loc[list(ypos), "p_novel"].max() * 1.25)
    F.pct(ax, "x", .01)
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", color=GRID, lw=.6)
    ax.set_axisbelow(True)
    ax.set_xlabel("junction occurrences not in GENCODE", fontsize=8)
    ax.set_title("Per junction, PB601 is close to the\nearlier runs", loc="left", fontsize=9,
                 color=INK, pad=6)
    # batch brackets
    for b, col in cfg["batch_colors"].items():
        yy = [ypos[s] for s in ypos if C.loc[s, "batch"] == b]
        if not yy:
            continue
        ax.plot([-.36, -.36], [min(yy) - .35, max(yy) + .35], transform=ax.get_yaxis_transform(),
                color=col, lw=3, solid_capstyle="round", clip_on=False)
    h = [plt.Rectangle((0, 0), 1, 1, fc=c, ec="none") for _, _, c in JCLS]
    ax.legend(h, [l.replace("< 5", f"< {cfg['min_mols']}") for _, l, _ in JCLS], frameon=False,
              fontsize=6.6, loc="upper left", bbox_to_anchor=(-.05, -.07), labelcolor=INK2,
              handlelength=1, handleheight=1)


def panel_model(ax, D, info, cfg):
    kk = np.linspace(D.k.min() * .95, D.k.max() * 1.03, 50)
    ax.plot(kk, 1 - (1 - info["p_ref"]) ** kk, color=MUTED, lw=1.4, ls=(0, (3, 2)), zorder=2)
    ax.text(.98, .03, f"dashed: per-junction rate of the\nearlier FLIGHT-seq runs "
            f"({info['p_ref']:.2%})", transform=ax.transAxes, fontsize=6.5, color=MUTED,
            ha="right", va="bottom")
    for b, col in cfg["batch_colors"].items():
        d = D[D.batch == b]
        ax.scatter(d.k, d.obs_novel, s=34, color=col, edgecolor=SURF, linewidth=1.2, zorder=3)
        if b.endswith(cfg["focus_run"]):
            for _, r in d.iterrows():
                ax.annotate(name(r["sample"], cfg), (r.k, r.obs_novel), xytext=(4, 2),
                            textcoords="offset points", fontsize=6, color=MUTED)
    F.pct(ax, "y")
    ax.grid(color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.set_xlabel("junctions per spliced molecule", fontsize=8)
    ax.set_ylabel("spliced reads with >= 1\njunction not in GENCODE", fontsize=8)
    ax.set_title("More junctions explain most of it", loc="left", fontsize=9, color=INK, pad=6)


def panel_decomp(ax, D, info, cfg):
    d = D[D.batch == f"FLIGHT-seq {cfg['focus_run']}"].sort_values("obs_novel")
    y = np.arange(len(d))
    ax.barh(y, d.excess_from_k, height=.62, color="#6da7ec", ec="none",
            label="more junctions per read")
    ax.barh(y, d.excess_from_rate, left=d.excess_from_k.clip(lower=0), height=.62,
            color="#eda100", ec="none", label="higher per-junction rate")
    for yy, (_, r) in zip(y, d.iterrows()):
        ax.text(max(r.excess_vs_ref, r.excess_from_k, 0) + .001, yy,
                f"{r.excess_vs_ref * 100:+.1f} pts", va="center", fontsize=6.5, color=INK2)
    ax.set_yticks(y)
    ax.set_yticklabels([name(s, cfg) for s in d["sample"]], fontsize=7, color=INK2)
    ax.axvline(0, color=AXIS, lw=.8)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v * 100:+.0f}"))
    ax.set_xlim(min(0, d.excess_from_rate.min()) - .002, d.excess_vs_ref.max() * 1.45)
    ax.grid(axis="x", color=GRID, lw=.6)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(f"points above the earlier runs ({info['obs_ref']:.1%})", fontsize=8)
    ax.set_title(f"{cfg['focus_run']}: excess reads with a\nnon-GENCODE junction", loc="left",
                 fontsize=9, color=INK, pad=6)
    ax.legend(frameon=False, fontsize=6.6, loc="upper left", bbox_to_anchor=(-.05, -.16),
              labelcolor=INK2, handlelength=1)


def panel_exons(ax, E, cfg):
    x = np.arange(len(EXON_BINS))
    for b, col in cfg["batch_colors"].items():
        d = E[E.batch == b]
        if d.empty:
            continue
        m = d.groupby("read_exons").frac_novel_junction.median().reindex(EXON_BINS)
        sh = d.groupby("read_exons").share_of_spliced.median().reindex(EXON_BINS)
        ax.plot(x, m, color=col, lw=2, zorder=3)
        ax.scatter(x, m, s=18 + 160 * sh, color=col, edgecolor=SURF, linewidth=1, zorder=4)
    ax.set_xticks(x)
    ax.set_xticklabels(EXON_BINS)
    F.pct(ax, "y")
    ax.grid(axis="y", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.set_xlabel("exons in the read", fontsize=8)
    ax.set_ylabel("reads with >= 1 junction\nnot in GENCODE", fontsize=8)
    ax.set_title("At matched exon count\n(dot size = share of reads)", loc="left", fontsize=9,
                 color=INK, pad=6)


def panel_recurrence(ax, D, cfg):
    rng = np.random.default_rng(1)
    for i, (b, col) in enumerate(cfg["batch_colors"].items()):
        d = D[D.batch == b].recurrence_in_reference
        ax.scatter(i + rng.uniform(-.12, .12, len(d)), d, s=22, color=col, alpha=.8,
                   edgecolor="none", zorder=3)
        if len(d):
            ax.plot([i - .2, i + .2], [d.median()] * 2, color=col, lw=2.4, zorder=4)
            ax.text(i + .24, d.median(), f"{d.median():.0%}", va="center", fontsize=6.8, color=INK)
    ax.set_xticks(range(len(cfg["batch_colors"])))
    ax.set_xticklabels([b.replace("FLIGHT-seq ", "FLIGHT-seq\n") for b in cfg["batch_colors"]],
                       fontsize=7)
    ax.set_xlim(-.5, len(cfg["batch_colors"]) - .4)
    F.pct(ax, "y")
    ax.set_ylim(.5, 1)
    ax.grid(axis="y", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.set_ylabel("non-GENCODE junction occurrences\nalso seen in earlier FLIGHT-seq", fontsize=8)
    ax.set_title("The new junctions recur\nacross libraries", loc="left", fontsize=9, color=INK,
                 pad=6)


def figure(D, E, info, cfg, prefix):
    F.style(cfg)
    fig = plt.figure(figsize=(13, 8.6))
    gs = fig.add_gridspec(2, 4, width_ratios=[1.15, 1, 1, 1], height_ratios=[1, 1],
                          hspace=.55, wspace=.55)
    axB = fig.add_subplot(gs[:, 0])
    axA, axC, axD = fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2]), fig.add_subplot(gs[0, 3])
    axE, axF = fig.add_subplot(gs[1, 1]), fig.add_subplot(gs[1, 2])
    axG = fig.add_subplot(gs[1, 3])
    panel_classes(axB, D, cfg)
    panel_k(axA, D, cfg)
    panel_model(axC, D, info, cfg)
    panel_decomp(axD, D, info, cfg)
    panel_exons(axE, E, cfg)
    panel_recurrence(axF, D, cfg)
    axG.axis("off")
    nf = D[D.batch == f"FLIGHT-seq {cfg['focus_run']}"]
    txt = (f"Earlier FLIGHT-seq runs (median)\n"
           f"  {info['k_ref']:.1f} junctions / spliced molecule\n"
           f"  {info['p_ref']:.2%} per-junction rate (fitted)\n"
           f"  {info['obs_ref']:.1%} reads with a non-GENCODE junction\n\n"
           f"{cfg['focus_run']} FLIGHT-seq (median)\n"
           f"  {nf.k.median():.1f} junctions / spliced molecule\n"
           f"  {nf.p_eff.median():.2%} per-junction rate\n"
           f"  {nf.obs_novel.median():.1%} reads with a non-GENCODE junction\n"
           f"  {nf.excess_from_k.median() * 100:+.1f} pts from more junctions\n"
           f"  {nf.excess_from_rate.median() * 100:+.1f} pts from the per-junction rate")
    axG.text(0, 1, txt, va="top", fontsize=7.4, color=INK2, family="monospace",
             transform=axG.transAxes)
    for ax, lab, dx in ((axB, "a", -.62), (axA, "b", -.3), (axC, "c", -.3), (axD, "d", -.35),
                        (axE, "e", -.3), (axF, "f", -.3)):
        ax.text(dx, 1.06, lab, transform=ax.transAxes, fontsize=13, fontweight="bold",
                color=INK, va="bottom")
    fig.text(.01, -.035,
             "Junction tables of each library's own flightcollapse 0.6.3 run (annotation GENCODE v44; "
             "short-read support = the STAR junction set used to guide alignment). Reads with a "
             "non-GENCODE junction from the chain scan (GENCODE v49, 5-bp snapping). Cell libraries"
             + (f"; {', '.join(cfg['exclude'])} excluded." if cfg["exclude"] else "."), fontsize=6.5, color=MUTED)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{prefix}.{ext}", dpi=cfg["dpi"], bbox_inches="tight")
    plt.close(fig)


def main():
    cfg = CONFIG
    out = Path(cfg["outdir"])
    out.mkdir(parents=True, exist_ok=True)
    D, E, info = load(cfg)
    D.to_csv(out / "junction_novelty_by_library.tsv", sep="\t", index=False, float_format="%.5f")
    E.to_csv(out / "junction_novelty_by_exons.tsv", sep="\t", index=False, float_format="%.5f")
    figure(D, E, info, cfg, out / "fig_junction_novelty")
    with pd.option_context("display.width", 230, "display.max_columns", 30,
                           "display.float_format", "{:.4f}".format):
        print(D.sort_values(["batch", "read_len_mean"])[
            ["sample", "batch", "read_len_mean", "k", "p_novel", "p_sr", "p_canon_rep",
             "p_canon_low", "p_noncanon", "recurrence_in_reference", "obs_novel", "p_eff",
             "excess_from_k", "excess_from_rate", "reads_with_rejected_junction"]].to_string(index=False))
        print(f"\nreference: {info}")
    print(f"\n  {out}/fig_junction_novelty.png/.pdf/.svg + junction_novelty_*.tsv")


if __name__ == "__main__":
    main()
