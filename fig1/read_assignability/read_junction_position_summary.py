#!/usr/bin/env python3
"""
read_junction_position_summary.py
=================================

Tables + figure for read_junction_position_scan.py: where in the read do the
junctions that are missing from GENCODE sit, and what do they look like, per batch
(earlier FLIGHT-seq runs, PB601 FLIGHT-seq, 10x).

Rates are per junction occurrence: (junctions not in GENCODE) / (all junctions)
inside each bin, per library; lines = median over the libraries of a batch.

Panels
  a  by junction number from the read's 5' end (1 = 5'-most junction)
  b  by junction number from the read's 3' end
  c  by exonic distance from the read's 5' end
  d  5'-most junctions only, by the length of the read's first (5') exon block
  e  by sequencing errors within +/- err_window bp of the junction
  f  by read identity
  g  what the non-GENCODE junctions are (short-read support x motif), share of all junctions
  h  reads with >= 1 non-GENCODE junction by number of junctions in the read
     (solid: any; dashed: excluding the reads whose only novel junction is terminal)

Outputs (OUTDIR/): jpos_rates.tsv, jpos_read_rates.tsv, jpos_composition.tsv,
                   jpos_standardized.tsv (batch rates standardized to the earlier-run mix),
                   fig_junction_position.{png,pdf,svg}

CONFIG-driven, no argparse:  python read_junction_position_summary.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import read_ambiguity_scan as _RAS
import fig_protocol_comparison_v2 as F


# =============================================================================
BASE = f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity"
CONFIG = {
    "results": f"{BASE}/results_jpos_v2",
    "outdir": f"{BASE}/summary_jpos_v2",
    "focus_run": "PB601",
    "exclude": [],
    "batch_colors": {"FLIGHT-seq": "#2a78d6", "FLIGHT-seq PB601": "#00a888", "10x": "#eb6834"},
    "min_junctions_per_bin": 2000,      # library x bin cells with fewer are dropped
    "font": F.CONFIG["font"],
    "dpi": 300,
}
# =============================================================================

INK, INK2, MUTED, GRID, AXIS, SURF = F.INK, F.INK2, F.MUTED, F.GRID, F.AXIS, F.SURF
ORDERS = {
    "idx5": ["1", "2", "3", "4-5", "6-10", "11+"],
    "idx3": ["1", "2", "3", "4-5", "6-10", "11+"],
    "dist5": ["<100", "100-300", "300-1k", "1-2k", "2k+"],
    "flank5": ["<=30", "31-100", ">100"],
    "local_err": ["0", "1", "2-3", "4+"],
    "ident": ["<97", "97-98", "98-99", "99-99.5", ">=99.5"],
    "n_junc": ["1", "2", "3-5", "6-10", "11-15", "16+"],
}
COMP = [("yes", "GT-AG", "short reads, GT-AG", "#184f95"),
        ("yes", "other_motifs", "short reads, other motif", "#6da7ec"),
        ("no", "GT-AG", "no short reads, GT-AG", "#eda100"),
        ("no", "other_motifs", "no short reads, other motif", "#55544f")]


def batch_of(m, cfg):
    if m["group"] == "FLIGHT-seq" and m.get("run", "") == cfg["focus_run"]:
        return f"FLIGHT-seq {cfg['focus_run']}"
    return m["group"]


def load(cfg):
    J, R = [], []
    for m in _RAS.CONFIG["samples"]:
        s = m["sample"]
        if m["material"] != "cells" or s in cfg["exclude"]:
            continue
        p = Path(cfg["results"]) / s
        jp, rp = p / f"{s}.jpos_junction_cube.tsv.gz", p / f"{s}.jpos_read_cube.tsv.gz"
        if not jp.exists():
            print(f"  [skip] {s}: no results")
            continue
        b = batch_of(m, cfg)
        J.append(pd.read_csv(jp, sep="\t", dtype=str, keep_default_na=False)
                 .assign(sample=s, batch=b))
        R.append(pd.read_csv(rp, sep="\t", dtype=str, keep_default_na=False)
                 .assign(sample=s, batch=b))
    J, R = pd.concat(J, ignore_index=True), pd.concat(R, ignore_index=True)
    J["n"], R["n"] = J.n.astype(int), R.n.astype(int)
    J["novel_g"] = J.st_gencode != "known"
    return J, R


def rates(J, col, cfg, mask=None):
    d = J if mask is None else J[mask]
    g = d.groupby(["batch", "sample", col])
    tot = g.n.sum()
    nov = d[d.novel_g].groupby(["batch", "sample", col]).n.sum().reindex(tot.index, fill_value=0)
    out = pd.DataFrame({"n_junctions": tot, "rate_novel": nov / tot}).reset_index()
    out = out[out.n_junctions >= cfg["min_junctions_per_bin"]]
    return out.rename(columns={col: "bin"}).assign(stratifier=col)


def read_rates(R, cfg):
    g = R.groupby(["batch", "sample", "n_junc"])
    tot = g.n.sum()
    any_ = R[R.nov_gencode != "0"].groupby(["batch", "sample", "n_junc"]).n.sum()
    # novel but NOT only at the read ends: 2+ novel, or one novel that is not terminal
    inner = R[((R.nov_gencode != "0") & (R.nov_terminal == "0"))
              | R.nov_gencode.isin(["2", "3+"])].groupby(["batch", "sample", "n_junc"]).n.sum()
    out = pd.DataFrame({"n_reads": tot,
                        "any_novel": any_.reindex(tot.index, fill_value=0) / tot,
                        "novel_not_only_terminal": inner.reindex(tot.index, fill_value=0) / tot})
    return out.reset_index()


def composition(J):
    tot = J.groupby(["batch", "sample"]).n.sum()
    d = J[J.novel_g].assign(m=lambda x: np.where(x.motif == "GT-AG", "GT-AG", "other_motifs"))
    c = d.groupby(["batch", "sample", "sr", "m"]).n.sum().unstack(["sr", "m"], fill_value=0)
    return c.div(tot, axis=0)


def standardized(J, cfg, ref="FLIGHT-seq",
                 strata_sets=(("term",), ("idx5", "idx3"), ("idx5", "idx3", "ident", "local_err"),
                              ("idx5", "idx3", "ident", "local_err", "read_len3"))):
    """Per-junction non-GENCODE rate of each batch, crude and directly standardized to the
    reference batch's mix of junction position / read identity / local errors / read length
    (pooled over the batch's libraries)."""
    J = J.assign(term=np.where((J.idx5 == "1") | (J.idx3 == "1"), "terminal", "internal"))
    rows = []
    for cols in strata_sets:
        cols = list(cols)
        t = J.groupby(["batch"] + cols).n.sum()
        nv = J[J.novel_g].groupby(["batch"] + cols).n.sum().reindex(t.index, fill_value=0)
        r = (nv / t).unstack(0)
        w = (t / t.groupby(level=0).transform("sum")).unstack(0).fillna(0)
        for b in r.columns:
            rows.append({"strata": "+".join(cols), "batch": b,
                         "crude_rate": float((r[b].fillna(0) * w[b]).sum()),
                         "standardized_rate": float((r[b].fillna(r[ref]) * w[ref]).sum())})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
def line_panel(ax, df, order, cfg, xlabel, title, ycol="rate_novel", ylabel=None):
    x = np.arange(len(order))
    for b, col in cfg["batch_colors"].items():
        d = df[df.batch == b]
        if d.empty:
            continue
        piv = d.pivot_table(index="bin", columns="sample", values=ycol).reindex(order)
        for s in piv.columns:
            ax.plot(x, piv[s], color=col, lw=.6, alpha=.25)
        m = piv.median(axis=1)
        ax.plot(x, m, color=col, lw=2.2, zorder=3)
        ax.scatter(x, m, s=20, color=col, edgecolor=SURF, linewidth=1, zorder=4)
    ax.set_xticks(x)
    ax.set_xticklabels(order, fontsize=7, rotation=30 if len(max(order, key=len)) > 4 else 0)
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=1))
    ax.grid(axis="y", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.set_xlabel(xlabel, fontsize=8)
    ax.set_ylabel(ylabel or "junctions not in GENCODE", fontsize=8)
    ax.set_title(title, loc="left", fontsize=9, color=INK, pad=6)


def comp_panel(ax, C, cfg):
    med = C.groupby(level="batch").median()
    y = np.arange(len(cfg["batch_colors"]))
    for yy, b in zip(y, cfg["batch_colors"]):
        if b not in med.index:
            continue
        x = 0.0
        for sr, m, _, col in COMP:
            w = med.loc[b].get((sr, m), 0.0)
            ax.barh(yy, w, left=x, height=.6, color=col, ec="none")
            x += w
        ax.text(x + .0005, yy, f"{x:.2%}", va="center", fontsize=6.8, color=INK2)
    ax.set_yticks(y)
    ax.set_yticklabels([b.replace(" PB", "\nPB") for b in cfg["batch_colors"]], fontsize=7.5)
    ax.invert_yaxis()
    F.pct(ax, "x", .01)
    ax.grid(axis="x", color=GRID, lw=.6)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("share of all junctions (median library)", fontsize=8)
    ax.set_title("What the non-GENCODE junctions are", loc="left", fontsize=9, color=INK, pad=6)
    h = [plt.Rectangle((0, 0), 1, 1, fc=c, ec="none") for *_, c in COMP]
    ax.legend(h, [l for _, _, l, _ in COMP], frameon=False, fontsize=6.5, loc="upper left",
              bbox_to_anchor=(-.02, -.22), labelcolor=INK2, handlelength=1, ncol=2)


def figure(J, R, cfg, prefix):
    F.style(cfg)
    fig, axs = plt.subplots(2, 4, figsize=(14, 7.6))
    plt.subplots_adjust(hspace=.62, wspace=.45)
    a = axs.ravel()
    line_panel(a[0], rates(J, "idx5", cfg), ORDERS["idx5"], cfg,
               "junction number from the read's 5' end", "By position from the 5' end")
    line_panel(a[1], rates(J, "idx3", cfg), ORDERS["idx3"], cfg,
               "junction number from the read's 3' end", "By position from the 3' end")
    line_panel(a[2], rates(J, "dist5", cfg), ORDERS["dist5"], cfg,
               "exonic bp from the read's 5' end", "By distance from the 5' end")
    line_panel(a[3], rates(J, "flank5", cfg, mask=J.idx5 == "1"), ORDERS["flank5"], cfg,
               "length of the read's first exon block (bp)", "5'-most junction:\nshort first exon?")
    line_panel(a[4], rates(J, "local_err", cfg), ORDERS["local_err"], cfg,
               "errors within +/- 20 bp of the junction", "Next to sequencing errors?")
    line_panel(a[5], rates(J, "ident", cfg), ORDERS["ident"], cfg,
               "read identity (%)", "By read identity")
    comp_panel(a[6], composition(J), cfg)
    rr = read_rates(R, cfg)
    x = np.arange(len(ORDERS["n_junc"]))
    for b, col in cfg["batch_colors"].items():
        d = rr[rr.batch == b]
        if d.empty:
            continue
        for ycol, ls in (("any_novel", "-"), ("novel_not_only_terminal", (0, (3, 2)))):
            m = d.pivot_table(index="n_junc", columns="sample", values=ycol) \
                 .reindex(ORDERS["n_junc"]).median(axis=1)
            a[7].plot(x, m, color=col, lw=2, ls=ls)
    a[7].set_xticks(x)
    a[7].set_xticklabels(ORDERS["n_junc"], fontsize=7)
    F.pct(a[7], "y")
    a[7].grid(axis="y", color=GRID, lw=.7)
    a[7].set_axisbelow(True)
    a[7].set_xlabel("junctions in the read", fontsize=8)
    a[7].set_ylabel("reads with >= 1 junction\nnot in GENCODE", fontsize=8)
    a[7].set_title("Per read (dashed: novel junction\nnot only at a read end)", loc="left",
                   fontsize=9, color=INK, pad=6)
    hb = [Line2D([], [], color=c, lw=2, label=b) for b, c in cfg["batch_colors"].items()]
    a[0].legend(handles=hb, frameon=False, fontsize=7, loc="upper right", labelcolor=INK2)
    for ax, lab in zip(a, "abcdefgh"):
        ax.text(-.28, 1.1, lab, transform=ax.transAxes, fontsize=13, fontweight="bold",
                color=INK, va="bottom")
    fig.text(.01, -.02, "Junctions after 5-bp snapping to GENCODE v49 sites. Thin lines = "
             "libraries, bold = median of the batch. Short reads = the STAR junction set "
             "the alignments were guided with. Cell libraries"
             + (f"; {', '.join(cfg['exclude'])} excluded." if cfg["exclude"] else "."), fontsize=6.5, color=MUTED)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{prefix}.{ext}", dpi=cfg["dpi"], bbox_inches="tight")
    plt.close(fig)


def main():
    cfg = CONFIG
    out = Path(cfg["outdir"])
    out.mkdir(parents=True, exist_ok=True)
    J, R = load(cfg)
    pd.concat([rates(J, c, cfg) for c in ("idx5", "idx3", "dist5", "flank5", "flank3",
                                          "local_err", "ident", "intron", "motif", "sr",
                                          "dist_site", "read_len3")]) \
        .to_csv(out / "jpos_rates.tsv", sep="\t", index=False, float_format="%.5f")
    read_rates(R, cfg).to_csv(out / "jpos_read_rates.tsv", sep="\t", index=False,
                              float_format="%.5f")
    C = composition(J)
    C.columns = [f"sr_{a}|{b}" for a, b in C.columns]
    C.reset_index().to_csv(out / "jpos_composition.tsv", sep="\t", index=False,
                           float_format="%.5f")
    figure(J, R, cfg, out / "fig_junction_position")
    st = standardized(J, cfg)
    st.to_csv(out / "jpos_standardized.tsv", sep="\t", index=False, float_format="%.5f")
    with pd.option_context("display.width", 220, "display.float_format", "{:.4f}".format):
        for c in ("idx5", "dist5", "local_err", "ident"):
            print(f"\n== GENCODE-novel junction rate by {c} (batch median) ==")
            print(rates(J, c, cfg).pivot_table(index="batch", columns="bin", values="rate_novel",
                                               aggfunc="median")
                  .reindex(columns=ORDERS[c]).to_string())
        print("\n== per-junction rate, crude vs standardized to the FLIGHT-seq reference mix ==")
        print(st.pivot_table(index="strata", columns="batch",
                             values=["crude_rate", "standardized_rate"]).to_string())
    print(f"\n  {out}/fig_junction_position.png/.pdf/.svg + jpos_*.tsv")


if __name__ == "__main__":
    main()
