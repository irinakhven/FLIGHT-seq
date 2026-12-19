#!/usr/bin/env python3
"""
read_catalogue_compare_summary.py
=================================

Tables + supplementary figure for read_catalogue_compare_scan.py: the same
libraries scored against GENCODE v49, the pooled flightcollapse catalogue (19
FLIGHT-seq libraries) and the hybrid catalogue (GENCODE + flightcollapse, the
catalogue behind the hybrid chain matrix).

Read categories (share of ALL admitted reads, per catalogue; chain-unit level =
models with identical intron chains count once, as in the chain matrix):
  complete      read's splice chain is in the catalogue (one chain unit)
  trunc1        chain absent, contained in exactly ONE longer catalogue chain
  trunc2        chain absent, contained in 2+ catalogue chains (ambiguous)
  novel_junc    not in catalogue, >= 1 junction absent from the catalogue
  new_comb      not in catalogue, all junctions known (new combination)
  mono_exon / mono_ig / mono_intr   single-exon reads in an exon / intergenic / intronic
  one_unit      complete + trunc1 = reads that map to exactly one chain unit
  model_unique  exact chain shared by exactly ONE transcript model (model level; for
                GENCODE this is the main figure's hero metric)

Supplementary figure
  a  composition per library for the three catalogues (rows ranked by read length
     within protocol; nuclei separate; ° = library not used to build the pooled
     catalogue)
  b  reads whose exact chain is supplied by flightcollapse only, by category
  c  one chain unit vs read length: GENCODE (open) -> hybrid (filled), cell libraries
  d  one chain unit per protocol and catalogue (cell libraries)

Outputs (OUTDIR/)
  catcmp_composition.tsv   long: sample x catalogue x category (+ read length, group)
  catcmp_rescue.tsv        hybrid rescues by flightcollapse category and GENCODE status
  catcmp_by_length.tsv     one_unit / complete by read-length bin, per catalogue
  catcmp_group_summary.tsv protocol medians per catalogue
  fig_catalogue_comparison_supp.{png,pdf,svg}

CONFIG-driven, no argparse:  python read_catalogue_compare_summary.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import gzip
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
    # "pooled": results of read_catalogue_compare_scan.py with fc_source "pooled"
    # "native": results with fc_source "native" (each library vs its own flightcollapse run)
    "catalogue_mode": "pooled",
    "native": {"results": f"{BASE}/results_catalogue_native_v2",
               "outdir": f"{BASE}/summary_catalogue_native_v2",
               "fc_title": "Own flightcollapse run\n(native, per library)",
               "hybrid_title": "GENCODE + own\nflightcollapse run"},
    "results": f"{BASE}/results_catalogue_v2",
    "outdir": f"{BASE}/summary_catalogue_v2",
    "catalogue_samples": _RCC.CONFIG["catalogue_samples"],
    "views": [("gencode", "GENCODE v49"),
              ("fc", "Pooled flightcollapse\n(19 FLIGHT-seq libraries)"),
              ("hybrid", "Hybrid: GENCODE +\nflightcollapse")],
    "cell_groups": ["FLIGHT-seq", "10x"],
    "blocks": [("FLIGHT-seq", ["FLIGHT-seq"]), ("10x", ["10x"]),
               ("nuclei", ["FLIGHT-seq nuclei", "10x nuclei"])],
    "sort_longest_first": True,
    "show_run": False,
    "bracket_x": -.74,
    "display_names": F.CONFIG["display_names"],
    "group_colors": F.CONFIG["group_colors"],
    "group_labels": F.CONFIG["group_labels"],
    "font": F.CONFIG["font"],
    "min_reads_per_bin": 2000,          # by-length panel: skip sparse library x bin cells
    "dpi": 300,
}
# =============================================================================

INK, INK2, MUTED, GRID, AXIS, SURF = F.INK, F.INK2, F.MUTED, F.GRID, F.AXIS, F.SURF
CATS = [
    ("complete",   "Complete chain in catalogue (1 chain unit)",  "#184f95"),
    ("trunc1",     "Truncated · inside 1 catalogue chain",         "#6da7ec"),
    ("trunc2",     "Truncated · inside 2+ chains (ambiguous)",     "#eda100"),
    ("novel_junc", "Not in catalogue · novel junction",            "#1baf7a"),
    ("new_comb",   "Not in catalogue · known junctions, new combination", "#0b6e4a"),
    ("mono_exon",  "Single-exon · within an exon",                 "#d3d1c9"),
    ("mono_ig",    "Single-exon · intergenic",                     "#97958c"),
    ("mono_intr",  "Single-exon · intronic",                       "#55544f"),
]
RESCUE = [
    ("NIC",   "NIC (known sites, new combination)", "#00b894"),
    ("NNC",   "NNC (novel splice site)",            "#6a4ce2"),
    ("IR",    "intron retention",                   "#ee7fac"),
    ("alt5",  "alternative 5' exon",                "#f2a600"),
    ("other", "other",                              "#97958c"),
]
LEN_BINS = ["<500", "500-1k", "1-1.5k", "1.5-2k", "2-3k", "3k+"]
IN_EXON = ("mono_model", "3p_exon", "other_exon")


def rescue_group(c):
    if c in ("NIC", "NNC", "IR"):
        return c
    if str(c).startswith("end5"):
        return "alt5"
    return "other"


# ----------------------------------------------------------------------------
# data
# ----------------------------------------------------------------------------
def read_cube(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False).assign(
        n_reads=lambda d: d.n_reads.astype(int))


def load(cfg):
    roster = {s["sample"]: s for s in _RAS.CONFIG["samples"]}
    rows, rescue, bylen = [], [], []
    for s, meta in roster.items():
        d = Path(cfg["results"]) / s
        cp, mp_, ap = (d / f"{s}.catcmp_chain_cube.tsv.gz", d / f"{s}.catcmp_mono_cube.tsv.gz",
                       d / f"{s}.catcmp_accounting.tsv")
        if not (cp.exists() and mp_.exists() and ap.exists()):
            print(f"  [skip] {s}: no catalogue-comparison results")
            continue
        ch, mo = read_cube(cp), read_cube(mp_)
        acc = pd.read_csv(ap, sep="\t").set_index("key")["count"]
        adm = float(acc.get("admitted", 0))
        if adm == 0:
            continue
        L = float(acc.get("len_sum_query", np.nan)) / adm
        base = {"sample": s, "group": meta["group"], "run": meta.get("run", ""),
                "material": meta.get("material", "cells"), "admitted": int(adm),
                "read_len_mean": L, "in_catalogue": s in set(cfg["catalogue_samples"])}
        for v, _ in cfg["views"]:
            ex, chn, jn = ch[f"exact_{v}"], ch[f"chains_{v}"], ch[f"junc_{v}"]
            n = ch.n_reads
            r = dict(base, catalogue=v)
            r["complete"] = n[ex != "0"].sum() / adm
            r["trunc1"] = n[(ex == "0") & (chn == "1")].sum() / adm
            r["trunc2"] = n[(ex == "0") & ~chn.isin(["0", "1"])].sum() / adm
            r["novel_junc"] = n[(chn == "0") & (jn == "novel")].sum() / adm
            r["new_comb"] = n[(chn == "0") & (jn == "known")].sum() / adm
            loc = mo[f"loc_{v}"]
            r["mono_exon"] = mo.n_reads[loc.isin(IN_EXON)].sum() / adm
            r["mono_ig"] = mo.n_reads[loc == "intergenic"].sum() / adm
            r["mono_intr"] = mo.n_reads[loc == "intronic"].sum() / adm
            r["one_unit"] = r["complete"] + r["trunc1"]
            r["model_unique"] = n[ex == "1"].sum() / adm
            rows.append(r)
            for lb in LEN_BINS:
                m = ch.read_len == lb
                tot = n[m].sum()
                bylen.append(dict(sample=s, group=meta["group"], catalogue=v, read_len=lb,
                                  n_spliced=int(tot),
                                  complete=n[m & (ex != "0")].sum() / tot if tot else np.nan,
                                  one_unit=n[m & ((ex != "0") | (chn == "1"))].sum() / tot
                                  if tot else np.nan))
        # rescues: exact chain in hybrid only through flightcollapse
        resc = ch[(ch.exact_gencode == "0") & (ch.exact_hybrid != "0")]
        gstat = np.where(resc.chains_gencode != "0", "truncated in GENCODE",
                         np.where(resc.junc_gencode == "novel", "novel junction in GENCODE",
                                  "new combination in GENCODE"))
        t = (resc.assign(rgroup=resc.rescue_cat.map(rescue_group), gencode_status=gstat)
             .groupby(["rgroup", "rescue_cat", "gencode_status"]).n_reads.sum().reset_index())
        t["frac_of_admitted"] = t.n_reads / adm
        t.insert(0, "group", meta["group"])
        t.insert(0, "sample", s)
        rescue.append(t)
    comp = pd.DataFrame(rows)
    return (comp, pd.concat(rescue, ignore_index=True) if rescue else pd.DataFrame(),
            pd.DataFrame(bylen))


# ----------------------------------------------------------------------------
# drawing
# ----------------------------------------------------------------------------
def ordered_blocks(lib, cfg):
    out = []
    for label, groups in cfg["blocks"]:
        d = lib[lib.group.isin(groups)].sort_values(
            "read_len_mean", ascending=not cfg["sort_longest_first"], na_position="last")
        if len(d):
            out.append((label, list(d["sample"])))
    return out


def ylayout(blocks):
    ypos, y = {}, 0.0
    for _, samples in blocks:
        for s in samples:
            ypos[s] = y
            y -= 1
        y -= .7
    return ypos


def lib_label(r, cfg):
    name = cfg["display_names"].get(r["sample"], r["sample"])
    if r["group"].endswith("nuclei"):
        name += f" ({r['group'].replace(' nuclei', '')})"
    if not r["in_catalogue"]:
        name += " °"
    return f"{name}  {r['read_len_mean'] / 1000:.2f} kb"


def panel_composition(ax, C, ypos, title, show_labels, lib, cfg, blocks):
    h, sep = .68, .0025
    for s, yy in ypos.items():
        r = C.loc[s]
        x = 0.0
        for k, _, col in CATS:
            w = r[k]
            if w - sep > 0:
                ax.add_patch(plt.Rectangle((x, yy - h / 2), w - sep, h, fc=col, ec="none"))
            x += w
        if r["complete"] >= .12:
            ax.text(r["complete"] / 2, yy, f"{r['complete']:.0%}", ha="center", va="center",
                    fontsize=6.8, color="white", fontweight="bold")
    ax.set_ylim(min(ypos.values()) - .7, max(ypos.values()) + .7)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, .5, 1])
    ax.set_xticklabels(["0", "50", "100"])
    ax.spines["left"].set_visible(False)
    ax.set_yticks(list(ypos.values()))
    L = lib.set_index("sample")
    if show_labels:
        ax.set_yticklabels([lib_label(dict(L.loc[s], sample=s), cfg) for s in ypos],
                           fontsize=7, color=INK2)
        for g, samples in blocks:
            yy = [ypos[s] for s in samples]
            bx = cfg["bracket_x"]
            col = cfg["group_colors"].get(g, MUTED) if g in cfg["group_colors"] else MUTED
            ax.plot([bx, bx], [min(yy) - .35, max(yy) + .35], transform=ax.get_yaxis_transform(),
                    color=col, lw=3, solid_capstyle="round", clip_on=False)
            ax.annotate(cfg["group_labels"].get(g, g).replace("\n", " "),
                        xy=(bx - .03, (max(yy) + min(yy)) / 2), xycoords=("axes fraction", "data"),
                        ha="right", va="center", fontsize=8, color=INK, fontweight="bold",
                        rotation=90 if len(samples) >= 2 else 0)
    else:
        ax.set_yticklabels([])
    cells = C[C.group.isin(cfg["cell_groups"])]
    med = cells.groupby("group")["complete"].median()
    sub = " · ".join(f"{g} {med[g]:.0%}" for g in cfg["cell_groups"] if g in med)
    ax.set_title(f"{title}\n", loc="left", fontsize=8.6, color=INK, pad=4)
    ax.text(0, 1.005, f"complete chain, median: {sub}", transform=ax.transAxes, fontsize=6.6,
            color=INK2, va="bottom")


def panel_rescue(ax, R, ypos, lib):
    h = .68
    piv = (R.groupby(["sample", "rgroup"]).frac_of_admitted.sum().unstack(fill_value=0)
           .reindex(columns=[k for k, _, _ in RESCUE], fill_value=0))
    xmax = 0
    for s, yy in ypos.items():
        x = 0.0
        row = piv.loc[s] if s in piv.index else pd.Series(0, index=piv.columns)
        for k, _, col in RESCUE:
            w = row[k]
            if w > .0005:
                ax.add_patch(plt.Rectangle((x, yy - h / 2), w - .0006, h, fc=col, ec="none"))
            x += w
        xmax = max(xmax, x)
        ax.text(x + .003, yy, f"{x:.1%}", va="center", fontsize=6.3, color=INK2)
    ax.set_ylim(min(ypos.values()) - .7, max(ypos.values()) + .7)
    ax.set_xlim(0, xmax * 1.45 if xmax else .1)
    F.pct(ax, "x", .1)
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])
    ax.grid(axis="x", color=GRID, lw=.6)
    ax.set_axisbelow(True)
    ax.set_title("Exact chain only in\nflightcollapse (hybrid)\n", loc="left", fontsize=8.6,
                 color=INK, pad=4)
    ax.set_xlabel("share of all reads (%)", fontsize=7.5)


def panel_length(ax, comp, cfg):
    labels = {}
    cells = comp[comp.group.isin(cfg["cell_groups"])]
    W = cells.pivot_table(index=["sample", "group", "read_len_mean"], columns="catalogue",
                          values="one_unit").reset_index()
    for g in cfg["cell_groups"]:
        d = W[W.group == g]
        col = cfg["group_colors"][g]
        for _, r in d.iterrows():
            ax.plot([r.read_len_mean / 1000] * 2, [r["gencode"], r["hybrid"]], color=col,
                    lw=1, alpha=.45, zorder=2)
        ax.scatter(d.read_len_mean / 1000, d["gencode"], s=30, facecolor=SURF, edgecolor=col,
                   linewidth=1.3, zorder=3)
        ax.scatter(d.read_len_mean / 1000, d["hybrid"], s=34, facecolor=col, edgecolor=SURF,
                   linewidth=1.3, zorder=4)
        lab = g
        if len(d) >= 3:
            rs = {v: np.corrcoef(d.read_len_mean, d[v])[0, 1] for v in ("gencode", "hybrid")}
            lab += f"  r = {rs['gencode']:.2f} → {rs['hybrid']:.2f}"
        labels[g] = lab
    F.pct(ax, "y")
    ax.grid(color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.set_xlabel("mean read length (kb)", fontsize=8)
    ax.set_ylabel("one chain unit (share of all reads)", fontsize=8)
    ax.set_title("Per library: mean read length\nopen = GENCODE, filled = hybrid", loc="left",
                 fontsize=9, color=INK, pad=6)
    handles = [Line2D([], [], ls="", marker="o", ms=5.5, mfc=cfg["group_colors"][g], mec=SURF,
                      label=labels.get(g, g)) for g in cfg["cell_groups"]]
    ax.legend(handles=handles, frameon=False, fontsize=6.8, loc="center left", labelcolor=INK2,
              handletextpad=.2, title="r with read length (GENCODE → hybrid)",
              title_fontsize=6.5)
    ax.get_legend().get_title().set_color(MUTED)


def panel_protocol(ax, comp, cfg):
    cells = comp[comp.group.isin(cfg["cell_groups"])]
    views = [v for v, _ in cfg["views"]]
    short = {"gencode": "GENCODE", "fc": "flight-\ncollapse", "hybrid": "hybrid"}
    ng = len(cfg["cell_groups"])
    rng = np.random.default_rng(0)
    for i, v in enumerate(views):
        for j, g in enumerate(cfg["cell_groups"]):
            d = cells[(cells.catalogue == v) & (cells.group == g)]["one_unit"]
            x = i + (j - (ng - 1) / 2) * .32
            col = cfg["group_colors"][g]
            ax.scatter(x + rng.uniform(-.06, .06, len(d)), d, s=14, color=col, alpha=.55,
                       edgecolor="none", zorder=3)
            if len(d):
                m = d.median()
                ax.plot([x - .12, x + .12], [m, m], color=col, lw=2.4, solid_capstyle="round",
                        zorder=4)
                ax.text(x + .15, m, f"{m:.0%}", ha="left", va="center", fontsize=6.8, color=INK)
    ax.set_xticks(range(len(views)))
    ax.set_xticklabels([short[v] for v in views], fontsize=7.5)
    ax.set_xlim(-.6, len(views) - .4)
    F.pct(ax, "y")
    ax.set_ylim(0, 1)
    ax.grid(axis="y", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.set_ylabel("one chain unit (share of all reads)", fontsize=8)
    ax.set_title("Protocol gap holds for\nevery catalogue (cells)", loc="left", fontsize=9,
                 color=INK, pad=6)


def panel_by_length(ax, bylen, cfg):
    """One chain unit by read-length bin (reads, not libraries): GENCODE dashed, hybrid solid."""
    x = np.arange(len(LEN_BINS))
    for g in cfg["cell_groups"]:
        col = cfg["group_colors"][g]
        for v, ls, lw in (("gencode", (0, (3, 2)), 1.6), ("hybrid", "-", 2.2)):
            d = bylen[(bylen.group == g) & (bylen.catalogue == v)
                      & (bylen.n_spliced >= cfg["min_reads_per_bin"])]
            piv = d.pivot_table(index="read_len", columns="sample",
                                values="one_unit").reindex(LEN_BINS)
            if v == "hybrid":
                for s in piv.columns:
                    ax.plot(x, piv[s], color=col, lw=.6, alpha=.22, zorder=1)
            m = piv.median(axis=1)
            ax.plot(x, m, color=col, lw=lw, ls=ls, zorder=3, solid_capstyle="round")
            if v == "hybrid":
                ax.scatter(x, m, s=22, color=col, edgecolor=SURF, linewidth=1.2, zorder=4)
                ok = np.isfinite(m.values)
                if ok.any():
                    i = np.where(ok)[0][-1]
                    ax.annotate(f"{m.iloc[i]:.0%}", (x[i], m.iloc[i]), xytext=(6, 0),
                                textcoords="offset points", va="center", fontsize=6.8, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels([b.replace("-", "–") for b in LEN_BINS], fontsize=7, rotation=30)
    ax.set_xlim(-.3, len(LEN_BINS) - .3)
    F.pct(ax, "y")
    ax.grid(axis="y", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.set_xlabel("aligned read length (bp, spliced reads)", fontsize=8)
    ax.set_ylabel("one chain unit (share of spliced reads)", fontsize=8)
    ax.set_title("At matched read length\nsolid = hybrid, dashed = GENCODE", loc="left",
                 fontsize=9, color=INK, pad=6)
    handles = [Line2D([], [], color=cfg["group_colors"][g], lw=2, label=g)
               for g in cfg["cell_groups"]]
    ax.legend(handles=handles, frameon=False, fontsize=7, loc="lower left", labelcolor=INK2)


def figure(comp, R, bylen, cfg, prefix):
    F.style(cfg)
    lib = comp[comp.catalogue == "gencode"].reset_index(drop=True)
    blocks = ordered_blocks(lib, cfg)
    ypos = ylayout(blocks)
    n_rows = len(ypos)
    fig = plt.figure(figsize=(13, 3.9 + .2 * n_rows))
    gs = fig.add_gridspec(2, 1, height_ratios=[.2 * n_rows + 1.1, 3.0], hspace=.3)
    gtop = gs[0].subgridspec(1, 4, width_ratios=[1, 1, 1, .62], wspace=.1)
    axes = [fig.add_subplot(gtop[0, i]) for i in range(4)]
    for i, (v, title) in enumerate(cfg["views"]):
        C = comp[comp.catalogue == v].set_index("sample")
        panel_composition(axes[i], C, ypos, title, i == 0, lib, cfg, blocks)
        axes[i].set_xlabel("share of all reads (%)", fontsize=7.5)
    panel_rescue(axes[3], R, ypos, lib)
    gb = gs[1].subgridspec(1, 4, width_ratios=[1.2, 1, 1, .85], wspace=.62)
    axLg, axC, axE, axD = (fig.add_subplot(gb[0, i]) for i in range(4))
    axLg.axis("off")
    h1 = [plt.Rectangle((0, 0), 1, 1, fc=c, ec="none") for _, _, c in CATS]
    l1 = axLg.legend(h1, [l for _, l, _ in CATS], ncol=1, frameon=False, fontsize=6.8,
                     loc="upper left", bbox_to_anchor=(-.05, 1.08), handlelength=1,
                     handleheight=1, labelcolor=INK2, title="a  read category (per catalogue)",
                     title_fontsize=7, alignment="left")
    axLg.add_artist(l1)
    h2 = [plt.Rectangle((0, 0), 1, 1, fc=c, ec="none") for _, _, c in RESCUE]
    axLg.legend(h2, [l for _, l, _ in RESCUE], ncol=1, frameon=False, fontsize=6.8,
                loc="upper left", bbox_to_anchor=(-.05, .38), handlelength=1, handleheight=1,
                labelcolor=INK2, title="b  flightcollapse category of the model\n"
                "    that supplies the exact chain", title_fontsize=7, alignment="left")
    panel_length(axC, comp, cfg)
    panel_by_length(axE, bylen, cfg)
    panel_protocol(axD, comp, cfg)
    for ax, lab, dx, dy in ((axes[0], "a", -.95, 1.03), (axes[3], "b", -.12, 1.03),
                            (axC, "c", -.3, 1.08), (axE, "d", -.3, 1.08),
                            (axD, "e", -.3, 1.08)):
        ax.text(dx, dy, lab, transform=ax.transAxes, fontsize=13, fontweight="bold", color=INK,
                va="bottom")
    fig.text(.01, .005,
             "Chain-unit level: catalogue models with an identical intron chain count once "
             "(as in the hybrid chain matrix). Splice sites snapped within 5 bp to the sites of "
             "the catalogue being scored. "
             + ("Each library scored against its own flightcollapse run. "
                if cfg.get("catalogue_mode") == "native" else
                "° = library not used to build the pooled flightcollapse catalogue (held out). ")
             + "Rows ranked by mean read length within each group.",
             fontsize=6.5, color=MUTED, wrap=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{prefix}.{ext}", dpi=cfg["dpi"], bbox_inches="tight")
    plt.close(fig)


def main():
    cfg = dict(CONFIG)
    if cfg["catalogue_mode"] == "native":
        nat = cfg["native"]
        cfg.update(results=nat["results"], outdir=nat["outdir"],
                   catalogue_samples=[s["sample"] for s in _RAS.CONFIG["samples"]],
                   views=[("gencode", "GENCODE v49"), ("fc", nat["fc_title"]),
                          ("hybrid", nat["hybrid_title"])])
    out = Path(cfg["outdir"])
    out.mkdir(parents=True, exist_ok=True)
    comp, R, bylen = load(cfg)
    if comp.empty:
        raise SystemExit("no results found in " + cfg["results"])
    keys = [k for k, _, _ in CATS] + ["one_unit", "model_unique"]
    comp.to_csv(out / "catcmp_composition.tsv", sep="\t", index=False, float_format="%.5f")
    R.to_csv(out / "catcmp_rescue.tsv", sep="\t", index=False, float_format="%.5f")
    bylen.to_csv(out / "catcmp_by_length.tsv", sep="\t", index=False, float_format="%.5f")
    gs = comp.groupby(["group", "catalogue"])[keys].median().reset_index()
    gs.to_csv(out / "catcmp_group_summary.tsv", sep="\t", index=False, float_format="%.4f")
    figure(comp, R, bylen, cfg, out / "fig_catalogue_comparison_supp")
    with pd.option_context("display.width", 230, "display.max_columns", 40,
                           "display.float_format", "{:.3f}".format):
        w = comp.pivot_table(index=["group", "sample", "read_len_mean"], columns="catalogue",
                             values=["complete", "one_unit", "model_unique"])
        w.columns = [f"{a}_{b}" for a, b in w.columns]
        print(w.reset_index().sort_values(["group", "read_len_mean"]).to_string(index=False))
        print("\n== protocol medians ==")
        print(gs.to_string(index=False))
        if not R.empty:
            print("\n== hybrid rescues by flightcollapse category (median share of all reads) ==")
            print(R.groupby(["group", "sample", "rgroup"]).frac_of_admitted.sum()
                  .groupby(["group", "rgroup"]).median().unstack().to_string())
    print(f"\n  {out}/fig_catalogue_comparison_supp.png/.pdf/.svg + catcmp_*.tsv")


if __name__ == "__main__":
    main()
