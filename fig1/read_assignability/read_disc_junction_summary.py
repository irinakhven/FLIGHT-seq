#!/usr/bin/env python3
"""
read_disc_junction_summary.py
=============================

Tables and figures from read_disc_junction_scan.py. N samples, group-aware.

Main question: what fraction of reads contains a junction that discriminates
between sister isoforms (distinct splice chains of the same gene)?
Reported for three denominators, because each hides something:
  of admitted reads   (mono-exonic reads can never carry a junction)
  of spliced reads
  of spliced reads in multi-isoform genes (the only reads where it can matter)
and at two strengths:
  global   the junction is used by some but not all sister chains
  local    ... by some but not all of the sister chains that SPAN it
           (a splicing choice at that position, incl. annotated intron retention)
  altsplice  the junction has a COMPETING junction among the sister chains
           (skipping, alt 5'/3' site, mutually exclusive exons): intron
           retention alone does not count. The strictest, most interpretable one.
plus pair resolution: the fraction of sister-chain pairs the read's junctions
separate (1 = the read tells every sister apart).

Outputs (OUT_PREFIX_*)
  _headline.tsv       one row per sample x view
  _by_length.tsv      per read-length bin (GENCODE view)
  _by_gclass.tsv      per gene complexity bin (GENCODE view)
  _group_summary.tsv  per protocol group: mean / min / max of the key metrics
  _overview.png/.pdf

CONFIG-driven, no argparse:  python read_disc_junction_summary.py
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


import read_ambiguity_scan as _RAS  # noqa: E402  (sample roster)

# =============================================================================
CONFIG = {
    # roster (incl. group: FLIGHT-seq / 10x / ... nuclei) comes from the scan config
    "samples": [{"sample": x["sample"], "group": x["group"]} for x in _RAS.CONFIG["samples"]],
    "results_dir": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/results_disc_v2",
    "out_prefix":  f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/summary_disc_v2/read_disc_junction",
    "group_order": ["FLIGHT-seq", "10x", "FLIGHT-seq nuclei", "10x nuclei"],
    "group_colors": {"FLIGHT-seq": "#2a78d6", "10x": "#eb6834",
                     "FLIGHT-seq nuclei": "#86b6ef", "10x nuclei": "#f2a07e"},
    "dpi": 200,
}
# =============================================================================

VIEWS = ("gencode", "joint")
LEN_BINS = ["<500", "500-1k", "1-1.5k", "1.5-2k", "2-3k", "3k+"]
GCLASS_BINS = ["2", "3-4", "5-9", "10-19", "20+"]
PAIRRES_BINS = ["0", "0-25", "25-50", "50-75", "75-99", "100"]
PAIRRES_COLORS = {"0": "#c3c2b7", "0-25": "#9ec5f4", "25-50": "#6da7ec", "50-75": "#3987e5",
                  "75-99": "#256abf", "100": "#184f95"}
COMP = ["mono-exonic read", "spliced · no GENCODE gene", "spliced · single-isoform gene",
        "multi-isoform · constitutive junctions only", "multi-isoform · global-only discriminating",
        "multi-isoform · vs retained intron only", "multi-isoform · alternative-splicing junction"]
COMP_COLORS = dict(zip(COMP, ["#c3c2b7", "#eda100", "#1baf7a", "#cde2fb", "#86b6ef", "#3987e5",
                              "#184f95"]))
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e1e0d9", "#fcfcfb"
PCT = matplotlib.ticker.PercentFormatter(1.0)

plt.rcParams.update({
    "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "axes.titlecolor": INK, "axes.titlesize": 11,
    "axes.labelsize": 9.5, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "legend.fontsize": 8, "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": SURF, "axes.facecolor": SURF,
})


def load(cfg):
    rd = Path(cfg["results_dir"])
    cubes, accs = [], {}
    for s in cfg["samples"]:
        n, g = s["sample"], s["group"]
        p = rd / n / f"{n}.disc_cube.tsv.gz"
        if not p.exists():
            print(f"  [skip] {n}: no {p.name}")
            continue
        c = pd.read_csv(p, sep="\t", dtype=str)
        c["n_reads"] = c["n_reads"].astype(np.int64)
        c["sample"], c["group"] = n, g
        cubes.append(c)
        accs[n] = pd.read_csv(rd / n / f"{n}.disc_accounting.tsv", sep="\t").set_index("key")["count"]
        print(f"  loaded {n} ({g}): {int(accs[n].get('admitted', 0)):,} admitted, "
              f"{c.n_reads.sum():,} spliced")
    if not cubes:
        raise SystemExit("No disc scan outputs found.")
    return pd.concat(cubes, ignore_index=True), accs


def order_samples(cube, cfg):
    grp = dict(zip(cube["sample"], cube["group"]))
    present = list(dict.fromkeys(cube["sample"]))
    out = []
    for g in cfg["group_order"] + sorted(set(grp.values()) - set(cfg["group_order"])):
        out += [s for s in present if grp[s] == g]
    return out, grp


def _multi(c, v):
    return ~c[f"gclass_{v}"].isin(["no_gene", "1"])


def headline(cube, accs, grp):
    rows = []
    for (s, v), c in [((s, v), c) for s, c in cube.groupby("sample", sort=False) for v in VIEWS]:
        a = accs[s]
        adm, sp = float(a.get("admitted", 0)), c.n_reads.sum()
        mul = c[_multi(c, v)]
        nm = mul.n_reads.sum()
        glob = mul.loc[mul[f"n_disc_{v}"] != "0", "n_reads"].sum()
        loc = mul.loc[mul[f"local_{v}"] == "1", "n_reads"].sum()
        alt = mul.loc[mul[f"altsplice_{v}"] == "1", "n_reads"].sum()
        pr_n = float(a.get(f"pairres_n_{v}", 0))
        rows.append({
            "sample": s, "group": grp[s], "view": v,
            "admitted": int(adm), "spliced": int(sp), "frac_spliced": sp / adm,
            "frac_novel_junction_of_spliced": c.loc[c.novel == "1", "n_reads"].sum() / sp,
            "frac_no_gene_of_spliced": c.loc[c[f"gclass_{v}"] == "no_gene", "n_reads"].sum() / sp,
            "frac_single_isoform_of_spliced": c.loc[c[f"gclass_{v}"] == "1", "n_reads"].sum() / sp,
            "frac_multi_isoform_of_spliced": nm / sp,
            "disc_global_of_admitted": glob / adm,
            "disc_global_of_spliced": glob / sp,
            "disc_global_of_multi": glob / nm if nm else np.nan,
            "disc_local_of_admitted": loc / adm,
            "disc_local_of_spliced": loc / sp,
            "disc_local_of_multi": loc / nm if nm else np.nan,
            "disc_altsplice_of_admitted": alt / adm,
            "disc_altsplice_of_spliced": alt / sp,
            "disc_altsplice_of_multi": alt / nm if nm else np.nan,
            "constitutive_only_of_multi": (nm - glob) / nm if nm else np.nan,
            "mean_pair_resolution_multi": float(a.get(f"pairres_sum_{v}", 0)) / pr_n if pr_n else np.nan,
            "pairs_all_resolved_of_multi": mul.loc[mul[f"pairres_{v}"] == "100", "n_reads"].sum() / nm
                                           if nm else np.nan,
            "pairs_half_or_more_of_multi": mul.loc[mul[f"pairres_{v}"].isin(["50-75", "75-99", "100"]),
                                                   "n_reads"].sum() / nm if nm else np.nan,
            "one_consistent_chain_of_multi": mul.loc[mul[f"n_consistent_{v}"] == "1", "n_reads"].sum() / nm
                                             if nm else np.nan,
            "outside_view_of_spliced": c.loc[c[f"outside_{v}"] == "1", "n_reads"].sum() / sp,
        })
    return pd.DataFrame(rows)


def by_stratum(cube, col, order, v="gencode"):
    rows = []
    for (s, b), c in cube.groupby(["sample", col]):
        if b not in order:
            continue
        mul = c[_multi(c, v)]
        n, nm = c.n_reads.sum(), mul.n_reads.sum()
        rows.append({
            "sample": s, "group": c.group.iloc[0], col: b, "bin_idx": order.index(b),
            "n_reads": int(n), "frac_multi": nm / n,
            "disc_local_of_spliced": mul.loc[mul[f"local_{v}"] == "1", "n_reads"].sum() / n,
            "disc_local_of_multi": mul.loc[mul[f"local_{v}"] == "1", "n_reads"].sum() / nm if nm else np.nan,
            "disc_global_of_multi": mul.loc[mul[f"n_disc_{v}"] != "0", "n_reads"].sum() / nm if nm else np.nan,
            "disc_altsplice_of_spliced": mul.loc[mul[f"altsplice_{v}"] == "1", "n_reads"].sum() / n,
            "disc_altsplice_of_multi": mul.loc[mul[f"altsplice_{v}"] == "1", "n_reads"].sum() / nm
                                       if nm else np.nan,
            "pairs_all_resolved_of_multi": mul.loc[mul[f"pairres_{v}"] == "100", "n_reads"].sum() / nm
                                           if nm else np.nan,
            "one_consistent_chain_of_multi": mul.loc[mul[f"n_consistent_{v}"] == "1", "n_reads"].sum() / nm
                                             if nm else np.nan,
        })
    return pd.DataFrame(rows)


def group_summary(hl):
    keys = ["frac_spliced", "frac_multi_isoform_of_spliced", "disc_global_of_admitted",
            "disc_local_of_admitted", "disc_local_of_spliced", "disc_local_of_multi",
            "disc_altsplice_of_admitted", "disc_altsplice_of_spliced", "disc_altsplice_of_multi",
            "constitutive_only_of_multi", "mean_pair_resolution_multi",
            "pairs_all_resolved_of_multi", "one_consistent_chain_of_multi"]
    rows = []
    for (g, v), d in hl.groupby(["group", "view"]):
        for k in keys:
            rows.append({"group": g, "view": v, "metric": k, "n": len(d), "mean": d[k].mean(),
                         "min": d[k].min(), "max": d[k].max()})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
def composition(cube, accs, v="gencode"):
    rows = {}
    for s, c in cube.groupby("sample"):
        adm = float(accs[s].get("admitted", 0))
        g = c[f"gclass_{v}"]
        mul = ~g.isin(["no_gene", "1"])
        glob = c[f"n_disc_{v}"] != "0"
        loc = c[f"local_{v}"] == "1"
        alt = c[f"altsplice_{v}"] == "1"
        f = {
            COMP[0]: float(accs[s].get("mono", 0)),
            COMP[1]: c.loc[g == "no_gene", "n_reads"].sum(),
            COMP[2]: c.loc[g == "1", "n_reads"].sum(),
            COMP[3]: c.loc[mul & ~glob, "n_reads"].sum(),
            COMP[4]: c.loc[mul & glob & ~loc & ~alt, "n_reads"].sum(),
            COMP[5]: c.loc[mul & loc & ~alt, "n_reads"].sum(),
            COMP[6]: c.loc[mul & alt, "n_reads"].sum(),
        }
        for k, x in f.items():
            rows[(s, k)] = x / adm
    return rows


def fig_overview(cube, accs, hl, bl, order, grp, cfg):
    gc = cfg["group_colors"]
    groups = list(dict.fromkeys(grp[s] for s in order))
    fig, ax = plt.subplots(2, 2, figsize=(15, 12))

    # (a) composition of ALL admitted reads (GENCODE view)
    a = ax[0, 0]
    f = composition(cube, accs)
    y = np.arange(len(order))[::-1]
    left = np.zeros(len(order))
    for k in COMP:
        v = np.array([f.get((s, k), 0) for s in order])
        a.barh(y, v, left=left, height=.72, color=COMP_COLORS[k], edgecolor=SURF, linewidth=1.2,
               label=k)
        for i, (l, vv) in enumerate(zip(left, v)):
            if vv >= .06:
                a.text(l + vv / 2, y[i], f"{vv:.0%}", ha="center", va="center", fontsize=7,
                       color="white" if k in COMP[5:] or k == COMP[2] else INK)
        left += v
    a.set_yticks(y)
    a.set_yticklabels(order)
    a.set_xlim(0, 1)
    a.xaxis.set_major_formatter(PCT)
    a.set_xlabel("fraction of admitted reads")
    a.set_title("Does the read carry a junction that separates sister isoforms?\n"
                "(GENCODE v49 sister chains; darkest = alternative-splicing junction)", loc="left")
    a.grid(axis="x", color=GRID, lw=.6)
    a.set_axisbelow(True)
    a.legend(ncol=2, frameon=False, loc="upper left", bbox_to_anchor=(0, -.08), fontsize=7.5)

    # (b) key fractions by group, three denominators
    a = ax[0, 1]
    h = hl[hl.view == "gencode"]
    mets = [("disc_altsplice_of_admitted", "alt-splice junction\nof admitted"),
            ("disc_altsplice_of_spliced", "alt-splice junction\nof spliced"),
            ("disc_altsplice_of_multi", "alt-splice junction\nof multi-isoform"),
            ("pairs_all_resolved_of_multi", "all sister pairs\nresolved · of multi")]
    w = .8 / len(groups)
    for i, g in enumerate(groups):
        d = h[h.group == g]
        xs = np.arange(len(mets)) + (i - (len(groups) - 1) / 2) * w
        a.bar(xs, [d[m].mean() for m, _ in mets], w * .9, color=gc.get(g, "#898781"),
              label=f"{g} (n={len(d)})")
        for xi, (m, _) in zip(xs, mets):
            a.scatter(np.full(len(d), xi), d[m], s=12, color=INK2, zorder=3)
            a.annotate(f"{d[m].mean():.0%}", (xi, d[m].max()), xytext=(0, 4),
                       textcoords="offset points", ha="center", fontsize=7.5, color=INK2)
    a.set_xticks(range(len(mets)))
    a.set_xticklabels([l for _, l in mets], fontsize=8)
    a.set_ylim(0, 1)
    a.yaxis.set_major_formatter(PCT)
    a.set_title("Reads with an alternative-splicing junction, by protocol\n"
                "(bars = group mean, dots = samples; GENCODE view)", loc="left")
    a.grid(axis="y", color=GRID, lw=.6)
    a.set_axisbelow(True)
    a.legend(frameon=False, loc="upper left")

    # (c) pair resolution distribution by group
    a = ax[1, 0]
    rows = []
    for s, c in cube.groupby("sample"):
        mul = c[_multi(c, "gencode")]
        t = mul.groupby("pairres_gencode").n_reads.sum() / mul.n_reads.sum()
        rows.append({"group": grp[s], **{b: t.get(b, 0) for b in PAIRRES_BINS}})
    pr = pd.DataFrame(rows)
    y = np.arange(len(groups))[::-1]
    left = np.zeros(len(groups))
    for b in PAIRRES_BINS:
        v = np.array([pr.loc[pr.group == g, b].mean() for g in groups])
        a.barh(y, v, left=left, height=.6, color=PAIRRES_COLORS[b], edgecolor=SURF, linewidth=1.2,
               label=f"{b}%")
        for yi, (l, vv) in enumerate(zip(left, v)):
            if vv >= .05:
                a.text(l + vv / 2, y[yi], f"{vv:.0%}", ha="center", va="center", fontsize=7.5,
                       color="white" if b in ("50-75", "75-99", "100") else INK)
        left += v
    a.set_yticks(y)
    a.set_yticklabels(groups)
    a.set_xlim(0, 1)
    a.xaxis.set_major_formatter(PCT)
    a.set_xlabel("fraction of spliced reads in multi-isoform genes (mean over samples)")
    a.set_title("What share of sister-isoform PAIRS does the read separate?", loc="left")
    a.legend(title="pairs separated", ncol=6, frameon=False, loc="upper left",
             bbox_to_anchor=(0, -.1), fontsize=7.5)

    # (d) vs read length
    a = ax[1, 1]
    for col, ls, lab in (("disc_altsplice_of_multi", "-", "alternative-splicing junction"),
                         ("pairs_all_resolved_of_multi", ":", "all sister pairs resolved")):
        for g in groups:
            d = bl[bl.group == g].pivot_table(index="bin_idx", columns="sample", values=col)
            c = gc.get(g, "#898781")
            a.fill_between(d.index, d.min(axis=1), d.max(axis=1), color=c, alpha=.12)
            a.plot(d.index, d.median(axis=1), ls=ls, marker="o", ms=4, lw=2, color=c,
                   label=f"{g} · {lab}")
    a.set_xticks(range(len(LEN_BINS)))
    a.set_xticklabels(LEN_BINS)
    a.set_xlabel("aligned transcript length of the read")
    a.set_ylim(0, 1)
    a.yaxis.set_major_formatter(PCT)
    a.set_ylabel("fraction of multi-isoform-gene reads")
    a.set_title("Discriminating power vs read length\n(band = min-max over samples)", loc="left")
    a.grid(axis="y", color=GRID, lw=.6)
    a.legend(frameon=False, fontsize=7.5, loc="upper left", bbox_to_anchor=(0, -.1), ncol=2)

    fig.suptitle("Discriminating junctions between sister isoforms", fontsize=14, color=INK,
                 x=.01, ha="left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{cfg['out_prefix']}_overview.{ext}", dpi=cfg["dpi"], bbox_inches="tight")
    plt.close(fig)


def main():
    cfg = CONFIG
    Path(cfg["out_prefix"]).parent.mkdir(parents=True, exist_ok=True)
    print("Loading...")
    cube, accs = load(cfg)
    order, grp = order_samples(cube, cfg)
    P = cfg["out_prefix"]
    hl = headline(cube, accs, grp)
    hl["_o"] = hl["sample"].map({s: i for i, s in enumerate(order)})
    hl = hl.sort_values(["view", "_o"]).drop(columns="_o")
    hl.to_csv(f"{P}_headline.tsv", sep="\t", index=False)
    bl = by_stratum(cube, "read_len", LEN_BINS)
    bl.to_csv(f"{P}_by_length.tsv", sep="\t", index=False)
    bg = by_stratum(cube, "gclass_gencode", GCLASS_BINS)
    bg.to_csv(f"{P}_by_gclass.tsv", sep="\t", index=False)
    gs = group_summary(hl)
    gs.to_csv(f"{P}_group_summary.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 230, "display.max_columns", 40,
                           "display.float_format", "{:.3f}".format):
        print("\n== GENCODE view ==")
        print(hl[hl.view == "gencode"][["sample", "frac_spliced", "frac_multi_isoform_of_spliced",
                                        "disc_global_of_admitted", "disc_local_of_admitted",
                                        "disc_local_of_multi", "disc_altsplice_of_admitted",
                                        "disc_altsplice_of_spliced", "disc_altsplice_of_multi",
                                        "mean_pair_resolution_multi", "pairs_all_resolved_of_multi",
                                        "one_consistent_chain_of_multi"]].to_string(index=False))
        print("\n== Group summary ==")
        print(gs.to_string(index=False))
    fig_overview(cube, accs, hl, bl, order, grp, cfg)
    print(f"\n  {P}_overview.png/.pdf")


if __name__ == "__main__":
    main()
