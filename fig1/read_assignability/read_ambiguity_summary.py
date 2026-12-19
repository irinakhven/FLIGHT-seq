#!/usr/bin/env python3
"""
read_ambiguity_summary.py
=========================

Tables and figures from read_ambiguity_scan.py outputs, N samples, group-aware
(FLIGHT-seq now; add the 10x libraries to CONFIG["samples"] with their group
when their scans exist -- nothing else changes).

Questions answered, per sample, as a fraction of admitted read mass
-------------------------------------------------------------------
  Q1  How much maps to exactly ONE model of the joint catalogue?
      -> frac_unique at each compatibility level (L1 / L1_3p / FSM / FSM_ends),
         and the same for the GENCODE-only catalogue at L1.
  Q2  How much matches a GENCODE splice chain exactly?
      -> FSM_gencode (strict = no site snapped; +snapped = within JUNCTION_TOL).
  Q3  How much could come from 1 / 2 / 3 / 4 / 5+ models (and 0 = none)?
      -> class-size distribution at every level; also within each read
         category (e.g. how ambiguous are exact-GENCODE-chain reads?).
  Strata: gene complexity (models per gene in the joint catalogue), read exon
  count, and per-model-category uniqueness (which flightcollapse categories
  absorb ambiguity).

Outputs (OUT_PREFIX_*)
  _headline.tsv          one row per sample: the answers to Q1-Q3
  _classsize_long.tsv    sample x level x bin -> reads, frac
  _by_category.tsv       sample x category x level x bin -> frac within category
  _by_stratum.tsv        sample x stratum x bin x level -> frac unique, n
  _model_uniqueness.tsv  sample x source x model category -> unique mass share
  _catalogue.tsv         merged-catalogue composition per sample
  _overview.png/.pdf     Fig 1: class sizes, uniqueness ladder, categories
  _stratified.png/.pdf   Fig 2: where ambiguity lives

CONFIG-driven, no argparse. Edit CONFIG and run:
    python read_ambiguity_summary.py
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


# =============================================================================
CONFIG = {
    "samples": [{"sample": s, "group": "FLIGHT-seq"} for s in
                ["BD14", "BD166b", "BD174a", "BD176c", "BD178b",
                 "BD45_FS_ctrl", "BD46", "BD67", "BD70"]]
               + [{"sample": s, "group": "10x"} for s in ["10x_SC", "10x_FL"]],
    # e.g. later: {"sample": "10x_SC", "group": "10x"}, {"sample": "10x_FL", "group": "10x"}
    "results_dir": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/results",
    "out_prefix":  f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/summary/read_ambiguity",
    "group_order": ["FLIGHT-seq", "10x"],
    "group_colors": {"FLIGHT-seq": "#2a78d6", "10x": "#eb6834"},
    "min_model_reads": 10,          # model-level medians use models with >= this many compatible reads
    "dpi": 200,
}
# =============================================================================

BINS = ["1", "2", "3", "4", "5+", "0"]
# ordinal: unique = darkest; 0 (no compatible model) = neutral gray
BIN_COLORS = {"1": "#184f95", "2": "#256abf", "3": "#3987e5", "4": "#6da7ec",
              "5+": "#9ec5f4", "0": "#c3c2b7"}
LEVELS = [  # (label, cube column, short description)
    ("L1 GENCODE-only", "n_l1_gencode", "sub-chain compatible, GENCODE catalogue"),
    ("L1 joint",        "n_l1",         "sub-chain compatible, GENCODE + flightcollapse"),
    ("chains joint",    "n_chains",     "L1, models with identical chains collapsed"),
    ("L1_3p joint",     "n_l1_3p",      "L1 + 3' end matches"),
    ("FSM joint",       "n_fsm",        "identical intron chain"),
    ("FSM_ends joint",  "n_fsm_ends",   "identical chain + both ends"),
]
CATS = ["FSM_gencode|strict", "FSM_gencode|snapped", "FSM_fc", "ISM", "chain_overhang",
        "novel_combination", "novel_junction", "mono_model", "mono_in_exon", "mono_nomatch"]
CAT_STYLE = {  # color, hatch
    "FSM_gencode|strict":  ("#2a78d6", None),
    "FSM_gencode|snapped": ("#2a78d6", "////"),
    "FSM_fc":              ("#1baf7a", None),
    "ISM":                 ("#eda100", None),
    "chain_overhang":      ("#898781", "////"),
    "novel_combination":   ("#eb6834", None),
    "novel_junction":      ("#e34948", None),
    "mono_model":          ("#4a3aa7", None),
    "mono_in_exon":        ("#e87ba4", None),
    "mono_nomatch":        ("#c3c2b7", None),
}
GENE_BINS = ["1", "2", "3-4", "5-9", "10-19", "20-49", "50+"]
EXON_BINS = ["1", "2", "3-5", "6-10", "11+"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"

plt.rcParams.update({
    "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "axes.titlecolor": INK, "axes.titlesize": 11,
    "axes.labelsize": 9.5, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "legend.fontsize": 8, "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb",
})


# ----------------------------------------------------------------------------
# loading
# ----------------------------------------------------------------------------
def load(cfg):
    rd = Path(cfg["results_dir"])
    cubes, accs, models, cats = [], [], [], []
    for s in cfg["samples"]:
        n, g = s["sample"], s["group"]
        d = rd / n
        p = d / f"{n}.read_cube.tsv.gz"
        if not p.exists():
            print(f"  [skip] {n}: no {p.name}")
            continue
        c = pd.read_csv(p, sep="\t", dtype=str)
        c["n_reads"] = c["n_reads"].astype(np.int64)
        c["cat2"] = np.where(c.category == "FSM_gencode",
                             "FSM_gencode|" + c.strict, c.category)
        c["sample"], c["group"] = n, g
        cubes.append(c)
        a = pd.read_csv(d / f"{n}.accounting.tsv", sep="\t").set_index("key")["count"]
        a.name = n
        accs.append(a)
        m = pd.read_csv(d / f"{n}.model_support.tsv.gz", sep="\t",
                        usecols=["model_id", "source", "category", "gene_n_models",
                                 "n_compat", "n_unique", "share", "n_unique_3p",
                                 "n_unique_fsm_ends"])
        m["sample"], m["group"] = n, g
        models.append(m)
        k = pd.read_csv(d / f"{n}.catalogue_summary.tsv", sep="\t").set_index("key")["count"]
        k.name = n
        cats.append(k)
        print(f"  loaded {n} ({g}): {c.n_reads.sum():,} admitted reads")
    if not cubes:
        raise SystemExit("No scan outputs found.")
    return (pd.concat(cubes, ignore_index=True), pd.concat(accs, axis=1).fillna(0),
            pd.concat(models, ignore_index=True), pd.concat(cats, axis=1).fillna(0))


def sample_order(cube, cfg):
    present = list(dict.fromkeys(cube["sample"]))
    grp = dict(zip(cube["sample"], cube["group"]))
    order = []
    for g in cfg["group_order"] + sorted(set(grp.values()) - set(cfg["group_order"])):
        order += [s for s in present if grp[s] == g]
    return order, grp


# ----------------------------------------------------------------------------
# tables
# ----------------------------------------------------------------------------
def classsize_long(cube):
    rows = []
    tot = cube.groupby("sample").n_reads.sum()
    for lab, col, _ in LEVELS:
        t = cube.groupby(["sample", col]).n_reads.sum().unstack(fill_value=0)
        for s in t.index:
            for b in BINS:
                v = int(t.loc[s].get(b, 0))
                rows.append({"sample": s, "level": lab, "bin": b, "reads": v,
                             "frac": v / tot[s]})
    return pd.DataFrame(rows)


def headline(cube, acc, cs, grp):
    rows = []
    for s, c in cube.groupby("sample", sort=False):
        tot = c.n_reads.sum()
        r = {"sample": s, "group": grp[s], "admitted_reads": int(tot),
             "gate_rejected": int(sum(acc.get(s, pd.Series()).get(k, 0)
                                      for k in ("gate_mapq", "gate_identity", "gate_coverage"))),
             "frac_spliced": c.loc[~c.category.str.startswith("mono"), "n_reads"].sum() / tot}
        # Q2
        cat = c.groupby("cat2").n_reads.sum()
        r["frac_exact_gencode_chain_strict"] = cat.get("FSM_gencode|strict", 0) / tot
        r["frac_exact_gencode_chain_incl_snapped"] = (cat.get("FSM_gencode|strict", 0)
                                                      + cat.get("FSM_gencode|snapped", 0)) / tot
        for k in CATS:
            r[f"cat_{k.replace('|', '_')}"] = cat.get(k, 0) / tot
        # Q1 / Q3
        sub = cs[cs["sample"] == s]
        for lab, _, _ in LEVELS:
            key = lab.replace(" ", "_")
            for b in BINS:
                r[f"{key}__{b}"] = float(sub.loc[(sub.level == lab) & (sub.bin == b), "frac"].sum())
        rows.append(r)
    return pd.DataFrame(rows)


def by_category(cube):
    rows = []
    for (s, k), c in cube.groupby(["sample", "cat2"]):
        tot = c.n_reads.sum()
        for lab, col, _ in LEVELS:
            t = c.groupby(col).n_reads.sum()
            for b in BINS:
                rows.append({"sample": s, "category": k, "category_reads": int(tot),
                             "level": lab, "bin": b, "frac_within_category": t.get(b, 0) / tot})
    return pd.DataFrame(rows)


def by_stratum(cube):
    rows = []
    for strat, col, order in (("gene_models", "gene_models", GENE_BINS),
                              ("read_exons", "read_exons", EXON_BINS)):
        for (s, b), c in cube.groupby(["sample", col]):
            if b not in order:
                continue
            tot = c.n_reads.sum()
            r = {"sample": s, "stratum": strat, "bin": b, "bin_idx": order.index(b),
                 "n_reads": int(tot)}
            for lab, lc, _ in LEVELS:
                r[f"frac_unique__{lab.replace(' ', '_')}"] = c.loc[c[lc] == "1", "n_reads"].sum() / tot
                r[f"frac_5plus__{lab.replace(' ', '_')}"] = c.loc[c[lc] == "5+", "n_reads"].sum() / tot
            rows.append(r)
    return pd.DataFrame(rows)


def model_uniqueness(models, min_reads):
    rows = []
    for (s, src, cat), m in models.groupby(["sample", "source", "category"]):
        det = m[m.n_compat > 0]
        well = m[m.n_compat >= min_reads]
        share = det.share.sum()
        rows.append({
            "sample": s, "source": src, "category": cat,
            "n_models": len(m), "n_detected": len(det),
            "compatible_reads": int(det.n_compat.sum()),
            "share_mass": share,
            "unique_reads": int(det.n_unique.sum()),
            "unique_frac_of_share": det.n_unique.sum() / share if share > 0 else np.nan,
            "unique_fsm_ends_reads": int(det.n_unique_fsm_ends.sum()),
            "n_models_ge_min": len(well),
            "median_model_unique_frac": float((well.n_unique / well.n_compat).median())
                                        if len(well) else np.nan,
        })
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# figures
# ----------------------------------------------------------------------------
def _stacked_h(ax, frame, order, bins, colors, hatches=None):
    y = np.arange(len(order))[::-1]
    left = np.zeros(len(order))
    for b in bins:
        v = np.array([frame.get((s, b), 0.0) for s in order])
        ax.barh(y, v, left=left, height=.72, color=colors[b], edgecolor="#fcfcfb",
                linewidth=1.2, hatch=(hatches or {}).get(b), label=b)
        for yi, (lv, vv) in enumerate(zip(left, v)):
            if vv >= .06:
                ax.text(lv + vv / 2, y[yi], f"{vv:.0%}", ha="center", va="center",
                        fontsize=7, color="white" if b in ("1", "2", "3") else INK)
        left += v
    ax.set_yticks(y)
    ax.set_yticklabels(order)
    ax.set_xlim(0, 1)
    ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
    ax.grid(axis="x", color=GRID, lw=.6)
    ax.set_axisbelow(True)


def fig_overview(cs, cube, order, grp, cfg):
    fig, ax = plt.subplots(2, 2, figsize=(15, 11))

    # (a) Q3 at the truncation-tolerant joint level
    a = ax[0, 0]
    f = cs[cs.level == "L1 joint"].set_index(["sample", "bin"]).frac.to_dict()
    _stacked_h(a, f, order, BINS, BIN_COLORS)
    a.set_title("How many joint-catalogue models could each read come from?\n"
                "(L1: sub-chain compatible, truncation-tolerant)", loc="left")
    a.set_xlabel("fraction of admitted reads")
    a.legend(title="compatible models", ncol=6, frameon=False, loc="upper left",
             bbox_to_anchor=(0, -.08), fontsize=8)

    # (b) Q1 ladder: unique fraction by level
    a = ax[0, 1]
    labs = [l for l, _, _ in LEVELS]
    x = np.arange(len(labs))
    for s in order:
        v = [cs.loc[(cs["sample"] == s) & (cs.level == l) & (cs.bin == "1"), "frac"].sum()
             for l in labs]
        a.plot(x, v, "-o", ms=4, lw=1.2, alpha=.55, color=cfg["group_colors"].get(grp[s], "#898781"))
    for g in dict.fromkeys(grp[s] for s in order):
        ss = [s for s in order if grp[s] == g]
        med = [np.median([cs.loc[(cs["sample"] == s) & (cs.level == l) & (cs.bin == "1"), "frac"].sum()
                          for s in ss]) for l in labs]
        a.plot(x, med, "-", lw=3, color=cfg["group_colors"].get(g, "#898781"),
               label=f"{g} median (n={len(ss)})")
        for xi, mv in zip(x, med):
            a.annotate(f"{mv:.0%}", (xi, mv), xytext=(0, 7), textcoords="offset points",
                       ha="center", fontsize=8, color=INK2)
    a.set_xticks(x)
    a.set_xticklabels([l.replace(" ", "\n") for l in labs], fontsize=8)
    a.set_ylim(0, 1)
    a.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
    a.set_ylabel("reads with exactly ONE compatible model")
    a.set_title("Unambiguous read mass by compatibility level\n"
                "(thin = samples; FSM levels count non-FSM reads as not unique)", loc="left")
    a.grid(axis="y", color=GRID, lw=.6)
    a.legend(frameon=False, loc="lower right")

    # (c) Q2 + composition: read categories
    a = ax[1, 0]
    tot = cube.groupby("sample").n_reads.sum()
    f = (cube.groupby(["sample", "cat2"]).n_reads.sum() / tot).to_dict()
    colors = {k: v[0] for k, v in CAT_STYLE.items()}
    hatches = {k: v[1] for k, v in CAT_STYLE.items()}
    _stacked_h(a, f, order, CATS, colors, hatches)
    for t in a.texts:
        t.set_color("white")
    a.set_title("Read categories (exact GENCODE splice chain = dark blue)", loc="left")
    a.set_xlabel("fraction of admitted reads")
    a.legend(ncol=3, frameon=False, loc="upper left", bbox_to_anchor=(0, -.08), fontsize=7.5)

    # (d) ambiguity within each category, pooled over samples (mean of sample fractions)
    a = ax[1, 1]
    bc = by_category(cube)
    bc = bc[bc.level == "L1 joint"]
    cats_present = [k for k in CATS if k in set(bc.category)]
    mean = bc.groupby(["category", "bin"]).frac_within_category.mean().to_dict()
    y = np.arange(len(cats_present))[::-1]
    left = np.zeros(len(cats_present))
    for b in BINS:
        v = np.array([mean.get((k, b), 0) for k in cats_present])
        a.barh(y, v, left=left, height=.72, color=BIN_COLORS[b], edgecolor="#fcfcfb",
               linewidth=1.2, label=b)
        left += v
    a.set_yticks(y)
    a.set_yticklabels(cats_present, fontsize=8)
    a.set_xlim(0, 1)
    a.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
    a.set_title("Class size WITHIN each read category (L1 joint)\n"
                "mean of per-sample fractions", loc="left")
    a.grid(axis="x", color=GRID, lw=.6)
    a.set_axisbelow(True)
    a.legend(title="compatible models", ncol=6, frameon=False, loc="upper left",
             bbox_to_anchor=(0, -.08), fontsize=8)

    fig.suptitle("Read-level assignment ambiguity against GENCODE + flightcollapse",
                 fontsize=14, color=INK, x=.01, ha="left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{cfg['out_prefix']}_overview.{ext}", dpi=cfg["dpi"], bbox_inches="tight")
    plt.close(fig)


def fig_stratified(cs, strat, mu, order, grp, cfg):
    fig, ax = plt.subplots(2, 2, figsize=(15, 12))
    show = [("L1 joint", "-"), ("L1_3p joint", "--"), ("FSM_ends joint", ":")]

    for a, (st, order_bins, xlabel) in zip(
            (ax[0, 0], ax[0, 1]),
            (("gene_models", GENE_BINS, "models per gene in the joint catalogue"),
             ("read_exons", EXON_BINS, "exons in the read"))):
        d = strat[strat.stratum == st]
        for lab, ls in show:
            col = f"frac_unique__{lab.replace(' ', '_')}"
            for g in dict.fromkeys(grp[s] for s in order):
                ss = [s for s in order if grp[s] == g]
                piv = d[d["sample"].isin(ss)].pivot_table(index="bin_idx", columns="sample",
                                                            values=col)
                c = cfg["group_colors"].get(g, "#898781")
                a.fill_between(piv.index, piv.min(axis=1), piv.max(axis=1), color=c, alpha=.12)
                a.plot(piv.index, piv.median(axis=1), ls=ls, marker="o", ms=4, lw=2, color=c,
                       label=f"{g} · {lab}")
        nmin = d.groupby("bin_idx").n_reads.min()
        for bi, nv in nmin.items():
            a.annotate(f"n≥{nv / 1e3:.0f}k", (bi, 0.01), fontsize=6.5, ha="center",
                       color="#898781", rotation=90, va="bottom")
        a.set_xticks(range(len(order_bins)))
        a.set_xticklabels(order_bins)
        a.set_xlabel(xlabel)
        a.set_ylim(0, 1)
        a.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
        a.set_ylabel("reads with ONE compatible model")
        a.grid(axis="y", color=GRID, lw=.6)
        a.legend(frameon=False, fontsize=7.5, ncol=3, loc="upper left", bbox_to_anchor=(0, -.13))
    ax[0, 0].set_title("Uniqueness vs gene complexity\n(band = min-max over samples, line = median)",
                       loc="left")
    ax[0, 1].set_title("Uniqueness vs read exon count\n(mono-exonic reads are the ambiguous tail)",
                       loc="left")

    # (c) GENCODE-only vs joint class sizes: what the flightcollapse models cost / buy
    a = ax[1, 0]
    labs = ["L1 GENCODE-only", "L1 joint", "chains joint"]
    width = .26
    for i, lab in enumerate(labs):
        sub = cs[cs.level == lab]
        mean = sub.groupby("bin").frac.mean()
        lo = sub.groupby("bin").frac.min()
        hi = sub.groupby("bin").frac.max()
        xs = np.arange(len(BINS)) + (i - 1) * width
        a.bar(xs, [mean.get(b, 0) for b in BINS], width * .92,
              color=["#9ec5f4", "#2a78d6", "#184f95"][i], label=lab,
              yerr=[[mean.get(b, 0) - lo.get(b, 0) for b in BINS],
                    [hi.get(b, 0) - mean.get(b, 0) for b in BINS]],
              error_kw=dict(lw=.8, ecolor=INK2, capsize=2))
    a.set_xticks(range(len(BINS)))
    a.set_xticklabels(BINS)
    a.set_xlabel("compatible models (0 = none)")
    a.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
    a.set_ylabel("fraction of reads (mean, min-max whiskers)")
    a.set_title("Catalogue effect: GENCODE-only vs joint vs chain-collapsed", loc="left")
    a.grid(axis="y", color=GRID, lw=.6)
    a.set_axisbelow(True)
    a.legend(frameon=False)

    # (d) which model categories hold unique mass
    a = ax[1, 1]
    m = mu.copy()
    m["label"] = np.where(m.source == "gencode", "GENCODE (all types)", "fc: " + m.category)
    agg = m.groupby(["sample", "label"])[["unique_reads", "share_mass"]].sum().reset_index()
    agg["uf"] = agg.unique_reads / agg.share_mass
    mass = agg.groupby("label").share_mass.sum().sort_values(ascending=False)
    labels = [l for l in mass.index if mass[l] > 0][:14][::-1]
    for yi, l in enumerate(labels):
        v = agg.loc[agg.label == l, "uf"].to_numpy()
        a.barh(yi, np.median(v), height=.65, color="#2a78d6" if l.startswith("GENCODE") else "#1baf7a")
        a.scatter(v, np.full(len(v), yi), s=10, color=INK2, zorder=3)
        a.text(1.01, yi, f"{mass[l] / mass.sum():.1%} of mass", va="center", fontsize=7,
               color=INK2, transform=a.get_yaxis_transform())
    a.set_yticks(range(len(labels)))
    a.set_yticklabels(labels, fontsize=8)
    a.set_xlim(0, 1)
    a.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
    a.set_xlabel("unique reads / fractional read share (median over samples; dots = samples)")
    a.set_title("Which models hold their reads uniquely? (L1 joint)", loc="left")
    a.grid(axis="x", color=GRID, lw=.6)
    a.set_axisbelow(True)

    fig.suptitle("Where the ambiguity lives", fontsize=14, color=INK, x=.01, ha="left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{cfg['out_prefix']}_stratified.{ext}", dpi=cfg["dpi"], bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------
def main():
    cfg = CONFIG
    Path(cfg["out_prefix"]).parent.mkdir(parents=True, exist_ok=True)
    print("Loading...")
    cube, acc, models, cats = load(cfg)
    order, grp = sample_order(cube, cfg)

    cs = classsize_long(cube)
    cs.to_csv(f"{cfg['out_prefix']}_classsize_long.tsv", sep="\t", index=False)
    hl = headline(cube, acc, cs, grp)
    hl = hl.set_index("sample").loc[order].reset_index()
    hl.to_csv(f"{cfg['out_prefix']}_headline.tsv", sep="\t", index=False)
    by_category(cube).to_csv(f"{cfg['out_prefix']}_by_category.tsv", sep="\t", index=False)
    strat = by_stratum(cube)
    strat.to_csv(f"{cfg['out_prefix']}_by_stratum.tsv", sep="\t", index=False)
    mu = model_uniqueness(models, cfg["min_model_reads"])
    mu.to_csv(f"{cfg['out_prefix']}_model_uniqueness.tsv", sep="\t", index=False)
    cats[order].to_csv(f"{cfg['out_prefix']}_catalogue.tsv", sep="\t")

    show = ["sample", "admitted_reads", "frac_exact_gencode_chain_strict",
            "frac_exact_gencode_chain_incl_snapped", "L1_GENCODE-only__1", "L1_joint__1",
            "L1_3p_joint__1", "FSM_joint__1", "FSM_ends_joint__1"]
    with pd.option_context("display.width", 220, "display.max_columns", 30,
                           "display.float_format", "{:.3f}".format):
        print("\n== Headline (fractions of admitted reads) ==")
        print(hl[show].to_string(index=False))
        print("\n== L1 joint class sizes ==")
        print(hl[["sample"] + [f"L1_joint__{b}" for b in BINS]].to_string(index=False))

    print("\nFigures...")
    fig_overview(cs, cube, order, grp, cfg)
    fig_stratified(cs, strat, mu, order, grp, cfg)
    print(f"  {cfg['out_prefix']}_overview.png/.pdf")
    print(f"  {cfg['out_prefix']}_stratified.png/.pdf")


if __name__ == "__main__":
    main()
