#!/usr/bin/env python3
"""
read_chain_ambiguity_summary.py
===============================

Tables and figures from read_chain_ambiguity_scan.py. N samples, group-aware.

Spliced reads (denominator = admitted spliced reads)
  How many models share the read's EXACT splice chain (GENCODE / joint)?
  How many models CONTAIN the read's chain (truncation allowed), and how many
  distinct chains do those models have?
  Exact-chain 0 is split into: truncated (chain contained in a longer model),
  new combination of known junctions, and >=1 novel junction.
Mono-exonic reads (denominator = admitted mono-exonic reads), separately
  Where do they sit (mono-exonic model / 3'-terminal exon / other exon /
  intronic / intergenic), how many models / distinct exons contain them, and
  how many of those also match their 3' end.

Outputs (OUT_PREFIX_*)
  _chain_headline.tsv        one row per sample (fractions of spliced reads)
  _chain_classsize_long.tsv  sample x view x bin
  _chain_by_stratum.tsv      uniqueness by read exon count / gene complexity
  _mono_headline.tsv         one row per sample (fractions of mono reads)
  _mono_classsize_long.tsv   sample x view x bin
  _mono_by_length.tsv        uniqueness by read length
  _chain_by_length.tsv       spliced: read-length distribution + ambiguity per length bin
  _disc5.tsv                 reads fitting >= 2 GENCODE transcripts: exonic bp missing
                             at the 5' end to reach the region that separates them
  _group_summary.tsv         per protocol group: mean / min / max of the key metrics
  _chain.png/.pdf, _mono.png/.pdf, _length.png/.pdf

CONFIG-driven, no argparse:  python read_chain_ambiguity_summary.py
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
    "results_dir": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/results_chain_v2",
    "out_prefix":  f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/summary_chain_v2/read_chain_ambiguity",
    "group_order": ["FLIGHT-seq", "10x", "FLIGHT-seq nuclei", "10x nuclei"],
    "group_colors": {"FLIGHT-seq": "#2a78d6", "10x": "#eb6834",
                     "FLIGHT-seq nuclei": "#86b6ef", "10x nuclei": "#f2a07e"},
    "dpi": 200,
}
# =============================================================================

BINS = ["1", "2", "3", "4", "5+", "0"]
BIN_COLORS = {"1": "#184f95", "2": "#256abf", "3": "#3987e5", "4": "#6da7ec",
              "5+": "#9ec5f4", "0": "#c3c2b7"}
ZERO_SPLIT = {"0 · truncated (in a longer chain)": "#eda100",
              "0 · known junctions, new chain": "#eb6834",
              "0 · novel junction": "#e34948"}
CHAIN_VIEWS = [  # label, column
    ("exact · GENCODE", "n_exact_gencode"),
    ("exact · joint", "n_exact_joint"),
    ("contained · GENCODE", "n_sub_gencode"),
    ("contained · joint", "n_sub_joint"),
    ("contained chains · GENCODE", "n_subchains_gencode"),
    ("contained chains · joint", "n_subchains_joint"),
]
MONO_VIEWS = [
    ("models · GENCODE", "n_models_gencode"),
    ("models · joint", "n_models_joint"),
    ("distinct exons · GENCODE", "n_exons_gencode"),
    ("distinct exons · joint", "n_exons_joint"),
    ("3' end matched · GENCODE", "n_3p_gencode"),
    ("3' end matched · joint", "n_3p_joint"),
]
LOCS = ["mono-exonic model", "3'-terminal exon", "other exon", "intronic", "intergenic"]
LOC_COLORS = {"mono-exonic model": "#4a3aa7", "3'-terminal exon": "#2a78d6",
              "other exon": "#1baf7a", "intronic": "#eda100", "intergenic": "#c3c2b7"}
EXON_BINS = ["2", "3-5", "6-10", "11+"]
GENE_BINS = ["1", "2", "3-4", "5-9", "10-19", "20-49", "50+"]
LEN_BINS = ["<250", "250-500", "500-1k", "1-2k", "2k+"]
SPLICED_LEN_BINS = ["<500", "500-1k", "1-1.5k", "1.5-2k", "2-3k", "3k+"]
DISC5_BINS = ["0", "1-100", "100-250", "250-500", "500-1k", "1-2k", "2k+", "3p_only"]
DISC5_COLORS = {"0": "#184f95", "1-100": "#256abf", "100-250": "#3987e5",
                "250-500": "#6da7ec", "500-1k": "#9ec5f4", "1-2k": "#f5c16c",
                "2k+": "#eb6834", "3p_only": "#c3c2b7"}
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e1e0d9", "#fcfcfb"

plt.rcParams.update({
    "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "axes.titlecolor": INK, "axes.titlesize": 11,
    "axes.labelsize": 9.5, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "legend.fontsize": 8, "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": SURF, "axes.facecolor": SURF,
})
PCT = matplotlib.ticker.PercentFormatter(1.0)


# ----------------------------------------------------------------------------
def load(cfg):
    rd = Path(cfg["results_dir"])
    cs, ms = [], []
    for s in cfg["samples"]:
        n, g = s["sample"], s["group"]
        pc = rd / n / f"{n}.chain_cube.tsv.gz"
        pm = rd / n / f"{n}.mono_cube.tsv.gz"
        if not (pc.exists() and pm.exists()):
            print(f"  [skip] {n}: chain scan outputs missing")
            continue
        for p, lst in ((pc, cs), (pm, ms)):
            c = pd.read_csv(p, sep="\t", dtype=str)
            c["n_reads"] = c["n_reads"].astype(np.int64)
            c["sample"], c["group"] = n, g
            lst.append(c)
        print(f"  loaded {n} ({g}): {cs[-1].n_reads.sum():,} spliced, "
              f"{ms[-1].n_reads.sum():,} mono")
    if not cs:
        raise SystemExit("No chain scan outputs found.")
    chain, mono = pd.concat(cs, ignore_index=True), pd.concat(ms, ignore_index=True)
    # exact-chain zero split
    z = np.where(chain.n_exact_joint != "0", "",
                 np.where(chain.n_sub_joint != "0", "0 · truncated (in a longer chain)",
                          np.where(chain.junctions == "known", "0 · known junctions, new chain",
                                   "0 · novel junction")))
    chain["zero_joint"] = z
    zg = np.where(chain.n_exact_gencode != "0", "",
                  np.where(chain.n_sub_gencode != "0", "0 · truncated (in a longer chain)",
                           "0 · not in GENCODE"))
    chain["zero_gencode"] = zg
    mono["loc"] = np.select(
        [mono.in_mono_model == "1", mono.in_3p_exon == "1", mono.in_other_exon == "1",
         mono.location == "intronic"],
        LOCS[:4], default="intergenic")
    return chain, mono


def order_samples(df, cfg):
    grp = dict(zip(df["sample"], df["group"]))
    present = list(dict.fromkeys(df["sample"]))
    out = []
    for g in cfg["group_order"] + sorted(set(grp.values()) - set(cfg["group_order"])):
        out += [s for s in present if grp[s] == g]
    return out, grp


def classsize(df, views, denom_label):
    rows = []
    tot = df.groupby("sample").n_reads.sum()
    for lab, col in views:
        t = df.groupby(["sample", col]).n_reads.sum().unstack(fill_value=0)
        for s in t.index:
            for b in BINS:
                v = int(t.loc[s].get(b, 0))
                rows.append({"sample": s, "view": lab, "bin": b, "reads": v,
                             f"frac_of_{denom_label}": v / tot[s]})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# tables
# ----------------------------------------------------------------------------
def chain_headline(chain, mono, grp):
    rows = []
    for s, c in chain.groupby("sample", sort=False):
        tot = c.n_reads.sum()
        nm = mono.loc[mono["sample"] == s, "n_reads"].sum()
        r = {"sample": s, "group": grp[s], "spliced_reads": int(tot), "mono_reads": int(nm),
             "frac_spliced_of_admitted": tot / (tot + nm),
             "frac_snapped": c.loc[c.strict == "snapped", "n_reads"].sum() / tot,
             "frac_novel_junction": c.loc[c.junctions == "novel", "n_reads"].sum() / tot}
        for src in ("gencode", "joint"):
            col = f"n_exact_{src}"
            r[f"frac_exact_in_{src}"] = c.loc[c[col] != "0", "n_reads"].sum() / tot
        r["frac_exact_fc_only"] = c.loc[c.exact_source == "fc", "n_reads"].sum() / tot
        for lab, col in CHAIN_VIEWS:
            key = lab.replace(" · ", "_").replace(" ", "_")
            t = c.groupby(col).n_reads.sum()
            for b in BINS:
                r[f"{key}__{b}"] = t.get(b, 0) / tot
        # conditional: among reads whose exact chain exists in the catalogue
        for src in ("gencode", "joint"):
            col = f"n_exact_{src}"
            sub = c[c[col] != "0"]
            st = sub.n_reads.sum()
            t = sub.groupby(col).n_reads.sum()
            for b in BINS[:-1]:
                r[f"given_exact_{src}__{b}"] = t.get(b, 0) / st if st else np.nan
        for z in ZERO_SPLIT:
            r[f"joint_{z}"] = c.loc[c.zero_joint == z, "n_reads"].sum() / tot
        rows.append(r)
    return pd.DataFrame(rows)


def chain_by_stratum(chain):
    rows = []
    for strat, col, order in (("read_exons", "read_exons", EXON_BINS),
                              ("gene_models", "gene_models", GENE_BINS)):
        for (s, b), c in chain.groupby(["sample", col]):
            if b not in order:
                continue
            tot = c.n_reads.sum()
            r = {"sample": s, "stratum": strat, "bin": b, "bin_idx": order.index(b),
                 "n_reads": int(tot)}
            for lab, vc in CHAIN_VIEWS:
                key = lab.replace(" · ", "_").replace(" ", "_")
                r[f"frac_1__{key}"] = c.loc[c[vc] == "1", "n_reads"].sum() / tot
            r["frac_exact_in_joint"] = c.loc[c.n_exact_joint != "0", "n_reads"].sum() / tot
            rows.append(r)
    return pd.DataFrame(rows)


def mono_headline(mono, chain, grp):
    rows = []
    for s, m in mono.groupby("sample", sort=False):
        tot = m.n_reads.sum()
        ns = chain.loc[chain["sample"] == s, "n_reads"].sum()
        r = {"sample": s, "group": grp[s], "mono_reads": int(tot),
             "frac_mono_of_admitted": tot / (tot + ns)}
        loc = m.groupby("loc").n_reads.sum()
        for l in LOCS:
            r[f"loc_{l}"] = loc.get(l, 0) / tot
        r["frac_in_mono_model_any"] = m.loc[m.in_mono_model == "1", "n_reads"].sum() / tot
        r["frac_in_3p_exon_any"] = m.loc[m.in_3p_exon == "1", "n_reads"].sum() / tot
        for lab, col in MONO_VIEWS:
            key = lab.replace(" · ", "_").replace(" ", "_").replace("'", "p")
            t = m.groupby(col).n_reads.sum()
            for b in BINS:
                r[f"{key}__{b}"] = t.get(b, 0) / tot
        ine = m[m.location == "in_exon"]
        it = ine.n_reads.sum()
        t = ine.groupby("n_models_joint").n_reads.sum()
        for b in BINS[:-1]:
            r[f"given_in_exon_models_joint__{b}"] = t.get(b, 0) / it if it else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


def mono_by_length(mono):
    rows = []
    for (s, b), m in mono.groupby(["sample", "read_len"]):
        tot = m.n_reads.sum()
        r = {"sample": s, "read_len": b, "bin_idx": LEN_BINS.index(b), "n_reads": int(tot)}
        for lab, col in MONO_VIEWS:
            key = lab.replace(" · ", "_").replace(" ", "_").replace("'", "p")
            r[f"frac_1__{key}"] = m.loc[m[col] == "1", "n_reads"].sum() / tot
        r["frac_in_exon"] = m.loc[m.location == "in_exon", "n_reads"].sum() / tot
        rows.append(r)
    return pd.DataFrame(rows)


def chain_by_length(chain):
    rows = []
    tot = chain.groupby("sample").n_reads.sum()
    for (s, b), c in chain.groupby(["sample", "read_len"]):
        n = c.n_reads.sum()
        r = {"sample": s, "group": c.group.iloc[0], "read_len": b,
             "bin_idx": SPLICED_LEN_BINS.index(b), "n_reads": int(n), "frac_of_spliced": n / tot[s]}
        for lab, col in CHAIN_VIEWS:
            key = lab.replace(" · ", "_").replace(" ", "_")
            r[f"frac_1__{key}"] = c.loc[c[col] == "1", "n_reads"].sum() / n
            r[f"frac_2plus__{key}"] = c.loc[~c[col].isin(["0", "1"]), "n_reads"].sum() / n
        rows.append(r)
    return pd.DataFrame(rows)


def disc5_table(chain):
    rows = []
    amb = chain[chain.disc5 != "na"]
    for (s, ex), c in amb.assign(exact=np.where(amb.n_exact_gencode != "0",
                                                "exact GENCODE chain", "no exact GENCODE chain"))\
                         .groupby(["sample", "exact"]):
        n = c.n_reads.sum()
        t = c.groupby("disc5").n_reads.sum()
        r = {"sample": s, "group": c.group.iloc[0], "subset": ex, "n_reads": int(n)}
        for b in DISC5_BINS:
            r[b] = t.get(b, 0) / n
        rows.append(r)
    for s, c in amb.groupby("sample"):
        n = c.n_reads.sum()
        t = c.groupby("disc5").n_reads.sum()
        r = {"sample": s, "group": c.group.iloc[0], "subset": "all ambiguous", "n_reads": int(n)}
        for b in DISC5_BINS:
            r[b] = t.get(b, 0) / n
        rows.append(r)
    return pd.DataFrame(rows)


def group_summary(ch, mh, bl):
    keys = ["frac_spliced_of_admitted", "frac_exact_in_gencode", "frac_exact_in_joint",
            "exact_GENCODE__1", "exact_joint__1", "contained_GENCODE__1",
            "contained_chains_GENCODE__1", "contained_chains_joint__1",
            "joint_0 · truncated (in a longer chain)", "joint_0 · novel junction"]
    rows = []
    for g, d in ch.groupby("group"):
        for k in keys:
            rows.append({"group": g, "metric": k, "n": len(d), "mean": d[k].mean(),
                         "min": d[k].min(), "max": d[k].max()})
    for g, d in mh.groupby("group"):
        for k in ["loc_intronic", "loc_intergenic", "models_joint__1", "models_joint__5+"]:
            rows.append({"group": g, "metric": "mono_" + k, "n": len(d), "mean": d[k].mean(),
                         "min": d[k].min(), "max": d[k].max()})
    for g, d in bl.groupby("group"):
        long = d[d.bin_idx >= SPLICED_LEN_BINS.index("1.5-2k")].groupby("sample").frac_of_spliced.sum()
        rows.append({"group": g, "metric": "frac_spliced_reads_>=1.5kb", "n": len(long),
                     "mean": long.mean(), "min": long.min(), "max": long.max()})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# figures
# ----------------------------------------------------------------------------
def _stacked(ax, frac, order, cats, colors, min_label=.06, dark=("1", "2", "3")):
    y = np.arange(len(order))[::-1]
    left = np.zeros(len(order))
    for c in cats:
        v = np.array([frac.get((s, c), 0.0) for s in order])
        ax.barh(y, v, left=left, height=.72, color=colors[c], edgecolor=SURF,
                linewidth=1.2, label=c)
        for i, (l, vv) in enumerate(zip(left, v)):
            if vv >= min_label:
                ax.text(l + vv / 2, y[i], f"{vv:.0%}", ha="center", va="center", fontsize=7,
                        color="white" if (c in dark or c in LOC_COLORS and c != "intergenic")
                        else INK)
        left += v
    ax.set_yticks(y)
    ax.set_yticklabels(order)
    ax.set_xlim(0, 1)
    ax.xaxis.set_major_formatter(PCT)
    ax.grid(axis="x", color=GRID, lw=.6)
    ax.set_axisbelow(True)


def _grouped(ax, long, views, fraccol, palette):
    w = .8 / len(views)
    for i, (lab, _) in enumerate(views):
        sub = long[long.view == lab]
        mean, lo, hi = (sub.groupby("bin")[fraccol].mean(), sub.groupby("bin")[fraccol].min(),
                        sub.groupby("bin")[fraccol].max())
        xs = np.arange(len(BINS)) + (i - (len(views) - 1) / 2) * w
        ax.bar(xs, [mean.get(b, 0) for b in BINS], w * .92, color=palette[i], label=lab,
               yerr=np.clip([[mean.get(b, 0) - lo.get(b, 0) for b in BINS],
                             [hi.get(b, 0) - mean.get(b, 0) for b in BINS]], 0, None),
               error_kw=dict(lw=.7, ecolor=INK2, capsize=1.5))
    ax.set_xticks(range(len(BINS)))
    ax.set_xticklabels(BINS)
    ax.set_xlabel("number of models (0 = none)")
    ax.yaxis.set_major_formatter(PCT)
    ax.grid(axis="y", color=GRID, lw=.6)
    ax.set_axisbelow(True)


def _strat_lines(ax, df, xcol_order, cols_styles, grp, order, cfg):
    for col, ls, lab in cols_styles:
        for g in dict.fromkeys(grp[s] for s in order):
            ss = [s for s in order if grp[s] == g]
            piv = df[df["sample"].isin(ss)].pivot_table(index="bin_idx", columns="sample",
                                                         values=col)
            c = cfg["group_colors"].get(g, "#898781")
            ax.fill_between(piv.index, piv.min(axis=1), piv.max(axis=1), color=c, alpha=.12)
            ax.plot(piv.index, piv.median(axis=1), ls=ls, marker="o", ms=4, lw=2, color=c,
                    label=f"{g} · {lab}")
    nmin = df.groupby("bin_idx").n_reads.min()
    for bi, nv in nmin.items():
        ax.annotate(f"n≥{nv / 1e3:.0f}k", (bi, .01), fontsize=6.5, ha="center",
                    va="bottom", color="#898781", rotation=90)
    ax.set_xticks(range(len(xcol_order)))
    ax.set_xticklabels(xcol_order)
    ax.set_ylim(0, 1)
    ax.yaxis.set_major_formatter(PCT)
    ax.grid(axis="y", color=GRID, lw=.6)
    ax.legend(frameon=False, fontsize=7.5, ncol=2, loc="upper left", bbox_to_anchor=(0, -.13))


def fig_chain(chain, cl, strat, order, grp, cfg):
    fig, ax = plt.subplots(2, 2, figsize=(15, 12))
    tot = chain.groupby("sample").n_reads.sum()
    cats = BINS[:-1] + list(ZERO_SPLIT)
    colors = {**BIN_COLORS, **ZERO_SPLIT}

    for a, src, zcol, title in (
            (ax[0, 0], "joint", "zero_joint",
             "How many joint-catalogue models share the read's EXACT splice chain?"),
            (ax[0, 1], "gencode", "zero_gencode",
             "How many GENCODE transcripts share the read's EXACT splice chain?")):
        col = f"n_exact_{src}"
        lab = np.where(chain[col] != "0", chain[col], chain[zcol])
        f = (chain.assign(lab=lab).groupby(["sample", "lab"]).n_reads.sum() / tot).to_dict()
        cc = cats if src == "joint" else BINS[:-1] + ["0 · truncated (in a longer chain)",
                                                       "0 · not in GENCODE"]
        col_map = {**colors, "0 · not in GENCODE": "#c3c2b7"}
        _stacked(a, f, order, cc, col_map)
        a.set_title(title + "\n(fraction of spliced reads; ends ignored)", loc="left")
        a.set_xlabel("fraction of spliced reads")
        a.legend(ncol=4, frameon=False, loc="upper left", bbox_to_anchor=(0, -.08), fontsize=7.5)

    a = ax[1, 0]
    pal = ["#9ec5f4", "#184f95", "#f5c16c", "#c98500", "#a5dcc5", "#127a55"]
    _grouped(a, cl, CHAIN_VIEWS, "frac_of_spliced", pal)
    a.set_ylabel("fraction of spliced reads (mean, min-max whiskers)")
    a.set_title("Exact vs contained chain, GENCODE vs joint\n"
                "(contained: read chain is a block of the model chain;\n"
                " contained chains: identical model chains counted once)", loc="left")
    a.legend(frameon=False, fontsize=7.5, ncol=2)

    a = ax[1, 1]
    _strat_lines(a, strat[strat.stratum == "read_exons"], EXON_BINS,
                 [("frac_1__exact_GENCODE", ":", "exact · GENCODE"),
                  ("frac_1__exact_joint", "-", "exact · joint"),
                  ("frac_1__contained_chains_joint", "--", "contained chains · joint")],
                 grp, order, cfg)
    a.set_xlabel("exons in the read")
    a.set_ylabel("reads matching exactly ONE model")
    a.set_title("Chain uniqueness vs read exon count\n(band = min-max over samples)", loc="left")

    fig.suptitle("Splice-chain-only ambiguity (spliced reads)", fontsize=14, color=INK,
                 x=.01, ha="left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{cfg['out_prefix']}_chain.{ext}", dpi=cfg["dpi"], bbox_inches="tight")
    plt.close(fig)


def fig_mono(mono, ml, mlen, order, grp, cfg):
    fig, ax = plt.subplots(2, 2, figsize=(15, 12))
    tot = mono.groupby("sample").n_reads.sum()

    a = ax[0, 0]
    f = (mono.groupby(["sample", "loc"]).n_reads.sum() / tot).to_dict()
    _stacked(a, f, order, LOCS, LOC_COLORS)
    a.set_title("Where do mono-exonic reads sit?\n(priority: mono model > 3'-terminal exon "
                "> other exon)", loc="left")
    a.set_xlabel("fraction of mono-exonic reads")
    a.legend(ncol=5, frameon=False, loc="upper left", bbox_to_anchor=(0, -.08), fontsize=7.5)

    a = ax[0, 1]
    f = (mono.groupby(["sample", "n_models_joint"]).n_reads.sum() / tot).to_dict()
    _stacked(a, f, order, BINS, BIN_COLORS)
    a.set_title("How many joint-catalogue models contain the read?\n"
                "(0 = intronic or intergenic)", loc="left")
    a.set_xlabel("fraction of mono-exonic reads")
    a.legend(title="models", ncol=6, frameon=False, loc="upper left",
             bbox_to_anchor=(0, -.08), fontsize=8)

    a = ax[1, 0]
    pal = ["#9ec5f4", "#184f95", "#f5c16c", "#c98500", "#a5dcc5", "#127a55"]
    _grouped(a, ml, MONO_VIEWS, "frac_of_mono", pal)
    a.set_ylabel("fraction of mono-exonic reads (mean, min-max whiskers)")
    a.set_title("Models vs distinct exons vs 3'-end-matched models", loc="left")
    a.legend(frameon=False, fontsize=7.5, ncol=2)

    a = ax[1, 1]
    _strat_lines(a, mlen, LEN_BINS,
                 [("frac_1__models_joint", "-", "models · joint"),
                  ("frac_1__distinct_exons_joint", "--", "distinct exons · joint"),
                  ("frac_1__3p_end_matched_joint", ":", "3' end matched · joint")],
                 grp, order, cfg)
    a.set_xlabel("read length")
    a.set_ylabel("reads matching exactly ONE")
    a.set_title("Mono-exonic uniqueness vs read length", loc="left")

    fig.suptitle("Mono-exonic reads (separate analysis; ends define the match)", fontsize=14,
                 color=INK, x=.01, ha="left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{cfg['out_prefix']}_mono.{ext}", dpi=cfg["dpi"], bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------
def fig_length(chain, bl, dt, order, grp, cfg):
    gc = cfg["group_colors"]
    groups = list(dict.fromkeys(grp[s] for s in order))
    fig, ax = plt.subplots(2, 2, figsize=(15, 12))

    # (a) read length distribution per group
    a = ax[0, 0]
    w = .8 / max(len(groups), 1)
    for i, g in enumerate(groups):
        d = bl[bl.group == g].pivot_table(index="bin_idx", columns="sample", values="frac_of_spliced",
                                          fill_value=0)
        xs = np.arange(len(SPLICED_LEN_BINS)) + (i - (len(groups) - 1) / 2) * w
        m = d.mean(axis=1).reindex(range(len(SPLICED_LEN_BINS)), fill_value=0)
        lo = d.min(axis=1).reindex(range(len(SPLICED_LEN_BINS)), fill_value=0)
        hi = d.max(axis=1).reindex(range(len(SPLICED_LEN_BINS)), fill_value=0)
        a.bar(xs, m, w * .92, color=gc.get(g, "#898781"), label=f"{g} (n={d.shape[1]})",
              yerr=np.clip([m - lo, hi - m], 0, None), error_kw=dict(lw=.7, ecolor=INK2, capsize=1.5))
    a.set_xticks(range(len(SPLICED_LEN_BINS)))
    a.set_xticklabels(SPLICED_LEN_BINS)
    a.set_xlabel("aligned transcript length of the read (spliced reads)")
    a.yaxis.set_major_formatter(PCT)
    a.set_ylabel("fraction of spliced reads (mean, min-max)")
    a.set_title("Read length distribution", loc="left")
    a.grid(axis="y", color=GRID, lw=.6)
    a.set_axisbelow(True)
    a.legend(frameon=False)

    # (b) ambiguity vs read length, by group
    a = ax[0, 1]
    for col, ls, lab in (("frac_1__contained_GENCODE", "-", "contained in ONE GENCODE transcript"),
                         ("frac_1__exact_GENCODE", ":", "exact chain = ONE GENCODE transcript")):
        for g in groups:
            d = bl[bl.group == g].pivot_table(index="bin_idx", columns="sample", values=col)
            c = gc.get(g, "#898781")
            a.fill_between(d.index, d.min(axis=1), d.max(axis=1), color=c, alpha=.12)
            a.plot(d.index, d.median(axis=1), ls=ls, marker="o", ms=4, lw=2, color=c,
                   label=f"{g} · {lab}")
    a.set_xticks(range(len(SPLICED_LEN_BINS)))
    a.set_xticklabels(SPLICED_LEN_BINS)
    a.set_xlabel("aligned transcript length of the read")
    a.set_ylim(0, 1)
    a.yaxis.set_major_formatter(PCT)
    a.set_ylabel("fraction of reads in the length bin")
    a.set_title("Does a longer read resolve the isoform?\n(band = min-max over samples, "
                "line = median)", loc="left")
    a.grid(axis="y", color=GRID, lw=.6)
    a.legend(frameon=False, fontsize=7.5, ncol=1, loc="upper left", bbox_to_anchor=(0, -.1))

    # (c) contained-GENCODE class size by group
    a = ax[1, 0]
    cl = classsize(chain, [("contained · GENCODE", "n_sub_gencode")], "spliced")
    cl["group"] = cl["sample"].map(grp)
    for i, g in enumerate(groups):
        d = cl[cl.group == g]
        m, lo, hi = (d.groupby("bin").frac_of_spliced.mean(), d.groupby("bin").frac_of_spliced.min(),
                     d.groupby("bin").frac_of_spliced.max())
        xs = np.arange(len(BINS)) + (i - (len(groups) - 1) / 2) * w
        a.bar(xs, [m.get(b, 0) for b in BINS], w * .92, color=gc.get(g, "#898781"), label=g,
              yerr=np.clip([[m.get(b, 0) - lo.get(b, 0) for b in BINS],
                            [hi.get(b, 0) - m.get(b, 0) for b in BINS]], 0, None),
              error_kw=dict(lw=.7, ecolor=INK2, capsize=1.5))
    a.set_xticks(range(len(BINS)))
    a.set_xticklabels(BINS)
    a.set_xlabel("GENCODE transcripts that contain the read's chain (0 = none)")
    a.yaxis.set_major_formatter(PCT)
    a.set_ylabel("fraction of spliced reads (mean, min-max)")
    a.set_title("How many GENCODE isoforms could each read come from?\n"
                "(truncation allowed: the question in the A/B scheme)", loc="left")
    a.grid(axis="y", color=GRID, lw=.6)
    a.set_axisbelow(True)
    a.legend(frameon=False)

    # (d) distance to the discriminating region, per group (all ambiguous reads)
    a = ax[1, 1]
    d = dt[dt.subset == "all ambiguous"]
    y = np.arange(len(groups))[::-1]
    left = np.zeros(len(groups))
    for b in DISC5_BINS:
        v = np.array([d.loc[d.group == g, b].mean() for g in groups])
        a.barh(y, v, left=left, height=.6, color=DISC5_COLORS[b], edgecolor=SURF, linewidth=1.2,
               label=b)
        for yi, (l, vv) in enumerate(zip(left, v)):
            if vv >= .05:
                a.text(l + vv / 2, y[yi], f"{vv:.0%}", ha="center", va="center", fontsize=7.5,
                       color="white" if b in ("0", "1-100", "100-250", "2k+") else INK)
        left += v
    a.set_yticks(y)
    a.set_yticklabels(groups)
    a.set_xlim(0, 1)
    a.xaxis.set_major_formatter(PCT)
    a.set_xlabel("fraction of reads that fit >= 2 GENCODE transcripts (mean over samples)")
    a.set_title("How far upstream is the region that would separate the candidates?\n"
                "(exonic bp missing at the read's 5' end; 0 = read already reaches it)", loc="left")
    a.legend(title="bp", ncol=4, frameon=False, loc="upper left", bbox_to_anchor=(0, -.1),
             fontsize=7.5)

    fig.suptitle("Read length and isoform ambiguity (spliced reads, GENCODE v49)", fontsize=14,
                 color=INK, x=.01, ha="left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{cfg['out_prefix']}_length.{ext}", dpi=cfg["dpi"], bbox_inches="tight")
    plt.close(fig)


def main():
    cfg = CONFIG
    Path(cfg["out_prefix"]).parent.mkdir(parents=True, exist_ok=True)
    print("Loading...")
    chain, mono = load(cfg)
    order, grp = order_samples(chain, cfg)
    P = cfg["out_prefix"]

    ch = chain_headline(chain, mono, grp).set_index("sample").loc[order].reset_index()
    ch.to_csv(f"{P}_chain_headline.tsv", sep="\t", index=False)
    cl = classsize(chain, CHAIN_VIEWS, "spliced")
    cl.to_csv(f"{P}_chain_classsize_long.tsv", sep="\t", index=False)
    st = chain_by_stratum(chain)
    st.to_csv(f"{P}_chain_by_stratum.tsv", sep="\t", index=False)
    mh = mono_headline(mono, chain, grp).set_index("sample").loc[order].reset_index()
    mh.to_csv(f"{P}_mono_headline.tsv", sep="\t", index=False)
    ml = classsize(mono, MONO_VIEWS, "mono")
    ml.to_csv(f"{P}_mono_classsize_long.tsv", sep="\t", index=False)
    mlen = mono_by_length(mono)
    mlen.to_csv(f"{P}_mono_by_length.tsv", sep="\t", index=False)
    has_len = "read_len" in chain.columns and chain.read_len.notna().all()
    if has_len:
        bl = chain_by_length(chain)
        bl.to_csv(f"{P}_chain_by_length.tsv", sep="\t", index=False)
        dt = disc5_table(chain)
        dt.to_csv(f"{P}_disc5.tsv", sep="\t", index=False)
        group_summary(ch, mh, bl).to_csv(f"{P}_group_summary.tsv", sep="\t", index=False)
    else:
        print("  [note] chain cubes lack read_len/disc5 (older scan): rerun "
              "read_chain_ambiguity_scan.py for the length figure")

    with pd.option_context("display.width", 220, "display.max_columns", 40,
                           "display.float_format", "{:.3f}".format):
        print("\n== Spliced reads: exact splice chain -> number of models (frac of spliced) ==")
        for src in ("GENCODE", "joint"):
            cols = [f"exact_{src}__{b}" for b in BINS]
            print(f"-- {src}")
            print(ch[["sample"] + cols].to_string(index=False))
        print("\n== Mono-exonic reads (frac of mono) ==")
        print(mh[["sample", "frac_mono_of_admitted"] + [f"loc_{l}" for l in LOCS]
                 + [f"models_joint__{b}" for b in BINS]].to_string(index=False))

    print("\nFigures...")
    fig_chain(chain, cl, st, order, grp, cfg)
    fig_mono(mono, ml, mlen, order, grp, cfg)
    print(f"  {P}_chain.png/.pdf\n  {P}_mono.png/.pdf")
    if has_len:
        fig_length(chain, bl, dt, order, grp, cfg)
        print(f"  {P}_length.png/.pdf")
        with pd.option_context("display.width", 220, "display.max_columns", 40,
                               "display.float_format", "{:.3f}".format):
            print("\n== Group summary ==")
            print(group_summary(ch, mh, bl).to_string(index=False))
            print("\n== Ambiguous reads (>=2 GENCODE): 5' bp missing to the discriminating region ==")
            print(dt[dt.subset == "all ambiguous"].to_string(index=False))


if __name__ == "__main__":
    main()
