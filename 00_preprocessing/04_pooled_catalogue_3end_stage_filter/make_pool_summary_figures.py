#!/usr/bin/env python3
"""Summary figures for the pooled 3'-filtered flightcollapse catalogues (std13, all19).

Reads only small tables of each pool root (no matrices):
  pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt/organoids_pooled.3endfilt.stagefilt.presence.tsv.gz
      every 3'-kept model: FC category, gene, per-sample UMIs (= per-sample pseudobulk), stage pass flags, keep
  pooled/flightcollapse_063_dedup_no3p_3endfilt/end_decisions.tsv.gz
      every no-3' model: 3'-end decision, reason, molecule fate
  hybrid_matrix_3endfilt_stagefilt/catalogue/*_merge_verdicts.tsv   GENCODE merge verdicts
  samples.tsv                                                           stage per sample

Figures (PNG + SVG) and the numbers behind each (TSV) go to OUT_DIR/<pool>/ and OUT_DIR/both/:
  fig1  composition by native FC category, horizontal 100% stacked: catalogue overall + every sample
        (models present at >= MIN_UMI UMIs; molecules)
  fig2  within-stage sharing: models by number of a stage's samples they are present in; stage-pass combinations
  fig3  3'-end filter: model funnel (both pools), decisions, removal by category, fate of removed molecules
  fig4  pseudobulk isoform switches across stages: top TOP_N genes (stage means) + per-sample view

Run: python make_pool_summary_figures.py [--set KEY=VALUE ...]
"""

from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import argparse
import itertools
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

CONFIG = dict(
    POOLS=f"std13={_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_std13_063,all19={_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063",
    OUT_DIR=f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/pooled_3endfilt_catalogue_pipeline/summary_figures",
    MIN_UMI=2,                  # "present in a sample" = the stage filter's rule
    # isoform-switch scan (fig4), on the stage-filtered flightcollapse models
    MIN_GENE_UMI_SAMPLE=30,     # a sample counts for a gene when the gene has >= this many UMIs there
    MIN_SAMPLES_PER_STAGE=2,    # ... and each stage needs this many such samples, counted by cDNA source:
    SAME_CDNA="BD180c_ribodepleted=BD180c",   # libraries made from the same cDNA count once for that rule
    MIN_ISO_USAGE=0.05,         # isoforms below this usage in every stage are pooled into "other"
    TOP_N=10,
    EXCLUDE_GENE_PREFIX="MT-",
)

STAGES = ["early", "intermediate", "adult"]
# native flightcollapse categories -> 8 display groups (fixed order = fixed colour slot)
CAT_GROUPS = [
    ("FSM", ["FSM"]),
    ("end3_novel", ["end3_novel"]),
    ("end5 (novel / extended / alt)", ["end5_novel", "end5_extended", "end5_alt"]),
    ("NIC", ["NIC"]),
    ("NNC", ["NNC"]),
    ("IR", ["IR"]),
    ("monoexon (3'UTR / internal / intergenic)", ["monoexon_3UTR", "monoexon_internal", "monoexon_intergenic"]),
    ("other (INFERRED / READTHROUGH)", ["INFERRED", "READTHROUGH"]),
]
CAT_OF = {c: g for g, cs in CAT_GROUPS for c in cs}
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
DARK_TEXT_ON = {"#f2a600"}          # near-black label on yellow, white elsewhere
INK, INK2, GRID, BASE, NEUTRAL = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#c2c2c2"
POOL_COLOURS = {"std13": SERIES[0], "all19": SERIES[1]}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": BASE, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK, "axes.titlecolor": INK, "axes.titlesize": 10,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "legend.frameon": False,
    "svg.fonttype": "none", "figure.dpi": 150,
})


def log(*a):
    print(*a, flush=True)


def human(n):
    n = float(n)
    for unit, d in (("B", 1e9), ("M", 1e6), ("k", 1e3)):
        if abs(n) >= d:
            return f"{n / d:.1f}{unit}"
    return f"{n:.0f}"


def clean_axes(ax, grid_axis="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_visible(grid_axis != "x")
    ax.tick_params(length=0)
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def save(fig, out, name):
    os.makedirs(out, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), bbox_inches="tight", dpi=200 if ext == "png" else None)
    plt.close(fig)
    log(f"  wrote {out}/{name}.png/.svg")


def hstack(ax, rows, shares, colours, labels_min=0.06, height=0.62):
    """Horizontal 100% stacked bars; rows top->bottom; shares: (n_rows, n_parts) summing to 1."""
    y = np.arange(len(rows))[::-1]
    left = np.zeros(len(rows))
    for j in range(shares.shape[1]):
        w = shares[:, j]
        ax.barh(y, w, left=left, height=height, color=colours[j], edgecolor="white", linewidth=1.2)
        for yi, l, wi in zip(y, left, w):
            if wi >= labels_min:
                ax.text(l + 0.004, yi, f"{wi * 100:.0f}%", va="center", ha="left", fontsize=7,
                        color=INK if colours[j] in DARK_TEXT_ON else "white")
        left += w
    ax.set_yticks(y, rows)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, .25, .5, .75, 1], ["0%", "25%", "50%", "75%", "100%"])
    clean_axes(ax)
    return y


# ------------------------------------------------------------------------------------------------ load
def load_pool(name, root):
    sdir = f"{root}/pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt"
    pres = pd.read_csv(f"{sdir}/organoids_pooled.3endfilt.stagefilt.presence.tsv.gz", sep="\t", low_memory=False)
    dec = pd.read_csv(f"{root}/pooled/flightcollapse_063_dedup_no3p_3endfilt/end_decisions.tsv.gz", sep="\t",
                      low_memory=False, usecols=["model_id", "category", "gene_name", "n_molecules", "decision",
                                                 "reason", "reassign"])
    ver = pd.read_csv(f"{root}/hybrid_matrix_3endfilt_stagefilt/catalogue/"
                      "organoids_pooled_3endfilt_stagefilt_gencode_v49_joint_merge_verdicts.tsv", sep="\t")
    st = pd.read_csv(f"{root}/samples.tsv", sep="\t", dtype=str)
    samples = st["sample"].tolist()
    stage_of = dict(zip(st["sample"], st["stage"]))
    week_of = dict(zip(st["sample"], st["age_week"].astype(int)))
    chem_of = dict(zip(st["sample"], st["condition"]))
    log(f"[{name}] {len(dec):,} no3p models, {len(pres):,} 3'-kept, {int(pres.keep.sum()):,} stage-kept, "
        f"{len(ver):,} merge verdicts, {len(samples)} samples")
    return dict(name=name, root=root, pres=pres, dec=dec, ver=ver, samples=samples, stage_of=stage_of,
                week_of=week_of, chem_of=chem_of)


def ordered_samples(P):
    return sorted(P["samples"], key=lambda s: (STAGES.index(P["stage_of"][s]), P["week_of"][s], s))


# ------------------------------------------------------------------------------------------------ fig1
def fig1(P, cfg, out):
    pres = P["pres"]
    kept = pres[pres.keep == 1].copy()
    kept["grp"] = kept.category.map(CAT_OF).fillna(CAT_GROUPS[-1][0])
    groups = [g for g, _ in CAT_GROUPS]
    samples = ordered_samples(P)
    rows, n_models, n_umi, sh_m, sh_u = [], [], [], [], []
    # overall catalogue row
    gm = kept.groupby("grp").size().reindex(groups, fill_value=0)
    gu = kept.groupby("grp").total_umi.sum().reindex(groups, fill_value=0)
    rows.append("Catalogue (all samples)")
    n_models.append(gm.sum()); n_umi.append(gu.sum()); sh_m.append(gm / gm.sum()); sh_u.append(gu / gu.sum())
    for s in samples:
        u = kept[f"umi_{s}"]
        present = u >= cfg["MIN_UMI"]
        gm = kept[present].groupby("grp").size().reindex(groups, fill_value=0)
        gu = kept.assign(u=u).groupby("grp").u.sum().reindex(groups, fill_value=0)
        rows.append(f"{s}  ·  w{P['week_of'][s]} {P['stage_of'][s]}")
        n_models.append(gm.sum()); n_umi.append(gu.sum()); sh_m.append(gm / gm.sum()); sh_u.append(gu / gu.sum())
    sh_m, sh_u = np.vstack(sh_m), np.vstack(sh_u)
    tab = pd.DataFrame({"row": rows, "models_present": n_models, "umis": n_umi})
    for j, g in enumerate(groups):
        tab[f"models_share:{g}"] = sh_m[:, j].round(4)
    for j, g in enumerate(groups):
        tab[f"umi_share:{g}"] = sh_u[:, j].round(4)
    tab.to_csv(f"{out}/fig1_category_composition.tsv", sep="\t", index=False)

    h = 0.32 * len(rows) + 1.9
    fig, axes = plt.subplots(1, 2, figsize=(16, h), sharey=True, gridspec_kw=dict(wspace=0.16))
    for ax, sh, tot, title, unit in ((axes[0], sh_m, n_models, "Transcript models present", "models"),
                                     (axes[1], sh_u, n_umi, "Molecules (UMIs)", "UMIs")):
        y = hstack(ax, rows, sh, SERIES)
        for yi, t in zip(y, tot):
            ax.text(1.01, yi, human(t) if unit == "UMIs" else f"{int(t):,}", va="center", ha="left",
                    fontsize=7.5, color=INK2, clip_on=False)
        ax.set_title(title)
        # stage separators
        ax.axhline(y[0] - 0.5, color=BASE, linewidth=0.8)
        for k in range(1, len(samples)):
            if P["stage_of"][samples[k]] != P["stage_of"][samples[k - 1]]:
                ax.axhline(y[k + 1] + 0.5, color=BASE, linewidth=0.8, linestyle=(0, (2, 2)))
    axes[0].get_yticklabels()[0].set_fontweight("bold")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in SERIES]
    fig.legend(handles, groups, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.02 - 0.3 / h), fontsize=8)
    fig.suptitle(f"{P['name']}: stage-filtered flightcollapse catalogue by native category "
                 f"({int(n_models[0]):,} models). Samples: models present at >= {cfg['MIN_UMI']} UMIs",
                 x=0.06, ha="left", fontsize=11, fontweight="bold", color=INK)
    save(fig, out, "fig1_category_composition")
    return tab


# ------------------------------------------------------------------------------------------------ fig2
def fig2(P, cfg, out):
    pres = P["pres"]
    samples = ordered_samples(P)
    members = {s: [x for x in samples if P["stage_of"][x] == s] for s in STAGES}
    need = {s: int(np.ceil(2 / 3 * len(m) - 1e-9)) for s, m in members.items()}
    fig, axes = plt.subplots(1, 4, figsize=(17, 3.8), gridspec_kw=dict(width_ratios=[1, 1, 1, 1.25], wspace=0.3))
    rows = []
    for ax, s in zip(axes[:3], STAGES):
        pr = (pres[[f"umi_{x}" for x in members[s]]] >= cfg["MIN_UMI"]).sum(axis=1)
        k = pr[pr > 0].value_counts().reindex(range(1, len(members[s]) + 1), fill_value=0)
        cols = [SERIES[0] if i >= need[s] else NEUTRAL for i in k.index]
        ax.bar(k.index, k.values, color=cols, width=0.7, edgecolor="white", linewidth=1.2)
        tot = int(k.sum())
        pas = int(k[k.index >= need[s]].sum())
        for i, v in k.items():
            ax.text(i, v, f"{v / 1000:.0f}k" if v >= 1000 else str(v), ha="center", va="bottom", fontsize=7,
                    color=INK2)
        ax.set_title(f"{s.capitalize()} ({len(members[s])} samples)")
        ax.set_xlabel(f"n samples with the model (>= {cfg['MIN_UMI']} UMIs)")
        ax.set_ylim(0, k.max() * 1.12)
        ax.set_xticks(k.index)
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1000:.0f}k"))
        clean_axes(ax, "y")
        ax.text(0, 1.02, f"pass at >= {need[s]}/{len(members[s])}: {pas:,} of {tot:,} ({pas / tot:.0%})",
                transform=ax.transAxes, ha="left", va="bottom", fontsize=8, color=INK2)
        ax.set_title(f"{s.capitalize()} ({len(members[s])} samples)", pad=16)
        for i, v in k.items():
            rows.append(dict(stage=s, n_samples_present=i, models=int(v), passes=i >= need[s]))
    axes[0].set_ylabel("3'-kept transcript models")
    # stage-pass combinations among kept models
    ax = axes[3]
    pos = ax.get_position()
    ax.set_position([pos.x0 + 0.06, pos.y0, pos.width - 0.06, pos.height])
    kept = pres[pres.keep == 1]
    combo = kept[[f"pass_{s}" for s in STAGES]].astype(int).astype(str).agg("".join, axis=1)
    names = {"100": "early only", "010": "intermediate only", "001": "adult only", "110": "early + intermediate",
             "011": "intermediate + adult", "101": "early + adult", "111": "all three stages"}
    order = ["111", "110", "011", "101", "100", "010", "001"]
    vc = combo.value_counts().reindex(order, fill_value=0)
    y = np.arange(len(order))[::-1]
    ax.barh(y, vc.values, color=SERIES[0], height=0.62, edgecolor="white")
    ax.set_yticks(y, [names[o] for o in order])
    for yi, v in zip(y, vc.values):
        ax.text(v, yi, f" {v:,} ({v / len(kept):.0%})", va="center", fontsize=7.5, color=INK2)
    ax.set_xlim(0, vc.max() * 1.35)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1000:.0f}k"))
    ax.set_title(f"Stages a kept model passes in ({len(kept):,})", pad=16)
    ax.yaxis.set_tick_params(pad=4)
    clean_axes(ax)
    handles = [plt.Rectangle((0, 0), 1, 1, color=SERIES[0]), plt.Rectangle((0, 0), 1, 1, color=NEUTRAL)]
    fig.legend(handles, ["passes the stage (>= 2/3 of its samples)", "below the stage threshold"],
               loc="lower center", ncol=2, bbox_to_anchor=(0.4, -0.12), fontsize=8)
    fig.suptitle(f"{P['name']}: how many samples of each stage share a model (3'-kept models, "
                 f"{len(pres):,})", x=0.06, ha="left", fontsize=11, fontweight="bold", color=INK, y=1.04)
    save(fig, out, "fig2_stage_sharing")
    t = pd.DataFrame(rows)
    t2 = vc.rename(index=names).rename("kept_models").reset_index().rename(columns={"index": "combination"})
    t.to_csv(f"{out}/fig2_stage_sharing.tsv", sep="\t", index=False)
    t2.to_csv(f"{out}/fig2_stage_pass_combinations.tsv", sep="\t", index=False)


# ------------------------------------------------------------------------------------------------ fig3
DEC_ORDER = ["keep", "remove_IP", "remove_unsupported"]
DEC_LABEL = {"keep": "kept (database site and/or PAS + long tails)", "remove_IP": "removed: internal priming",
             "remove_unsupported": "removed: unsupported end"}
DEC_COL = {"keep": SERIES[0], "remove_IP": SERIES[1], "remove_unsupported": SERIES[2]}
FATE_ORDER = ["compatible_downstream_same_chain", "compatible_downstream_truncation",
              "compatible_upstream_same_chain", "compatible_upstream_truncation", "dropped"]
FATE_LABEL = {"compatible_downstream_same_chain": "to a longer end, same splice chain",
              "compatible_downstream_truncation": "to a longer model it truncates",
              "compatible_upstream_same_chain": "to a shorter end, same splice chain",
              "compatible_upstream_truncation": "to a shorter model it truncates",
              "dropped": "dropped (no compatible kept model)"}


def funnel(P):
    v = P["ver"].verdict.value_counts()
    return [("flightcollapse 0.6.3, native 3' off", len(P["dec"])),
            ("after 3'-end filter", int((P["dec"].decision == "keep").sum())),
            ("after stage filter", int(P["pres"].keep.sum())),
            ("kept in GENCODE v49 merge", int(v.drop("redundant_with_gencode", errors="ignore").sum()))]


def fig3_funnel(pools, out):
    steps = [s for s, _ in funnel(pools[0])]
    fig, ax = plt.subplots(figsize=(9, 3.2))
    y = np.arange(len(steps))[::-1] * 1.0
    hgt = 0.36
    rows = []
    for k, P in enumerate(pools):
        vals = [n for _, n in funnel(P)]
        yy = y + (hgt / 2 if k == 0 else -hgt / 2)
        ax.barh(yy, vals, height=hgt - 0.04, color=POOL_COLOURS.get(P["name"], SERIES[k]), label=P["name"])
        for yi, v in zip(yy, vals):
            ax.text(v, yi, f" {v:,}  ({v / vals[0]:.0%})", va="center", fontsize=7.5, color=INK2)
        rows += [dict(pool=P["name"], step=s, models=n, share_of_no3p=round(n / vals[0], 4))
                 for s, n in funnel(P)]
    ax.set_yticks(y, steps)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1000:.0f}k"))
    ax.set_xlim(0, max(r["models"] for r in rows) * 1.32)
    clean_axes(ax)
    ax.legend(loc="lower right", fontsize=8)
    ax.set_title("Transcript models at each step")
    save(fig, out, "fig3a_model_funnel")
    pd.DataFrame(rows).to_csv(f"{out}/fig3a_model_funnel.tsv", sep="\t", index=False)


def fig3(P, out):
    dec = P["dec"]
    fig = plt.figure(figsize=(15, 8.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 2.4], width_ratios=[1, 1], hspace=0.62, wspace=0.6)
    # B: decisions, models vs molecules
    ax = fig.add_subplot(gs[0, 0])
    g = dec.groupby("decision").agg(models=("model_id", "size"), molecules=("n_molecules", "sum")).reindex(DEC_ORDER)
    sh = np.vstack([g.models / g.models.sum(), g.molecules / g.molecules.sum()])
    y = hstack(ax, ["transcript models", "molecules"], sh, [DEC_COL[d] for d in DEC_ORDER], height=0.55)
    for yi, t in zip(y, [g.models.sum(), g.molecules.sum()]):
        ax.text(1.01, yi, human(t), va="center", fontsize=7.5, color=INK2, clip_on=False)
    ax.set_title("3'-end decision for every model end")
    # C: removal share by native category (models)
    ax = fig.add_subplot(gs[1, 0])
    ct = pd.crosstab(dec.category, dec.decision).reindex(columns=DEC_ORDER, fill_value=0)
    ct = ct.loc[ct.sum(axis=1).sort_values(ascending=False).index]
    sh = (ct.T / ct.sum(axis=1)).T.values
    y = hstack(ax, list(ct.index), sh, [DEC_COL[d] for d in DEC_ORDER])
    for yi, t in zip(y, ct.sum(axis=1)):
        ax.text(1.01, yi, f"{t:,}", va="center", fontsize=7.5, color=INK2, clip_on=False)
    ax.set_title("Decision by native flightcollapse category (models)")
    # D: reasons (models + molecules) as a table-like bar
    ax = fig.add_subplot(gs[1, 1])
    rs = dec.groupby(["decision", "reason"]).agg(models=("model_id", "size"), molecules=("n_molecules", "sum"))
    rs = rs.reset_index()
    rs["order"] = rs.decision.map({d: i for i, d in enumerate(DEC_ORDER)})
    rs = rs.sort_values(["order", "models"], ascending=[True, False])
    yy = np.arange(len(rs))[::-1]
    ax.barh(yy, rs.molecules, color=[DEC_COL[d] for d in rs.decision], height=0.62, edgecolor="white")
    lab = [r.replace("verdict:", "").replace("no database site, no PAS+long tail", "no database site, no PAS + long tails")
           for r in rs.reason]
    ax.set_yticks(yy, lab, fontsize=8)
    for yi, m, n in zip(yy, rs.molecules, rs.models):
        ax.text(m, yi, f" {human(m)} molecules · {n:,} models", va="center", fontsize=7, color=INK2)
    ax.set_xscale("log")
    ax.set_xlim(rs.molecules.min() / 2, rs.molecules.max() * 12)
    ax.set_xlabel("molecules (log scale)")
    clean_axes(ax)
    ax.set_title("Reason behind each decision")
    # E: fate of the molecules of removed ends
    ax = fig.add_subplot(gs[0, 1])
    rem = dec[dec.decision != "keep"].copy()
    rem["fate"] = rem.reassign.fillna("").str.split(":").str[0]
    ft = rem.groupby(["decision", "fate"]).n_molecules.sum().unstack(fill_value=0).reindex(
        index=DEC_ORDER[1:], columns=FATE_ORDER, fill_value=0)
    fate_cols = [SERIES[3], SERIES[4], SERIES[5], SERIES[6], NEUTRAL]
    sh = (ft.T / ft.sum(axis=1)).T.values
    y = hstack(ax, ["internal priming", "unsupported end"], sh, fate_cols, height=0.55)
    for yi, t in zip(y, ft.sum(axis=1)):
        ax.text(1.01, yi, f"{human(t)} molecules", va="center", fontsize=7.5, color=INK2, clip_on=False)
    ax.set_title("Where the molecules of removed ends went")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in fate_cols]
    ax.legend(handles, [FATE_LABEL[f] for f in FATE_ORDER], loc="upper left", bbox_to_anchor=(0, -0.22),
              ncol=2, fontsize=7.5)
    handles = [plt.Rectangle((0, 0), 1, 1, color=DEC_COL[d]) for d in DEC_ORDER]
    fig.legend(handles, [DEC_LABEL[d] for d in DEC_ORDER], loc="upper center", ncol=3,
               bbox_to_anchor=(0.5, 0.955), fontsize=8.5)
    kept_n = int((dec.decision == "keep").sum())
    fig.suptitle(f"{P['name']}: 3'-end filter on {len(dec):,} no-3' models -> {kept_n:,} kept "
                 f"({kept_n / len(dec):.0%} of models, "
                 f"{dec.n_molecules[dec.decision == 'keep'].sum() / dec.n_molecules.sum():.0%} of molecules)",
                 x=0.06, ha="left", fontsize=11, fontweight="bold", color=INK, y=0.995)
    save(fig, out, "fig3_3endfilter")
    ct.assign(total=ct.sum(axis=1)).to_csv(f"{out}/fig3_decision_by_category.tsv", sep="\t")
    rs.drop(columns="order").to_csv(f"{out}/fig3_reasons.tsv", sep="\t", index=False)
    ft.to_csv(f"{out}/fig3_removed_molecule_fate.tsv", sep="\t")


# ------------------------------------------------------------------------------------------------ fig4
def switch_scan(P, cfg):
    pres = P["pres"]
    kept = pres[(pres.keep == 1) & pres.gene_name.notna()].copy()
    kept = kept[~kept.gene_name.astype(str).str.startswith(cfg["EXCLUDE_GENE_PREFIX"])]
    kept = kept[~kept.gene_name.astype(str).str.lower().isin(["", "novel", "nan"])]
    samples = ordered_samples(P)
    stage = np.array([P["stage_of"][s] for s in samples])
    alias = dict(x.split("=", 1) for x in cfg["SAME_CDNA"].split(",") if x)
    source = np.array([alias.get(s, s) for s in samples])
    U = kept[[f"umi_{s}" for s in samples]].to_numpy(dtype=float)
    genes = kept.gene_name.to_numpy()
    order = np.argsort(genes, kind="stable")
    U, genes, kept = U[order], genes[order], kept.iloc[order]
    bounds = np.flatnonzero(np.r_[True, genes[1:] != genes[:-1], True])
    res = []
    for a, b in zip(bounds[:-1], bounds[1:]):
        if b - a < 2:
            continue
        X = U[a:b]
        tot = X.sum(axis=0)
        ok = tot >= cfg["MIN_GENE_UMI_SAMPLE"]
        if any(len(set(source[ok & (stage == s)])) < cfg["MIN_SAMPLES_PER_STAGE"] for s in STAGES):
            continue
        F = np.divide(X, tot, out=np.zeros_like(X), where=tot > 0)
        mean = np.vstack([F[:, ok & (stage == s)].mean(axis=1) for s in STAGES]).T      # iso x stage
        major = mean.max(axis=1) >= cfg["MIN_ISO_USAGE"]
        if major.sum() < 2:
            continue
        best = None
        for i, j in itertools.combinations(range(3), 2):
            d = np.abs(mean[:, i] - mean[:, j])
            k = int(np.argmax(d))
            if best is None or d[k] > best[0]:
                tvd = 0.5 * d.sum()
                hi, lo = (i, j) if mean[k, i] > mean[k, j] else (j, i)
                fh = F[k, ok & (stage == STAGES[hi])]
                fl = F[k, ok & (stage == STAGES[lo])]
                best = (float(d[k]), tvd, i, j, k, bool(fh.min() > fl.max()), hi, lo)
        dk, tvd, i, j, k, sep, hi, lo = best
        res.append(dict(
            gene=genes[a], n_isoforms=int(b - a), n_major=int(major.sum()), gene_umi=int(X.sum()),
            score=round(dk, 4), score_tvd=round(float(tvd), 4), stages=f"{STAGES[i]} vs {STAGES[j]}",
            top_isoform=kept.model_id.iloc[a + k], top_category=kept.category.iloc[a + k],
            top_isoform_up_in=STAGES[hi], top_delta=round(float(mean[k, hi] - mean[k, lo]), 4),
            samples_separate=bool(sep),
            dominant_changes=bool(np.argmax(mean[:, i]) != np.argmax(mean[:, j])),
            **{f"usage_{s}": ";".join(f"{v:.3f}" for v in mean[:, n]) for n, s in enumerate(STAGES)},
            isoforms=";".join(kept.model_id.iloc[a:b])))
    df = pd.DataFrame(res)
    # eligible = the dominant isoform differs between the two stages AND every sample of one stage is above
    # every sample of the other for the isoform that changes most; ranked by that isoform's usage change
    df["eligible"] = df.samples_separate & df.dominant_changes
    df = df.sort_values(["eligible", "score", "gene_umi"], ascending=[False, False, False])
    log(f"[{P['name']}] isoform-switch scan: {len(df):,} genes tested, {int(df.samples_separate.sum()):,} "
        f"separated, {int(df.eligible.sum()):,} separated with a dominant-isoform switch")
    return df


def gene_fractions(P, gene, cfg):
    pres = P["pres"]
    sub = pres[(pres.keep == 1) & (pres.gene_name == gene)]
    samples = ordered_samples(P)
    X = sub[[f"umi_{s}" for s in samples]].to_numpy(dtype=float)
    tot = X.sum(axis=0)
    F = np.divide(X, tot, out=np.zeros_like(X), where=tot > 0)
    ok = tot >= cfg["MIN_GENE_UMI_SAMPLE"]
    stage = np.array([P["stage_of"][s] for s in samples])
    mean = np.vstack([F[:, ok & (stage == s)].mean(axis=1) for s in STAGES]).T
    keep = mean.max(axis=1) >= cfg["MIN_ISO_USAGE"]
    # at most 5 named isoforms (by largest stage usage), the rest -> other
    rank = np.argsort(-mean.max(axis=1))
    named = [r for r in rank if keep[r]][:5]
    other = [r for r in range(len(sub)) if r not in named]
    ids = [sub.model_id.iloc[r] for r in named]
    cats = [sub.category.iloc[r] for r in named]
    Fm = np.vstack([mean[named], mean[other].sum(axis=0, keepdims=True)]) if other else mean[named]
    Fs = np.vstack([F[named], F[other].sum(axis=0, keepdims=True)]) if other else F[named]
    return ids, cats, Fm, Fs, tot, ok, samples, bool(other)


def short_id(mid):
    a, _, b = mid.partition("|")
    return f"{a.split('.')[0]}|{b}" if b else a.split(".")[0]


def fig4(P, df, cfg, out):
    top = df[df.eligible].head(cfg["TOP_N"])
    n = len(top)
    if not n:
        log(f"[{P['name']}] no gene passed the switch scan")
        return
    ncol = 2
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(15, 2.35 * nrow), squeeze=False,
                             gridspec_kw=dict(hspace=1.05, wspace=0.55))
    for ax, (_, r) in zip(axes.flat, top.iterrows()):
        ids, cats, Fm, _, _, ok, samples, has_other = gene_fractions(P, r.gene, cfg)
        cols = SERIES[:len(ids)] + ([NEUTRAL] if has_other else [])
        stage_n = [int((ok & (np.array([P['stage_of'][s] for s in samples]) == s)).sum()) for s in STAGES]
        hstack(ax, [f"{s} (n={k})" for s, k in zip(STAGES, stage_n)], Fm.T, cols, labels_min=0.08, height=0.66)
        ax.set_title(f"{r.gene}   Δ usage {r.score:.2f} ({short_id(r.top_isoform)} up in {r.top_isoform_up_in}) · "
                     f"{human(r.gene_umi)} UMIs", fontsize=9)
        labs = [f"{short_id(i)} ({c})" for i, c in zip(ids, cats)] + (["other isoforms"] if has_other else [])
        handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in cols]
        ax.legend(handles, labs, loc="upper left", bbox_to_anchor=(0, -0.18), ncol=2, fontsize=7,
                  handlelength=1, columnspacing=1)
    for ax in axes.flat[n:]:
        ax.axis("off")
    fig.suptitle(f"{P['name']}: top {n} isoform switches across development (pseudobulk: mean of per-sample "
                 "isoform fractions per stage; dominant isoform changes, all samples separate)",
                 x=0.06, ha="left", fontsize=11, fontweight="bold", color=INK, y=0.995)
    fig.subplots_adjust(top=1 - 0.75 / fig.get_figheight())
    save(fig, out, "fig4_isoform_switch_top")

    # per-sample view of the same genes
    samples = ordered_samples(P)
    fig, axes = plt.subplots(nrow, ncol, figsize=(15, (0.2 * len(samples) + 1.5) * nrow), squeeze=False,
                             gridspec_kw=dict(hspace=0.75, wspace=0.6))
    for ax, (_, r) in zip(axes.flat, top.iterrows()):
        ids, cats, _, Fs, tot, ok, samples, has_other = gene_fractions(P, r.gene, cfg)
        cols = SERIES[:len(ids)] + ([NEUTRAL] if has_other else [])
        rows = [f"{s} · w{P['week_of'][s]}" + ("" if o else " (low)") for s, o in zip(samples, ok)]
        y = hstack(ax, rows, Fs.T, cols, labels_min=0.15, height=0.7)
        ax.tick_params(axis="y", labelsize=6.5)
        for yi, t in zip(y, tot):
            ax.text(1.01, yi, f"{int(t):,}", va="center", fontsize=6, color=INK2, clip_on=False)
        for k in range(1, len(samples)):
            if P["stage_of"][samples[k]] != P["stage_of"][samples[k - 1]]:
                ax.axhline(y[k] + 0.5, color=INK2, linewidth=0.8, linestyle=(0, (2, 2)))
        ax.set_title(f"{r.gene} (gene UMIs per sample at right)", fontsize=9)
        labs = [f"{short_id(i)} ({c})" for i, c in zip(ids, cats)] + (["other isoforms"] if has_other else [])
        handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in cols]
        ax.legend(handles, labs, loc="upper left", bbox_to_anchor=(0, -0.04), ncol=2, fontsize=6.5,
                  handlelength=1, columnspacing=1)
    for ax in axes.flat[n:]:
        ax.axis("off")
    fig.suptitle(f"{P['name']}: per-sample isoform fractions of the same genes (dashed lines separate stages; "
                 f"'(low)' = < {cfg['MIN_GENE_UMI_SAMPLE']} gene UMIs, not used for the stage means)",
                 x=0.06, ha="left", fontsize=11, fontweight="bold", color=INK, y=0.998)
    fig.subplots_adjust(top=1 - 0.75 / fig.get_figheight())
    save(fig, out, "fig4b_isoform_switch_per_sample")


# ------------------------------------------------------------------------------------------------ main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    a = ap.parse_args()
    cfg = dict(CONFIG)
    for ov in a.set:
        k, v = ov.split("=", 1)
        if k not in cfg:
            sys.exit(f"unknown CONFIG key {k}")
        cfg[k] = type(cfg[k])(v) if not isinstance(cfg[k], str) else v
    log("CONFIG", cfg)
    pools = [load_pool(*p.split("=", 1)) for p in cfg["POOLS"].split(",")]
    both = os.path.join(cfg["OUT_DIR"], "both")
    os.makedirs(both, exist_ok=True)
    fig3_funnel(pools, both)
    scans = {}
    for P in pools:
        out = os.path.join(cfg["OUT_DIR"], P["name"])
        os.makedirs(out, exist_ok=True)
        log(f"[{P['name']}] figures -> {out}")
        fig1(P, cfg, out)
        fig2(P, cfg, out)
        fig3(P, out)
        df = switch_scan(P, cfg)
        df.to_csv(f"{out}/fig4_isoform_switch_scan.tsv", sep="\t", index=False)
        fig4(P, df, cfg, out)
        scans[P["name"]] = df
    # do the top genes of one pool replicate in the other?
    if len(scans) == 2:
        (n1, d1), (n2, d2) = scans.items()
        rows = []
        for na, da, nb, db in ((n1, d1, n2, d2), (n2, d2, n1, d1)):
            ref = db.set_index("gene")
            rk = {g: i + 1 for i, g in enumerate(db[db.eligible].gene)}
            for i, r in enumerate(da[da.eligible].head(cfg["TOP_N"]).itertuples(), 1):
                o = ref.loc[r.gene] if r.gene in ref.index else None
                rows.append(dict(pool=na, rank=i, gene=r.gene, score=r.score, stages=r.stages,
                                 top_isoform=r.top_isoform, up_in=r.top_isoform_up_in,
                                 **{f"{nb}_rank": rk.get(r.gene, ""),
                                    f"{nb}_score": "" if o is None else o.score,
                                    f"{nb}_eligible": "" if o is None else o.eligible}))
        pd.DataFrame(rows).to_csv(f"{both}/fig4_top_genes_cross_pool.tsv", sep="\t", index=False)
    json.dump({k: v for k, v in cfg.items()}, open(os.path.join(cfg["OUT_DIR"], "config_used.json"), "w"), indent=2)
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
