"""
Fig. 1c - chemistry optimisation (forest plot vs same-day STD) beside the
variance decomposition.

Left, one row per tested change, every library compared with the STD
library(ies) of its own experiment day (same number of cells loaded):
  genes / cell at 3,000 UMIs   log2(test / same-day STD), depth-matched (bd_retorg ds3000)
  cDNA size (pre-amp, bp)      log2(test / same-day STD)
  transcriptome shift          MOFAcell distance to the same-day STD
                               (R2-weighted factor space, in factor SDs)
Dots = libraries, diamond = mean, bar = 95% t-interval (n >= 3).
Grey band = central 95% of STD-vs-STD differences on the same day
(leave-one-out), i.e. the replicate noise floor.

Right:
  top     variance decomposition of the released pseudobulk PCA scores
          (bd_retorg factor_ranking_pseudobulk.csv, share of captured variance;
          factors are confounded, so shares overlap and do not sum to 100%)
  bottom  MOFAcell per cell type: between experiment days / chemistry within
          day / replicate-level within day / not captured

    python -m mofaliana.fig1c_panel
Writes results/figures/fig1c_chemistry_variance.{pdf,svg,png} and the
plotted numbers as fig1c_forest_data.csv / fig1c_variance_data.csv.
"""
import os
import numpy as np
import pandas as pd
from scipy import stats as ss
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from . import io
import config as C

# ==============================================================================
# CONFIG
# ==============================================================================
CFG = dict(
    summary_raw=C.SAMPLES_SUMMARY,
    summary_ds=os.path.join(C.BD_RETORG_ROOT, "ds3000", "comparison", "samples_summary.csv"),
    factor_ranking=os.path.join(C.BD_RETORG_ROOT, C.DEPTH, "comparison", "joint",
                                "factor_ranking_pseudobulk.csv"),
    mofa_dir=os.path.join(C.OUT_ROOT, "nonint", "mofacell"),
    out=os.path.join(C.OUT_ROOT, "figures", "fig1c_chemistry_variance"),
    # libraries that act as the day's STD in addition to std_samples.txt
    #   BD_81  Maxima + SEQURNA on the grey LU-31 titration day (only reference that day)
    #   BD_115 STD at 50k cells (reference for BD_116, 2x Maxima at 50k)
    #   BD_201a-c STD chemistry with the standard TSO ordered from IDT: the only
    #             reference on 20.10.2026 (LU-38), where every library has a TSO variant
    extra_std=["BD_81", "BD_115", "BD_201a", "BD_201b", "BD_201c"],
    # rows using these days get a footnote mark
    day_marks={"02.03.2026": "†", "20.10.2026": "‡"},
    footnotes=["† includes the low-quality LU-31 titration day (02.03.2026)",
               "‡ reference = STD chemistry with IDT-synthesised standard TSO (BD_201a–c)"],
    # libraries whose cDNA metrics are shared with their reference (same cDNA)
    no_cdna=["BD_46_ribodpl"],
    # (group, row label, libraries, compare-to cells_loaded or None = same as test)
    rows=[
        ("RT enzyme", "SSIV (1×)",                    ["BD_108", "BD_135", "BD_89", "BD_70", "BD_91", "BD_82"], None),
        ("RT enzyme", "SSIV (2×)",                    ["BD_120a", "BD_120b", "BD_120c", "BD_94"], None),
        ("RT enzyme", "DBscript Turbo + SEQURNA",     ["BD_151", "BD_153", "BD_155"], None),
        ("RT enzyme", "DBscript Turbo + Ultima H",    ["BD_169", "BD_171"], None),
        ("RT enzyme", "aCat715 (± aptamer)",          ["BD_95", "BD_96", "BD_97", "BD_87", "BD_88"], None),
        ("RT enzyme", "aCat607",                      ["BD_84", "BD_85"], None),
        ("RT enzyme", "SuperScript V",                ["BD_207a", "BD_207b", "BD_207c"], None),
        ("RT enzyme", "SuperScript V + PEG 2.5%",     ["BD_208a", "BD_208b", "BD_208c"], None),
        ("RT reaction", "2× Maxima",                  ["BD_121a", "BD_121b", "BD_121c", "BD_109", "BD_93", "BD_116"], None),
        ("RT reaction", "RT at 42 °C",                ["BD_165a", "BD_165b", "BD_165c"], None),
        ("RT reaction", "RT 90 min",                  ["BD_168a", "BD_168b", "BD_168c"], None),
        ("RT reaction", "RT only + KAPA PCR",         ["BD_74", "BD_76"], None),
        ("RNase inhibitor", "Takara RI",              ["BD_118a", "BD_118b", "BD_118c", "BD_106", "BD_133", "BD_45"], None),
        ("RNase inhibitor", "DIANA RI",               ["BD_61"], None),
        ("Additives", "Betaine + 2× Maxima", ["BD_119a", "BD_119b", "BD_119c", "BD_107", "BD_134", "BD_67"], None),
        ("Additives", "Betaine 1.5 M",                ["BD_62"], None),
        ("Additives", "Trehalose 0.3 M + betaine",    ["BD_64"], None),
        ("Additives", "PEG 2.5%",                     ["BD_178a", "BD_178b", "BD_178c", "BD_183a", "BD_183b", "BD_183c"], None),
        ("Additives", "PEG 5%",                       ["BD_167a", "BD_167b", "BD_167c", "BD_181a", "BD_181b", "BD_181c",
                                                       "BD_184a", "BD_184b", "BD_184c"], None),
        ("Additives", "PEG 5% + betaine",             ["BD_58"], None),
        ("Additives", "6-aminocaproic acid 2.5%",     ["BD_122"], None),
        ("Additives", "TSO 1 µM",                     ["BD_65"], None),
        ("Library / input", "PTO PCR primers",        ["BD_177a", "BD_177b", "BD_177c"], None),
        ("Library / input", "Ribo-depletion",         ["BD_46_ribodpl"], None),
        ("Library / input", "Biotinylated TSO",       ["BD_203a", "BD_205a", "BD_205b", "BD_205c"], None),
        ("Library / input", "20,000 cells loaded",    ["BD_92"], 3000.0),
        ("Library / input", "50,000 cells loaded",    ["BD_115", "BD_173", "BD_175", "BD_179"], 3000.0),
    ],
    # variance panel: factor -> display label; highlighted ones are the four in the text
    variance_labels={
        "experiment_date": "Experiment day", "cell_type_sheet": "Organoid age (week)",
        "organoid_batch": "Organoid batch", "elution_volume": "Elution volume",
        "cells_loaded": "Cells loaded", "rt_enzyme": "RT enzyme",
        "rnase_inhibitor": "RNase inhibitor", "rt_enzyme_conc": "RT enzyme conc.",
        "seq_platform": "Sequencing arm", "age_week_nominal": "Organoid age (weeks)",
    },
    variance_top=8,
    variance_highlight=["experiment_date", "cell_type_sheet", "organoid_batch", "rt_enzyme"],
    n_libraries=132,
    size_mm=(183, 120),
    font="Liberation Sans",          # metric-identical to Arial; swap to Arial in Illustrator
    colors=dict(ink="#0b0b0b", ink2="#52514e", muted="#8d8c86", grid="#e6e5e1",
                band="#ecebe7", point="#52514e", mean="#0b0b0b",
                hi="#2a78d6", lo="#c9c8c2",
                between="#2a78d6", chem="#eb6834", resid="#1baf7a", uncaptured="#ecebe7"),
)


# ==============================================================================
def _num(x):
    return pd.to_numeric(x, errors="coerce")


def load_tables():
    raw = pd.read_csv(CFG["summary_raw"]).drop_duplicates("sample").set_index("sample")
    ds = pd.read_csv(CFG["summary_ds"]).drop_duplicates("sample").set_index("sample")
    md = io.load_metadata()
    t = pd.DataFrame(index=raw.index.difference(C.EXCLUDE_SAMPLES, sort=False))
    t["day"] = raw["experiment_date"].astype(str)
    t["batch"] = raw["organoid_batch"].astype(str)
    t["loaded"] = _num(raw["cells_loaded"])
    t["genes3k"] = _num(ds["median_genes_raw"]).reindex(t.index)
    t["cdna_bp"] = _num(raw["cdna_size_bp"])
    t.loc[t.index.isin(CFG["no_cdna"]), "cdna_bp"] = np.nan
    t["is_std"] = md["is_std"].reindex(t.index).fillna(False) | t.index.isin(CFG["extra_std"])
    return t


def shift_vectors():
    """Per library: factor scores standardised, and R2-based factor weights."""
    sc = pd.read_csv(os.path.join(CFG["mofa_dir"], "factor_scores.csv"), index_col=0)
    r2 = pd.read_csv(os.path.join(CFG["mofa_dir"], "r2_per_view_factor.csv"), index_col=0)
    w = r2.mean(0).reindex(sc.columns)
    w = w / w.sum()
    sc = sc.drop(index=C.EXCLUDE_SAMPLES, errors="ignore")
    z = (sc - sc.mean()) / sc.std()
    return z, w


def refs_for(s, t, loaded=None):
    """STD libraries of the same experiment day AND organoid batch, same cells loaded.

    (23.10.2026 processed LU-37 w28 and LU-35 w38 side by side, so day alone is not enough.)
    """
    day, batch = t.loc[s, "day"], t.loc[s, "batch"]
    L = t.loc[s, "loaded"] if loaded is None else loaded
    r = t.index[(t["day"] == day) & (t["batch"] == batch) & t["is_std"]
                & (t["loaded"] == L) & (t.index != s)]
    return list(r)


def effects(t, z, w):
    rows = []
    for g, label, libs, loaded in CFG["rows"]:
        for s in libs:
            if s not in t.index:
                continue
            ref = refs_for(s, t, loaded)
            if not ref:
                continue
            e = dict(group=g, row=label, sample=s, day=t.loc[s, "day"], refs=";".join(ref),
                     mark=CFG["day_marks"].get(t.loc[s, "day"], ""))
            for m in ("genes3k", "cdna_bp"):
                a, b = t.loc[s, m], t.loc[ref, m].mean()
                e[m] = np.log2(a / b) if np.isfinite(a) and np.isfinite(b) and b > 0 else np.nan
            if s in z.index and all(r in z.index for r in ref):
                d = z.loc[s] - z.loc[ref].mean()
                e["shift"] = float(np.sqrt((w * d ** 2).sum()))
            else:
                e["shift"] = np.nan
            rows.append(e)
    return pd.DataFrame(rows)


def noise_floor(t, z, w):
    rows = []
    for s in t.index[t["is_std"]]:
        ref = refs_for(s, t)
        if not ref:
            continue
        e = dict(sample=s)
        for m in ("genes3k", "cdna_bp"):
            a, b = t.loc[s, m], t.loc[ref, m].mean()
            e[m] = np.log2(a / b) if np.isfinite(a) and np.isfinite(b) and b > 0 else np.nan
        if s in z.index:
            d = z.loc[s] - z.loc[ref].mean()
            e["shift"] = float(np.sqrt((w * d ** 2).sum()))
        rows.append(e)
    return pd.DataFrame(rows)


def summarise(eff):
    out = []
    for (g, r), d in eff.groupby(["group", "row"], sort=False):
        o = dict(group=g, row=r, n_libraries=len(d), n_days=d["day"].nunique(),
                 mark="".join(sorted(set("".join(d["mark"])))))
        for m in ("genes3k", "cdna_bp", "shift"):
            v = d[m].dropna().values
            o[f"{m}_mean"] = v.mean() if len(v) else np.nan
            if len(v) >= 3:
                h = ss.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
                o[f"{m}_lo"], o[f"{m}_hi"] = v.mean() - h, v.mean() + h
                if m == "shift":        # a distance cannot be negative
                    o[f"{m}_lo"] = max(o[f"{m}_lo"], 0.0)
            else:
                o[f"{m}_lo"] = o[f"{m}_hi"] = np.nan
            if m != "shift" and len(v):
                o[f"{m}_pct_change"] = 100 * (2 ** v.mean() - 1)
        out.append(o)
    return pd.DataFrame(out)


def variance_tables():
    fr = pd.read_csv(CFG["factor_ranking"])
    fr = fr.sort_values("share_of_captured_variance", ascending=False).head(CFG["variance_top"])
    vs = pd.read_csv(os.path.join(CFG["mofa_dir"], "view_summary.csv"), index_col=0)
    part = pd.DataFrame(index=vs.index)
    part["between_day"] = vs["r2_total"] * vs["share_between_day"]
    part["chemistry_within_day"] = vs["chemistry_within_day"]
    part["replicate_within_day"] = (vs["r2_total"] - part["between_day"]
                                    - part["chemistry_within_day"]).clip(lower=0)
    part["not_captured"] = 1 - vs["r2_total"]
    part = part.sort_values("between_day", ascending=True)
    return fr, part


# ==============================================================================
def draw(eff, summ, floor, fr, part):
    col = CFG["colors"]
    plt.rcParams.update({
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "font.family": "sans-serif", "font.sans-serif": [CFG["font"], "Arial", "DejaVu Sans"],
        "font.size": 6, "axes.labelsize": 6, "axes.titlesize": 6.5,
        "xtick.labelsize": 5.5, "ytick.labelsize": 6, "axes.linewidth": 0.5,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 2, "ytick.major.size": 0,
        "axes.edgecolor": col["ink2"], "text.color": col["ink"],
        "axes.labelcolor": col["ink"], "xtick.color": col["ink2"], "ytick.color": col["ink"],
    })
    W, H = (x / 25.4 for x in CFG["size_mm"])
    fig = plt.figure(figsize=(W, H))

    # ---- y layout: group header lines + rows
    ys, labels, ylab_pos, y = {}, [], [], 0.0
    headers = []
    for g in dict.fromkeys(summ["group"]):
        headers.append((g, y)); y += 1.0
        for r in summ.loc[summ["group"] == g, "row"]:
            ys[r] = y; y += 1.0
        y += 0.35
    ymax = y

    left, top, bottom = 0.2, 0.9, 0.06
    widths = [0.13, 0.11, 0.11]
    gap = 0.018
    xs = [left]
    for wd in widths[:-1]:
        xs.append(xs[-1] + wd + gap)
    metrics = [("genes3k", "Genes/cell at 3k UMI\nlog2 vs same-day STD", True),
               ("cdna_bp", "cDNA size\nlog2 vs same-day STD", True),
               ("shift", "Transcriptome shift\nMOFAcell (factor SD)", False)]
    axes = []
    for k, ((m, title, centred), x0, wd) in enumerate(zip(metrics, xs, widths)):
        ax = fig.add_axes([x0, bottom, wd, top - bottom])
        axes.append(ax)
        f = floor[m].dropna()
        if centred:
            lo, hi = np.percentile(f, [2.5, 97.5])
            ax.axvspan(lo, hi, color=col["band"], lw=0, zorder=0)
            ax.axvline(0, color=col["muted"], lw=0.5, zorder=1)
        else:
            hi = np.percentile(f, 95)
            ax.axvspan(0, hi, color=col["band"], lw=0, zorder=0)
        for _, r in summ.iterrows():
            yy = ys[r["row"]]
            d = eff.loc[eff["row"] == r["row"], m].dropna()
            if not len(d):
                continue
            jit = np.linspace(-0.18, 0.18, len(d)) if len(d) > 1 else [0]
            ax.scatter(d.values, yy + np.asarray(jit), s=4, color=col["point"], lw=0,
                       alpha=0.75, zorder=2)
            if np.isfinite(r[f"{m}_lo"]):
                ax.plot([r[f"{m}_lo"], r[f"{m}_hi"]], [yy, yy], color=col["mean"], lw=0.8, zorder=3)
            if np.isfinite(r[f"{m}_mean"]):
                ax.scatter([r[f"{m}_mean"]], [yy], marker="D", s=9, color=col["mean"],
                           lw=0.4, edgecolor="white", zorder=4)
        ax.set_ylim(ymax - 0.2, -0.8)
        ax.set_yticks([])
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.set_title(title, loc="left", fontsize=6, color=col["ink"], pad=3)
        for g, hy in headers:
            ax.axhline(hy + 0.5 - 1.0 + 0.35 if hy > 0 else -0.2, color=col["grid"], lw=0.4, zorder=0)
        if m == "shift":
            ax.set_xlim(0, np.nanmax(np.r_[eff[m].values, summ["shift_hi"].values]) * 1.08)
    # symmetric x for the two log2 panels
    for ax, (m, _, centred) in zip(axes, metrics):
        if centred:
            v = np.nanmax(np.abs(np.r_[eff[m].dropna().values, floor[m].dropna().values,
                                       summ[[f"{m}_lo", f"{m}_hi"]].values.ravel()]))
            lim = np.ceil(v * 4) / 4
            ax.set_xlim(-lim, lim)

    # labels column
    lab = fig.add_axes([0.005, bottom, left - 0.01, top - bottom])
    lab.set_ylim(ymax - 0.2, -0.8); lab.set_xlim(0, 1); lab.axis("off")
    for g, hy in headers:
        lab.text(0.0, hy, g, fontsize=6, fontweight="bold", va="center", color=col["ink"])
    for _, r in summ.iterrows():
        name = r["row"] + (f" {r['mark']}" if r["mark"] else "")
        lab.text(0.04, ys[r["row"]], name, fontsize=6, va="center", color=col["ink"])
        lab.text(1.0, ys[r["row"]], f"{r['n_libraries']} / {r['n_days']}", fontsize=5.5,
                 va="center", ha="right", color=col["ink2"])
    lab.text(1.0, -0.8, "libs / days", fontsize=5, ha="right", va="bottom", color=col["muted"])

    # ---- right: variance decomposition
    rx = xs[-1] + widths[-1] + 0.165
    rw = 0.97 - rx
    ax = fig.add_axes([rx, 0.585, rw, 0.315])
    lab_v = [CFG["variance_labels"].get(f, f) for f in fr["factor"]]
    val = fr["share_of_captured_variance"].values * 100
    cols = [col["hi"] if f in CFG["variance_highlight"] else col["lo"] for f in fr["factor"]]
    yy = np.arange(len(val))
    ax.barh(yy, val, height=0.62, color=cols, lw=0)
    for y0, v in zip(yy, val):
        ax.text(v + 1.5, y0, f"{v:.0f}%", va="center", fontsize=5.5, color=col["ink"])
    ax.set_yticks(yy); ax.set_yticklabels(lab_v)
    ax.set_ylim(len(val) - 0.4, -0.6)
    ax.set_xlim(0, max(val) * 1.22)
    ax.set_xlabel("Share of captured variance (%)")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_title(f"Variance decomposition\n{CFG['n_libraries']} libraries, pseudobulk PCA",
                 loc="left", fontsize=6, pad=3)

    # ---- right bottom: MOFAcell partition per cell type
    ax = fig.add_axes([rx, bottom, rw, 0.36])
    ax.tick_params(axis="y", labelsize=5.5)
    keys = [("between_day", "Between days", col["between"]),
            ("chemistry_within_day", "Chemistry (within day)", col["chem"]),
            ("replicate_within_day", "Replicate (within day)", col["resid"]),
            ("not_captured", "Not captured", col["uncaptured"])]
    yy = np.arange(len(part))
    leftv = np.zeros(len(part))
    for k, name, c in keys:
        v = part[k].values * 100
        ax.barh(yy, v, left=leftv, height=0.66, color=c, lw=0.6, edgecolor="white", label=name)
        leftv += v
    ax.set_yticks(yy)
    ax.set_yticklabels([s.replace("_", " ").replace("Muller", "Müller") for s in part.index])
    ax.set_xlim(0, 100); ax.set_ylim(-0.6, len(part) - 0.4)
    ax.set_xlabel("% library-to-library variance (MOFAcell)")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(ncol=2, frameon=False, fontsize=5, loc="lower left",
              bbox_to_anchor=(-0.75, 1.0), handlelength=0.9, columnspacing=0.8,
              handletextpad=0.4, borderaxespad=0.2)

    fig.text(0.005, 0.012, "    ".join(CFG["footnotes"]),
             fontsize=5, color=col["ink2"])
    return fig


def main():
    t = load_tables()
    z, w = shift_vectors()
    eff = effects(t, z, w)
    floor = noise_floor(t, z, w)
    summ = summarise(eff)
    fr, part = variance_tables()
    d = os.path.dirname(CFG["out"])
    os.makedirs(d, exist_ok=True)
    eff.to_csv(os.path.join(d, "fig1c_forest_libraries.csv"), index=False)
    summ.to_csv(os.path.join(d, "fig1c_forest_data.csv"), index=False)
    floor.to_csv(os.path.join(d, "fig1c_noise_floor.csv"), index=False)
    fr.to_csv(os.path.join(d, "fig1c_variance_data.csv"), index=False)
    part.to_csv(os.path.join(d, "fig1c_mofacell_partition.csv"))
    fig = draw(eff, summ, floor, fr, part)
    # Methods: fig1c_chemistry_variance.pdf
    # 1. Each test library is compared with STD libraries from the same experiment day, organoid batch and cells loaded (20.10.2026: IDT-TSO STD, BD_201a-c).
    # 2. Genes per cell at 3,000 UMI (ds3000 median) and cDNA size are log2 ratios to the mean of those references; transcriptome shift is the R2-weighted distance in standardised non-integrated MOFAcell factor space.
    # 3. Grey band: central 95% of leave-one-out STD-vs-STD values (95th percentile for the shift); diamonds are row means with t 95% CI where n >= 3.
    # 4. Variance decomposition: share of pseudobulk-PCA variance captured by each metadata factor (bd_retorg factor_ranking_pseudobulk.csv, 132 libraries); factors are confounded, so shares overlap and do not sum to 100%.
    fig.savefig(f"{CFG['out']}.pdf", dpi=300)     # text kept as text (Type 42)
    plt.close(fig)
    io.log(f"wrote {CFG['out']}.pdf")


if __name__ == "__main__":
    main()
