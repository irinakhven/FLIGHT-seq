"""
splicing_correlation_maps.py
============================
Sample-by-sample correlation of alternative splice-site usage (PSI) between adult retina (43 recount3 bulk
libraries + 3 Riepe 2024 Iso-Seq donors) and the all19 retinal organoid libraries (ordered by week).

Uses nova05_known_isoforms.py (same folder) for inputs, junction clustering (6 nt) and the Riepe loader.
Outputs (RES_DIR/correlation_maps): spearman_psi_{annotated,novel}_{allcells,matched}.tsv,
organoid_vs_retina_median_spearman_by_library.tsv, organoid_vs_reference_groups_median_spearman_annotated.tsv,
fig_splicing_correlation_heatmaps.png, fig_organoid_vs_retina_by_week.png
"""
import os
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import nova05_known_isoforms as nv  # noqa: E402

# ============================== CONFIG ======================================
CONFIG = dict(nv.CONFIG)
CONFIG.update({
    "SAMPLES_TSV": Path(os.environ.get("SAMPLES_TSV", nv.ROOT / "samples.tsv")),   # sample, age_week
    "MIN_COV": 20, "MIN_COV_ISOSEQ": 10,       # reads / UMIs per splice-site group
    "MIN_FRAC_COVERED": 0.7,                   # in retina libraries and in organoid libraries
    "MIN_SD": 0.01, "MIN_PAIRS": 200,
    "MIN_CT_CELLS": 20,                        # cell types used for composition matching per library
    "VMIN": 0.2, "VMAX": 0.9,
})
# ============================================================================

import numpy as np                     # noqa: E402
import pandas as pd                    # noqa: E402
from scipy import sparse               # noqa: E402
import matplotlib                      # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt        # noqa: E402


def junction_counts(cfg):
    ch = nv.load_chains(cfg); ch["n_intr"] = ch.introns.map(len)
    pb = sparse.load_npz(cfg["OUT_DIR"] / "pb_lib_celltype.npz").tocsr().astype(np.float64)
    grp = pd.read_csv(cfg["OUT_DIR"] / "pb_lib_celltype_groups.tsv", sep="\t")
    tot = np.asarray(pb.sum(0)).ravel()
    c = ch[ch.chrom.isin(cfg["CHROMS"]) & ch.strand.isin(["+", "-"]) & ch.chain_class.isin(cfg["CAND_CLASSES"]) & (ch.n_intr > 0)]
    c = c[~c.chain_class.str.startswith("fc_") | (tot[c.index] >= cfg["MIN_FC_UMI"])]
    CL = nv.Clusters({(r.chrom, r.strand, a, b) for r in c.itertuples() for a, b in r.introns}, cfg["SHIFT_NT"])
    ann = {CL.cid[(r.chrom, r.strand, a, b)] for r in c[c.chain_class.isin(cfg["KNOWN_CLASSES"])].itertuples() for a, b in r.introns}
    rows, cols = [], []
    for i, r in zip(c.index, c.itertuples()):
        for a, b in r.introns:
            rows.append(i); cols.append(CL.cid[(r.chrom, r.strand, a, b)])
    M = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(ch), CL.n)); M.data[:] = 1
    rep = {}
    for key, k in CL.cid.items():
        rep.setdefault(k, key)
    libs_o = [l for l in grp["sample"].unique() if l not in cfg["EXCLUDE_LIBS"]]
    O_all, O_mat = {}, {}
    for l in libs_o:
        g = grp[grp["sample"] == l]
        O_all[l] = M.T @ np.asarray(pb[g.index.to_numpy()].sum(0)).ravel()
        w = [(ix, cfg["MATCH_WEIGHTS"][ct], n) for ix, ct, n in zip(g.index, g.cell_type, g.n_cells)
             if ct in cfg["MATCH_WEIGHTS"] and n >= cfg["MIN_CT_CELLS"]]
        ws = sum(x[1] for x in w)
        O_mat[l] = M.T @ sum(wt / ws * np.asarray(pb[ix].todense()).ravel() / n for ix, wt, n in w)
    libs = pd.read_csv(cfg["RETINA_LIBS"], sep="\t")
    JR = {}
    for proj in cfg["STUDIES"]:
        stem = cfg["RECOUNT_DIR"] / f"sra.junctions.{proj}.ALL"
        rr = pd.read_csv(f"{stem}.RR.gz", sep="\t", usecols=[0, 1, 2, 4], low_memory=False)
        rr.columns = ["chrom", "start", "end", "strand"]
        kid = np.array([CL.lookup(a, s, b, e) if s in "+-" else None for a, b, e, s in zip(rr.chrom, rr.start, rr.end, rr.strand)], dtype=object)
        ok = np.array([k is not None for k in kid])
        P = sparse.csr_matrix((np.ones(ok.sum()), (kid[ok].astype(int), np.where(ok)[0])), shape=(CL.n, len(rr)))
        mm = pd.read_csv(f"{stem}.MM.gz", sep=r"\s+", comment="%", header=None, names=["r", "c", "v"]).iloc[1:]
        for mc, eid in zip(libs[libs.project == proj].matrix_col, libs[libs.project == proj].external_id):
            x = mm[mm.c == mc]
            JR[eid] = P @ np.bincount(x.r.to_numpy() - 1, weights=x.v.to_numpy(float), minlength=len(rr))
    RP = nv.load_riepe(cfg)
    JL = defaultdict(lambda: np.zeros(CL.n))
    for r in RP.itertuples(index=False):
        if not r.introns:
            continue
        ks = [CL.lookup(r.chrom, r.strand, a, b) for a, b in r.introns]
        for s in ["s1", "s2", "s3"]:
            v = getattr(r, s)
            for k in ks:
                if v > 0 and k is not None:
                    JL[s][k] += v
    JR = pd.DataFrame(JR); JL = pd.DataFrame({f"Riepe_{s}": JL[s] for s in ["s1", "s2", "s3"]})
    return JR, JL, pd.DataFrame(O_all), pd.DataFrame(O_mat), ann, rep, libs


def psi_features(cfg, JR, JL, JO, JOM, ann, rep):
    X = pd.concat([JR, JL, JO], axis=1); XM = pd.concat([JR, JL, JOM], axis=1)
    Xn, XMn = X.to_numpy(), XM.to_numpy()
    groups = defaultdict(list)
    for k in np.where(Xn.sum(1) > 0)[0]:
        c, s, a, b = rep[k]; groups[(c, s, "d", a)].append(k); groups[(c, s, "a", b)].append(k)
    feats, nov = [], []
    for ks in groups.values():
        if len(ks) < 2:
            continue
        ks = np.array(ks); isann = np.array([k in ann for k in ks])
        if not isann.any():
            continue
        major = ks[np.argmax(np.where(isann, Xn[ks].sum(1), -1))]
        for k, an in zip(ks, isann):
            if k != major:
                feats.append((k, ks)); nov.append(not an)
    num = np.vstack([Xn[k] for k, ks in feats]); den = np.vstack([Xn[ks].sum(0) for k, ks in feats])
    numM = np.vstack([XMn[k] for k, ks in feats]); denM = np.vstack([XMn[ks].sum(0) for k, ks in feats])
    cols = list(X.columns)
    mincov = np.array([cfg["MIN_COV_ISOSEQ"] if c in JL.columns else cfg["MIN_COV"] for c in cols])
    ok = den >= mincov
    PSI = np.where(ok, num / np.maximum(den, 1e-12), np.nan); PSIM = np.where(ok, numM / np.maximum(denM, 1e-12), np.nan)
    ri = [cols.index(c) for c in JR.columns]; oi = [cols.index(c) for c in JO.columns]
    keep = (ok[:, ri].mean(1) >= cfg["MIN_FRAC_COVERED"]) & (ok[:, oi].mean(1) >= cfg["MIN_FRAC_COVERED"]) & (np.nanstd(PSI, 1) > cfg["MIN_SD"])
    return PSI, PSIM, np.array(nov), keep, cols


def main(cfg=CONFIG):
    out = cfg["RES_DIR"] / "correlation_maps"; out.mkdir(parents=True, exist_ok=True)
    JR, JL, JO, JOM, ann, rep, libs = junction_counts(cfg)
    PSI, PSIM, nov, keep, cols = psi_features(cfg, JR, JL, JO, JOM, ann, rep)
    corr = lambda P, sel: pd.DataFrame(P[sel], columns=cols).corr(method="spearman", min_periods=cfg["MIN_PAIRS"])
    R = {"annotated_allcells": corr(PSI, keep & ~nov), "novel_allcells": corr(PSI, keep & nov),
         "annotated_matched": corr(PSIM, keep & ~nov), "novel_matched": corr(PSIM, keep & nov)}
    ret_cols, lr_cols, org_cols = list(JR.columns), list(JL.columns), list(JO.columns)
    week = pd.read_csv(cfg["SAMPLES_TSV"], sep="\t").set_index("sample").age_week.to_dict()
    lib = libs.set_index("external_id")

    def rinfo(e):
        t, p = lib.loc[e, "experiment_title"], lib.loc[e, "project"]
        if p == "SRP015336":
            return "Farkas 2013", "Farkas 2013", t.split(":")[1].split(";")[0].strip()
        if p == "SRP098761":
            d = t.split(":")[1].split(";")[0].strip(); reg = "macula" if "Macular" in d else "periphery"
            return "Li 2014", f"Li 2014 {reg}", f"Li {d.split()[0]} {reg[0].upper()}"
        reg = "macula" if t.startswith("Macular") else "periphery"
        return "Schumacker 2020", f"Schumacker {reg}", f"Schumacker {reg[0].upper()}{t.split('retina')[1]}"
    RI = pd.DataFrame([dict(sample=e, study=rinfo(e)[0], group=rinfo(e)[1], label=rinfo(e)[2]) for e in ret_cols]).sort_values(["group", "label"])
    OI = pd.DataFrame([dict(sample=l, week=week[l]) for l in org_cols]).sort_values(["week", "sample"])
    og = lambda w: "Organoid w20–21" if w <= 21 else "Organoid w26–29" if w <= 29 else "Organoid w31–32" if w <= 32 else "Organoid w38"
    order = list(RI["sample"]) + lr_cols + list(OI["sample"])
    labels = dict(zip(RI["sample"], RI.label)) | {s: f"Iso-Seq donor {s[-1]}" for s in lr_cols} | {s: f"w{week[s]} {s}" for s in OI["sample"]}
    gl = list(RI.group) + ["Iso-Seq retina"] * len(lr_cols) + [og(w) for w in OI.week]
    for nm, r in R.items():
        r.loc[order, order].rename(index=labels, columns=labels).round(4).to_csv(out / f"spearman_psi_{nm}.tsv", sep="\t")
    WK = pd.DataFrame([dict(sample=s, week=week[s], **{k: np.nanmedian(R[n].loc[s, ret_cols]) for k, n in
                       [("ann_all", "annotated_allcells"), ("ann_match", "annotated_matched"), ("nov_all", "novel_allcells"), ("nov_match", "novel_matched")]},
                       ann_all_riepe=np.nanmedian(R["annotated_allcells"].loc[s, lr_cols]), nov_all_riepe=np.nanmedian(R["novel_allcells"].loc[s, lr_cols]))
                       for s in OI["sample"]])
    WK.round(4).to_csv(out / "organoid_vs_retina_median_spearman_by_library.tsv", sep="\t", index=False)
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "legend.fontsize": 7, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 400, "savefig.bbox": "tight"})
    cmap = plt.get_cmap("viridis").copy(); cmap.set_bad("#d9d9d9")
    gcol = {"Farkas 2013": "#08519c", "Li 2014 macula": "#3182bd", "Li 2014 periphery": "#9ecae1", "Schumacker macula": "#31a354",
            "Schumacker periphery": "#a1d99b", "Iso-Seq retina": "#756bb1", "Organoid w20–21": "#fdd0a2", "Organoid w26–29": "#fd8d3c",
            "Organoid w31–32": "#d94801", "Organoid w38": "#7f2704"}
    bounds = [0] + [i for i in range(1, len(gl)) if gl[i] != gl[i - 1]] + [len(gl)]
    # ---- figure 1: heatmaps
    W, H = 7.2, 4.0; side, x0, gap, y0 = 2.75, 1.45, 0.25, 0.75
    fig = plt.figure(figsize=(W, H))
    axs = [fig.add_axes([x0 / W, y0 / H, side / W, side / H]), fig.add_axes([(x0 + side + gap) / W, y0 / H, side / W, side / H])]
    for ax, nm, title in [(axs[0], "annotated_allcells", f"Annotated junctions ({(keep & ~nov).sum() / 1000:.0f}k)"),
                          (axs[1], "novel_allcells", f"Novel junctions ({(keep & nov).sum() / 1000:.1f}k)")]:
        A = R[nm].loc[order, order].to_numpy().copy(); np.fill_diagonal(A, np.nan)
        im = ax.imshow(A, cmap=cmap, vmin=cfg["VMIN"], vmax=cfg["VMAX"], interpolation="nearest", aspect="auto")
        for b in bounds[1:-1]:
            ax.axhline(b - 0.5, color="white", lw=0.6); ax.axvline(b - 0.5, color="white", lw=0.6)
        for b0, b1 in zip(bounds[:-1], bounds[1:]):
            ax.add_patch(plt.Rectangle((-2.7, b0 - 0.5), 1.9, b1 - b0, color=gcol[gl[b0]], clip_on=False, lw=0))
            ax.add_patch(plt.Rectangle((b0 - 0.5, -2.7), b1 - b0, 1.9, color=gcol[gl[b0]], clip_on=False, lw=0))
        ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
        ax.set_xlim(-0.5, len(order) - 0.5); ax.set_ylim(len(order) - 0.5, -0.5); ax.set_title(title, pad=9, loc="left")
    for b0, b1 in zip(bounds[:-1], bounds[1:]):
        axs[0].text(-3.4, (b0 + b1 - 1) / 2, f"{gl[b0]} ({b1 - b0})", ha="right", va="center", fontsize=7)
    fig.text(0.01, (y0 + side + 0.28) / H, "a", fontweight="bold", fontsize=10)
    fig.text((x0 + side + gap - 0.12) / W, (y0 + side + 0.28) / H, "b", fontweight="bold", fontsize=10)
    cax = fig.add_axes([(x0 + side * 0.5) / W, 0.28 / H, (side + gap) / W, 0.09 / H])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both"); cb.set_label("Spearman ρ of junction PSI between samples", fontsize=8)
    fig.savefig(out / "fig_splicing_correlation_heatmaps.png"); plt.close(fig)
    # ---- figure 2: organoid x reference groups, and trend by week
    Ra = R["annotated_allcells"]; refs = [g for g in dict.fromkeys(gl) if not g.startswith("Organoid")]
    osamp = list(OI["sample"])
    Mt = pd.DataFrame({g: [np.nanmedian(Ra.loc[s, [x for x, gg in zip(order, gl) if gg == g]]) for s in osamp] for g in refs},
                      index=[labels[s] for s in osamp])
    Mt["Other organoids"] = [np.nanmedian(Ra.loc[s, [x for x in osamp if x != s]]) for s in osamp]
    Mt.round(3).to_csv(out / "organoid_vs_reference_groups_median_spearman_annotated.tsv", sep="\t")
    studies = RI.groupby("study")["sample"].apply(list).to_dict(); sn = list(studies)

    def between(r):
        return float(np.nanmedian(np.concatenate([r.loc[studies[x], studies[y]].to_numpy().ravel() for i, x in enumerate(sn) for y in sn[i + 1:]])))
    W, H = 7.2, 3.7
    fig = plt.figure(figsize=(W, H))
    axc = fig.add_axes([1.05 / W, 0.95 / H, 2.75 / W, 2.35 / H]); axd = fig.add_axes([4.75 / W, 0.55 / H, 2.3 / W, 2.75 / H])
    Z = Mt.to_numpy(); imc = axc.imshow(Z, cmap=cmap, vmin=cfg["VMIN"], vmax=cfg["VMAX"], aspect="auto")
    for i in range(Z.shape[0]):
        for j in range(Z.shape[1]):
            axc.text(j, i, f"{Z[i, j]:.2f}", ha="center", va="center", fontsize=7, color="black" if Z[i, j] > 0.6 else "white")
    axc.set_xticks(range(Z.shape[1])); axc.set_xticklabels(Mt.columns, rotation=40, ha="right")
    axc.set_yticks(range(Z.shape[0])); axc.set_yticklabels(Mt.index); axc.tick_params(length=0)
    [s.set_visible(False) for s in axc.spines.values()]
    axc.set_title("Organoids resemble each other more than any retina set", fontsize=8, loc="left", x=-0.33, pad=6)
    cb = fig.colorbar(imc, ax=axc, fraction=0.05, pad=0.02); cb.set_label("median Spearman ρ", fontsize=7)
    for key, keyM, col, lab, bs in [("ann_all", "ann_match", "#2b6ca3", "annotated", between(Ra)),
                                    ("nov_all", "nov_match", "#d95f02", "novel", between(R["novel_allcells"]))]:
        jit = -0.25 if lab == "annotated" else 0.25
        axd.scatter(WK.week + jit, WK[key], s=14, color=col, zorder=3, lw=0)
        axd.scatter(WK.week + jit, WK[keyM], s=14, facecolor="none", edgecolor=col, lw=0.8, zorder=3)
        m = WK.groupby("week")[key].median(); axd.plot(m.index + jit, m.values, color=col, lw=1, zorder=2)
        axd.axhline(bs, color=col, ls="--", lw=0.8)
        if lab == "annotated":
            axd.text(38.8, bs + 0.008, "retina vs retina", color=col, fontsize=7, ha="right", va="bottom")
        else:
            axd.text(35, bs - 0.008, "retina vs retina", color=col, fontsize=7, ha="center", va="top")
        axd.text(38.8, m.values[-1] - 0.035, lab, color=col, fontsize=7, ha="right", va="top")
    axd.set_xlabel("Organoid age (weeks)"); axd.set_ylabel(f"Median ρ with {len(ret_cols)} retina libraries")
    axd.set_xticks([20, 26, 28, 32, 38]); axd.set_ylim(0.15, 0.72)
    axd.set_title("No gain in similarity with age", fontsize=8, loc="left", pad=6)
    axd.scatter([], [], s=14, color="grey", label="all cells"); axd.scatter([], [], s=14, facecolor="none", edgecolor="grey", label="retina composition")
    axd.legend(loc="upper left", handletextpad=0.2, borderaxespad=0.1)
    fig.text(0.005, 3.55 / H, "c", fontweight="bold", fontsize=10); fig.text(4.2 / W, 3.55 / H, "d", fontweight="bold", fontsize=10)
    fig.savefig(out / "fig_organoid_vs_retina_by_week.png"); plt.close(fig)
    print(f"features: annotated {(keep & ~nov).sum():,}, novel {(keep & nov).sum():,} -> {out}")
    return R, WK, Mt


if __name__ == "__main__":
    main()
