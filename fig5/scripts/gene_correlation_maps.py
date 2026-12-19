"""
gene_correlation_maps.py
========================
Gene-level (expression) counterpart of splicing_correlation_maps.py: sample-by-sample similarity of adult retina and
all19 retinal organoids from gene counts, for the same libraries.

  adult retina, short read : recount3 gene_sums (G026) for the 43 neural-retina libraries; base-pair coverage divided
                             by the gene's exonic length -> TPM-like (molecule-proportional)
  adult retina, Iso-Seq    : Riepe 2024 IsoQuant transcript-model counts summed per gene (3 donors)
  organoids                : FLIGHT-seq pseudobulk UMIs per gene per library (all chains of the gene), all cells and
                             composition-matched to adult retina (same weights as the splicing maps)
Genes: protein-coding, nuclear, matched by Ensembl gene id (version stripped), expressed (>= MIN_CPM in >= MIN_FRAC of
retina or of organoid libraries). Values log2(CPM + 1).

Outputs (RES_DIR/gene_correlation_maps): spearman_gene_{allcells,matched}.tsv, gene_pca_scores.tsv,
organoid_vs_retina_gene_vs_splicing.tsv, fig_gene_correlation.pdf
Uses splicing_correlation_maps.py and nova05_known_isoforms.py (same folder).
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import splicing_correlation_maps as sc   # noqa: E402
import nova05_known_isoforms as nv       # noqa: E402

# ============================== CONFIG ======================================
CONFIG = dict(sc.CONFIG)
CONFIG.update({
    "GENE_DIR": Path(os.environ.get("GENE_DIR", sc.CONFIG["RES_DIR"] / "gene_correlation_maps")),
    "GENE_GTF": Path(os.environ.get("GENE_GTF", sc.CONFIG["RECOUNT_DIR"] / "human.gene_sums.G026.gtf.gz")),
    "GENE_TYPES": ["protein_coding"],
    "MIN_CPM": 1.0, "MIN_FRAC": 0.5,
    "N_HVG": 2000,                         # most variable genes (across short-read retina + organoids) for PCA
    "VMIN": 0.5, "VMAX": 0.95,
    "SPLICE_TABLE": Path(os.environ.get("SPLICE_TABLE", sc.CONFIG["RES_DIR"] / "correlation_maps" /
                                        "organoid_vs_retina_median_spearman_by_library.tsv")),
    "STUDY_NAMES": {"SRP015336": "Farkas 2013", "SRP098761": "Li 2014", "SRP222833": "Schumacker 2020"},
    "COLORS": {"early": "#F6C28B", "intermediate": "#E08A2E", "adult": "#9C4F12", "retina": "#1B8A7A",
               "isoseq": "#6A51A3", "gene": "#4D4D4D", "splice": "#2166AC"},
    "FORMATS": ["pdf"],
    "SIZES": (8, 7, 6.5),
})
# ============================================================================

import gzip                             # noqa: E402
import re                               # noqa: E402
import numpy as np                      # noqa: E402
import pandas as pd                     # noqa: E402
from scipy import sparse                # noqa: E402
import matplotlib                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt         # noqa: E402

strip = lambda g: str(g).split(".")[0]   # noqa: E731


def gene_annotation(cfg):
    rows = []
    with gzip.open(cfg["GENE_GTF"], "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            a = dict(re.findall(r'(\S+) "([^"]*)"', f[8]))
            rows.append((strip(a["gene_id"]), a.get("gene_name"), a.get("gene_type"), f[0], int(f[5])))
    return pd.DataFrame(rows, columns=["gene", "symbol", "type", "chrom", "bp_length"]).drop_duplicates("gene").set_index("gene")


def retina_shortread(cfg, ann):
    libs = pd.read_csv(cfg["RETINA_LIBS"], sep="\t")
    out = []
    for proj in cfg["STUDIES"]:
        G = pd.read_csv(cfg["RECOUNT_DIR"] / f"sra.gene_sums.{proj}.G026.gz", sep="\t", comment="#", index_col=0)
        G.index = G.index.map(strip); G = G.groupby(level=0).sum()
        keep = [e for e in libs[libs.project == proj].external_id if e in G.columns]
        out.append(G[keep])
    G = pd.concat(out, axis=1)
    L = ann.bp_length.reindex(G.index)
    return G.div(L, axis=0).dropna(), libs           # coverage / exonic length ~ molecules


def retina_isoseq(cfg):
    T = nv.load_riepe(cfg)
    T["gene"] = T.riepe_gene.map(strip)
    return T.groupby("gene")[["s1", "s2", "s3"]].sum().rename(columns=lambda s: f"Riepe_{s}")


def organoid_genes(cfg):
    ch = nv.load_chains(cfg)
    pb = sparse.load_npz(cfg["OUT_DIR"] / "pb_lib_celltype.npz").tocsr().astype(np.float64)
    grp = pd.read_csv(cfg["OUT_DIR"] / "pb_lib_celltype_groups.tsv", sep="\t")
    genes = ch.gene_key.map(strip).to_numpy()
    ug, gi = np.unique(genes, return_inverse=True)
    A = sparse.csr_matrix((np.ones(len(gi)), (gi, np.arange(len(gi)))), shape=(len(ug), pb.shape[1]))
    GP = (A @ pb.T).tocsc()                          # genes x (library, cell type); pb is groups x chains
    libs = [l for l in grp["sample"].unique() if l not in cfg["EXCLUDE_LIBS"]]
    O_all, O_mat = {}, {}
    for l in libs:
        g = grp[grp["sample"] == l]
        O_all[l] = np.asarray(GP[:, g.index.to_numpy()].sum(1)).ravel()
        w = [(ix, cfg["MATCH_WEIGHTS"][ct], n) for ix, ct, n in zip(g.index, g.cell_type, g.n_cells)
             if ct in cfg["MATCH_WEIGHTS"] and n >= cfg["MIN_CT_CELLS"]]
        ws = sum(x[1] for x in w)
        O_mat[l] = sum(wt / ws * np.asarray(GP[:, ix].todense()).ravel() / n for ix, wt, n in w)
    return pd.DataFrame(O_all, index=ug), pd.DataFrame(O_mat, index=ug)


def cpm(X):
    return X.div(X.sum(0), axis=1) * 1e6


def main(cfg=CONFIG):
    out = cfg["GENE_DIR"]; out.mkdir(parents=True, exist_ok=True)
    ann = gene_annotation(cfg)
    R, libs = retina_shortread(cfg, ann); L = retina_isoseq(cfg); O, OM = organoid_genes(cfg)
    ok = ann[ann.type.isin(cfg["GENE_TYPES"]) & (ann.chrom != "chrM")].index
    genes = sorted(set(ok) & set(R.index) & set(O.index))
    R, O, OM = cpm(R.loc[genes]), cpm(O.loc[genes]), cpm(OM.loc[genes])
    L = cpm(L.reindex(genes).fillna(0))
    expr = ((R >= cfg["MIN_CPM"]).mean(1) >= cfg["MIN_FRAC"]) | ((O >= cfg["MIN_CPM"]).mean(1) >= cfg["MIN_FRAC"])
    genes = expr[expr].index
    X = np.log2(pd.concat([R, L, O], axis=1).loc[genes] + 1); XM = np.log2(pd.concat([R, L, OM], axis=1).loc[genes] + 1)
    C = {"allcells": X.corr(method="spearman"), "matched": XM.corr(method="spearman")}
    smp = pd.read_csv(cfg["SAMPLES_TSV"], sep="\t").set_index("sample")
    ret, lr, org = list(R.columns), list(L.columns), sorted(O.columns, key=lambda s: (smp.loc[s, "age_week"], s))
    proj = dict(zip(libs.external_id, libs.project))
    ret = sorted(ret, key=lambda s: (proj[s], s))
    order = ret + lr + org
    for k, c in C.items():
        c.loc[order, order].round(4).to_csv(out / f"spearman_gene_{k}.tsv", sep="\t")
    # PCA on the most variable genes (short-read retina + organoids), Iso-Seq projected
    fit = ret + org
    v = X[fit].var(1).sort_values(ascending=False).index[:cfg["N_HVG"]]
    Y = X.loc[v, fit]; mu = Y.mean(1)
    U, S, Vt = np.linalg.svd((Y.sub(mu, axis=0)).T.to_numpy(), full_matrices=False); ve = S ** 2 / (S ** 2).sum()
    P = pd.DataFrame(np.vstack([(Y.sub(mu, axis=0)).T.to_numpy() @ Vt[:3].T,
                                (X.loc[v, lr].sub(mu, axis=0)).T.to_numpy() @ Vt[:3].T]), index=fit + lr, columns=["PC1", "PC2", "PC3"])
    kind = {**{s: "retina" for s in ret}, **{s: "isoseq" for s in lr}, **{s: smp.loc[s, "stage"] for s in org}}
    P["group"] = P.index.map(kind); P["study"] = P.index.map(lambda s: cfg["STUDY_NAMES"].get(proj.get(s), ""))
    P.round(4).to_csv(out / "gene_pca_scores.tsv", sep="\t")
    # organoid similarity to retina: genes vs splicing
    SP = pd.read_csv(cfg["SPLICE_TABLE"], sep="\t").set_index("sample")
    WK = pd.DataFrame({"week": smp.loc[org, "age_week"],
                       "gene_all": [np.median(C["allcells"].loc[s, ret]) for s in org],
                       "gene_matched": [np.median(C["matched"].loc[s, ret]) for s in org],
                       "gene_isoseq": [np.median(C["allcells"].loc[s, lr]) for s in org],
                       "splice_annotated_all": SP.reindex(org).ann_all.values,
                       "splice_annotated_matched": SP.reindex(org).ann_match.values,
                       "splice_annotated_isoseq": SP.reindex(org).ann_all_riepe.values}, index=org)
    WK.round(4).to_csv(out / "organoid_vs_retina_gene_vs_splicing.tsv", sep="\t")
    within = lambda c, a, b: float(np.median(c.loc[a, b].to_numpy()[~np.eye(len(a), dtype=bool)] if a == b else c.loc[a, b].to_numpy()))  # noqa: E731
    stats = {"genes": len(genes), "hvg": len(v), "pc_var": ve[:3].round(3).tolist(),
             "retina_vs_retina": within(C["allcells"], ret, ret), "organoid_vs_organoid": within(C["allcells"], org, org),
             "organoid_vs_retina_all": within(C["allcells"], org, ret), "organoid_vs_retina_matched": within(C["matched"], org, ret),
             "isoseq_vs_retina": within(C["allcells"], lr, ret), "isoseq_vs_organoid": within(C["allcells"], lr, org)}
    pd.Series(stats).to_json(out / "gene_correlation_summary.json", indent=1)
    fig = draw(cfg, C, P, ve, WK, ret, lr, org, proj, smp)
    return C, P, WK, stats, fig


def draw(cfg, C, P, ve, WK, ret, lr, org, proj, smp):
    b, m, s_ = cfg["SIZES"]; K = cfg["COLORS"]
    plt.rcParams.update({"font.size": b, "axes.titlesize": b, "axes.labelsize": b, "legend.fontsize": m,
                         "xtick.labelsize": s_, "ytick.labelsize": s_, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.6, "legend.frameon": False, "axes.titlelocation": "left",
                         "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42})
    W, H = 7.2, 6.6
    fig = plt.figure(figsize=(W, H))
    ax_in = lambda x, top, w, h: fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H])   # noqa: E731
    letter = lambda x, top, t: fig.text(x / W, 1 - top / H, t, fontweight="bold", fontsize=b + 1, va="top")  # noqa: E731
    order = ret + lr + org
    study = {s: cfg["STUDY_NAMES"][proj[s]] for s in ret}
    gl = [f"Retina, {study[s]}" for s in ret] + ["Retina, Iso-Seq"] * len(lr) + \
         [f"Organoid w{cfg_stage(smp, s)}" for s in org]
    gcol = {"Retina, Farkas 2013": "#0B5D52", "Retina, Li 2014": K["retina"], "Retina, Schumacker 2020": "#8FD0C4",
            "Retina, Iso-Seq": K["isoseq"], "Organoid w20–21": K["early"], "Organoid w26–32": K["intermediate"],
            "Organoid w38": K["adult"]}
    bounds = [0] + [i for i in range(1, len(gl)) if gl[i] != gl[i - 1]] + [len(gl)]
    cmap = plt.get_cmap("viridis").copy(); cmap.set_bad("#d9d9d9")
    side = 2.35
    axs = [ax_in(1.55, 0.3, side, side), ax_in(1.55 + side + 0.35, 0.3, side, side)]
    for ax, k, title in [(axs[0], "allcells", "Organoids: all cells"), (axs[1], "matched", "Organoids: retina cell composition")]:
        A = C[k].loc[order, order].to_numpy().copy(); np.fill_diagonal(A, np.nan)
        im = ax.imshow(A, cmap=cmap, vmin=cfg["VMIN"], vmax=cfg["VMAX"], interpolation="nearest", aspect="auto")
        for bb in bounds[1:-1]:
            ax.axhline(bb - 0.5, color="white", lw=0.5); ax.axvline(bb - 0.5, color="white", lw=0.5)
        for b0, b1 in zip(bounds[:-1], bounds[1:]):
            ax.add_patch(plt.Rectangle((-2.7, b0 - 0.5), 1.9, b1 - b0, color=gcol[gl[b0]], clip_on=False, lw=0))
            ax.add_patch(plt.Rectangle((b0 - 0.5, -2.7), b1 - b0, 1.9, color=gcol[gl[b0]], clip_on=False, lw=0))
        ax.set_xticks([]); ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
        ax.set_xlim(-0.5, len(order) - 0.5); ax.set_ylim(len(order) - 0.5, -0.5); ax.set_title(title, pad=8)
    for b0, b1 in zip(bounds[:-1], bounds[1:]):
        yy = (b0 + b1 - 1) / 2 + (-1.2 if gl[b0] == "Retina, Iso-Seq" else 1.2 if gl[b0] == "Organoid w20–21" else 0)
        axs[0].text(-3.4, yy, f"{gl[b0]} ({b1 - b0})", ha="right", va="center", fontsize=m)
    cax = ax_in(1.55 + side + 0.35 + side + 0.15, 0.6, 0.08, side - 0.6)
    cb = fig.colorbar(im, cax=cax, extend="both"); cb.set_label("Spearman ρ of gene expression", fontsize=m)
    letter(0.0, 0.0, "a"); letter(1.55 + side + 0.15, 0.0, "b")
    # c: PCA
    top2 = 0.3 + side + 0.65
    axc = ax_in(0.45, top2 + 0.2, 2.2, 2.2)
    for st, mk in zip(["Farkas 2013", "Li 2014", "Schumacker 2020"], ["o", "s", "^"]):
        q = P[(P.group == "retina") & (P.study == st)]
        axc.scatter(q.PC1, q.PC2, s=11, marker=mk, fc="none", ec=K["retina"], lw=0.7, label=f"Retina, {st}")
    q = P[P.group == "isoseq"]; axc.scatter(q.PC1, q.PC2, s=22, marker="D", c=K["isoseq"], lw=0, label="Retina, Iso-Seq (projected)")
    for stg, lab in [("early", "w20–21"), ("intermediate", "w26–32"), ("adult", "w38")]:
        q = P[P.group == stg]; axc.scatter(q.PC1, q.PC2, s=14, c=K[stg], ec="0.3", lw=0.3, label=f"Organoid {lab}")
    axc.set_xticks([]); axc.set_yticks([]); axc.margins(0.08)
    axc.set_xlabel(f"PC1 ({ve[0] * 100:.0f}%)"); axc.set_ylabel(f"PC2 ({ve[1] * 100:.0f}%)")
    axc.set_title(f"Gene expression PCA ({cfg['N_HVG']} variable genes)")
    axc.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), handletextpad=0.2, labelspacing=0.35, borderaxespad=0)
    letter(0.0, top2, "c")
    # d: genes vs splicing, similarity to retina by week (short-read and Iso-Seq retina as reference)
    axd = ax_in(4.85, top2 + 0.2, 2.25, 2.2)
    for key, col, filled, lab in [("gene_all", K["gene"], True, "genes, vs retina RNA-seq"),
                                  ("gene_isoseq", K["gene"], False, "genes, vs retina Iso-Seq"),
                                  ("splice_annotated_all", K["splice"], True, "splice sites, vs retina RNA-seq"),
                                  ("splice_annotated_isoseq", K["splice"], False, "splice sites, vs retina Iso-Seq")]:
        axd.scatter(WK.week, WK[key], s=12, fc=col if filled else "white", ec=col, lw=0.7, label=lab, zorder=3)
        mm = WK.groupby("week")[key].median(); axd.plot(mm.index, mm.values, color=col, lw=0.9, ls="-" if filled else (0, (2, 1.5)))
    axd.set_ylim(0, 1); axd.set_xticks([20, 26, 29, 32, 38]); axd.set_xlabel("Organoid age (weeks)")
    axd.set_ylabel("Organoid–retina median Spearman ρ")
    axd.set_title("Similarity to retina: genes vs splicing")
    axd.legend(loc="lower left", handletextpad=0.2, labelspacing=0.3, borderaxespad=0.2)
    letter(4.3, top2, "d")
    for fmt in cfg["FORMATS"]:
        fig.savefig(cfg["GENE_DIR"] / f"fig_gene_correlation.{fmt}")
    return fig


def cfg_stage(smp, s):
    return {"early": "20–21", "intermediate": "26–32", "adult": "38"}[smp.loc[s, "stage"]]


if __name__ == "__main__":
    main()
