#!/usr/bin/env python3
"""Per-sample consistency / outlier QC for the pooled organoid catalogue.

Uses the per-sample pseudobulk UMI columns of the stage-filter presence table
(all models that passed the 3'-end filter, i.e. BEFORE the stage filter, so the
stage filter itself cannot make samples look alike).

Outputs (OUT_DIR): sample_qc.tsv, gene_corr.tsv, isoform_usage_dist.tsv,
pca_gene.tsv, pca_isoform.tsv, sample_consistency.png/.svg
"""
import os, re, json, math
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pathlib import Path
DATA = Path(os.environ.get("FLIGHTSEQ_DATA", Path(__file__).resolve().parents[2] / "data"))
CONFIG = dict(
    PRESENCE=os.environ.get("PRESENCE", str(DATA / "figure3/ED4m/presence.tsv.gz")),
    SAMPLES=os.environ.get("SAMPLES", str(DATA / "atlases/all19/sample_design.tsv")),
    INDEX_LOG=os.environ.get("INDEX_LOG", ""),
    OUT_DIR=os.environ.get("OUT_DIR", "results/ED4m"),
    # 4-bin design; weeks -> bin
    BINS=os.environ.get("BINS", "early:20-21,w26-28:26-28,w29-32:29-32,adult:38"),
    MIN_MEAN_CPM=float(os.environ.get("MIN_MEAN_CPM", 10)),
    N_HVG=int(os.environ.get("N_HVG", 2000)),
    ISO_MIN_GENE_UMI=int(os.environ.get("ISO_MIN_GENE_UMI", 50)),   # in EVERY sample
    ISO_MIN_USAGE=float(os.environ.get("ISO_MIN_USAGE", 0.05)),      # pooled usage for an isoform to count
)

PAL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def bins_of(spec):
    out = []
    for part in spec.split(","):
        name, rng = part.split(":")
        lo, hi = (rng.split("-") + [rng])[:2]
        out.append((name, int(lo), int(hi)))
    return out


def main(cfg):
    os.makedirs(cfg["OUT_DIR"], exist_ok=True)
    st = pd.read_csv(cfg["SAMPLES"], sep="\t", dtype=str)
    st["age_week"] = st.age_week.astype(int)
    B = bins_of(cfg["BINS"])
    st["bin"] = [next((n for n, lo, hi in B if lo <= w <= hi), "other") for w in st.age_week]
    samples = st["sample"].tolist()
    cols = [f"umi_{s}" for s in samples]
    P = pd.read_csv(cfg["PRESENCE"], sep="\t", usecols=["model_id", "gene_name", "category"] + cols)
    P = P[["model_id", "gene_name", "category"] + cols].rename(columns=dict(zip(cols, samples)))
    X = P[samples].astype(float)

    # ---------- basic QC ----------
    idx = {}
    if os.path.exists(cfg["INDEX_LOG"]):
        for l in open(cfg["INDEX_LOG"]):
            m = re.search(r"\] (\S+): ([\d,]+) indexed -> ([\d,]+) kept, ([\d,]+) barcodes", l)
            if m:
                idx[m.group(1)] = [int(m.group(i).replace(",", "")) for i in (2, 3, 4)]
    g = X.groupby(P.gene_name).sum()
    tot = g.sum()
    mt = g[g.index.str.startswith("MT-")].sum() / tot
    ribo = g[g.index.str.match(r"^RP[SL]\d")].sum() / tot
    qc = pd.DataFrame({
        "age_week": st.set_index("sample").age_week, "bin": st.set_index("sample").bin,
        "batch": st.set_index("sample").organoid_batch, "condition": st.set_index("sample").condition,
        "umis_3endkept_models": tot.astype(int), "genes_ge10umi": (g >= 10).sum(),
        "models_ge2umi": (X >= 2).sum(), "frac_mito": mt.round(4), "frac_ribo": ribo.round(4),
    })
    if idx:
        qc["reads_indexed"] = [idx.get(s, [np.nan] * 3)[0] for s in samples]
        qc["reads_dedup_kept"] = [idx.get(s, [np.nan] * 3)[1] for s in samples]
        qc["dedup_keep_rate"] = (qc.reads_dedup_kept / qc.reads_indexed).round(3)

    # ---------- gene-level pseudobulk ----------
    g = g[~g.index.str.startswith("MT-")]
    cpm = g / g.sum() * 1e6
    cpm = cpm[cpm.mean(axis=1) >= cfg["MIN_MEAN_CPM"]]
    L = np.log2(cpm + 1)
    hv = L.var(axis=1).sort_values(ascending=False).index[: cfg["N_HVG"]]
    Lh = L.loc[hv]
    C = Lh.corr(method="pearson")
    C.round(4).to_csv(f"{cfg['OUT_DIR']}/gene_corr.tsv", sep="\t")
    Z = (Lh.T - Lh.T.mean())
    U, S, Vt = np.linalg.svd(Z.values, full_matrices=False)
    ve = S ** 2 / (S ** 2).sum()
    pg = pd.DataFrame(U[:, :4] * S[:4], index=samples, columns=[f"PC{i+1}" for i in range(4)])
    pg.round(3).to_csv(f"{cfg['OUT_DIR']}/pca_gene.tsv", sep="\t")

    # ---------- isoform usage ----------
    gsum = X.groupby(P.gene_name).transform("sum")
    ok_gene = (X.groupby(P.gene_name).sum() >= cfg["ISO_MIN_GENE_UMI"]).all(axis=1)
    ok_gene = ok_gene[ok_gene].index
    pooled_use = X.sum(axis=1) / X.groupby(P.gene_name).transform("sum").sum(axis=1)
    keep = P.gene_name.isin(ok_gene) & (pooled_use >= cfg["ISO_MIN_USAGE"])
    n_iso = keep.groupby(P.gene_name).sum()
    multi = n_iso[n_iso >= 2].index
    sel = keep & P.gene_name.isin(multi)
    F = (X[sel] / gsum[sel]).fillna(0)
    genes_sel = P.gene_name[sel]
    n = len(samples); D = np.zeros((n, n))
    Fv = F.values
    gcodes = pd.factorize(genes_sel)[0]
    ng = gcodes.max() + 1
    for i in range(n):
        for j in range(i + 1, n):
            tv = np.bincount(gcodes, weights=np.abs(Fv[:, i] - Fv[:, j]), minlength=ng) / 2
            D[i, j] = D[j, i] = tv.mean()
    Dd = pd.DataFrame(D, index=samples, columns=samples)
    Dd.round(4).to_csv(f"{cfg['OUT_DIR']}/isoform_usage_dist.tsv", sep="\t")
    Zf = F.T - F.T.mean()
    U2, S2, _ = np.linalg.svd(Zf.values, full_matrices=False)
    ve2 = S2 ** 2 / (S2 ** 2).sum()
    pi = pd.DataFrame(U2[:, :4] * S2[:4], index=samples, columns=[f"PC{i+1}" for i in range(4)])
    pi.round(3).to_csv(f"{cfg['OUT_DIR']}/pca_isoform.tsv", sep="\t")

    # ---------- per-sample consistency ----------
    stage = st.set_index("sample").stage
    binof = qc["bin"]
    for s in samples:
        same_b = [t for t in samples if t != s and binof[t] == binof[s]]
        same_st = [t for t in samples if t != s and stage[t] == stage[s]]
        other_st = [t for t in samples if stage[t] != stage[s]]
        qc.loc[s, "gene_r_same_stage"] = C.loc[s, same_st].mean()
        qc.loc[s, "gene_r_other_stage"] = C.loc[s, other_st].mean()
        qc.loc[s, "iso_d_same_stage"] = Dd.loc[s, same_st].mean()
        qc.loc[s, "iso_d_other_stage"] = Dd.loc[s, other_st].mean()
        qc.loc[s, "gene_nn"] = C.loc[s].drop(s).idxmax()
        qc.loc[s, "iso_nn"] = Dd.loc[s].drop(s).idxmin()
    qc["gene_PC1"], qc["gene_PC2"] = pg.PC1.round(2), pg.PC2.round(2)
    qc["iso_PC1"], qc["iso_PC2"] = pi.PC1.round(3), pi.PC2.round(3)
    for c in ["gene_r_same_stage", "gene_r_other_stage"]:
        qc[c] = qc[c].round(4)
    for c in ["iso_d_same_stage", "iso_d_other_stage"]:
        qc[c] = qc[c].round(4)
    qc.index.name = "sample"
    qc.to_csv(f"{cfg['OUT_DIR']}/sample_qc.tsv", sep="\t")
    meta = dict({k: v for k,v in cfg.items() if k not in ("PRESENCE","SAMPLES","INDEX_LOG","OUT_DIR")}, n_genes_expr=int(len(L)), n_hvg=int(len(hv)), gene_pc_var=[round(v, 3) for v in ve[:4]],
                n_iso_genes=int(len(multi)), n_iso_models=int(sel.sum()), iso_pc_var=[round(v, 3) for v in ve2[:4]])
    json.dump(meta, open(f"{cfg['OUT_DIR']}/config_used.json", "w"), indent=1)

    # ---------- figure ----------
    plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2,
                         "ytick.color": INK2, "axes.edgecolor": "#c2c2c2"})
    order = sorted(samples, key=lambda s: (qc.age_week[s], s))
    binnames = [b[0] for b in B]
    bcol = {b: PAL[i] for i, b in enumerate(binnames)}
    fig = plt.figure(figsize=(15, 11))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.32)
    lab = [f"{s} · w{qc.age_week[s]}" for s in order]

    def heat(ax, M, title, cmap, fmt):
        M = M.loc[order, order]
        im = ax.imshow(M.values, cmap=cmap)
        ax.set_xticks(range(len(order))); ax.set_xticklabels(lab, rotation=90, fontsize=7)
        ax.set_yticks(range(len(order))); ax.set_yticklabels(lab, fontsize=7)
        for k, s in enumerate(order):
            ax.get_xticklabels()[k].set_color(bcol.get(qc.bin[s], INK2))
            ax.get_yticklabels()[k].set_color(bcol.get(qc.bin[s], INK2))
        for i in range(len(order)):
            for j in range(len(order)):
                if i != j:
                    ax.text(j, i, fmt(M.values[i, j]), ha="center", va="center", fontsize=4.5, color=INK)
        ax.set_title(title, loc="left", fontsize=10, fontweight="bold")
        plt.colorbar(im, ax=ax, fraction=0.04, pad=0.02)

    heat(fig.add_subplot(gs[0, 0]), C, f"Gene pseudobulk: Pearson r (log2 CPM, top {len(hv)} variable genes)",
         "Blues", lambda v: f"{v:.3f}"[1:])
    heat(fig.add_subplot(gs[0, 1]), Dd, f"Isoform usage: mean within-gene distance (TVD, {len(multi)} genes)",
         "Oranges_r", lambda v: f"{v:.3f}"[1:])

    def pca(ax, Pc, var, title):
        for b in binnames:
            ss = [s for s in samples if qc.bin[s] == b]
            ax.scatter(Pc.loc[ss, "PC1"], Pc.loc[ss, "PC2"], s=70, color=bcol[b], edgecolor="white", lw=1.5,
                       label=b, zorder=3)
        for s in samples:
            ax.annotate(f"{s} w{qc.age_week[s]}", (Pc.PC1[s], Pc.PC2[s]), fontsize=7, color=INK2,
                        xytext=(4, 3), textcoords="offset points")
        ax.set_xlabel(f"PC1 ({var[0]*100:.0f}%)"); ax.set_ylabel(f"PC2 ({var[1]*100:.0f}%)")
        ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.set_title(title, loc="left", fontsize=10, fontweight="bold")
        ax.legend(frameon=False, fontsize=8)

    pca(fig.add_subplot(gs[1, 0]), pg, ve, "Gene pseudobulk PCA")
    pca(fig.add_subplot(gs[1, 1]), pi, ve2, "Isoform-usage PCA")
    fig.savefig(f"{cfg['OUT_DIR']}/sample_consistency.png", dpi=170, bbox_inches="tight")
    fig.savefig(f"{cfg['OUT_DIR']}/sample_consistency.svg", bbox_inches="tight")
    plt.close(fig)
    # ED4m uses the sample sheet order and a common diagonal for the two matrices.
    chart, ax = plt.subplots(figsize=(6.3, 5.2))
    chart.subplots_adjust(left=.25, right=.78, bottom=.08, top=.88)
    ticks = np.arange(len(samples))
    low = np.ma.masked_where(~np.tri(len(samples), k=-1, dtype=bool), C.loc[samples,samples].values)
    high = np.ma.masked_where(~np.tri(len(samples), k=-1, dtype=bool).T, Dd.loc[samples,samples].values)
    a = ax.imshow(low, cmap="Blues", vmin=.4, vmax=1, interpolation="none")
    b = ax.imshow(high, cmap="Oranges_r", vmin=.03, vmax=.14, interpolation="none")
    ax.set_xticks([])
    ax.set_yticks(ticks, [s.replace("_ribodepleted","_ribo").replace("_FS_ctrl","") for s in samples], fontsize=8)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for label, group in zip(ax.get_yticklabels(), st.stage):
        label.set_color(dict(early="#3297ee",intermediate="#1564bd",adult="#08306b").get(group, INK))
    for k, (im, title) in enumerate([(a,"Gene Pearson r (lower)"),(b,"Mean usage TVD (upper)")]):
        cb = chart.colorbar(im, cax=chart.add_axes([.81,.55-.35*k,.024,.27]))
        cb.set_label(title,fontsize=8)
    batch = pd.Categorical(st.organoid_batch.where(st.organoid_batch.str.startswith("LU-"),"External")).codes
    bar = ax.inset_axes([0,1.02,1,.04])
    bar.imshow(batch[None,:], aspect="auto", interpolation="none", cmap="tab10", vmin=0,vmax=batch.max())
    bar.set_axis_off()
    bar.text(-.02,.5,"Batch",transform=bar.transAxes,ha="right",va="center",fontsize=8)
    ax.set_title("m   Similarity between libraries", loc="left",pad=23,fontsize=11,fontweight="bold")
    chart.savefig(Path(cfg["OUT_DIR"])/"ED4m_similarity.pdf", bbox_inches="tight")
    plt.close(chart)
    print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main(CONFIG)
