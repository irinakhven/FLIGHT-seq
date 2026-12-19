#!/usr/bin/env python3
"""
cmp08_exact_isoforms.py — isoforms per cell counting only UMIs whose reads were
assigned by GENCODE splice-chain matching (pass 1: fsm_exact + monoexon), i.e.
with the bestmatch-fallback UMIs removed.

The matrix builder writes one matrix with all tiers mixed, and the assignment
reason only per transcript (*_gencode_isoform_reason_counts.tsv, all barcodes),
not per cell. So per isoform i, p_i = pass-1 reads / all reads, and for a cell
with n_ci UMIs on isoform i the number of isoforms it detects from splice-chain
UMIs alone is estimated as its expectation

    E[# isoforms] = sum_i 1 - (1 - p_i) ^ n_ci

(UMIs of one isoform assumed to carry the transcript-wide reason mix; exact for
isoforms with p = 0 or 1). EXACT_MIN_SHARE gives a second, deterministic count:
isoforms whose reads are >= that share pass-1, counted on all their UMIs.
A cell-exact count needs the builder rerun without the fallback tier.

Per depth (raw, and every cell multinomially downsampled to DEPTHS UMIs):
    isoforms_all, isoforms_exact (expectation), isoforms_exact_det (share filter),
    genes_all, genes_exact, iso_per_gene_all, iso_per_gene_exact

Outputs: qc/exact_isoforms_per_cell.csv.gz, qc/exact_isoforms_summary.csv,
figures/fig3_exact_chain_isoforms.{pdf,png}

    python cmp08_exact_isoforms.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp

# =============================================================================
# CONFIG
# =============================================================================
OUT_DIR = os.environ.get("CMP_OUT", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_embedding_explorer/tenx_vs_flight")
BD_RETORG_DIR = os.environ.get("BD_RETORG_DIR", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis")
EXACT_REASONS = ["fsm_exact", "monoexon"]     # pass 1 of the builder
DEPTHS = ["raw", 1000, 2000, 3000, 5000, 8000]
HEADLINE_DEPTH = 3000
EXACT_MIN_SHARE = 0.5
SEED = 0

# =============================================================================
sys.path.insert(0, BD_RETORG_DIR)
from bd_retorg.downsample import downsample_to_target   # noqa: E402


def exact_share(s, iso_ids):
    r = pd.read_csv(os.path.join(OUT_DIR, "assignment", f"{s}_gencode_isoform_reason_counts.tsv"),
                    sep="\t", index_col=0).reindex(iso_ids).fillna(0)
    tot = r["total"].replace(0, np.nan)
    return (r[EXACT_REASONS].sum(1) / tot).fillna(0).to_numpy()


def gene_indicator(genes):
    codes, uniq = pd.factorize(pd.Series(genes).fillna("NA").astype(str))
    return sp.csr_matrix((np.ones(len(codes), np.float32), (np.arange(len(codes)), codes)),
                         shape=(len(codes), len(uniq)))


def counts(X, p, G):
    """Per cell: isoforms/genes from all UMIs, expected from pass-1 UMIs, share-filtered."""
    X = sp.csr_matrix(X)
    B = (X > 0).astype(np.float32)
    iso_all = np.asarray(B.sum(1)).ravel()
    gen_all = np.asarray(((B @ G) > 0).sum(1)).ravel()
    # P(isoform seen with >= 1 pass-1 UMI) per nonzero entry
    P = X.copy().astype(np.float64)
    P.data = 1.0 - np.power(1.0 - p[P.indices], P.data)
    iso_ex = np.asarray(P.sum(1)).ravel()
    # gene detected from pass-1 UMIs: 1 - prod_i (1 - P_ci) over its isoforms
    L = P.copy()
    L.data = np.log(np.clip(1.0 - L.data, 1e-12, 1.0))
    LG = sp.csr_matrix(L @ G)
    LG.data = 1.0 - np.exp(LG.data)
    gen_ex = np.asarray(LG.sum(1)).ravel()
    keep = (p >= EXACT_MIN_SHARE).astype(np.float32)
    iso_det = np.asarray((B @ sp.diags(keep)).sum(1)).ravel()
    return dict(isoforms_all=iso_all, genes_all=gen_all, isoforms_exact=iso_ex,
                genes_exact=gen_ex, isoforms_exact_det=iso_det,
                iso_per_gene_all=iso_all / np.maximum(gen_all, 1),
                iso_per_gene_exact=iso_ex / np.maximum(gen_ex, 1e-9))


def main():
    import anndata as ad
    f = pd.read_csv(os.path.join(OUT_DIR, "cmp_sample_factors.csv"), index_col=0)
    rows = []
    for s in f.index:
        a = ad.read_h5ad(os.path.join(OUT_DIR, "cells", f"{s}_iso.h5ad"))
        X = sp.csr_matrix(a.X)
        p = exact_share(s, a.var_names)
        G = gene_indicator(a.var["associated_gene"].values)
        tot = np.asarray(X.sum(1)).ravel()
        for D in DEPTHS:
            if D == "raw":
                Xd, ok = X, np.ones(X.shape[0], bool)
            else:
                Xd, _ = downsample_to_target(X, D, seed=SEED)
                ok = tot >= D
            c = counts(Xd[ok], p, G)
            df = pd.DataFrame(c)
            df.insert(0, "barcode", a.obs_names[ok])
            df.insert(0, "depth", str(D))
            df.insert(0, "platform", f.loc[s, "platform"])
            df.insert(0, "sample", s)
            rows.append(df)
        d = rows[-len(DEPTHS) + DEPTHS.index(HEADLINE_DEPTH)]
        print(f"{s:7s} @{HEADLINE_DEPTH}: isoforms all {d.isoforms_all.median():6.0f}  "
              f"pass-1 only {d.isoforms_exact.median():6.0f}  "
              f"(share>={EXACT_MIN_SHARE}: {d.isoforms_exact_det.median():6.0f})  "
              f"iso/gene {d.iso_per_gene_all.median():.2f} -> {d.iso_per_gene_exact.median():.2f}")
    out = pd.concat(rows, ignore_index=True)
    out.to_csv(os.path.join(OUT_DIR, "qc", "exact_isoforms_per_cell.csv.gz"), index=False,
               compression="gzip")
    summ = (out.groupby(["sample", "platform", "depth"])
               .agg(n_cells=("barcode", "size"), **{c: (c, "median") for c in
                    ["isoforms_all", "isoforms_exact", "isoforms_exact_det", "genes_all",
                     "genes_exact", "iso_per_gene_all", "iso_per_gene_exact"]})
               .reset_index())
    summ.to_csv(os.path.join(OUT_DIR, "qc", "exact_isoforms_summary.csv"), index=False)
    figure(out, summ)


def figure(cells, summ):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import cmp07_figures as F                      # shared style + colours
    COL, INK2, INK3 = F.COL, F.INK2, F.INK3

    fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.0), gridspec_kw=dict(wspace=0.6))
    fig.subplots_adjust(left=0.11, right=0.98, top=0.87, bottom=0.27)

    # a: per-sample medians @HEADLINE_DEPTH, all UMIs vs pass-1 only, paired
    ax = axs[0]; F.tag(ax, "a")
    h = summ[summ.depth == str(HEADLINE_DEPTH)]
    rng = np.random.default_rng(1)
    for k, p in enumerate(["FLIGHT-seq", "10x"]):
        d = h[h.platform == p]
        x0 = 2 * k + rng.uniform(-0.1, 0.1, len(d))
        for xa, (_, r) in zip(x0, d.iterrows()):
            ax.plot([xa, xa + 1], [r.isoforms_all, r.isoforms_exact], color=COL[p],
                    lw=0.7, alpha=0.5)
        ax.scatter(x0, d.isoforms_all, s=18, facecolor="white", edgecolor=COL[p], lw=1, zorder=3)
        ax.scatter(x0 + 1, d.isoforms_exact, s=18, color=COL[p], edgecolor="white", lw=0.5, zorder=3)
    ax.set_xticks([0, 1, 2, 3], ["all\nUMIs", "splice-\nchain", "all\nUMIs", "splice-\nchain"])
    ax.text(0.5, -0.32, "FLIGHT-seq (13)", transform=ax.get_xaxis_transform(), ha="center",
            color=COL["FLIGHT-seq"], fontsize=6.5)
    ax.text(2.5, -0.32, "10x-PacBio (2)", transform=ax.get_xaxis_transform(), ha="center",
            color=COL["10x"], fontsize=6.5)
    ax.set_xlim(-0.5, 3.5); ax.grid(axis="x", visible=False)
    ax.set_ylabel(f"median isoforms per cell\n(@{HEADLINE_DEPTH:,} UMIs)")
    ax.set_title("Isoforms per cell")

    # b: saturation, pass-1 only (solid) and all (dashed)
    ax = axs[1]; F.tag(ax, "b")
    sat = summ[summ.depth != "raw"].copy()
    sat["D"] = sat.depth.astype(int)
    for s, d in sat.groupby("sample"):
        d = d[d.n_cells >= 100].sort_values("D")
        p = d.platform.iloc[0]
        w, al = (1.4, 1) if p == "10x" else (0.8, 0.6)
        ax.plot(d.D, d.isoforms_exact, color=COL[p], lw=w, alpha=al)
        ax.plot(d.D, d.isoforms_all, color=COL[p], lw=0.6, alpha=0.35 * al + 0.1, ls="--")
    ax.set_xscale("log"); ax.set_xticks([1000, 3000, 8000], ["1k", "3k", "8k"]); ax.minorticks_off()
    ax.set_xlabel("UMIs per cell (downsampled)"); ax.set_ylabel("median isoforms per cell")
    ax.set_title("Saturation")
    ax.plot([], [], color=INK2, lw=1.2, label="splice-chain UMIs")
    ax.plot([], [], color=INK2, lw=0.6, ls="--", label="all UMIs")
    ax.legend(frameon=False, loc="upper left", fontsize=6)

    # c: isoforms per detected gene
    ax = axs[2]; F.tag(ax, "c")
    for k, p in enumerate(["FLIGHT-seq", "10x"]):
        d = h[h.platform == p]
        x0 = 2 * k + rng.uniform(-0.1, 0.1, len(d))
        for xa, (_, r) in zip(x0, d.iterrows()):
            ax.plot([xa, xa + 1], [r.iso_per_gene_all, r.iso_per_gene_exact], color=COL[p],
                    lw=0.7, alpha=0.5)
        ax.scatter(x0, d.iso_per_gene_all, s=18, facecolor="white", edgecolor=COL[p], lw=1, zorder=3)
        ax.scatter(x0 + 1, d.iso_per_gene_exact, s=18, color=COL[p], edgecolor="white", lw=0.5, zorder=3)
    ax.set_xticks([0, 1, 2, 3], ["all\nUMIs", "splice-\nchain", "all\nUMIs", "splice-\nchain"])
    ax.text(0.5, -0.32, "FLIGHT-seq", transform=ax.get_xaxis_transform(), ha="center",
            color=COL["FLIGHT-seq"], fontsize=6.5)
    ax.text(2.5, -0.32, "10x-PacBio", transform=ax.get_xaxis_transform(), ha="center",
            color=COL["10x"], fontsize=6.5)
    ax.set_xlim(-0.5, 3.5); ax.grid(axis="x", visible=False)
    ax.set_ylabel(f"isoforms per detected gene\n(per cell, @{HEADLINE_DEPTH:,} UMIs)")
    ax.set_title("Isoforms per gene")
    F.save(fig, "fig3_exact_chain_isoforms")


if __name__ == "__main__":
    main()
