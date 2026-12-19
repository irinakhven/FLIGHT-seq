#!/usr/bin/env python3
"""
ed7_cellcycle_isoforms.py
=========================
Extended Data figure: cell-cycle isoform switch in the std13 retinal organoid long-read atlas.

  A  UMAP of all cells coloured by cell-cycle phase (strict call from Scanpy scores)
  B  the same UMAP, S and G2/M cells coloured by annotated cell type
  C  transcript models of the five isoform pairs (5'->3', introns shortened)
  D  share of each gene's UMIs from the S-phase and resting isoform, by phase with bootstrap intervals

Pipeline
  1. isoform x cell counts from the 13 per-sample joint matrices (union of isoform ids),
     cells and UMAP from cells.csv.gz, low-quality labels removed (EXCLUDE_LABELS)
  2. gene counts = isoform counts summed by associated_gene (std13 annotation)
  3. Normalize non-rod cells to 1e4 and apply log1p. Score with Scanpy score_genes_cell_cycle
     (Tirosh 2016 lists, 2019 update, seed 0).
  4. strict call: S or G2/M when the score exceeds median + MAD_K * 1.4826 * MAD of the scored
     cells. A cell passing both gets the phase with the larger margin.
  5. panels A/B: every cell drawn; cells of NOT_CYCLING_AB types (photoreceptor lineage) and
     unscored cells shown as G1
     panel D: pooled UMI share per phase over cells not in PANEL_D_EXCLUDE (rods), with the
     strict calls of step 4
  6. panel C: exons/CDS of the ten transcripts from the GENCODE v49 GTF

Outputs (OUT_DIR): ED7_cellcycle_isoforms.pdf/.png, panel_A..D.pdf, source data CSVs
(cell_cycle_calls.csv, panel_D_shares.csv with share and interval bounds, panel_C_models.csv).

Run: python ed7_cellcycle_isoforms.py --out OUTPUT_DIRECTORY
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import argparse
import os
import re
import gzip
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmread

LR = f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled_full"
CONFIG = {
    "MATRIX_DIR": f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_std13_063/"
                  "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial_refined3p_v2/samples",
    "SAMPLES": ["BD174a", "BD180c", "BD201c", "BD14", "BD166b", "BD206a", "BD45_FS_ctrl", "BD46",
                "BD117c", "BD154", "BD132", "BD176c", "BD209c"],
    "CELLS_CSV": f"{LR}/data/std13/results/cells.csv.gz",          # index sample:barcode, cell_type, umap1/2
    "ANNOTATION": f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled/annotation/std13_isoform_annotation.tsv.gz",
    "GTF": f"{_FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf",
    "OUT_DIR": "ED7_cellcycle_isoforms",
    "CACHE": False,

    "EXCLUDE_LABELS": ["Low_quality", "Doublet_like", "Stressed", "Low_confidence"],
    "SCORE_EXCLUDE": ["Rod_photoreceptors"],
    "NOT_CYCLING_AB": ["Rod_photoreceptors", "Photoreceptor_precursors", "Cone_photoreceptors"],
    "PANEL_D_EXCLUDE": ["Rod_photoreceptors"],
    "MAD_K": 3.0,
    "SEED": 0,

    "N_BOOT": 200,                       # panel D: cell-level bootstrap of the pooled share (as in sphase_isoform_module.py)
    "CI": 95,
    "MIN_CELLS_CI": 5,                   # no interval below this many cells
    "D_SHOW_CI": True,                  # draw the intervals as whiskers in panel D

    # gene: (S-phase isoform, resting isoform), with the ENST ids used for panel C
    "PAIRS": {
        "UNG": (("UNG-201", "ENST00000242576", "UNG2, nuclear"), ("UNG-202", "ENST00000336865", "UNG1, mitochondrial")),
        "DUT": (("DUT-202", "ENST00000455976", "DUT-N, nuclear"), ("DUT-201", "ENST00000331200", "DUT-M, mitochondrial")),
        "MCM7": (("MCM7-201", "ENST00000303887", "full length"), ("MCM7-203", "ENST00000425308", "alternative first exon")),
        "PCNA": (("PCNA-201", "ENST00000379143", "proximal promoter"), ("PCNA-202", "ENST00000379160", "upstream first exon")),
        "CENPS": (("CENPS-201", "ENST00000309048", "138 aa"), ("CENPS-204", "ENST00000477755", "alternative first exon")),
    },
    "S_GENES": "MCM5 PCNA TYMS FEN1 MCM7 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 CENPU HELLS RFC2 POLR1B "
               "NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 CDC6 EXO1 TIPIN "
               "DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B MRPL36 E2F8".split(),
    "G2M_GENES": "HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 PIMREG "
                 "SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP CDCA3 JPT1 CDC20 "
                 "TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 KIF23 HMMR AURKA PSRC1 ANLN LBR "
                 "CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 CENPA".split(),

    # look
    "FIG_SIZE": (7.2, 6.3),              # inches, full page width
    "FONT": ["Arial", "Helvetica", "DejaVu Sans"],
    "FONT_SIZE": 7,
    "COL_PHASE": {"G1": "#d9d9d9", "S": "#e8710a", "G2M": "#5e3c99"},
    "COL_TYPE": {"Retinal_progenitors": ("Progenitors", "#7b1f7a"), "Cycling_cells": ("Cycling cells", "#e0119d"),
                 "Muller_glia": ("Müller glia", "#4a72e8"), "other": ("other", "#8c8c8c")},
    "COL_S_ISO": "#e8710a",
    "COL_REST_ISO": "#4d4d4d",
    "INTRON_FRAC": 0.035,                # panel C: each intron drawn as this fraction of the gene's width
}


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


# -----------------------------------------------------------------------------
# data
# -----------------------------------------------------------------------------
def load_counts(cfg, wanted):
    """Isoform x cell matrices of all samples -> cells x isoforms CSR on the union of isoform ids.
    Only barcodes in `wanted` (sample:barcode) are kept; the joint matrices hold every barcode."""
    cache = os.path.join(cfg["OUT_DIR"], "iso_counts.npz")
    cache_ids = os.path.join(cfg["OUT_DIR"], "iso_counts_ids.npz")
    if cfg["CACHE"] and os.path.exists(cache) and os.path.exists(cache_ids):
        log("loading cached counts")
        z = np.load(cache_ids, allow_pickle=True)
        return sp.load_npz(cache).tocsr(), z["cells"].astype(str), z["isos"].astype(str)
    blocks, cells, iso_index = [], [], {}
    for s in cfg["SAMPLES"]:
        d = os.path.join(cfg["MATRIX_DIR"], s)
        isos = pd.read_csv(os.path.join(d, f"{s}_joint_isoforms.txt"), header=None)[0].astype(str).values
        bcs = pd.read_csv(os.path.join(d, f"{s}_joint_cells.txt"), header=None)[0].astype(str).values
        ids = np.array([f"{s}:{b}" for b in bcs])
        sel = np.where(np.isin(ids, list(wanted)))[0]
        m = mmread(os.path.join(d, f"{s}_joint_umi_corrected_isoform_matrix.mtx")).tocsc()[:, sel].tocoo()  # isoforms x cells
        cols = np.array([iso_index.setdefault(i, len(iso_index)) for i in isos])
        blocks.append((m.col, cols[m.row], m.data, len(sel)))
        cells += list(ids[sel])
        log(f"  {s}: {len(sel)} of {len(bcs)} barcodes kept, {len(isos)} isoforms")
        del m
    n_iso, off, R, C, V = len(iso_index), 0, [], [], []
    for r, c, v, n in blocks:
        R.append(r + off); C.append(c); V.append(v); off += n
    X = sp.csr_matrix((np.concatenate(V).astype(np.float32), (np.concatenate(R), np.concatenate(C))), shape=(off, n_iso))
    isos = np.array(sorted(iso_index, key=iso_index.get))
    cells = np.array(cells)
    if cfg["CACHE"]:
        os.makedirs(cfg["OUT_DIR"], exist_ok=True)
        sp.save_npz(cache, X)
        np.savez(cache_ids, cells=cells, isos=isos)
    return X, cells, isos


def load_data(cfg):
    obs = pd.read_csv(cfg["CELLS_CSV"], index_col=0)
    obs = obs[~obs.cell_type.isin(cfg["EXCLUDE_LABELS"])]
    X, cells, isos = load_counts(cfg, set(obs.index))
    keep = pd.Index(cells).get_indexer(obs.index)
    if (keep < 0).any():
        raise ValueError(f"{(keep < 0).sum()} annotated cells missing from the count matrices")
    X = X[keep]
    ann = pd.read_csv(cfg["ANNOTATION"], sep="\t", low_memory=False).set_index("transcript_id").reindex(isos)
    gene = ann["associated_gene"].fillna("NA").astype(str).values
    tname = ann["transcript_name"].fillna("").astype(str).values
    genes = pd.unique(gene)                 # first-appearance (genomic) order; score_genes binning depends on it
    code = pd.Index(genes).get_indexer(gene)
    M = sp.csr_matrix((np.ones(len(code), np.float32), (np.arange(len(code)), code)), shape=(len(code), len(genes)))
    G = (X @ M).tocsr()
    log(f"{X.shape[0]} cells, {X.shape[1]} isoforms, {G.shape[1]} genes")
    return dict(X=X, G=G, obs=obs, genes=genes, gene=gene, tname=tname)


def score_cell_cycle(cfg, D):
    import anndata as ad
    import scanpy as sc
    obs = D["obs"]
    scored = ~obs.cell_type.isin(cfg["SCORE_EXCLUDE"]).values
    a = ad.AnnData(D["G"][scored].astype(np.float32), obs=obs.loc[scored, ["sample", "cell_type"]].copy())
    a.var_names = pd.Index(D["genes"]).astype(str)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sg = [g for g in cfg["S_GENES"] if g in a.var_names]
    gg = [g for g in cfg["G2M_GENES"] if g in a.var_names]
    log(f"scoring {scored.sum()} cells with {len(sg)} S and {len(gg)} G2/M genes")
    sc.tl.score_genes_cell_cycle(a, s_genes=sg, g2m_genes=gg, random_state=cfg["SEED"])
    s, g = a.obs.S_score.values, a.obs.G2M_score.values

    return call_phases(cfg, obs, scored, s, g)


def call_phases(cfg, obs, scored, s, g):
    """Assign phases from Scanpy scores in the original cell order."""
    def thr(v):
        m = np.median(v)
        return m + cfg["MAD_K"] * 1.4826 * np.median(np.abs(v - m))
    tS, tG = thr(s), thr(g)
    strict = np.where((s > tS) | (g > tG), np.where(s - tS >= g - tG, "S", "G2M"), "G1")
    cc = pd.DataFrame(index=obs.index)
    cc["cell_type"] = obs.cell_type.values
    cc["scored"] = scored
    cc["S_score"] = np.nan
    cc["G2M_score"] = np.nan
    cc.loc[scored, "S_score"] = s
    cc.loc[scored, "G2M_score"] = g
    cc["phase_strict"] = "G1"
    cc.loc[scored, "phase_strict"] = strict
    cc["phase_AB"] = np.where(obs.cell_type.isin(cfg["NOT_CYCLING_AB"]).values, "G1", cc.phase_strict.values)
    log(f"thresholds S {tS:.3f}, G2/M {tG:.3f}; strict: {cc.phase_strict.value_counts().to_dict()}; "
        f"panels A/B: {cc.phase_AB.value_counts().to_dict()}")
    return cc, (tS, tG)


def pooled_ratio_ci(x, n, rng, nboot, ci=95, min_cells=5):
    """sum(x)/sum(n) over cells, with a percentile interval from resampling cells with replacement."""
    est = x.sum() / max(n.sum(), 1)
    if len(x) < min_cells:
        return est, np.nan, np.nan
    idx = rng.integers(0, len(x), (nboot, len(x)))
    b = x[idx].sum(1) / np.maximum(n[idx].sum(1), 1)
    a = (100 - ci) / 2
    return est, np.percentile(b, a), np.percentile(b, 100 - a)


def panel_d_shares(cfg, D, cc):
    rng = np.random.default_rng(cfg["SEED"])
    use = ~D["obs"].cell_type.isin(cfg["PANEL_D_EXCLUDE"]).values
    Xc = D["X"].tocsc()
    rows = []
    for gname, (siso, riso) in cfg["PAIRS"].items():
        n = np.asarray(Xc[:, np.where(D["gene"] == gname)[0]].sum(1)).ravel()
        for role, (iname, _, _) in (("S-phase", siso), ("resting", riso)):
            col = np.where(D["tname"] == iname)[0]
            if len(col) != 1:
                raise ValueError(f"{iname}: {len(col)} isoform models with this exact name")
            x = Xc[:, col[0]].toarray().ravel()
            for p in ("G1", "S", "G2M"):
                m = use & (cc.phase_strict.values == p) & (n > 0)
                est, lo, hi = pooled_ratio_ci(x[m], n[m], rng, cfg["N_BOOT"], cfg["CI"], cfg["MIN_CELLS_CI"])
                rows.append(dict(gene=gname, isoform=iname, role=role, phase=p, cells=int(m.sum()),
                                 isoform_umis=float(x[m].sum()), gene_umis=float(n[m].sum()),
                                 share=float(est), ci_lo=float(lo), ci_hi=float(hi), n_boot=cfg["N_BOOT"]))
    return pd.DataFrame(rows)


def read_models(gtf, ensts):
    """exons and CDS (0-based half-open) of the given transcripts from a GENCODE GTF."""
    want = set(ensts)
    rx = re.compile(r'transcript_id "(ENST\d+)')
    tx = {}
    op = gzip.open if gtf.endswith(".gz") else open
    log(f"reading {len(want)} transcript models from {os.path.basename(gtf)}")
    with op(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#") or "ENST" not in line:
                continue
            f = line.split("\t", 8)
            if f[2] not in ("exon", "CDS"):
                continue
            m = rx.search(f[8])
            if not m or m.group(1) not in want:
                continue
            t = tx.setdefault(m.group(1), dict(chrom=f[0], strand=f[6], exon=[], CDS=[]))
            t[f[2]].append((int(f[3]) - 1, int(f[4])))
    missing = want - set(tx)
    if missing:
        raise ValueError(f"not in GTF: {sorted(missing)}")
    for t in tx.values():
        t["exon"].sort()
        t["CDS"].sort()
    return tx


# -----------------------------------------------------------------------------
# panels
# -----------------------------------------------------------------------------
def _umap_axes(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_aspect("equal", adjustable="datalim")


def panel_a(ax, cfg, obs, cc):
    x, y, ph = obs.umap1.values, obs.umap2.values, cc.phase_AB.values
    col = cfg["COL_PHASE"]
    ax.scatter(x[ph == "G1"], y[ph == "G1"], s=0.4, c=col["G1"], lw=0, rasterized=True)
    for p in ("S", "G2M"):
        m = ph == p
        ax.scatter(x[m], y[m], s=2.5, c=col[p], lw=0, rasterized=True)
    n = pd.Series(ph).value_counts()
    ncyc = int(n.get("S", 0) + n.get("G2M", 0))
    ax.set_title(f"{ncyc:,} of {len(ph):,} cells in S or G2/M", loc="left", fontweight="bold")
    handles = [ax.scatter([], [], s=12, c=col[p], label=f"{'G2/M' if p == 'G2M' else p} ({int(n.get(p, 0)):,})")
               for p in ("G1", "S", "G2M")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0, 1.02), ncol=3, frameon=False,
              handletextpad=0.1, columnspacing=1.0, borderaxespad=0)
    _umap_axes(ax)


def panel_b(ax, cfg, obs, cc):
    x, y = obs.umap1.values, obs.umap2.values
    cyc = cc.phase_AB.values != "G1"
    ct = obs.cell_type.values
    grp = np.where(np.isin(ct, [k for k in cfg["COL_TYPE"] if k != "other"]), ct, "other")
    ax.scatter(x[~cyc], y[~cyc], s=0.4, c=cfg["COL_PHASE"]["G1"], lw=0, rasterized=True)
    handles = []
    for k, (lab, col) in cfg["COL_TYPE"].items():
        m = cyc & (grp == k)
        ax.scatter(x[m], y[m], s=2.5, c=col, lw=0, rasterized=True)
        handles.append(ax.scatter([], [], s=12, c=col, label=f"{lab} ({int(m.sum()):,})"))
    top = (cyc & np.isin(grp, ["Muller_glia", "Cycling_cells"])).sum() / max(cyc.sum(), 1)
    ax.set_title(f"{top:.0%} of cycling cells are Müller glia or cycling cluster", loc="left", fontweight="bold")
    ax.legend(handles=handles, title="Annotated cell type\nof S and G2/M cells", loc="center left",
              bbox_to_anchor=(1.0, 0.5), frameon=False, alignment="left", handletextpad=0.1)
    _umap_axes(ax)


def _compress(exon_lists, intron_frac):
    """display coordinate (0..1) for genomic positions, exons to scale, every intron the same width."""
    iv = sorted(e for ex in exon_lists for e in ex)
    blocks = []
    for s, e in iv:
        if blocks and s <= blocks[-1][1]:
            blocks[-1][1] = max(blocks[-1][1], e)
        else:
            blocks.append([s, e])
    ex_bp = sum(e - s for s, e in blocks)
    gap = intron_frac
    scale = (1 - gap * (len(blocks) - 1)) / ex_bp
    starts, pos = [], 0.0
    for s, e in blocks:
        starts.append(pos)
        pos += (e - s) * scale + gap

    def f(p):
        for (s, e), st in zip(blocks, starts):
            if p <= e:
                return st + max(0, p - s) * scale if p >= s else st
        return 1.0
    return f


def panel_c(ax, cfg, models):
    ax.set_xlim(0, 2.15)
    nG = len(cfg["PAIRS"])
    ax.set_ylim(-0.6, nG * 2.2)
    ax.axis("off")
    rows = []
    for k, (gname, (siso, riso)) in enumerate(cfg["PAIRS"].items()):
        y0 = (nG - 1 - k) * 2.2 + 1.3
        ts = [models[siso[1]], models[riso[1]]]
        plus = ts[0]["strand"] == "+"
        f = _compress([t["exon"] for t in ts], cfg["INTRON_FRAC"])
        X = (lambda p: 0.28 + 1.0 * f(p)) if plus else (lambda p: 0.28 + 1.0 * (1 - f(p)))
        ax.text(0.0, y0 - 0.4, gname, va="center", ha="left", fontsize=cfg["FONT_SIZE"] + 1)
        for j, ((iname, enst, desc), t, col) in enumerate(zip((siso, riso), ts, (cfg["COL_S_ISO"], cfg["COL_REST_ISO"]))):
            y = y0 - 0.85 * j
            xs = sorted([X(t["exon"][0][0]), X(t["exon"][-1][1])])
            ax.plot(xs, [y, y], c=col, lw=0.6, solid_capstyle="butt")
            for s, e in t["exon"]:
                a, b = sorted([X(s), X(e)])
                ax.add_patch(_rect(a, y - 0.11, b - a, 0.22, col))
            for s, e in t["CDS"]:
                a, b = sorted([X(s), X(e)])
                ax.add_patch(_rect(a, y - 0.22, b - a, 0.44, col))
            ax.text(1.33, y, f"{iname}  {desc}", va="center", ha="left", color=col)
            for s, e in t["exon"]:
                rows.append(dict(gene=gname, isoform=iname, enst=enst, chrom=t["chrom"], strand=t["strand"],
                                 feature="exon", start0=s, end=e))
            for s, e in t["CDS"]:
                rows.append(dict(gene=gname, isoform=iname, enst=enst, chrom=t["chrom"], strand=t["strand"],
                                 feature="CDS", start0=s, end=e))
    ax.set_title("Isoform pairs differ at 5′ end", loc="left", fontweight="bold", pad=12)
    ax.text(0.0, 1.0, "5′→3′, introns shortened", transform=ax.transAxes, va="bottom", color="#777777",
            fontsize=cfg["FONT_SIZE"] - 0.5)
    return pd.DataFrame(rows)


def _rect(x, y, w, h, c):
    import matplotlib.patches as mp
    return mp.Rectangle((x, y), max(w, 0.002), h, color=c, lw=0)


def panel_d(axs, cfg, sh):
    ph = ["G1", "S", "G2M"]
    for ax, gname in zip(axs, cfg["PAIRS"]):
        d = sh[sh.gene == gname]
        for role, col in (("resting", cfg["COL_REST_ISO"]), ("S-phase", cfg["COL_S_ISO"])):
            r = d[d.role == role].set_index("phase").loc[ph]
            if cfg["D_SHOW_CI"]:
                ax.vlines(range(3), r.ci_lo.values, r.ci_hi.values, color=col, lw=0.8)
            ax.plot(range(3), r.share.values, "-o", c=col, ms=3, lw=1.2)
        ax.set_ylim(0, 1)
        ax.set_yticks([0, 1])
        ax.set_xlim(-0.25, 2.25)
        ax.text(1.04, 0.5, gname, transform=ax.transAxes, va="center")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axs[-1].set_xticks(range(3))
    axs[-1].set_xticklabels(["G1", "S", "G2/M"])
    for ax in axs[:-1]:
        ax.tick_params(labelbottom=False)
    axs[len(axs) // 2].set_ylabel("Share of gene UMIs", labelpad=2)
    axs[0].set_title("S-phase isoform share rises\nfrom G1 to S in all 5 genes", loc="left", fontweight="bold")


# -----------------------------------------------------------------------------
def make_figure(cfg, obs, cc, sh, models):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": cfg["FONT"], "font.size": cfg["FONT_SIZE"],
                         "axes.titlesize": cfg["FONT_SIZE"] + 1, "pdf.fonttype": 42, "svg.fonttype": "none",
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
    fig = plt.figure(figsize=cfg["FIG_SIZE"])
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.2], width_ratios=[1.9, 1], hspace=0.32, wspace=0.32,
                          left=0.03, right=0.92, top=0.93, bottom=0.08)
    top = gs[0, :].subgridspec(1, 3, width_ratios=[1, 1, 0.42], wspace=0.04)
    axA, axB = fig.add_subplot(top[0]), fig.add_subplot(top[1])
    axC = fig.add_subplot(gs[1, 0])
    sub = gs[1, 1].subgridspec(len(cfg["PAIRS"]), 1, hspace=0.25)
    axD = [fig.add_subplot(sub[i]) for i in range(len(cfg["PAIRS"]))]
    panel_a(axA, cfg, obs, cc)
    panel_b(axB, cfg, obs, cc)
    mdf = panel_c(axC, cfg, models)
    panel_d(axD, cfg, sh)
    axC.legend(handles=[Line2D([], [], c=cfg["COL_S_ISO"], lw=4, label="S-phase isoform"),
                        Line2D([], [], c=cfg["COL_REST_ISO"], lw=4, label="resting isoform")],
               title="Isoform in c; its share of the gene's UMIs in d", loc="upper left", bbox_to_anchor=(0, 0.02),
               ncol=2, frameon=False, alignment="left")
    yAB = max(axA.get_position().y1, axB.get_position().y1) + 0.035
    yCD = max(axC.get_position().y1, axD[0].get_position().y1) + 0.06
    for ax, l, y in ((axA, "A", yAB), (axB, "B", yAB), (axC, "C", yCD), (axD[0], "D", yCD)):
        fig.text(ax.get_position().x0 - 0.012, y, l, fontweight="bold", fontsize=cfg["FONT_SIZE"] + 3,
                 ha="right", va="bottom")
    return fig, mdf


def save_single_panels(cfg, obs, cc, sh, models):
    import matplotlib.pyplot as plt
    out = cfg["OUT_DIR"]
    for name, size, draw in (("A", (3.2, 2.8), lambda f: panel_a(f.add_subplot(111), cfg, obs, cc)),
                             ("B", (4.0, 2.8), lambda f: panel_b(f.add_subplot(111), cfg, obs, cc)),
                             ("C", (4.6, 3.4), lambda f: panel_c(f.add_subplot(111), cfg, models))):
        f = plt.figure(figsize=size)
        draw(f)
        f.savefig(os.path.join(out, f"panel_{name}.pdf"), bbox_inches="tight", dpi=400)
        plt.close(f)
    f, axs = plt.subplots(len(cfg["PAIRS"]), 1, figsize=(2.3, 3.6), sharex=True)
    panel_d(list(axs), cfg, sh)
    f.savefig(os.path.join(out, "panel_D.pdf"), bbox_inches="tight")
    plt.close(f)


def run(cfg=CONFIG):
    t0 = time.time()
    os.makedirs(cfg["OUT_DIR"], exist_ok=True)
    D = load_data(cfg)
    cc, thr = score_cell_cycle(cfg, D)
    cc.to_csv(os.path.join(cfg["OUT_DIR"], "cell_cycle_calls.csv"))
    sh = panel_d_shares(cfg, D, cc)
    sh.to_csv(os.path.join(cfg["OUT_DIR"], "panel_D_shares.csv"), index=False)
    tab = sh.assign(txt=lambda d: d.share.map("{:.3f}".format) + " [" + d.ci_lo.map("{:.3f}".format) + "–"
                    + d.ci_hi.map("{:.3f}".format) + "]")
    log(f"panel D shares [{cfg['CI']}% bootstrap CI, {cfg['N_BOOT']} resamples of cells]:\n"
        + tab.pivot(index=["gene", "role"], columns="phase", values="txt")[["G1", "S", "G2M"]].to_string())
    ensts = [i[1] for pair in cfg["PAIRS"].values() for i in pair]
    models = read_models(cfg["GTF"], ensts)
    fig, mdf = make_figure(cfg, D["obs"], cc, sh, models)
    mdf.to_csv(os.path.join(cfg["OUT_DIR"], "panel_C_models.csv"), index=False)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(cfg["OUT_DIR"], f"ED7_cellcycle_isoforms.{ext}"), dpi=400, bbox_inches="tight")
    import matplotlib.pyplot as plt
    plt.close(fig)
    save_single_panels(cfg, D["obs"], cc, sh, models)
    log(f"done in {time.time() - t0:.0f}s -> {cfg['OUT_DIR']}")


def main():
    parser = argparse.ArgumentParser(description="Reproduce the Extended Data Figure 7 component panels.")
    parser.add_argument("--out", required=True, help="directory for plots and source tables")
    parser.add_argument("--matrix-dir", default=CONFIG["MATRIX_DIR"], help="parent of the 13 sample folders")
    parser.add_argument("--cells-csv", default=CONFIG["CELLS_CSV"], help="time-course cell labels and UMAP")
    parser.add_argument("--annotation", default=CONFIG["ANNOTATION"], help="std13 transcript annotation TSV")
    parser.add_argument("--gtf", default=CONFIG["GTF"], help="GENCODE v49 annotation GTF")
    parser.add_argument("--cache", action="store_true", help="reuse count cache in --out with identical inputs")
    args = parser.parse_args()
    run(dict(
        CONFIG, OUT_DIR=args.out, MATRIX_DIR=args.matrix_dir, CELLS_CSV=args.cells_csv,
        ANNOTATION=args.annotation, GTF=args.gtf, CACHE=args.cache,
    ))


if __name__ == "__main__":
    main()
