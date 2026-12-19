#!/usr/bin/env python3
"""
isoform_switch_panels.py
========================

Per-gene figure panels for cell-type isoform switches (microexons and domain-level
changes) plus a splicing-regulator page.

Per gene (one page):
  row 1  UMAPs: cell type | cell-type isoform | partner isoform | usage of the
         cell-type isoform within the pair (kNN-smoothed)
  row 2  isoform models (introns compressed) with differential exonic sequence in red
         and Pfam domains projected onto the genome under each coding model
  row 3  pseudo-sashimi: exon and junction usage per 1,000 cells, aggregated from
         isoform UMIs, for the switching cell types vs all other cell types
  row 4  isoform usage per cell type (stacked) | protein schematic (domains,
         differing residues in red)

Regulator page: UMAPs of SRRM3/SRRM4/PTBP1 (+ extras) and a per-cell microexon
inclusion index (all isoform-specific microexon pairs), a cell-type dotplot and the
index vs SRRM3+SRRM4 / PTBP1 per cell type.

Note: sashimi tracks are not read pileups; they are junction/exon usage derived
from the isoform x cell UMI matrix (each UMI is assigned to one full-length isoform).

Edit CONFIG, then:  python isoform_switch_panels.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import gzip
import os
import re
import warnings
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle, Arc
import matplotlib.gridspec as gridspec

warnings.filterwarnings("ignore")

ATLAS = f"{_FLIGHTSEQ_DATA}/all19_atlas/release"
LATEST = f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas"
FOLLOWUP = f"{LATEST}/domain_sequence_followup"

CONFIG = {
    "H5AD": f"{ATLAS}/all19_final_atlas.h5ad",
    "CELL_LABELS": None,
    "LABEL_CELL_COL": "cell_id",
    "LABEL_CELLTYPE_COL": "outlier_cell_type",
    "LABEL_OBS_COL": "cell_type",       # labels read from the h5ad
    "EXCLUDE_CELLTYPES": ["Unresolved", "RGC-like", "Vascular"],   # never 'switching' or 'rest'
    "COUNTS_LAYER": "counts",          # raw UMIs; falls back to X if absent
    "UMAP_KEY": "X_umap_integrated",
    "EXPORT_DIR": f"{LATEST}/isoform_function_export",
    "PAIRS": f"{FOLLOWUP}/tables/isoform_pairs.tsv.gz",
    "FEATURES": f"{FOLLOWUP}/tables/isoform_features.tsv.gz",
    "PFAM_HITS": f"{FOLLOWUP}/tables/pfam_hits_merged.tsv.gz",
    "OUT_DIR": f"{FOLLOWUP}/switch_panels",

    # gene selection: None = automatic ranking; lists override; EXTRA appended
    "MICROEXON_GENES": None,
    "DOMAIN_GENES": None,
    "EXTRA_GENES": ["APP", "APLP2", "CRB1", "PRPF40A", "SMARCC2", "SMARCE1"],
    "N_MICROEXON": 10,
    "N_DOMAIN": 8,
    "DOMAIN_MECH_CLASSES": ["GENCODE-exact", "FlightCollapse-discovered (novel splicing)"],
    "DOMAIN_MIN_NEW_FRAC": 0.5,        # gained/lost domain must lie >=50% in differing residues

    "REGULATORS": ["SRRM3", "SRRM4", "PTBP1"],
    "EXTRA_REGULATORS": ["PTBP2", "RBFOX1", "RBFOX2", "NOVA1", "ELAVL4", "MSI1", "MSI2", "CELF4"],

    "N_OTHER_ISOFORMS": 3,             # extra expressed isoforms drawn in grey
    "MAX_INTRON_BP": 250,              # compressed intron length in the model axis
    "MIN_JUNCTION_FRAC": 0.03,         # hide arcs < 3% of the strongest arc in a track
    "SMOOTH": True,                    # kNN-smooth the per-cell usage ratio
    "SMOOTH_K": 30,
    "POINT_SIZE": 1.0,
    "DPI": 200,
}

NEURONAL = ["Precursors", "Rod_photoreceptors", "Cone_photoreceptors", "Bipolar_cells",
            "Horizontal_cells", "Amacrine_cells", "Retinal_ganglion_cells"]
NON_NEURONAL = ["Progenitors", "Cycling_cells", "Glia", "Muller_glia", "RPE_cells", "Vascular"]
CT_ORDER = NEURONAL + NON_NEURONAL + ["RGC-like", "Unresolved"]
C_ISO, C_PART, C_OTHER, C_DIFF = "#257de0", "#f47230", "#c8c8c8", "#ec4647"
TXT, TXT2 = "#191919", "#666666"
DOM_COLORS = ["#00b894", "#6a4ce2", "#f2a600", "#ee7fac", "#008a17", "#257de0", "#f47230", "#9c9c9c"]
CT_COLORS = dict(zip(CT_ORDER, ["#c9d9f2", "#0b3d91", "#257de0", "#00b894", "#008a17", "#6a4ce2",
                                "#ee7fac", "#f2a600", "#ec4647", "#9c9c9c", "#7a7a7a", "#f47230",
                                "#5c3a1e", "#b03a8c", "#dcdcdc"]))
plt.rcParams.update({"pdf.fonttype": 42, "font.size": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": "#bdbdbd",
                     "xtick.color": TXT2, "ytick.color": TXT, "font.family": "DejaVu Sans"})


# ============================================================================ helpers
class Tx:
    def __init__(self, tid, gene, chrom, strand, exons):
        self.tid, self.gene, self.chrom, self.strand = tid, gene, chrom, strand
        self.exons = sorted(exons)

    @property
    def introns(self):
        e = self.exons
        return [(e[k][1], e[k + 1][0]) for k in range(len(e) - 1)]   # donor end, acceptor start

    @property
    def tx_exons(self):
        return self.exons if self.strand == "+" else self.exons[::-1]

    def t2g(self, t):
        off = 0
        for a, b in self.tx_exons:
            L = b - a + 1
            if t < off + L:
                return a + (t - off) if self.strand == "+" else b - (t - off)
            off += L
        return None

    def tx_range_to_genomic(self, t0, t1):
        """0-based half-open transcript interval -> list of genomic (a,b) blocks"""
        out, off = [], 0
        for a, b in self.tx_exons:
            L = b - a + 1
            s, e = max(t0, off), min(t1, off + L)
            if s < e:
                if self.strand == "+":
                    out.append((a + s - off, a + e - off - 1))
                else:
                    out.append((b - (e - off - 1), b - (s - off)))
            off += L
        return out


def diff_masks(p1, p2):
    pre = 0
    for a, b in zip(p1, p2):
        if a != b:
            break
        pre += 1
    suf = 0
    while suf < min(len(p1), len(p2)) - pre and p1[len(p1) - 1 - suf] == p2[len(p2) - 1 - suf]:
        suf += 1
    m1, m2 = np.zeros(len(p1), bool), np.zeros(len(p2), bool)
    m1[pre:len(p1) - suf] = True
    m2[pre:len(p2) - suf] = True
    return m1, m2


def cluster_domains(doms):
    """merge overlapping Pfam hits (same region, overlapping families) -> [(start, end, 'A/B')]"""
    out = []
    for a, b, n in sorted(doms):
        if out and a <= out[-1][1] - 0.5 * (b - a):
            pa, pb, names = out[-1]
            if n not in names:
                names.append(n)
            out[-1] = (pa, max(pb, b), names)
        else:
            out.append((a, b, [n]))
    return [(a, b, "/".join(n[:2]) + ("+" if len(n) > 2 else "")) for a, b, n in out]


def dom_color(label):
    fams = sorted(label.rstrip("+").split("/"))
    return DOM_COLORS[sum(map(ord, fams[0])) % (len(DOM_COLORS) - 1)]


def save(fig, path):
    fig.savefig(path + ".pdf", bbox_inches="tight")
    fig.savefig(path + ".png", dpi=CONFIG["DPI"], bbox_inches="tight")


# ============================================================================ context
def load_tables():
    ex = pd.read_csv(f"{CONFIG['EXPORT_DIR']}/isoform_exons.tsv.gz", sep="\t")
    txs = {t: Tx(t, g.gene_key.iat[0], g.chrom.iat[0], g.strand.iat[0], list(zip(g.start, g.end)))
           for t, g in ex.groupby("transcript_id", sort=False)}
    pb = pd.read_csv(f"{CONFIG['EXPORT_DIR']}/pseudobulk_all19_celltype.tsv.gz", sep="\t")
    pb["count"] = pb["sum_counts"] if "sum_counts" in pb.columns else pb["sum_X"]
    pb["gene"] = pb.transcript_id.map({t: x.gene for t, x in txs.items()})
    pb = pb[~pb.cell_type.isin(CONFIG["EXCLUDE_CELLTYPES"])]
    ncell = pb.groupby("cell_type").n_cells.max()
    P = pd.read_csv(CONFIG["PAIRS"], sep="\t", low_memory=False)
    F = pd.read_csv(CONFIG["FEATURES"], sep="\t", index_col=0)
    pf = pd.read_csv(CONFIG["PFAM_HITS"], sep="\t").dropna(subset=["pfam_name"])
    dom = defaultdict(list)
    for r in pf.itertuples():
        dom[r.protein_id].append((int(r.env_from), int(r.env_to), r.pfam_name))
    return dict(txs=txs, pb=pb, ncell=ncell, P=P, F=F, dom=dom)


def unique_candidate_pairs(ctx):
    P = ctx["P"]
    c = P[P.group == "candidate"].copy()
    c["micro"] = (c.ev_microexon_inc + c.ev_microexon_skip) > 0
    u = (c.groupby(["gene", "transcript_id", "partner_id"])
         .agg(n_ct=("cell_type", "nunique"), cts=("cell_type", lambda s: ";".join(sorted(s))),
              dmax=("delta_usage", "max"), mech=("mechanism_class", "first"),
              micro=("micro", "any"), inc=("ev_microexon_inc", "max"), skip=("ev_microexon_skip", "max"),
              gain=("pfam_gained", "first"), lost=("pfam_lost", "first"),
              pchange=("protein_change", "first"))
         .reset_index().sort_values(["n_ct", "dmax"], ascending=False))
    return u


def substantial_domain_change(ctx, r):
    """gained/lost Pfam domain whose envelope lies mostly in the differing residues"""
    F, dom = ctx["F"], ctx["dom"]
    p1, p2 = F.protein.get(r.transcript_id), F.protein.get(r.partner_id)
    if not isinstance(p1, str) or not isinstance(p2, str) or p1 == p2:
        return False, ""
    if not (F.cds_complete.get(r.transcript_id) and F.cds_complete.get(r.partner_id)):
        return False, ""
    m1, m2 = diff_masks(p1, p2)
    from collections import Counter
    c1 = Counter(n for *_, n in dom.get(r.transcript_id, []))
    c2 = Counter(n for *_, n in dom.get(r.partner_id, []))
    hits = []
    for pid, m, extra, sign in ((r.transcript_id, m1, c1 - c2, "+"), (r.partner_id, m2, c2 - c1, "-")):
        for a, b, n in dom.get(pid, []):
            if extra.get(n, 0) <= 0:
                continue
            seg = m[a - 1:b]
            if len(seg) and seg.mean() >= CONFIG["DOMAIN_MIN_NEW_FRAC"]:
                hits.append(sign + n)
    return bool(hits), ";".join(sorted(set(hits)))


def select_genes(ctx):
    u = unique_candidate_pairs(ctx)
    micro = u[u.micro].drop_duplicates("gene")
    mg = CONFIG["MICROEXON_GENES"] or list(micro.gene.head(CONFIG["N_MICROEXON"]))
    d = u[u.mech.isin(CONFIG["DOMAIN_MECH_CLASSES"])].copy()
    flags = [substantial_domain_change(ctx, r) for r in d.itertuples()]
    d["dom_ok"] = [f[0] for f in flags]
    d["dom_change"] = [f[1] for f in flags]
    d = d[d.dom_ok].drop_duplicates("gene")
    dg = CONFIG["DOMAIN_GENES"] or [g for g in d.gene if g not in mg][:CONFIG["N_DOMAIN"]]
    extra = [g for g in CONFIG["EXTRA_GENES"] if g in set(u.gene) and g not in mg + dg]
    chosen = []
    for g, kind in [(g, "microexon") for g in mg] + [(g, "domain") for g in dg] + [(g, "extra") for g in extra]:
        pool = u[u.gene == g]
        if kind == "microexon":
            pool = pool[pool.micro] if pool.micro.any() else pool
        if kind == "domain" and g in set(d.gene):
            pool = d[d.gene == g]
        if kind == "extra":
            has_dom = pool.gain.notna() | pool.lost.notna()
            pool = pool.assign(_d=has_dom).sort_values(["_d", "dmax"], ascending=False)
        r = pool.iloc[0]
        chosen.append(dict(gene=g, kind=kind, transcript_id=r.transcript_id, partner_id=r.partner_id,
                           cts=r.cts.split(";"), mech=r.mech, dmax=r.dmax,
                           dom_change=r.get("dom_change", "") if "dom_change" in r else ""))
    return pd.DataFrame(chosen)


# ============================================================================ per-cell data
def load_cells():
    import anndata as ad
    import scipy.sparse as sp
    a = ad.read_h5ad(CONFIG["H5AD"])
    key = CONFIG["UMAP_KEY"] or next((k for k in a.obsm.keys() if "umap" in k.lower()), None)
    if key is None:
        raise SystemExit(f"no UMAP in obsm: {list(a.obsm.keys())}")
    print(f"UMAP: obsm['{key}']; layers={list(a.layers.keys())}")
    if CONFIG["LABEL_OBS_COL"]:
        ct = a.obs[CONFIG["LABEL_OBS_COL"]].astype(str)
    else:
        lab = pd.read_csv(CONFIG["CELL_LABELS"], sep="\t").set_index(CONFIG["LABEL_CELL_COL"])
        ct = lab[CONFIG["LABEL_CELLTYPE_COL"]].reindex(a.obs_names)
    if ct.isna().mean() > 0.5 and "cell_type" in a.obs.columns:
        ct = a.obs["cell_type"].astype(str)
    X = a.layers[CONFIG["COUNTS_LAYER"]] if CONFIG["COUNTS_LAYER"] in a.layers else a.X
    X = sp.csr_matrix(X)
    tot = np.asarray(X.sum(1)).ravel()
    gcol = next((c for c in ["gene", "gene_name", "gene_symbol", "gene_name_gtf", "associated_gene"]
                 if c in a.var.columns), None)
    if gcol:
        genes = a.var[gcol].astype(str).values
    else:
        genes = pd.Series(a.var_names).str.extract(r"^[A-Za-z]{2}_(.+)_[0-9a-f]{14}$")[0].fillna("").values
    conn = None
    if CONFIG["SMOOTH"]:
        if "connectivities" in a.obsp.keys():
            conn = sp.csr_matrix(a.obsp["connectivities"])
        else:
            from sklearn.neighbors import NearestNeighbors
            nn = NearestNeighbors(n_neighbors=CONFIG["SMOOTH_K"]).fit(a.obsm[key])
            conn = nn.kneighbors_graph(mode="connectivity")
        conn = conn + sp.identity(conn.shape[0], format="csr")
        rs = np.asarray(conn.sum(1)).ravel()
        conn = sp.diags(1 / rs) @ conn
    cells = dict(umap=np.asarray(a.obsm[key])[:, :2], ct=ct.fillna("NA").astype(str).values,
                 X=X.tocsc(), tot=np.maximum(tot, 1), var=pd.Index(a.var_names), genes=genes, conn=conn)
    del a
    return cells


def iso_counts(cells, tid):
    if tid not in cells["var"]:
        return np.zeros(len(cells["tot"]))
    j = cells["var"].get_loc(tid)
    return np.asarray(cells["X"][:, j].todense()).ravel()


def gene_counts(cells, gene):
    idx = np.where(cells["genes"] == gene)[0]
    if not len(idx):
        return None
    return np.asarray(cells["X"][:, idx].sum(1)).ravel()


def lognorm(cells, c):
    return np.log1p(c / cells["tot"] * 1e4)


def smooth_ratio(cells, num, den):
    if cells["conn"] is not None:
        num, den = cells["conn"] @ num, cells["conn"] @ den
    r = np.full(len(num), np.nan)
    ok = den > (0.2 if cells["conn"] is not None else 0)
    r[ok] = num[ok] / den[ok]
    return r


# ============================================================================ drawing
def umap_panel(ax, cells, values, title, cmap="Reds", vmin=None, vmax=None, cat=False,
               cbar="right", legend=False):
    xy = cells["umap"]
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    if cat:
        for ct in CT_ORDER + sorted(set(cells["ct"]) - set(CT_ORDER)):
            m = cells["ct"] == ct
            if m.any():
                ax.scatter(xy[m, 0], xy[m, 1], s=CONFIG["POINT_SIZE"], c=CT_COLORS.get(ct, "#dddddd"),
                           lw=0, rasterized=True, label=ct.replace("_", " "))
        if legend:
            ax.legend(frameon=False, fontsize=5, markerscale=5, loc="upper left",
                      bbox_to_anchor=(-0.05, 0.0), ncol=2, handletextpad=0.1, columnspacing=0.6)
        ax.set_title(title, fontsize=8, loc="left")
        return
    v = np.asarray(values, float)
    nan = np.isnan(v) | (v <= 0) if vmin is None else np.isnan(v)
    ax.scatter(xy[nan, 0], xy[nan, 1], s=CONFIG["POINT_SIZE"], c="#e6e6e6", lw=0, rasterized=True)
    o = np.where(~nan)[0]
    o = o[np.argsort(v[o])]
    if len(o):
        hi = vmax if vmax is not None else np.nanpercentile(v[o], 99)
        sc = ax.scatter(xy[o, 0], xy[o, 1], s=CONFIG["POINT_SIZE"], c=v[o], cmap=cmap,
                        vmin=vmin if vmin is not None else 0, vmax=hi, lw=0, rasterized=True)
        cb = (plt.colorbar(sc, ax=ax, fraction=0.04, pad=0.01) if cbar == "right" else
              plt.colorbar(sc, ax=ax, fraction=0.04, pad=0.02, orientation="horizontal", shrink=0.6))
        cb.ax.tick_params(labelsize=6)
        cb.outline.set_visible(False)
    ax.set_title(title, fontsize=8, loc="left")


class Compressor:
    def __init__(self, txs):
        ivs = sorted(e for t in txs for e in t.exons)
        merged = []
        for a, b in ivs:
            if merged and a <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        self.blocks, pos = [], 0.0
        for k, (a, b) in enumerate(merged):
            if k:
                gap = a - merged[k - 1][1] - 1
                pos += min(gap, CONFIG["MAX_INTRON_BP"])
            self.blocks.append((a, b, pos))
            pos += b - a + 1
        self.length = pos
        self.strand = txs[0].strand

    def __call__(self, g):
        prev = None
        for a, b, p in self.blocks:
            if g < a:
                if prev is None:
                    return p - min(a - g, CONFIG["MAX_INTRON_BP"])
                pa, pb, pp = prev
                gap = a - pb - 1
                frac = (g - pb) / max(gap, 1)
                return pp + (pb - pa + 1) + frac * min(gap, CONFIG["MAX_INTRON_BP"])
            if g <= b:
                return p + (g - a)
            prev = (a, b, p)
        a, b, p = self.blocks[-1]
        return p + (b - a + 1) + min(g - b, CONFIG["MAX_INTRON_BP"])


def grect(ax, comp, a, b, y0, h, color, minfrac=0.0025, **kw):
    """genomic [a,b] -> rectangle in compressed, strand-oriented axis coordinates"""
    x0, x1 = comp(a), comp(b)
    lo, w = min(x0, x1), abs(x1 - x0)
    mw = comp.length * minfrac
    if w < mw:
        lo, w = lo - (mw - w) / 2, mw
    ax.add_patch(Rectangle((lo, y0), w, h, color=color, lw=0, **kw))


def draw_models(ax, comp, models, ctx, diff_ivs):
    """models: list of (label, Tx, color, protein_id or None)"""
    y = 0
    yt, yl = [], []
    for lab, tx, col, pid in models:
        x0, x1 = comp(tx.exons[0][0]), comp(tx.exons[-1][1])
        ax.plot([x0, x1], [y, y], color=col, lw=0.8, zorder=1)
        for a, b in tx.exons:
            grect(ax, comp, a, b, y - 0.22, 0.44, col, zorder=2)
            for da, db in diff_ivs.get(tx.tid, []):
                s, e = max(a, da), min(b, db)
                if s <= e:
                    grect(ax, comp, s, e, y - 0.28, 0.56, C_DIFF, minfrac=0.004, zorder=3)
        yt.append(y); yl.append(lab)
        if pid is not None and isinstance(ctx["F"].protein.get(pid), str):
            a0 = ctx["F"].utr5_len.get(pid)
            doms = cluster_domains(ctx["dom"].get(pid, []))
            last = -1e18
            for d0, d1, n in doms:
                c = dom_color(n)
                blocks = tx.tx_range_to_genomic(int(a0) + 3 * (d0 - 1), int(a0) + 3 * d1)
                xs = [comp(v) for bl in blocks for v in bl]
                for ga, gb in blocks:
                    grect(ax, comp, ga, gb, y - 0.62, 0.22, c, zorder=2)
                if xs:
                    mid, half = (min(xs) + max(xs)) / 2, 0.0045 * comp.length * len(n)
                    if mid - half > last:
                        ax.text(mid, y - 0.72, n, fontsize=5.5, ha="center", va="top", color=TXT2)
                        last = mid + half
            y -= 1.55
        else:
            y -= 1.0
    ax.set_yticks(yt)
    ax.set_yticklabels(yl, fontsize=6.5)
    ax.set_ylim(y + 0.3, 0.7)
    ax.set_xlim(-comp.length * 0.01, comp.length * 1.01)
    ax.set_xticks([])
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def sashimi_track(ax, comp, txs_gene, counts, ncells, title, color):
    """counts: dict tid -> UMI sum in this group"""
    seg_cov, junc = defaultdict(float), defaultdict(float)
    for t, c in counts.items():
        if c <= 0 or t not in txs_gene:
            continue
        tx = txs_gene[t]
        for a, b in tx.exons:
            seg_cov[(a, b)] += c
        for d, acc in tx.introns:
            junc[(d, acc)] += c
    scale = 1000.0 / max(ncells, 1)
    # exon coverage as bars over merged exonic blocks (piecewise by unique exon boundaries)
    bounds = sorted({p for a, b in seg_cov for p in (a, b + 1)})
    ymax = 0
    for i in range(len(bounds) - 1):
        s, e = bounds[i], bounds[i + 1] - 1
        v = sum(c for (a, b), c in seg_cov.items() if a <= s and e <= b) * scale
        if v > 0:
            grect(ax, comp, s, e, 0, v, color, minfrac=0.0015, alpha=0.85)
            ymax = max(ymax, v)
    if not junc:
        ax.set_ylim(0, 1)
        return
    jmax = max(junc.values())
    for (d, acc), c in sorted(junc.items(), key=lambda x: x[1]):
        if c < CONFIG["MIN_JUNCTION_FRAC"] * jmax:
            continue
        x0, x1 = sorted((comp(d), comp(acc)))
        h = ymax * (0.35 + 0.5 * c / jmax)
        w = max(x1 - x0, 1)
        ax.add_patch(Arc(((x0 + x1) / 2, ymax * 1.02), w, 2 * h, theta1=0, theta2=180,
                         lw=0.4 + 2.2 * c / jmax, color=color, alpha=0.9))
        ax.text((x0 + x1) / 2, ymax * 1.02 + h, f"{c * scale:.0f}", fontsize=5.5, ha="center",
                va="bottom", color=TXT)
    ax.set_ylim(0, ymax * 2.1 if ymax else 1)
    ax.set_xlim(-comp.length * 0.01, comp.length * 1.01)
    ax.set_xticks([])
    ax.set_ylabel("UMI / 1k cells", fontsize=6)
    ax.set_title(title, fontsize=7, loc="left", color=TXT)


def usage_bars(ax, ctx, gene, iso, part, cts_hi):
    pb = ctx["pb"][ctx["pb"].gene == gene]
    tab = pb.pivot_table(index="cell_type", columns="transcript_id", values="count", aggfunc="sum", fill_value=0)
    order = [c for c in CT_ORDER if c in tab.index and c not in CONFIG["EXCLUDE_CELLTYPES"]]
    tab = tab.loc[order]
    tot = tab.sum(1).replace(0, np.nan)
    fi = tab.get(iso, 0) / tot
    fp = tab.get(part, 0) / tot
    fo = 1 - fi.fillna(0) - fp.fillna(0)
    y = np.arange(len(order))[::-1]
    ax.barh(y, fi, color=C_ISO, height=0.75, label="cell-type isoform")
    ax.barh(y, fp, left=fi, color=C_PART, height=0.75, label="partner")
    ax.barh(y, fo, left=fi + fp, color=C_OTHER, height=0.75, label="other isoforms")
    ax.set_yticks(y)
    ax.set_yticklabels([("* " if c in cts_hi else "") + c.replace("_", " ") for c in order], fontsize=6.5)
    ax.set_xlim(0, 1)
    for yi, c in zip(y, order):
        ax.text(1.01, yi, f"{int(tab.loc[c].sum())}", fontsize=5.5, va="center", color=TXT2,
                transform=ax.get_yaxis_transform())
    ax.legend(frameon=False, fontsize=6, loc="upper left", bbox_to_anchor=(0, -0.2), ncol=3)
    ax.set_title("isoform usage per cell type, pseudobulk UMIs  (* = switching cell types; right: gene UMIs)", fontsize=7, loc="left")


def protein_panel(ax, ctx, iso, part):
    F, dom = ctx["F"], ctx["dom"]
    p1, p2 = F.protein.get(iso), F.protein.get(part)
    rows = [("cell-type isoform", iso, p1, C_ISO), ("partner", part, p2, C_PART)]
    if not isinstance(p1, str) or not isinstance(p2, str):
        ax.text(0.5, 0.5, "non-coding isoform in pair", ha="center", va="center", transform=ax.transAxes)
        ax.axis("off")
        return
    m1, m2 = diff_masks(p1, p2)
    cdom = {pid: cluster_domains(dom.get(pid, [])) for pid in (iso, part)}
    names = sorted({n for pid in (iso, part) for *_, n in cdom[pid]})
    L = max(len(p1), len(p2))
    # alignment: internal change -> gapped (shared N- and C-termini aligned);
    # otherwise align on the longer shared terminus
    pre = next((i for i, (a, b) in enumerate(zip(p1, p2)) if a != b), min(len(p1), len(p2)))
    suf = next((i for i, (a, b) in enumerate(zip(p1[::-1], p2[::-1])) if a != b), min(len(p1), len(p2)))
    suf = min(suf, min(len(p1), len(p2)) - pre)
    L = max(len(p1), len(p2))
    mode = "N-terminus"
    maps = {}
    for pid, p in ((iso, p1), (part, p2)):
        if pre >= 10 and suf >= 10:
            gap = L - len(p)
            cut = len(p) - suf
            maps[pid] = (lambda c, gp: (lambda i: i if i < c else i + gp))(cut, gap)
            mode = "shared N- and C-termini (gapped)"
        elif suf > pre:
            maps[pid] = (lambda o: (lambda i: i + o))(L - len(p))
            mode = "shared C-terminus"
        else:
            maps[pid] = lambda i: i
    for k, (lab, pid, p, col) in enumerate(rows):
        y = 1 - k
        f = maps[pid]
        segs = [(0, len(p))]
        if f(len(p) - 1) - f(0) != len(p) - 1:      # gapped
            c = len(p) - suf
            segs = [(0, c), (c, len(p))]
        for a0, b0 in segs:
            if b0 > a0:
                ax.add_patch(Rectangle((f(a0), y - 0.08), b0 - a0, 0.16, color="#d9d9d9", lw=0))
        m = m1 if k == 0 else m2
        idx = np.where(m)[0]
        if len(idx):
            runs = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
            for r in runs:
                ax.add_patch(Rectangle((f(r[0]), y - 0.26), max(len(r), L * 0.004), 0.52, color=C_DIFF,
                                       lw=0, zorder=5))
        last = -1e9
        for d0, d1, n in cdom[pid]:
            x0, x1 = f(d0 - 1), f(d1 - 1) + 1
            ax.add_patch(Rectangle((x0, y - 0.2), x1 - x0, 0.4, color=dom_color(n), lw=0, alpha=0.6, zorder=4))
            half = 0.0085 * L * len(n)
            if (x0 + x1) / 2 - half > last:
                ax.text((x0 + x1) / 2, y + 0.24, n, fontsize=5.5, ha="center", va="bottom", color=TXT2)
                last = (x0 + x1) / 2 + half
        ax.text(f(0), y - 0.3, f"{lab}: {len(p)} aa" + (" (NMD-sensitive)" if F.nmd.get(pid) else ""),
                fontsize=6, ha="left", va="top", color=col)
    ax.set_xlim(-0.02 * L, L * 1.02)
    ax.set_ylim(-0.75, 1.6)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(f"amino acid (aligned on {mode})")
    ax.set_title("protein: Pfam domains; red = residues differing between the pair", fontsize=7, loc="left")


def differential_intervals(t1, t2):
    def sub(A, B):
        out = []
        for a, b in A.exons:
            segs = [(a, b)]
            for c, d in B.exons:
                new = []
                for s, e in segs:
                    if d < s or c > e:
                        new.append((s, e))
                    else:
                        if s < c:
                            new.append((s, c - 1))
                        if d < e:
                            new.append((d + 1, e))
                segs = new
            out += segs
        # ignore terminal overhangs (different ends) for the red overlay
        lo = max(A.exons[0][0], B.exons[0][0])
        hi = min(A.exons[-1][1], B.exons[-1][1])
        return [(s, e) for s, e in out if s >= lo and e <= hi]
    return {t1.tid: sub(t1, t2), t2.tid: sub(t2, t1)}


# ============================================================================ pages
def gene_page(ctx, cells, row, pdf):
    g, iso, part = row.gene, row.transcript_id, row.partner_id
    txs = ctx["txs"]
    t1, t2 = txs[iso], txs[part]
    gene_tx = {t: x for t, x in txs.items() if x.gene == g and x.chrom == t1.chrom}
    pbg = ctx["pb"][ctx["pb"].gene == g]
    tot_by_tx = pbg.groupby("transcript_id")["count"].sum().sort_values(ascending=False)
    others = [t for t in tot_by_tx.index if t not in (iso, part) and t in gene_tx][:CONFIG["N_OTHER_ISOFORMS"]]
    usage = tot_by_tx / tot_by_tx.sum()
    models = [(f"{iso.split('_')[-1]}  cell-type ({usage.get(iso, 0):.0%})", t1, C_ISO, iso),
              (f"{part.split('_')[-1]}  partner ({usage.get(part, 0):.0%})", t2, C_PART, part)]
    models += [(f"{t.split('_')[-1]}  other ({usage.get(t, 0):.0%})", gene_tx[t], "#9c9c9c", None) for t in others]
    comp = Compressor([m[1] for m in models])
    if comp.strand == "-":   # draw 5'->3' left to right
        L = comp.length
        base = comp
        comp = (lambda f: (lambda x: L - f(x)))(base)
        comp.length = L
    diff = differential_intervals(t1, t2)

    fig = plt.figure(figsize=(11, 10.5))
    gs = gridspec.GridSpec(5, 4, height_ratios=[1.25, 1.35, 0.75, 0.75, 1.15], hspace=0.6, wspace=0.45)
    hi = set(row.cts)
    if cells is not None:
        ci, cp = iso_counts(cells, iso), iso_counts(cells, part)
        umap_panel(fig.add_subplot(gs[0, 0]), cells, None, "cell type (legend: regulator page)", cat=True)
        umap_panel(fig.add_subplot(gs[0, 1]), cells, lognorm(cells, ci), f"cell-type isoform\nlog1p CP10k")
        umap_panel(fig.add_subplot(gs[0, 2]), cells, lognorm(cells, cp), f"partner isoform\nlog1p CP10k", cmap="Oranges")
        umap_panel(fig.add_subplot(gs[0, 3]), cells, smooth_ratio(cells, ci, ci + cp),
                   "usage: cell-type / (cell-type + partner)" + ("\nkNN-smoothed" if CONFIG["SMOOTH"] else ""),
                   cmap="coolwarm", vmin=0, vmax=1)
    ax = fig.add_subplot(gs[1, :])
    draw_models(ax, comp, models, ctx, diff)
    def intronic_end(A, B):
        e = A.tx_exons[-1]
        L = e[1] - e[0] + 1
        ov = sum(max(0, min(e[1], y - 1) - max(e[0], x + 1) + 1) for x, y in B.introns)
        return ov > 0.5 * L
    flags = []
    if intronic_end(t1, t2):
        flags.append("cell-type isoform 3\u2032 end lies in a partner intron")
    if intronic_end(t2, t1):
        flags.append("partner 3\u2032 end lies in a cell-type-isoform intron")
    kind = {"microexon": "microexon switch", "domain": "domain-level switch", "extra": "switch"}[row.kind]
    extra = f"   domain change: {row.dom_change}" if isinstance(row.dom_change, str) and row.dom_change else ""
    extra += ("   [" + "; ".join(flags) + "]") if flags else ""
    ax.set_title(f"{g}  ({t1.chrom}:{t1.exons[0][0]:,}-{t1.exons[-1][1]:,} {t1.strand}, introns compressed)   "
                 f"{kind}; {row.mech}{extra}", fontsize=8, loc="left", color=TXT)
    grpA = [c for c in hi]
    grpB = [c for c in ctx["ncell"].index if c not in hi and c != "NA"]
    for k, (grp, lab, col) in enumerate([(grpA, "switching cell types: " + ", ".join(c.replace('_', ' ') for c in grpA), C_ISO),
                                         (grpB, "all other cell types", C_PART)]):
        sub = pbg[pbg.cell_type.isin(grp)].groupby("transcript_id")["count"].sum().to_dict()
        n = ctx["ncell"].reindex(grp).sum()
        sashimi_track(fig.add_subplot(gs[2 + k, :]), comp, gene_tx, sub, n, lab, col)
    usage_bars(fig.add_subplot(gs[4, :2]), ctx, g, iso, part, hi)
    protein_panel(fig.add_subplot(gs[4, 2:]), ctx, iso, part)
    fig.suptitle(f"{g}: {iso} vs {part}", fontsize=9, x=0.06, ha="left", y=0.995, color=TXT2)
    save(fig, f"{CONFIG['OUT_DIR']}/{row.kind}_{g}")
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def microexon_index(ctx, cells):
    u = unique_candidate_pairs(ctx)
    u = u[u.micro & ((u.inc > 0) ^ (u.skip > 0))]
    inc_ids = [r.transcript_id if r.inc > 0 else r.partner_id for r in u.itertuples()]
    exc_ids = [r.partner_id if r.inc > 0 else r.transcript_id for r in u.itertuples()]
    pb = ctx["pb"]
    s = pb.groupby(["cell_type", "transcript_id"])["count"].sum()
    rows = []
    for ct in ctx["ncell"].index:
        i = sum(s.get((ct, t), 0) for t in inc_ids)
        e = sum(s.get((ct, t), 0) for t in exc_ids)
        rows.append(dict(cell_type=ct, inc_umis=i, skip_umis=e, inclusion_index=i / (i + e) if i + e else np.nan))
    ct_idx = pd.DataFrame(rows).set_index("cell_type")
    cell_idx = None
    if cells is not None:
        inc = sum(iso_counts(cells, t) for t in inc_ids)
        exc = sum(iso_counts(cells, t) for t in exc_ids)
        cell_idx = smooth_ratio(cells, inc, inc + exc)
    return ct_idx, cell_idx, len(u)


def regulator_page(ctx, cells, pdf):
    ct_idx, cell_idx, npairs = microexon_index(ctx, cells)
    regs = CONFIG["REGULATORS"] + CONFIG["EXTRA_REGULATORS"]
    expr = {}
    if cells is not None:
        for g in regs:
            c = gene_counts(cells, g)
            if c is not None:
                expr[g] = lognorm(cells, c)
    fig = plt.figure(figsize=(11, 8.5))
    gs = gridspec.GridSpec(2, 4, height_ratios=[1, 1], hspace=0.55, wspace=0.75)
    if cells is not None:
        umap_panel(fig.add_subplot(gs[0, 0]), cells, None, "cell type", cat=True, legend=True)
        for k, g in enumerate(CONFIG["REGULATORS"][:2]):
            umap_panel(fig.add_subplot(gs[0, 1 + k]), cells, expr.get(g, np.zeros(len(cells["tot"]))),
                       f"{g}  log1p CP10k" + ("" if g in expr else " (not in atlas)"))
        umap_panel(fig.add_subplot(gs[0, 3]), cells, cell_idx,
                   f"microexon inclusion index\n({npairs} isoform-specific pairs, kNN-smoothed)",
                   cmap="coolwarm", vmin=0, vmax=1)
        g = CONFIG["REGULATORS"][2]
        umap_panel(fig.add_subplot(gs[1, 0]), cells, expr.get(g, np.zeros(len(cells["tot"]))),
                   f"{g}  log1p CP10k", cmap="Purples", cbar="bottom")
    # dotplot: regulators x cell types
    ax = fig.add_subplot(gs[1, 1:3])
    order = [c for c in CT_ORDER if c in ct_idx.index and c not in CONFIG["EXCLUDE_CELLTYPES"]]
    genes_plot = [g for g in regs if g in expr]
    if cells is not None and genes_plot:
        ct = cells["ct"]
        for xi, g in enumerate(genes_plot):
            v = expr[g]
            means = np.array([v[ct == c].mean() if (ct == c).any() else 0 for c in order])
            fracs = np.array([(v[ct == c] > 0).mean() if (ct == c).any() else 0 for c in order])
            sc = means / means.max() if means.max() > 0 else means
            ax.scatter(np.full(len(order), xi), np.arange(len(order))[::-1], s=8 + 140 * fracs,
                       c=sc, cmap="Reds", vmin=0, vmax=1, edgecolor="#bdbdbd", lw=0.3)
        xi = len(genes_plot)
        vals = ct_idx.reindex(order).inclusion_index.values
        ax.scatter(np.full(len(order), xi), np.arange(len(order))[::-1], s=70, c=vals, cmap="coolwarm",
                   vmin=0, vmax=1, marker="s", edgecolor="#bdbdbd", lw=0.3)
        ax.set_xticks(range(len(genes_plot) + 1))
        ax.set_xticklabels(genes_plot + ["microexon\nindex"], rotation=60, ha="right", fontsize=6.5)
        ax.set_yticks(np.arange(len(order))[::-1])
        ax.set_yticklabels([c.replace("_", " ") for c in order], fontsize=6.5)
        ax.set_title("dot: size = % expressing, colour = mean scaled per gene; square: inclusion index",
                     fontsize=7, loc="left")
    # index vs regulators per cell type
    ax2 = fig.add_subplot(gs[1, 3])
    if cells is not None and all(g in expr for g in CONFIG["REGULATORS"]):
        ct = cells["ct"]
        srrm = np.array([np.mean(expr[CONFIG["REGULATORS"][0]][ct == c] + expr[CONFIG["REGULATORS"][1]][ct == c])
                         for c in order])
        ptb = np.array([np.mean(expr[CONFIG["REGULATORS"][2]][ct == c]) for c in order])
        idx = ct_idx.reindex(order).inclusion_index.values
        ax2.scatter(srrm, idx, s=22, c=[CT_COLORS.get(c, "#999") for c in order], edgecolor="white", lw=0.5)
        for x, y, c in zip(srrm, idx, order):
            ax2.text(x, y, " " + c.replace("_", " "), fontsize=5, va="center", color=TXT2)
        ok = ~np.isnan(idx)
        r1 = np.corrcoef(srrm[ok], idx[ok])[0, 1]
        r2 = np.corrcoef(ptb[ok], idx[ok])[0, 1]
        ax2.set_xlabel(f"mean SRRM3 + SRRM4 (log1p CP10k)\nPearson r = {r1:.2f};  vs PTBP1 r = {r2:.2f}", fontsize=6.5)
        ax2.set_ylabel("microexon inclusion index (pseudobulk)")
        ax2.set_ylim(-0.05, 1.05)
        ax2.set_title("per cell type", fontsize=7, loc="left")
    fig.suptitle("Microexon program and splicing regulators", fontsize=9, x=0.06, ha="left", y=0.995)
    save(fig, f"{CONFIG['OUT_DIR']}/regulators_microexon_index")
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)
    if cells is not None and CONFIG["EXTRA_REGULATORS"]:
        ex = [g for g in CONFIG["EXTRA_REGULATORS"] if g in expr]
        n = len(ex)
        if n:
            fig, axs = plt.subplots(2, (n + 1) // 2, figsize=(2.8 * ((n + 1) // 2), 5.4))
            for ax, g in zip(np.ravel(axs), ex):
                umap_panel(ax, cells, expr[g], f"{g}  log1p CP10k")
            for ax in np.ravel(axs)[n:]:
                ax.axis("off")
            save(fig, f"{CONFIG['OUT_DIR']}/regulators_extra_umaps")
            pdf.savefig(fig, bbox_inches="tight")
            plt.close(fig)
    ct_idx.to_csv(f"{CONFIG['OUT_DIR']}/microexon_inclusion_index_by_celltype.tsv", sep="\t")


def main(with_cells=True):
    os.makedirs(CONFIG["OUT_DIR"], exist_ok=True)
    ctx = load_tables()
    sel = select_genes(ctx)
    sel.to_csv(f"{CONFIG['OUT_DIR']}/selected_switches.tsv", sep="\t", index=False)
    print(sel[["gene", "kind", "transcript_id", "partner_id", "mech", "dom_change"]].to_string())
    cells = load_cells() if with_cells else None
    with PdfPages(f"{CONFIG['OUT_DIR']}/isoform_switch_panels_all.pdf") as pdf:
        regulator_page(ctx, cells, pdf)
        for row in sel.itertuples():
            print("  panel", row.gene)
            try:
                gene_page(ctx, cells, row, pdf)
            except Exception as e:  # noqa
                print(f"  ! {row.gene}: {e!r}")
    print("done ->", CONFIG["OUT_DIR"])


if __name__ == "__main__":
    main()
