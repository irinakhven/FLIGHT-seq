"""
fig08_isoform_fidelity.py
=========================
Figure: isoform fidelity of retinal organoids (all19, w20-38) vs adult human retina.

  (outputs: PDF, Illustrator-editable text)
  a, b  PCA of pseudobulk splice-site usage (PSI; same features and libraries as the correlation heatmaps):
        43 recount3 adult retina libraries + 18 organoid libraries fitted, 3 Riepe 2024 Iso-Seq retinas projected.
        a: annotated alternative splice sites, b: novel splice sites.
  c     Gene groups (nova07 MH odds ratios): novel organoid-biased junction genes vs annotated-isoform switch genes.
  Fetal retina (Hoshino 2017, recount3 SRP119766, 13 whole-retina libraries D52-D136) is projected onto the PCA and
  shown as an extra PSI column (FIG_FETAL=0 to omit).
  d-i   Selected events. Left: the two isoforms in transcript orientation (introns compressed), the part unique to the
        highlighted isoform coloured. Right: PSI of the event junction per library: organoids by stage
        (early w20-21, intermediate w26-32, adult w38), adult retina short-read (recount3) and Iso-Seq.
        PSI = reads of the event junction / reads of all junctions sharing its donor or acceptor (6-nt clusters).

Uses splicing_correlation_maps.py and nova05_known_isoforms.py (same folder).
Optional: FIG_NUCLEI="BD186a,1419" adds the adult-retina nuclei long-read libraries as references (PCA projection, event
columns); outputs then carry the suffix _with_nuclei.
Outputs (RES_DIR/figure_isoform_fidelity): fig_isoform_fidelity.pdf, pathway_panel_values.tsv, pca_scores.tsv, event_psi_by_library.tsv,
event_partners.tsv
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import splicing_correlation_maps as sc   # noqa: E402
import nova05_known_isoforms as nv       # noqa: E402

# ============================== CONFIG ======================================
CONFIG = dict(sc.CONFIG)
CONFIG.update({
    "FIG_DIR": Path(os.environ.get("FIG_DIR", sc.CONFIG["RES_DIR"] / "figure_isoform_fidelity")),
    "STAGE_LABELS": {"early": "20–21", "intermediate": "26–32", "adult": "38"},
    "STUDY_NAMES": {"SRP015336": "Farkas 2013", "SRP098761": "Li 2014", "SRP222833": "Schumacker 2020"},
    "PARTNER_CLASSES": ["gencode", "shared", "fc_FSM"],
    "INTRON_CAP_FRAC": 0.12,      # compressed intron length, fraction of the window's exonic length
    "MIN_DEN_ISOSEQ": 10,         # Iso-Seq reads at the splice-site group to show a PSI
    # group: novel_shared / novel_org / known_switch ; chain = highlighted isoform ; partner = None -> automatic
    # (most-UMI annotated chain using the competing junction); enriched = where the highlighted isoform is enriched
    "EVENTS": [
        dict(gene="STX3", group="novel_shared", chain="SC_STX3_682e389e4a0b4b", partner=None,
             junction="chr11:59803301-59803839(+)", what="novel 3′ splice site (−9 nt)", enriched="both"),
        dict(gene="SAMD11", group="novel_shared", chain="SC_SAMD11_4e4c9eb7d0a1bb", partner=None,
             junction="chr1:933974-935771(+)", what="novel first exon", enriched="both"),
        dict(gene="CAMK1D", group="novel_org", chain="SC_CAMK1D_8a4c76531a2d90", partner=None,
             junction="chr10:12432034-12553224(+)", what="novel first exon", enriched="organoid"),
        dict(gene="CACNA2D4", group="novel_org", chain="SC_CACNA2D4_493c23f13780a5", partner=None,
             junction="chr12:1797536-1799999(-)", what="21-nt exon skipped", enriched="organoid"),
        dict(gene="KIF21A", group="known_switch", chain="SC_KIF21A_eb1b2c3346e3f8", partner="SC_KIF21A_89fd460ee01a7f",
             junction="chr12:39311554-39318072(-)", what="annotated, organoid-dominant", enriched="organoid"),
        dict(gene="GABBR2", group="known_switch", chain="SC_GABBR2_2223793e759898", partner="SC_GABBR2_450543691160aa",
             junction="chr9:98389005-98394174(-)", what="annotated, retina-dominant", enriched="retina"),
        # APBB1 (SC_APBB1_d703c96bfd9ab8 vs SC_APBB1_d2586ec0287336) dropped: retinal nuclei side with organoids
    ],
    "GROUP_TITLES": {"novel_shared": "Novel isoforms shared with adult retina",
                     "novel_org": "Novel isoforms specific to organoids",
                     "known_switch": "Annotated isoforms used differently in organoids and retina"},
    "COLORS": {"early": "#F6C28B", "intermediate": "#E08A2E", "adult": "#9C4F12",
               "retina": "#1B8A7A", "isoseq": "#6A51A3", "novel": "#C51B7D", "known": "#2166AC",
               "shared_exon": "#B8B8B8"},
    "FIGSIZE": (7.2, 9.85),
    "LAYOUT": {"top": 0.0, "pca_h": 1.55, "path_h": 2.45, "row_h": 0.62},
    "FORMATS": ["pdf"],                     # Illustrator-editable (Type 42 fonts); add "png" for a raster copy
    "R7_DIR": Path(os.environ.get("R7_DIR", sc.CONFIG["RES_DIR"].parent / "results_genesets")),
    "FDR": 0.05,
    "PATHWAY_ANALYSES": {"novel": "A_novel_organoid_biased", "known": "B_known_switch"},
    "PATHWAY_XLIM": (0.12, 20),
    "PATHWAY_SETS": [
        ("GOBP_CELL_JUNCTION_ORGANIZATION", "Cell junction organization", "Adhesion, synapse, signalling"),
        ("GOBP_FOCAL_ADHESION_ASSEMBLY", "Focal adhesion assembly", "Adhesion, synapse, signalling"),
        ("GOBP_REGULATION_OF_CELL_SUBSTRATE_ADHESION", "Cell–substrate adhesion", "Adhesion, synapse, signalling"),
        ("GOCC_SYNAPSE", "Synapse", "Adhesion, synapse, signalling"),
        ("GOBP_SYNAPSE_ASSEMBLY", "Synapse assembly", "Adhesion, synapse, signalling"),
        ("REACTOME_EPH_EPHRIN_SIGNALING", "EPH–ephrin signalling", "Adhesion, synapse, signalling"),
        ("GOBP_TRANSMEMBRANE_RECEPTOR_PROTEIN_TYROSINE_KINASE_SIGNALING_PATHWAY", "RTK signalling", "Adhesion, synapse, signalling"),
        ("REACTOME_NERVOUS_SYSTEM_DEVELOPMENT", "Nervous system development", "Adhesion, synapse, signalling"),
        ("GOCC_MICROTUBULE", "Microtubule", "Adhesion, synapse, signalling"),
        ("GOBP_PHOTOTRANSDUCTION", "Phototransduction", "Photoreceptor and retinal disease"),
        ("GOCC_PHOTORECEPTOR_OUTER_SEGMENT", "Photoreceptor outer segment", "Photoreceptor and retinal disease"),
        ("GOCC_PHOTORECEPTOR_CONNECTING_CILIUM", "Connecting cilium", "Photoreceptor and retinal disease"),
        ("GOCC_CILIUM", "Cilium", "Photoreceptor and retinal disease"),
        ("HPO_RETINAL_DYSTROPHY_OR_PIGMENTARY_RETINOPATHY", "Retinal dystrophy genes (HPO)", "Photoreceptor and retinal disease"),
        ("REACTOME_TRANSLATION", "Translation", "Housekeeping"),
        ("GOCC_RIBONUCLEOPROTEIN_COMPLEX", "Ribonucleoprotein complex", "Housekeeping"),
        ("GOCC_MITOCHONDRION", "Mitochondrion", "Housekeeping"),
    ],
    "SIZES": (8, 7, 6.5),
    # optional retinal-nuclei long-read references (not in the paper version): set FIG_NUCLEI="BD186a,1419"
    "NUCLEI": {k: v for k, v in {"BD186a": "Nuclei FLIGHT", "1419": "Nuclei 10x"}.items()
               if k in os.environ.get("FIG_NUCLEI", "").split(",")},
    "NUC_ROOT": Path(os.environ.get("NUC_ROOT", f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_BD69_BD182c_BD186a_1419_20261116/samples")),
    "NUC_COLORS": {"BD186a": "#D6604D", "1419": "#4393C3"},
    # fetal retina time course (Hoshino et al. 2017, GSE104827 / recount3 SRP119766), whole retina D52-D136;
    # projected reference like Iso-Seq; FIG_FETAL=0 switches it off
    "FETAL": os.environ.get("FIG_FETAL", "1") != "0",
    "FETAL_PROJECT": "SRP119766", "FETAL_REGIONS": ["whole retina"],
    "FETAL_CMAP": ["#D9E2B6", "#5B6E1E"],   # light (D52) -> dark (D136)
})
# ============================================================================

import re                               # noqa: E402
import numpy as np                      # noqa: E402
import pandas as pd                     # noqa: E402
import matplotlib                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt         # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402


def style(cfg):
    b, m, s = cfg["SIZES"]
    plt.rcParams.update({"font.size": b, "axes.titlesize": b, "axes.labelsize": b, "legend.fontsize": m,
                         "xtick.labelsize": s, "ytick.labelsize": s, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                         "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                         "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 400,
                         "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42})


def jparse(s):
    m = re.match(r"(chr[^:]+):(\d+)-(\d+)\(([+-])\)", s)
    return m.group(1), m.group(4), int(m.group(2)), int(m.group(3))


# ---------------------------------------------------------------- data
class _RecClusters(nv.Clusters):
    last = None

    def __init__(self, *a, **k):
        super().__init__(*a, **k); _RecClusters.last = self


def load_nuclei(cfg):
    """nuclei junction tables (flightcollapse): 1-based intron (donor + 1, acceptor), UMI-deduplicated molecules"""
    out = {}
    for s in cfg["NUCLEI"]:
        J = pd.read_csv(cfg["NUC_ROOT"] / s / "flightcollapse_063" / f"{s}.junctions.tsv.gz", sep="\t",
                        usecols=["contig", "strand", "donor", "acceptor", "n_mols"])
        J = J[J.strand.isin(["+", "-"])]
        out[s] = pd.DataFrame({"chrom": J.contig.values, "strand": J.strand.values, "a": (J.donor + 1).values,
                               "b": J.acceptor.values, "n": J.n_mols.astype(float).values})
    return out


def load(cfg):
    orig = sc.nv.Clusters; sc.nv.Clusters = _RecClusters
    try:
        JR, JL, JO, JOM, ann, rep, libs = sc.junction_counts(cfg)
    finally:
        sc.nv.Clusters = orig
    NUC = load_nuclei(cfg); JN = {}
    for s_, J in NUC.items():                    # nuclei junctions on the same 6-nt clusters
        v = np.zeros(_RecClusters.last.n)
        for c, st, a, b, n in J.itertuples(index=False):
            k = _RecClusters.last.lookup(c, st, a, b)
            if k is not None:
                v[k] += n
        JN[s_] = v
    JN = pd.DataFrame(JN, index=JL.index) if JN else pd.DataFrame(index=JL.index)
    FL = fetal_libs(cfg); JF = pd.DataFrame(index=JL.index)
    if len(FL):                                   # fetal recount3 junctions on the same 6-nt clusters
        stem = cfg["RECOUNT_DIR"] / f"sra.junctions.{cfg['FETAL_PROJECT']}.ALL"
        rr = pd.read_csv(f"{stem}.RR.gz", sep="\t", usecols=[0, 1, 2, 4], low_memory=False)
        kmap = np.array([(_RecClusters.last.lookup(c, st, a, b) if st in "+-" else None)
                         for c, a, b, st in rr.itertuples(index=False, name=None)], dtype=object)
        mm = pd.read_csv(f"{stem}.MM.gz", sep=r"\s+", comment="%", header=None, names=["r", "c", "v"]).iloc[1:]
        col2id = dict(zip(FL.matrix_col, FL.index))
        mm = mm[mm.c.isin(col2id)]; mm["k"] = kmap[mm.r.to_numpy() - 1]; mm = mm[mm.k.notna()]
        X = mm.groupby(["k", "c"]).v.sum().unstack(fill_value=0).rename(columns=col2id)
        JF = X.reindex(index=range(_RecClusters.last.n), columns=list(FL.index), fill_value=0).astype(float)
        JF.index = JL.index
    PSI, PSIM, nov, keep, cols = sc.psi_features(cfg, JR, pd.concat([JL, JN, JF], axis=1), JO, JOM, ann, rep)
    smp = pd.read_csv(cfg["SAMPLES_TSV"], sep="\t").set_index("sample")
    return dict(JR=JR, JL=JL, JN=JN, JF=JF, FL=FL, NUC=NUC, JO=JO, ann=ann, rep=rep, libs=libs, PSI=PSI, nov=nov,
                keep=keep, cols=cols, smp=smp)


def fetal_libs(cfg):
    """recount3 matrix columns of the fetal series: ID file order = MM column; MD gives SRR, age (days) and region"""
    if not cfg["FETAL"]:
        return pd.DataFrame(columns=["matrix_col", "age_days", "region"])
    stem = cfg["RECOUNT_DIR"]
    ids = pd.read_csv(stem / f"sra.junctions.{cfg['FETAL_PROJECT']}.ALL.ID.gz", sep="\t").rail_id.tolist()
    md = pd.read_csv(stem / f"sra.sra.{cfg['FETAL_PROJECT']}.MD.gz", sep="\t", usecols=["rail_id", "external_id", "sample_attributes", "sample_title"])
    md["matrix_col"] = md.rail_id.map({r: i + 1 for i, r in enumerate(ids)})
    md["region"] = md.sample_attributes.str.extract(r"region;;([^|]+)")[0].str.strip()
    md["age_days"] = md.sample_title.str.extract(r"D(\d+)")[0].astype(int)
    md = md[md.region.isin(cfg["FETAL_REGIONS"])].sort_values("age_days")
    return md.set_index("external_id")[["matrix_col", "age_days", "region", "sample_title"]]


def pca(D, feat, n=3):
    ci = {c: i for i, c in enumerate(D["cols"])}
    fit = list(D["JR"].columns) + list(D["JO"].columns); proj = list(D["JL"].columns) + list(D["JN"].columns) + list(D["JF"].columns)
    X = D["PSI"][feat][:, [ci[c] for c in fit]]
    ok = ~np.isnan(X).any(1); X = X[ok]; mu = X.mean(1, keepdims=True); Xc = (X - mu).T
    _, S, Vt = np.linalg.svd(Xc, full_matrices=False); ve = S ** 2 / (S ** 2).sum()
    Y = D["PSI"][feat][:, [ci[c] for c in proj]][ok]; Y = np.where(np.isnan(Y), mu, Y)
    sc_ = np.vstack([Xc @ Vt[:n].T, (Y - mu).T @ Vt[:n].T])
    return pd.DataFrame(sc_, index=fit + proj, columns=[f"PC{i + 1}" for i in range(n)]), ve[:n], int(ok.sum())


def sample_table(cfg, D):
    rows = [dict(sample=s, kind="organoid", stage=D["smp"].loc[s, "stage"], week=D["smp"].loc[s, "age_week"])
            for s in D["JO"].columns]
    st = dict(zip(D["libs"].external_id, D["libs"].project))
    rows += [dict(sample=s, kind="retina", stage="retina", study=cfg["STUDY_NAMES"].get(st.get(s), st.get(s)))
             for s in D["JR"].columns]
    rows += [dict(sample=s, kind="isoseq", stage="isoseq", study="Riepe 2024 Iso-Seq") for s in D["JL"].columns]
    rows += [dict(sample=s, kind="nuclei", stage=s, study=cfg["NUCLEI"][s]) for s in D["JN"].columns]
    rows += [dict(sample=s, kind="fetal", stage="fetal", week=D["FL"].loc[s, "age_days"] / 7,
                  study="Hoshino 2017 fetal retina") for s in D["JF"].columns]
    return pd.DataFrame(rows).set_index("sample")


class RepIndex:
    """cluster id lookup by junction coordinates (within shift) and splice-site groups"""
    def __init__(self, rep, shift):
        self.rep, self.s = rep, shift
        self.by = defaultdict(list); self.don = defaultdict(set); self.acc = defaultdict(set)
        for k, (c, st, a, b) in rep.items():
            self.by[c, st].append((a, b, k)); self.don[c, st, a].add(k); self.acc[c, st, b].add(k)

    def find(self, c, st, a, b):
        best = None
        for x, y, k in self.by.get((c, st), ()):
            if abs(x - a) <= self.s and abs(y - b) <= self.s:
                d = abs(x - a) + abs(y - b)
                if best is None or d < best[0]:
                    best = (d, k)
        return None if best is None else best[1]

    def group(self, k):
        c, st, a, b = self.rep[k]
        return sorted(self.don[c, st, a] | self.acc[c, st, b])


def retina_raw_counts(cfg, events, nuclei=None, fetal=None):
    """event-junction and shared-site reads in every retina library, from ALL retina junctions (not only those
    in the organoid catalogue): recount3 per library and Riepe Iso-Seq per donor"""
    sh = cfg["SHIFT_NT"]; ev = [jparse(e["junction"]) for e in events]
    num = defaultdict(lambda: defaultdict(float)); den = defaultdict(lambda: defaultdict(float))

    def hit(c, s, a, b):
        out = []
        for i, (ec, es, ea, eb) in enumerate(ev):
            if c == ec and s == es and (abs(a - ea) <= sh or abs(b - eb) <= sh):
                out.append((i, abs(a - ea) <= sh and abs(b - eb) <= sh))
        return out
    libs = pd.read_csv(cfg["RETINA_LIBS"], sep="\t")
    if fetal is not None and len(fetal):
        libs = pd.concat([libs, pd.DataFrame({"external_id": fetal.index, "project": cfg["FETAL_PROJECT"],
                                              "matrix_col": fetal.matrix_col.values})])
    projects = list(cfg["STUDIES"]) + ([cfg["FETAL_PROJECT"]] if fetal is not None and len(fetal) else [])
    for proj in projects:
        stem = cfg["RECOUNT_DIR"] / f"sra.junctions.{proj}.ALL"
        rr = pd.read_csv(f"{stem}.RR.gz", sep="\t", usecols=[0, 1, 2, 4], low_memory=False)
        rr.columns = ["chrom", "start", "end", "strand"]
        sel = {}
        for ec, es, ea, eb in ev:
            m = (rr.chrom == ec) & (rr.strand == es) & (((rr.start - ea).abs() <= sh) | ((rr.end - eb).abs() <= sh))
            for r in np.where(m)[0]:
                sel[r + 1] = hit(*rr.iloc[r][["chrom", "strand", "start", "end"]])
        mm = pd.read_csv(f"{stem}.MM.gz", sep=r"\s+", comment="%", header=None, names=["r", "c", "v"]).iloc[1:]
        mm = mm[mm.r.isin(sel)]
        col2id = dict(zip(libs[libs.project == proj].matrix_col, libs[libs.project == proj].external_id))
        for r, c, v in mm.itertuples(index=False):
            if c in col2id:
                for i, exact in sel[r]:
                    den[i][col2id[c]] += v
                    if exact:
                        num[i][col2id[c]] += v
    RP = nv.load_riepe(cfg)
    for t in RP.itertuples(index=False):
        for a, b in t.introns:
            for i, exact in hit(t.chrom, t.strand, a, b):
                for s_ in ["s1", "s2", "s3"]:
                    v = getattr(t, s_)
                    if v > 0:
                        den[i][f"Riepe_{s_}"] += v
                        if exact:
                            num[i][f"Riepe_{s_}"] += v
    for s_, J in (nuclei or {}).items():
        for i, (ec, es, ea, eb) in enumerate(ev):
            m = (J.chrom == ec) & (J.strand == es)
            da, db = (J.a - ea).abs() <= sh, (J.b - eb).abs() <= sh
            den[i][s_] += J.n[m & (da | db)].sum(); num[i][s_] += J.n[m & da & db].sum()
    return num, den


def event_psi(cfg, D, RI, ev, i, num, den):
    """organoids: catalogue junction clusters (all organoid junctions); retina: raw counts (retina_raw_counts)"""
    k = RI.find(*jparse(ev["junction"]))
    g = RI.group(k)
    n_o, d_o = D["JO"].iloc[k], D["JO"].iloc[g].sum(axis=0)
    rows = [dict(sample=s, reads=n_o[s], denominator=d_o[s]) for s in D["JO"].columns]
    rows += [dict(sample=s, reads=num[i].get(s, 0.0), denominator=den[i].get(s, 0.0))
             for s in list(D["JR"].columns) + list(D["JL"].columns) + list(D["JN"].columns) + list(D["JF"].columns)]
    E = pd.DataFrame(rows); E.insert(0, "gene", ev["gene"])
    mind = np.where(E["sample"].isin(list(D["JL"].columns) + list(D["JN"].columns)), cfg["MIN_DEN_ISOSEQ"], cfg["MIN_COV"])
    E["psi"] = np.where(E.denominator >= mind, E.reads / E.denominator.replace(0, np.nan), np.nan)
    return E, k, g


def chain_exons(ST, cid):
    r = ST.loc[cid]
    ex = sorted(zip(map(int, r.starts.split(",")), map(int, r.ends.split(","))))
    return r.chrom, r.strand, ex


def pick_partner(cfg, ch, tot, RI, ev, k, g):
    """most-UMI annotated chain of the gene that uses a competing junction of the event's splice-site group"""
    me = ch[ch.chain_id == ev["chain"]].iloc[0]
    cand = ch[(ch.gene_key == me.gene_key) & ch.chain_class.isin(cfg["PARTNER_CLASSES"]) & (ch.chain_id != ev["chain"])]
    best = None
    for i, r in cand.iterrows():
        ks = {RI.find(r.chrom, r.strand, a, b) for a, b in r.introns}
        if k in ks or not (ks & set(g)):
            continue
        if best is None or tot[i] > best[1]:
            best = (r.chain_id, tot[i])
    return best[0]


# ---------------------------------------------------------------- structure geometry
def intervals_minus(A, B):
    out = []
    for s, e in A:
        cur = [(s, e)]
        for bs, be in B:
            nxt = []
            for x, y in cur:
                if be < x or bs > y:
                    nxt.append((x, y)); continue
                if bs > x:
                    nxt.append((x, bs - 1))
                if be < y:
                    nxt.append((be + 1, y))
            cur = nxt
        out += cur
    return out


def window(exA, exB, span):
    """event span (all junctions of its splice-site group) widened to the exons that border it in either isoform,
    plus one more exon on each side"""
    lo, hi = span
    ex = sorted(set(exA) | set(exB))
    left = [e for e in ex if e[0] < lo]; right = [e for e in ex if e[1] > hi]
    for side, pool in (("l", left), ("r", right)):
        if not pool:
            continue
        if side == "l":
            starts = sorted({e[0] for e in pool}, reverse=True)
            lo = starts[min(1, len(starts) - 1)]
        else:
            ends = sorted({e[1] for e in pool})
            hi = ends[min(1, len(ends) - 1)]
    return lo, hi


def coord_map(exA, exB, lo, hi, cap_frac):
    pts = sorted({lo, hi + 1} | {p for s, e in exA + exB for p in (s, e + 1) if lo <= p <= hi + 1})
    exonic = lambda x: any(s <= x <= e for s, e in exA + exB)   # noqa: E731
    segs = [(pts[i], pts[i + 1], exonic(pts[i])) for i in range(len(pts) - 1)]
    exl = sum(b - a for a, b, isx in segs if isx); cap = max(30, cap_frac * exl)
    x, M = 0.0, []
    for a, b, isx in segs:
        L = (b - a) if isx else min(b - a, cap)
        M.append((a, b, x, L, isx, (b - a) > cap and not isx)); x += L

    def f(p):
        for a, b, x0, L, _, _ in M:
            if a <= p <= b:
                return x0 + (p - a) / max(b - a, 1) * L
        return 0.0 if p < lo else x
    return f, x, M


def same_ends(exA, exB):
    """transcript start/end variation is not the event: where the terminal exons of both isoforms overlap,
    draw them with the same outer end"""
    exA, exB = [list(e) for e in exA], [list(e) for e in exB]
    ov = lambda x, y: x[0] <= y[1] and y[0] <= x[1]   # noqa: E731
    if ov(exA[0], exB[0]):
        exA[0][0] = exB[0][0] = max(exA[0][0], exB[0][0])
    if ov(exA[-1], exB[-1]):
        exA[-1][1] = exB[-1][1] = min(exA[-1][1], exB[-1][1])
    return [tuple(e) for e in exA], [tuple(e) for e in exB]


def draw_structure(ax, cfg, chrom, strand, exA, exB, labA, labB, colA, colB, span):
    exA, exB = same_ends(exA, exB)
    lo, hi = window(exA, exB, span)
    f, W, M = coord_map(exA, exB, lo, hi, cfg["INTRON_CAP_FRAC"])
    X = (lambda p: W - f(p)) if strand == "-" else f
    clip = lambda iv: [(max(a, lo), min(b, hi)) for a, b in iv if b >= lo and a <= hi]   # noqa: E731
    uA, uB = clip(intervals_minus(exA, exB)), clip(intervals_minus(exB, exA))
    C = cfg["COLORS"]; h = 0.34
    for y, ex, uni, col, lab in [(1, exA, uA, colA, labA), (0, exB, uB, colB, labB)]:
        inw = [(max(s, lo), min(e, hi)) for s, e in ex if e >= lo and s <= hi]
        if not inw:
            continue
        x0, x1 = sorted([X(inw[0][0]), X(inw[-1][1] + 1)])
        ax.plot([x0, x1], [y, y], color="0.45", lw=0.7, zorder=1)
        if ex[0][0] < lo:      # continues outside the window
            xe = X(lo); ax.plot([xe, xe + (-0.04 if strand == "+" else 0.04) * W], [y, y], color="0.45", lw=0.7, ls=(0, (1, 1.5)))
        if ex[-1][1] > hi:
            xe = X(hi + 1); ax.plot([xe, xe + (0.04 if strand == "+" else -0.04) * W], [y, y], color="0.45", lw=0.7, ls=(0, (1, 1.5)))
        for s, e in inw:
            a, b = sorted([X(s), X(e + 1)])
            ax.add_patch(Rectangle((a, y - h), b - a, 2 * h, fc=C["shared_exon"], ec="none", zorder=2))
        for s, e in uni:
            if e < lo or s > hi:
                continue
            a, b = sorted([X(max(s, lo)), X(min(e, hi) + 1)])
            b = max(b, a + 0.006 * W)         # keep a short difference visible
            ax.add_patch(Rectangle((a, y - h), b - a, 2 * h, fc=col, ec="none", zorder=3))
        ax.text(-0.08 * W, y, lab, ha="right", va="center", fontsize=plt.rcParams["legend.fontsize"], color=col)
    for a, b, x0, L, isx, comp in M:          # mark compressed introns
        if comp:
            xm = (W - (x0 + L / 2)) if strand == "-" else x0 + L / 2
            ax.text(xm, 0.5, "//", ha="center", va="center", fontsize=plt.rcParams["xtick.labelsize"], color="0.55")
    ax.set_xlim(-0.06 * W, 1.06 * W); ax.set_ylim(-0.6, 1.6); ax.axis("off")
    return hi - lo + 1


# ---------------------------------------------------------------- panels
def draw_pca(ax, cfg, S, P, ve, title):
    C = cfg["COLORS"]; P = P.join(S)
    r = P[P.kind == "retina"]
    for (st, mk) in zip(sorted(r.study.unique()), ["o", "s", "^"]):
        q = r[r.study == st]
        ax.scatter(q.PC1, q.PC2, s=11, marker=mk, fc="none", ec=C["retina"], lw=0.7, label=f"Retina, {st}", zorder=2)
    q = P[P.kind == "isoseq"]
    ax.scatter(q.PC1, q.PC2, s=22, marker="D", c=C["isoseq"], lw=0, label="Retina, Iso-Seq (projected)", zorder=3)
    for stg in ["early", "intermediate", "adult"]:
        q = P[(P.kind == "organoid") & (P.stage == stg)]
        ax.scatter(q.PC1, q.PC2, s=14, c=C[stg], ec="0.3", lw=0.3, label=f"Organoid w{cfg['STAGE_LABELS'][stg]}", zorder=3)
    q = P[P.kind == "fetal"]
    if len(q):
        from matplotlib.colors import LinearSegmentedColormap
        fcm = LinearSegmentedColormap.from_list("fetal", cfg["FETAL_CMAP"])
        ax.scatter(q.PC1, q.PC2, s=16, marker="^", c=fcm((q.week.to_numpy() - 7) / 13), ec="0.3", lw=0.3,
                   label="Fetal retina D52–136 (projected)", zorder=4)
    for s_, lab in cfg["NUCLEI"].items():
        ax.scatter(P.loc[s_, "PC1"], P.loc[s_, "PC2"], s=42, marker="*", c=cfg["NUC_COLORS"][s_], ec="0.2", lw=0.4,
                   label=f"Retina, {lab.replace('Nuclei', 'nuclei')} (projected)", zorder=5)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel(f"PC1 ({ve[0] * 100:.0f}%)"); ax.set_ylabel(f"PC2 ({ve[1] * 100:.0f}%)")
    ax.set_title(title); ax.margins(0.08)


def draw_psi(ax, cfg, S, E, show_x):
    C = cfg["COLORS"]; E = E.set_index("sample").join(S)
    cats = [("early", E[(E.kind == "organoid") & (E.stage == "early")]),
            ("intermediate", E[(E.kind == "organoid") & (E.stage == "intermediate")]),
            ("adult", E[(E.kind == "organoid") & (E.stage == "adult")])]
    fet = cfg["FETAL"] and (E.kind == "fetal").any()
    if fet:
        cats += [("fetal", E[E.kind == "fetal"])]
    cats += [("retina", E[E.kind == "retina"]), ("isoseq", E[E.kind == "isoseq"])]
    cats += [(s_, E[E.index == s_]) for s_ in cfg["NUCLEI"]]
    Cn = dict(C, **cfg["NUC_COLORS"])
    from matplotlib.colors import LinearSegmentedColormap
    fcm = LinearSegmentedColormap.from_list("fetal", cfg["FETAL_CMAP"])
    rng = np.random.default_rng(0)
    for i, (k, q) in enumerate(cats):
        v = q.psi.dropna().to_numpy()
        if len(v) == 0:
            ax.text(i, 0.5, "n.d.", ha="center", va="center", fontsize=plt.rcParams["xtick.labelsize"], color="0.4"); continue
        if k in cfg["NUCLEI"]:
            ax.scatter([i], v, s=34, marker="*", c=Cn[k], ec="0.2", lw=0.35, zorder=3); continue
        if k == "fetal":
            qq = q.dropna(subset=["psi"]); wk = qq.week.to_numpy()
            ax.scatter(i + rng.uniform(-0.18, 0.18, len(qq)), qq.psi, s=9, marker="^", c=fcm((wk - 7) / 13), ec="0.3", lw=0.25, zorder=2)
            ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color="0.1", lw=1.1, zorder=3); continue
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=7, c=Cn[k], ec="0.35" if k in ("early", "intermediate", "adult") else "none",
                   lw=0.25, alpha=0.9 if k != "retina" else 0.75, zorder=2)
        ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color="0.1", lw=1.1, zorder=3)
    nc = len(cats)
    ax.set_ylim(-0.06, 1.06); ax.set_yticks([0, 0.5, 1]); ax.set_xlim(-0.6, nc - 0.4)
    ax.set_xticks(range(nc))
    ax.set_xticklabels([cfg["STAGE_LABELS"]["early"], cfg["STAGE_LABELS"]["intermediate"], cfg["STAGE_LABELS"]["adult"]]
                       + (["D52–136"] if fet else []) + ["RNA-seq", "Iso-Seq"] + [cfg["NUCLEI"][s_] for s_ in cfg["NUCLEI"]]
                       if show_x else [], rotation=45, ha="right", rotation_mode="anchor")
    ax.axvline(2.5, color="0.8", lw=0.6, zorder=0)
    if fet:
        ax.axvline(3.5, color="0.8", lw=0.6, zorder=0)
    ax.set_ylabel("PSI")


def main(cfg=CONFIG):
    out = cfg["FIG_DIR"]; out.mkdir(parents=True, exist_ok=True)
    style(cfg)
    D = load(cfg); S = sample_table(cfg, D)
    sfx = "_with_nuclei" if cfg["NUCLEI"] else ""
    PA, veA, nA = pca(D, D["keep"] & ~D["nov"]); PN, veN, nN = pca(D, D["keep"] & D["nov"])
    pd.concat([PA.add_prefix("annotated_"), PN.add_prefix("novel_")], axis=1).join(S).round(4).to_csv(out / f"pca_scores{sfx}.tsv", sep="\t")
    RI = RepIndex(D["rep"], cfg["SHIFT_NT"])
    ch = nv.load_chains(cfg)
    from scipy import sparse
    tot = np.asarray(sparse.load_npz(cfg["OUT_DIR"] / "pb_lib_celltype.npz").sum(0)).ravel()
    ST = pd.read_csv(cfg["OUT_DIR"] / "chain_structures.tsv.gz", sep="\t").set_index("chain_id")
    EV, PR = [], []
    num, den = retina_raw_counts(cfg, cfg["EVENTS"], D["NUC"], D["FL"])
    for i, ev in enumerate(cfg["EVENTS"]):
        E, k, g = event_psi(cfg, D, RI, ev, i, num, den)
        partner = ev["partner"] or pick_partner(cfg, ch, tot, RI, ev, k, g)
        span = (min(D["rep"][x][2] for x in g), max(D["rep"][x][3] for x in g))
        EV.append(E); PR.append(dict(gene=ev["gene"], chain=ev["chain"], partner=partner, junction=ev["junction"],
                                     group_size=len(g), span_start=span[0], span_end=span[1]))
        ev["_partner"], ev["_E"], ev["_span"] = partner, E, span
    pd.concat(EV).merge(S, left_on="sample", right_index=True).round(4).to_csv(out / f"event_psi_by_library{sfx}.tsv", sep="\t", index=False)
    pd.DataFrame(PR).to_csv(out / f"event_partners{sfx}.tsv", sep="\t", index=False)

    # ---------------- layout (inches from the top-left corner)
    W, H = cfg["FIGSIZE"]; fs = cfg["SIZES"]; C = cfg["COLORS"]; nev = len(cfg["EVENTS"])
    fig = plt.figure(figsize=cfg["FIGSIZE"])
    ax_in = lambda x, top, w, h: fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H])   # noqa: E731
    txt = lambda x, top, t, **k: fig.text(x / W, 1 - top / H, t, **k)                      # noqa: E731
    letters = iter("abcdefghijk")
    letter = lambda x, top: txt(x, top, next(letters), fontweight="bold", fontsize=fs[0] + 1, va="top")  # noqa: E731
    L_ = cfg["LAYOUT"]
    # a, b: PCA
    t = L_["top"]
    axA = ax_in(0.42, t + 0.2, 1.85, L_["pca_h"]); axB = ax_in(2.75, t + 0.2, 1.85, L_["pca_h"])
    draw_pca(axA, cfg, S, PA, veA, f"Annotated splice sites (n = {nA / 1000:.1f}k)")
    draw_pca(axB, cfg, S, PN, veN, f"Novel splice sites (n = {nN})")
    h, l = axA.get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", bbox_to_anchor=(4.85 / W, 1 - (t + 0.2) / H), handletextpad=0.2, labelspacing=0.4,
               borderaxespad=0)
    letter(0.0, t); letter(2.38, t)
    # c: gene groups
    t += 0.2 + L_["pca_h"] + 0.5
    axC = ax_in(2.55, t + 0.25, 2.25, L_["path_h"])
    draw_pathways(fig, axC, cfg)
    letter(0.0, t)
    txt(0.18, t, "Gene groups carrying organoid-enriched isoforms", fontweight="bold", fontsize=fs[0], va="top")
    # d-i: events
    t += 0.25 + L_["path_h"] + 0.55; last_group = None; psi_axes = []; row = L_["row_h"]
    for i, ev in enumerate(cfg["EVENTS"]):
        if ev["group"] != last_group:
            t += 0.08 if last_group else 0
            txt(0.0, t, cfg["GROUP_TITLES"][ev["group"]], fontweight="bold", va="top", fontsize=fs[0])
            t += 0.22; last_group = ev["group"]
        axs = ax_in(2.45, t + 0.06, 2.6, row - 0.16)
        axp = ax_in(5.75, t + 0.06, 1.42, row - 0.2)
        chrom, strand, exA = chain_exons(ST, ev["chain"]); _, _, exB = chain_exons(ST, ev["_partner"])
        if ev["group"].startswith("novel"):
            colA, colB, labA, labB = C["novel"], C["known"], "novel", "annotated"
        elif ev["enriched"] == "organoid":
            colA, colB, labA, labB = C["adult"], C["retina"], "organoid", "retina"
        else:
            colA, colB, labA, labB = C["retina"], C["adult"], "retina", "organoid"
        Lw = draw_structure(axs, cfg, chrom, strand, exA, exB, labA, labB, colA, colB, ev["_span"])
        letter(0.0, t + 0.1)
        txt(0.18, t + 0.1, ev["gene"], fontstyle="italic", va="top", fontsize=fs[0])
        txt(0.18, t + 0.29, ev["what"], va="top", fontsize=fs[2], color="0.3")
        txt(0.18, t + 0.43, f"{chrom}, {Lw / 1000:.1f} kb shown", va="top", fontsize=fs[2], color="0.5")
        draw_psi(axp, cfg, S, ev["_E"], show_x=(i == nev - 1))
        psi_axes.append(axp); t += row
    pa = psi_axes[-1]
    yl = -1.3 - 0.75 * bool(cfg["NUCLEI"]); f0 = 1 if cfg["FETAL"] else 0
    pa.annotate("Organoid" if cfg["NUCLEI"] else "Organoid, wk", xy=(0.9, yl), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=fs[1])
    if cfg["FETAL"]:
        pa.annotate("Fetal", xy=(3, yl), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=fs[1])
    pa.annotate("Adult retina", xy=(3.75 + f0 + 0.5 * len(cfg["NUCLEI"]), yl), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=fs[1])
    psi_axes[0].set_title("Event junction usage", fontsize=fs[0], pad=4)
    for fmt in cfg["FORMATS"]:
        fig.savefig(out / f"fig_isoform_fidelity{'_with_nuclei' if cfg['NUCLEI'] else ''}.{fmt}")
    return fig, D, S, PA, PN


def draw_pathways(fig, ax, cfg):
    """MH odds ratios (nova07) for selected gene groups: novel organoid-biased junction genes vs annotated-isoform
    switch genes; filled = FDR < 0.05 (enrichment or depletion)"""
    C = cfg["COLORS"]; fs = cfg["SIZES"]
    tabs = {}
    for key, fn in cfg["PATHWAY_ANALYSES"].items():
        T = pd.read_csv(cfg["R7_DIR"] / f"genesets_{fn}.tsv", sep="\t")
        Fo = pd.read_csv(cfg["R7_DIR"] / "genesets_focus_and_celltype_programs.tsv", sep="\t")
        tabs[key] = pd.concat([T, Fo[Fo.analysis == fn]]).drop_duplicates("gene_set").set_index("gene_set")
    rows = cfg["PATHWAY_SETS"]; y = 0; ys, labels, blocks = [], [], []
    last = None
    for gs, lab, blk in rows:
        if blk != last:
            y += 1.5
            blocks.append((blk, y)); last = blk
        ys.append(y); labels.append(lab); y += 1
    out = []
    for (key, col, off) in [("novel", C["novel"], -0.17), ("known", C["known"], 0.17)]:
        T = tabs[key]
        for (gs, lab, blk), yy in zip(rows, ys):
            if gs not in T.index:
                continue
            r = T.loc[gs]; orr = float(np.clip(r.mh_odds_ratio, cfg["PATHWAY_XLIM"][0] * 1.05, cfg["PATHWAY_XLIM"][1] / 1.05))
            sig = (r.q_enriched < cfg["FDR"]) if r.mh_odds_ratio >= 1 else (r.q_depleted < cfg["FDR"])
            ax.scatter([orr], [yy + off], s=16, marker="o", fc=col if sig else "white", ec=col, lw=0.8, zorder=3)
            out.append(dict(analysis=key, gene_set=gs, label=lab, block=blk, n_genes=r.n_genes, n_flagged=r.n_flagged,
                            expected=r.expected, mh_odds_ratio=r.mh_odds_ratio, q_enriched=r.q_enriched,
                            q_depleted=r.q_depleted))
    ax.axvline(1, color="0.6", lw=0.6, zorder=1)
    for blk, y0 in blocks[1:]:
        ax.axhline(y0 - 1.75, color="0.85", lw=0.5)
    ax.set_xscale("log"); ax.set_xlim(*cfg["PATHWAY_XLIM"])
    ticks = [t for t in [0.25, 0.5, 1, 2, 4, 8, 16] if cfg["PATHWAY_XLIM"][0] <= t <= cfg["PATHWAY_XLIM"][1]]
    ax.set_xticks(ticks); ax.set_xticklabels([f"{t:g}" for t in ticks]); ax.minorticks_off()
    ax.set_yticks(ys); ax.set_yticklabels(labels); ax.set_ylim(y - 0.4, -0.1)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Odds ratio vs other testable genes")
    trans = ax.get_yaxis_transform()
    for blk, y0 in blocks:
        ax.text(-1.02, y0 - 1.0, blk, transform=trans, ha="left", va="center", fontsize=fs[1], fontstyle="italic", color="0.35")
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], ls="", marker="o", mfc=C["novel"], mec=C["novel"], ms=4.5),
          Line2D([], [], ls="", marker="o", mfc=C["known"], mec=C["known"], ms=4.5),
          Line2D([], [], ls="", marker="o", mfc="0.3", mec="0.3", ms=4.5),
          Line2D([], [], ls="", marker="o", mfc="white", mec="0.3", ms=4.5)]
    ax.legend(hs, ["Novel organoid-biased junctions", "Annotated-isoform switches", "FDR < 0.05", "not significant"],
              loc="upper left", bbox_to_anchor=(1.03, 1.0), handletextpad=0.2, labelspacing=0.4, borderaxespad=0)
    pd.DataFrame(out).round(5).to_csv(cfg["FIG_DIR"] / "pathway_panel_values.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
