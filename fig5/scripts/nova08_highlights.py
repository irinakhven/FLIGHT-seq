"""
nova08_highlights.py
====================
Step 8 (all19 organoid vs adult retina): independent Iso-Seq check of novel chains, and an evidence table for
genes worth mentioning in the paper.

1. Iso-Seq check of every novel chain (Riepe et al. 2024, 3 adult retinas, IsoQuant models): a chain is "present"
   when an Iso-Seq model has the same intron chain (junctions within SHIFT_NT); its novel key junction is
   "used" when Iso-Seq reads span it. Summarised against the nova04 retina class (short-read junction PSI).
2. Evidence table for genes highlighted in earlier reports + retinal-disease genes with organoid-enriched isoforms:
   nova04 novel-chain class and key-junction PSI, Iso-Seq presence, nova05 dominant isoform organoid vs retina,
   switch type and Iso-Seq verdict, organoid cell-type program.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
from pathlib import Path

ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
HERE = Path(os.environ.get("ANALYSIS_DIR", ROOT / "organoid_vs_retina_all19"))
# ============================== CONFIG ======================================
CONFIG = {
    "R4_DIR": Path(os.environ.get("R4_DIR", HERE / "results")),
    "R5_DIR": Path(os.environ.get("R5_DIR", HERE / "results_known_isoforms")),
    "R7_DIR": Path(os.environ.get("R7_DIR", HERE / "results_genesets")),
    "OUT_DIR": Path(os.environ.get("OUT_DIR", ROOT / "novel_isoforms_all19")),
    "RIEPE_GTF": Path(os.environ.get("RIEPE_GTF", f"{_FLIGHTSEQ_DATA}/references/riepe2024/isoquant_aln.sorted.transcript_models.gtf")),
    "RIEPE_COUNTS": Path(os.environ.get("RIEPE_COUNTS", f"{_FLIGHTSEQ_DATA}/references/riepe2024/isoquant_aln.sorted.transcript_model_grouped_counts.tsv")),
    "HPO_DIR": Path(os.environ.get("HPO_DIR", HERE / "resources/hpo")),
    "RES_DIR": Path(os.environ.get("RES_DIR", HERE / "results_highlights")),
    "SHIFT_NT": 6,
    "MIN_GENE_LR_READS": 20,      # Iso-Seq reads in the gene to call a chain absent
    # genes discussed in earlier reports (retina_shortread_validation, recurrent_unsupported, nova04 IRD list, expected-gene review)
    "EARLIER_GENES": {
        "positive_earlier": ["STX3", "WHRN", "SAMD11", "INVS", "IMPDH1", "ATP1B2", "PRCD", "CNNM4", "SDCCAG8", "DRAM2", "OPN1SW", "TULP1"],
        "negative_earlier": ["RD3", "CRX", "CFAP418", "SOX4", "NCAM1", "GPR143", "TEAD1", "SATB1", "DMBX1", "STXBP5L", "RAX",
                             "TMEM216", "OLAH", "DCAF1", "XRCC4", "RNF175"],
        "ird_biased_nova04": ["CACNA2D4", "PCDH15", "ODAD2", "IFT88", "CCDC40", "RBP4", "PITPNM3", "SCAPER", "LARGE1", "SLC7A14",
                              "FSD1L", "RP1", "OPN1MW", "RGR", "FKTN", "RCBTB1", "POMGNT2"],
        "expected_review": ["ABCA4", "ARR3", "CACNA1F", "CNGB1", "CRB1", "GNAT1", "IFT140", "PDE6B", "PDE6G", "PRPH2", "RAX2", "RBP3",
                            "RS1", "SAMD7", "USH2A", "VSX2"],
    },
}
# ============================================================================

import bisect
import collections
import gzip
import json
import re

import numpy as np
import pandas as pd


def opentext(p):
    p = Path(p)
    if not p.exists() and Path(str(p) + ".gz").exists():
        p = Path(str(p) + ".gz")
    return gzip.open(p, "rt") if p.suffix == ".gz" else open(p)


class Fuzzy:
    """junction lookup within SHIFT_NT on both ends (per chrom/strand)"""
    def __init__(self, junctions, shift):
        self.s = shift; self.idx = collections.defaultdict(list)
        for c, st, a, b in set(junctions):
            self.idx[c, st].append((a, b))
        for k in self.idx:
            self.idx[k].sort()
        self.A = {k: [a for a, _ in v] for k, v in self.idx.items()}

    def find(self, c, st, a, b):
        js = self.idx.get((c, st))
        if not js:
            return None
        A = self.A[c, st]; best = None
        for i in range(bisect.bisect_left(A, a - self.s), bisect.bisect_right(A, a + self.s)):
            d = abs(js[i][0] - a) + abs(js[i][1] - b)
            if abs(js[i][1] - b) <= self.s and (best is None or d < best[0]):
                best = (d, js[i])
        return None if best is None else best[1]


def load_riepe(cfg):
    tx = {}
    pt, pg = re.compile(r'transcript_id "([^"]+)"'), re.compile(r'gene_id "([^"]+)"')
    for line in opentext(cfg["RIEPE_GTF"]):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if f[2] != "exon":
            continue
        d = tx.setdefault(pt.search(f[8]).group(1), [f[0], f[6], []]); d[2].append((int(f[3]), int(f[4])))
    cnt = pd.read_csv(cfg["RIEPE_COUNTS"], sep="\t").rename(columns={"#feature_id": "tid"})
    reads = dict(zip(cnt.tid, cnt[[c for c in cnt.columns if c != "tid"]].sum(1)))
    out = []
    for t, (c, s, ex) in tx.items():
        ex = sorted(ex)
        out.append((c, s, tuple((ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)), reads.get(t, 0.0)))
    return out


def chain_introns(cfg, ids):
    st = pd.read_csv(cfg["OUT_DIR"] / "chain_structures.tsv.gz", sep="\t").set_index("chain_id")
    out = {}
    for cid in ids:
        if cid in st.index:
            x = st.loc[cid]; ex = sorted(zip(map(int, x.starts.split(",")), map(int, x.ends.split(","))))
            out[cid] = (x.chrom, x.strand, tuple((ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)))
    return out


def jparse(s):
    m = re.match(r"(chr[^:]+):(\d+)-(\d+)\(([+-])\)", str(s))
    return (m.group(1), m.group(4), int(m.group(2)), int(m.group(3))) if m else None


def main(cfg=CONFIG):
    res = cfg["RES_DIR"]; res.mkdir(parents=True, exist_ok=True)
    CS = pd.read_csv(cfg["R4_DIR"] / "retina_chain_status.tsv.gz", sep="\t", low_memory=False)
    RP = load_riepe(cfg)
    # Iso-Seq junction reads and chain index (fuzzy junctions -> canonical Iso-Seq coordinates)
    FZ = Fuzzy([(c, s, a, b) for c, s, ch, _ in RP for a, b in ch], cfg["SHIFT_NT"])
    jreads = collections.Counter(); chains = collections.Counter(); gene_lr = collections.Counter()
    for c, s, ch, r in RP:
        if r <= 0:
            continue
        for a, b in ch:
            jreads[(c, s, a, b)] += r
        chains[(c, s, ch)] += r
    intr = chain_introns(cfg, CS.chain_id)
    # gene-level Iso-Seq reads: reads of models sharing >= 1 junction with any chain of the gene
    gj = collections.defaultdict(set)
    for cid, gk in zip(CS.chain_id, CS.gene_key):
        if cid in intr:
            c, s, ch = intr[cid]
            for a, b in ch:
                hit = FZ.find(c, s, a, b)
                if hit:
                    gj[gk].add((c, s) + hit)
    gene_cov = {g: max(jreads.get(k, 0.0) for k in ks) for g, ks in gj.items()}   # max Iso-Seq reads on a gene junction
    rows = []
    for r in CS.itertuples(index=False):
        if r.chain_id not in intr:
            continue
        c, s, ch = intr[r.chain_id]
        hits = [FZ.find(c, s, a, b) for a, b in ch]
        mapped = tuple(h for h in hits if h)
        lr_chain = chains.get((c, s, mapped), 0.0) if len(mapped) == len(ch) and ch else 0.0
        kj = jparse(r.key_junction)
        kh = FZ.find(*kj) if kj else None
        g_reads = gene_cov.get(r.gene_key, 0.0)
        rows.append(dict(chain_id=r.chain_id, gene=r.associated_gene, gene_key=r.gene_key, retina_chain_class=r.retina_chain_class,
                         confidence=r.confidence, umi=r.umi, isoseq_chain_reads=lr_chain,
                         isoseq_key_junction_reads=jreads.get((c, s) + kh, 0.0) if kh else (np.nan if kj is None else 0.0),
                         isoseq_gene_junction_reads=g_reads))
    LR = pd.DataFrame(rows)
    # Iso-Seq PSI of the key junction: reads / reads of all Iso-Seq junctions sharing its donor or acceptor
    don, acc = collections.Counter(), collections.Counter()
    for (c, s, a, b), n in jreads.items():
        don[c, s, a] += n; acc[c, s, b] += n
    kj = dict(zip(CS.chain_id, CS.key_junction.map(jparse)))
    def lrpsi(k):
        if k is None:
            return np.nan, np.nan
        n = jreads.get(k, 0.0); d = don[k[:3]] + acc[k[:2] + (k[3],)] - n
        return (n / d if d > 0 else np.nan), d
    ps = LR.chain_id.map(lambda c: lrpsi(kj.get(c)))
    LR["isoseq_key_psi"] = [p[0] for p in ps]; LR["isoseq_key_denominator"] = [p[1] for p in ps]
    LR["isoseq_covered"] = LR.isoseq_gene_junction_reads >= cfg["MIN_GENE_LR_READS"]
    LR["isoseq_chain_present"] = LR.isoseq_chain_reads > 0
    LR["isoseq_key_junction_used"] = LR.isoseq_key_junction_reads > 0
    LR.to_csv(res / "novel_chains_isoseq_check.tsv.gz", sep="\t", index=False)
    cov = LR[LR.isoseq_covered & LR.confidence.isin(["high", "medium"])]
    tab = cov.groupby("retina_chain_class").agg(chains=("chain_id", "size"), chain_present=("isoseq_chain_present", "mean"),
                                                key_junction_used=("isoseq_key_junction_used", "mean"))
    kj_tab = (LR.merge(CS[["chain_id", "key_junction"]], on="chain_id").dropna(subset=["key_junction"]).drop_duplicates("key_junction"))
    kj_tab = kj_tab[(kj_tab.isoseq_key_denominator >= 10) & kj_tab.confidence.isin(["high", "medium"])]
    kj_tab = kj_tab.groupby("retina_chain_class").agg(junctions=("key_junction", "size"),
                                                      isoseq_psi_median=("isoseq_key_psi", "median"),
                                                      isoseq_psi_gt_0_1=("isoseq_key_psi", lambda v: (v > 0.1).mean()))
    kj_tab.round(3).to_csv(res / "novel_key_junction_class_vs_isoseq_psi.tsv", sep="\t")
    print(kj_tab.round(3).to_string())
    tab.round(3).to_csv(res / "novel_chain_class_vs_isoseq.tsv", sep="\t")
    print(tab.round(3).to_string())

    # ---------------- gene evidence table
    g5 = pd.read_csv(cfg["R5_DIR"] / "known_isoform_gene_summary.tsv.gz", sep="\t").set_index("gene")
    sw = pd.read_csv(cfg["R5_DIR"] / "known_isoform_switches.tsv", sep="\t")
    sw = sw[sw.identifiable_and_covered].set_index("gene")
    prog = pd.read_csv(cfg["R7_DIR"] / "gene_celltype_program.tsv", sep="\t", index_col=0).organoid_program
    groups = {g: k for k, gs in cfg["EARLIER_GENES"].items() for g in gs}
    # add: IRD/retina genes with LR-supported internal or last-exon switches, and organoid-biased novel chains absent from Iso-Seq
    fid = pd.read_csv(cfg["R4_DIR"] / "retina_ird_genes.tsv", sep="\t")
    ird_genes = set(fid.gene)
    for g in sw.index[(sw.longread_verdict == "supports_retina_top") & sw.category.isin(["internal_switch", "alt_last_exon"])]:
        groups.setdefault(g, "new_isoseq_supported_switch")
    LRc = LR.merge(CS[["chain_id", "chain_name", "key_junction", "psi_ref", "psi_ret", "psi_org_early", "psi_org_adult", "share_all",
                        "primary_event"]], on="chain_id")
    rows = []
    for g, grp in groups.items():
        d = LRc[LRc.gene == g].sort_values("umi", ascending=False)
        top = d.iloc[0] if len(d) else None
        biased = d[d.retina_chain_class.isin(["organoid_biased", "early_only"])]
        sup = d[d.retina_chain_class.isin(["retina_supported", "partly_supported", "known_path_coobserved"])]
        G5 = g5.loc[g] if g in g5.index else None
        if isinstance(G5, pd.DataFrame):
            G5 = G5.iloc[0]
        S = sw.loc[g] if g in sw.index else None
        if isinstance(S, pd.DataFrame):
            S = S.iloc[0]
        rows.append(dict(
            gene=g, group=grp, organoid_program=prog.get(g5.loc[g, "gene_key"] if G5 is not None else "", None) if G5 is not None else None,
            n_novel_chains=len(d), top_novel_chain=None if top is None else top.chain_name,
            top_novel_share=None if top is None else top.share_all, top_novel_retina_class=None if top is None else top.retina_chain_class,
            top_novel_psi_org_w38=None if top is None else top.psi_org_adult, top_novel_psi_retina=None if top is None else top.psi_ret,
            top_novel_isoseq_chain_reads=None if top is None else top.isoseq_chain_reads,
            top_novel_isoseq_key_jx_reads=None if top is None else top.isoseq_key_junction_reads,
            top_novel_isoseq_key_psi=None if top is None else top.isoseq_key_psi,
            biased_isoseq_max_psi=biased.isoseq_key_psi.max() if len(biased) else None,
            biased_isoseq_denominator=biased.isoseq_key_denominator.max() if len(biased) else None,
            n_organoid_biased=len(biased), biased_chains=";".join(biased.chain_name.astype(str).head(4)),
            biased_isoseq_chain_present=int((biased.isoseq_chain_reads > 0).sum()),
            n_retina_supported=len(sup), supported_isoseq_chain_present=int((sup.isoseq_chain_reads > 0).sum()),
            same_dominant=None if G5 is None else bool(G5.same_top), organoid_top_share=None if G5 is None else G5.org_top_share,
            retina_top_share=None if G5 is None else G5.ret_top_share, isoseq_top_is_organoid_top=None if G5 is None else G5.lr_top_is_org_top,
            isoseq_reads=None if G5 is None else G5.lr_reads,
            switch_category=None if S is None else S.category, switch_isoseq=None if S is None else S.longread_verdict,
            switch_pair=None if S is None else f"{S.org_top_junction} -> {S.ret_top_junction}",
            switch_psi_org_ret=None if S is None else f"{S.pair_psi_org:.2f} / {S.pair_psi_ret:.2f}" if S.pair_psi_org == S.pair_psi_org else None))
    T = pd.DataFrame(rows)
    T.to_csv(res / "paper_gene_evidence.tsv", sep="\t", index=False)
    return LR, tab, T


if __name__ == "__main__":
    main()
