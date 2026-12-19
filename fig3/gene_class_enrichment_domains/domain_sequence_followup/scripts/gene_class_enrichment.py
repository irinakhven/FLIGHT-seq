#!/usr/bin/env python3
"""
gene_class_enrichment.py
========================

Non-GO gene classifications for the isoform-specific atlas markers.

Sources (each optional; skipped if missing):
  HGNC          gene groups (family-level, e.g. histones, ribosomal proteins, ZNFs),
                locus types
  UniProt       keywords, protein families (superfamily level), EC top class
  HPA           protein class, main subcellular location
  curated       TFs (Lambert 2018 via pySCENIC), kinases (UniProt pkinfam),
                FMRP CLIP targets (Darnell 2011), GPI-anchored, GPCRs,
                CRISPR core-essential (Hart 2017), mouse-essential (MGI)

Test per class: candidate genes vs eligible background (4,037 genes in the
prefiltered marker table). Crude Fisher + logistic regression adjusted for tested
isoforms/events, detection, abundance, # GENCODE transcripts, # QC-retained isoforms
and gene pseudobulk UMIs. BH-FDR within source. Sensitivity: strict candidates
(reproducible, delta usage >= 0.2; from pair_replication.py) vs the same background.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import gzip
import io
import os
import re
import warnings
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

CONFIG = {
    "UNIVERSE": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/eligible_gene_universe.tsv",
    "EXPORT_DIR": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export",
    "EXT_DIR": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/ext_data",
    "OUT_DIR": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables",
    "PSEUDOBULK": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export/pseudobulk_all19_celltype.tsv.gz",
    "ISOFORM_EXONS": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export/isoform_exons.tsv.gz",
    "REPLICATION": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/pair_replication.tsv",   # 'strict' candidate set
    "MIN_CLASS_GENES": 10,   # genes in universe
    "MIN_CAND_GENES": 3,
    # log_n_qc_isoforms / log_gene_umis: number of QC-retained isoforms and pseudobulk UMIs
    # per gene. Both strongly predict candidacy (more isoforms = more chances; more UMIs =
    # more power) and must be adjusted for.
    "COVARIATES": ["log_tested_isoforms", "log_tested_events", "max_gene_pct_in",
                   "log_max_isoform_mean_in", "log_gencode_tx", "log_n_qc_isoforms", "log_gene_umis"],
}


# ----------------------------------------------------------------------------- loaders
def _read_maybe_parts(path):
    if os.path.exists(path):
        return open(path, "rb").read()
    if not os.path.isdir(os.path.dirname(path)):
        return None
    parts = sorted(p for p in os.listdir(os.path.dirname(path))
                   if p.startswith(os.path.basename(path) + ".part"))
    if not parts:
        return None
    return b"".join(open(os.path.join(os.path.dirname(path), p), "rb").read() for p in parts)


def load_universe():
    u = pd.read_csv(CONFIG["UNIVERSE"], sep="\t")
    cx = pd.read_csv(os.path.join(CONFIG["EXT_DIR"], "gencode44_complexity.tsv"), sep="\t")
    u = u.merge(cx[["gene", "n_gencode44_tx", "n_gencode44_pc_tx"]], on="gene", how="left")
    u["n_gencode44_tx"] = u["n_gencode44_tx"].fillna(1)
    u["log_tested_isoforms"] = np.log1p(u["n_tested_isoforms"])
    u["log_tested_events"] = np.log1p(u["n_tested_events"])
    u["log_max_isoform_mean_in"] = np.log1p(u["max_isoform_mean_in"])
    u["log_gencode_tx"] = np.log1p(u["n_gencode44_tx"])
    pb = pd.read_csv(CONFIG["PSEUDOBULK"], sep="\t", usecols=["transcript_id", "sum_counts"])
    ex = pd.read_csv(CONFIG["ISOFORM_EXONS"], sep="\t", usecols=["transcript_id", "gene_key"]).drop_duplicates()
    g = pb.merge(ex, on="transcript_id").groupby("gene_key").agg(
        n_qc_isoforms=("transcript_id", "nunique"), gene_umis=("sum_counts", "sum"))
    u = u.merge(g, left_on="gene", right_index=True, how="left")
    u["n_qc_isoforms"] = u["n_qc_isoforms"].fillna(1)
    u["gene_umis"] = u["gene_umis"].fillna(0)
    u["log_n_qc_isoforms"] = np.log1p(u["n_qc_isoforms"])
    u["log_gene_umis"] = np.log1p(u["gene_umis"])
    u["candidate"] = u["candidate"].astype(bool)
    rep = pd.read_csv(CONFIG["REPLICATION"], sep="\t", usecols=["gene", "group", "strict"])
    strict = set(rep.loc[(rep.group == "candidate") & rep.strict, "gene"])
    u["strict_candidate"] = u["gene"].isin(strict) & u["candidate"]
    return u


def memberships():
    """Return long DataFrame: gene, source, class."""
    rows = []
    ext, exp = CONFIG["EXT_DIR"], CONFIG["EXPORT_DIR"]

    # curated lists
    lists = {
        "Protein kinase (UniProt pkinfam)": f"{ext}/gene_lists/lists/kinases.tsv",
        "FMRP CLIP target (Darnell 2011)": f"{ext}/gene_lists/lists/fmrp_list_gencode.tsv",
        "GPI-anchored": f"{ext}/gene_lists/lists/gpi_anchored.tsv",
        "GPCR": f"{ext}/gene_lists/lists/gpcr_union.tsv",
        "Core essential, CRISPR (Hart 2017)": f"{ext}/gene_lists/lists/CEGv2_subset_universe.tsv",
        "Non-essential, CRISPR (Hart 2017)": f"{ext}/gene_lists/lists/NEGv1_subset_universe.tsv",
        "Essential in mouse (MGI)": f"{ext}/gene_lists/lists/mgi_essential.tsv",
    }
    for name, p in lists.items():
        if os.path.exists(p):
            for g in open(p).read().split():
                rows.append((g.strip(), "curated", name))

    # HGNC
    raw = _read_maybe_parts(f"{exp}/hgnc_complete_set.txt")
    if raw is not None:
        h = pd.read_csv(io.BytesIO(raw), sep="\t", low_memory=False)
        for r in h[["symbol", "locus_type", "gene_group"]].itertuples():
            if isinstance(r.locus_type, str):
                rows.append((r.symbol, "HGNC locus type", r.locus_type))
            if isinstance(r.gene_group, str):
                for grp in r.gene_group.split("|"):
                    rows.append((r.symbol, "HGNC gene group", grp.strip()))
        hg = h

    # UniProt
    raw = _read_maybe_parts(f"{exp}/uniprot_human_reviewed.tsv.gz")
    if raw is not None:
        up = pd.read_csv(io.BytesIO(gzip.decompress(raw)), sep="\t", low_memory=False)
        gcol = "Gene Names (primary)"
        for r in up.itertuples(index=False):
            d = r._asdict() if hasattr(r, "_asdict") else None
        up = up.rename(columns={gcol: "gene"})
        for _, r in up.iterrows():
            g = r["gene"]
            if not isinstance(g, str):
                continue
            g = g.split(";")[0].strip()
            if isinstance(r.get("Keywords"), str):
                for k in r["Keywords"].split(";"):
                    rows.append((g, "UniProt keyword", k.strip()))
            fam = r.get("Protein families")
            if isinstance(fam, str):
                # superfamily / family names, drop subfamily qualifiers after first comma
                for f in fam.split(";"):
                    f = f.strip().split(",")[0].strip()
                    if f:
                        rows.append((g, "UniProt family", f))
            pf = r.get("Pfam")
            if isinstance(pf, str):
                for a in pf.split(";"):
                    if a.strip():
                        rows.append((g, "Pfam domain family (UniProt xref)", a.strip()))
            loc = r.get("Subcellular location [CC]")
            if isinstance(loc, str):
                for t in re.findall(r"(?:LOCATION: |\. )([A-Z][A-Za-z ,\-]+?)(?: \{|;|\.|,)", loc):
                    t = t.strip()
                    if 2 < len(t) < 40 and not t.startswith(("Note", "Isoform")):
                        rows.append((g, "UniProt subcellular location", t))
            ec = r.get("EC number")
            if isinstance(ec, str):
                top = {e.strip().split(".")[0] for e in ec.split(";") if e.strip()}
                names = {"1": "EC1 oxidoreductase", "2": "EC2 transferase", "3": "EC3 hydrolase",
                         "4": "EC4 lyase", "5": "EC5 isomerase", "6": "EC6 ligase",
                         "7": "EC7 translocase"}
                for t in top:
                    if t in names:
                        rows.append((g, "UniProt EC class", names[t]))
                rows.append((g, "UniProt EC class", "Any EC (enzyme)"))

    # HPA
    raw = _read_maybe_parts(f"{exp}/proteinatlas.tsv.zip")
    if raw is not None:
        z = zipfile.ZipFile(io.BytesIO(raw))
        hpa = pd.read_csv(z.open(z.namelist()[0]), sep="\t", low_memory=False)
        for _, r in hpa.iterrows():
            g = r["Gene"]
            pc = r.get("Protein class")
            if isinstance(pc, str):
                for c in pc.split(","):
                    rows.append((g, "HPA protein class", c.strip()))
            loc = r.get("Subcellular main location")
            if isinstance(loc, str):
                for c in loc.split(","):
                    rows.append((g, "HPA main location", c.strip()))
    m = pd.DataFrame(rows, columns=["gene", "source", "cls"]).drop_duplicates()
    return m


# ----------------------------------------------------------------------------- tests
def logit_or(y, x, cov):
    X = sm.add_constant(pd.concat([x.rename("cls").astype(float), cov], axis=1))
    try:
        fit = sm.Logit(y.astype(float), X).fit(disp=0, maxiter=200)
        b, se = fit.params["cls"], fit.bse["cls"]
        return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se), fit.pvalues["cls"]
    except Exception:
        return (np.nan,) * 4


def test_classes(u, m):
    cov = u[CONFIG["COVARIATES"]].copy()
    cov = (cov - cov.mean()) / cov.std()
    y = u["candidate"]
    genes = u["gene"]
    res = []
    m = m[m["gene"].isin(set(genes))]
    for (src, cls), sub in m.groupby(["source", "cls"]):
        x = genes.isin(set(sub["gene"]))
        n = int(x.sum())
        a = int((x & y).sum())
        if n < CONFIG["MIN_CLASS_GENES"] or a < CONFIG["MIN_CAND_GENES"]:
            continue
        b = n - a
        c = int(y.sum()) - a
        d = len(y) - n - c
        orc, p = fisher_exact([[a, b], [c, d]])
        ora, lo, hi, pa = logit_or(y, x, cov)
        res.append(dict(source=src, cls=cls, n_genes=n, n_cand=a,
                        cand_frac=a / y.sum(), bg_frac=b / (~y).sum(),
                        odds_ratio=orc, p=p, adj_or=ora, adj_ci_lo=lo, adj_ci_hi=hi, adj_p=pa,
                        cand_genes=",".join(sorted(genes[x & y]))))
    r = pd.DataFrame(res)
    for col in ["p", "adj_p"]:
        r[col.replace("p", "fdr")] = np.nan
        for src, idx in r.groupby("source").groups.items():
            v = r.loc[idx, col].fillna(1)
            r.loc[idx, col.replace("p", "fdr")] = multipletests(v, method="fdr_bh")[1]
    return r.sort_values("adj_p")


def main():
    os.makedirs(CONFIG["OUT_DIR"], exist_ok=True)
    u = load_universe()
    m = memberships()
    print("membership rows by source:\n", m.groupby("source").gene.nunique())
    m.to_csv(f"{CONFIG['OUT_DIR']}/gene_class_membership.tsv.gz", sep="\t", index=False)
    r = test_classes(u, m)
    # sensitivity: strict candidates vs the same background (non-strict candidates dropped)
    us = u[~u.candidate | u.strict_candidate].copy()
    us["candidate"] = us["strict_candidate"]
    rs = test_classes(us.reset_index(drop=True), m)
    rs = rs[["source", "cls", "n_cand", "adj_or", "adj_ci_lo", "adj_ci_hi", "adj_p", "adj_fdr"]].add_prefix("strict_")
    r = r.merge(rs, left_on=["source", "cls"], right_on=["strict_source", "strict_cls"], how="left") \
         .drop(columns=["strict_source", "strict_cls"])
    r.to_csv(f"{CONFIG['OUT_DIR']}/gene_class_enrichment.tsv", sep="\t", index=False)
    u.to_csv(f"{CONFIG['OUT_DIR']}/gene_universe_with_covariates.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_colwidth", 60)
    print(r.drop(columns="cand_genes").head(40).to_string())
    return u, m, r


if __name__ == "__main__":
    main()
