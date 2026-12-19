"""
nova_names.py
=============
Readable names for the novel splice chains: <GENE>_<NIC|NNC><rank>, rank = order by atlas UMIs within the gene and
category (GNB1_NIC1 is the most expressed NIC chain of GNB1). Genes without a symbol use the Ensembl id; chains on
unannotated loci use novelGene_<chrom>_<start>. Chain ids (SC_...) stay the primary key; this is a lookup table.

Output: RES_DIR/chain_names.tsv  (chain_id, chain_name, gene, category, umi)
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
from pathlib import Path

ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
# ============================== CONFIG ======================================
CONFIG = {
    "OUT_DIR": Path(os.environ.get("OUT_DIR", ROOT / "novel_isoforms_all19")),          # reads novel_chains.tsv
    "RES_DIR": Path(os.environ.get("RES_DIR", ROOT / "organoid_vs_retina_all19/results")),
    "CATEGORY": {"novel_in_catalog": "NIC", "novel_not_in_catalog": "NNC"},
}
# ============================================================================
import re

import pandas as pd


def gene_label(gene, gene_key):
    g = str(gene) if isinstance(gene, str) and gene else str(gene_key)
    m = re.match(r"novelGene:(chr[^:]+):(\d+)-\d+", g) or re.match(r"novelGene:(chr[^:]+):(\d+)-\d+", str(gene_key))
    if m:
        return f"novelGene_{m.group(1)}_{m.group(2)}"
    return g


def build_names(nv, cfg=CONFIG):
    nv = nv.copy()
    nv["category"] = nv.structural_category.map(cfg["CATEGORY"]).fillna("NOV")
    nv["gene"] = [gene_label(g, k) for g, k in zip(nv.associated_gene, nv.gene_key)]
    nv = nv.sort_values(["gene_key", "category", "umi", "chain_id"], ascending=[True, True, False, True])
    nv["rank"] = nv.groupby(["gene_key", "category"]).cumcount() + 1
    nv["chain_name"] = nv.gene + "_" + nv.category + nv["rank"].astype(str)
    # two loci with the same symbol (rare): keep names unique
    dup = nv.chain_name.duplicated(keep=False)
    nv.loc[dup, "chain_name"] = nv.loc[dup, "chain_name"] + "." + nv.loc[dup, "gene_key"].astype(str).str[-4:]
    return nv[["chain_id", "chain_name", "gene", "category", "umi"]]


def main(cfg=CONFIG):
    out = cfg["OUT_DIR"]
    nv = pd.read_csv(out / "novel_chains.tsv", sep="\t", low_memory=False,
                     usecols=["chain_id", "associated_gene", "gene_key", "structural_category", "umi"])
    names = build_names(nv, cfg)
    assert names.chain_name.is_unique
    res = cfg["RES_DIR"]; res.mkdir(parents=True, exist_ok=True)
    names.to_csv(res / "chain_names.tsv", sep="\t", index=False)
    print(f"{len(names):,} chain names -> {res / 'chain_names.tsv'}")
    return names


if __name__ == "__main__":
    main()
