"""Per-group annotation of the hybrid splice-chain features (one row per chain id).

    python build_isoform_annotation.py

Chains (SC_<gene>_<hash>) are splice-chain units: every catalogue model with the same intron chain
(GENCODE v49 and FlightCollapse) is one feature, ends ignored. A chain is named after the GENCODE
transcript it contains or derives from (transcript_name from GENCODE v49, e.g. FDX2-203); chains
without a GENCODE member are named <gene> <FlightCollapse tag> (near <closest GENCODE name>).
Writes ANNOT_DIR/<group>_isoform_annotation.tsv.gz with the columns lr_isoform_timecourse.py reads.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import gzip
import os
import re

import numpy as np
import pandas as pd

# =============================================================================
# CONFIG
# =============================================================================
FC = f"{_FLIGHTSEQ_DATA}/flightcollapse_dev"
PREFIX = "organoids_pooled_3endfilt_stagefilt"
GROUPS = {
    "std13": f"{FC}/organoid_pooled_std13_063/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial_refined3p_v2",
    "std19": f"{FC}/organoid_pooled_all19_063/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial",
    "std11": f"{FC}/organoid_pooled_tc11_063/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial",
}
# representative transcript per chain: the notebook's display-name tables where they exist,
# otherwise the catalogue's chain_metadata.tsv (same column)
REPRESENTATIVE = {
    "std13": f"{FC}/organoid_shared_063/fc_atlas_pipeline/hybrid_chain_std13_vs_all19_comparison/19a9f8e5b8/tables/std13_chain_display_names.tsv.gz",
    "std19": f"{FC}/organoid_shared_063/fc_atlas_pipeline/hybrid_chain_std13_vs_all19_comparison/19a9f8e5b8/tables/all19_chain_display_names.tsv.gz",
    "std11": f"{GROUPS['std11']}/catalogue/{PREFIX}_joint_splice_chains_chain_metadata.tsv",
}
GENCODE_GTF = f"{_FLIGHTSEQ_DATA}/oranoids_matrices/gencode.v49.tx_exon_cds.gtf.gz"
ANNOT_DIR = f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled/annotation"
# =============================================================================

ENST = re.compile(r"(ENST\d+)")


def gencode_table(path):
    rows = []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            f = l.split("\t", 9)
            if f[2] != "transcript":
                continue
            a = f[8]
            g = lambda k: (re.search(k + r' "([^"]+)"', a) or [None, ""])[1]
            rows.append(dict(enst=g("transcript_id").split(".")[0], gencode_name=g("transcript_name"),
                             gencode_type=g("transcript_type"), mane='"MANE_Select"' in a,
                             canonical='"Ensembl_canonical"' in a))
    return pd.DataFrame(rows).drop_duplicates("enst").set_index("enst")


def annotate(group, gc):
    meta = pd.read_csv(f"{GROUPS[group]}/matrix/{PREFIX}_splice_chains_fsm_ism_partial_joint_isoform_metadata.txt",
                       sep="\t", low_memory=False).set_index("transcript_id")
    rp = REPRESENTATIVE[group]
    rep = pd.read_csv(rp, sep="\t", low_memory=False)
    rep = rep.rename(columns={rep.columns[0]: "chain_id"}).set_index("chain_id")["representative_transcript_id"]
    rep = rep.reindex(meta.index).fillna("").astype(str)
    enst = rep.str.extract(ENST)[0]
    assoc = meta["associated_transcript"].fillna("").astype(str).str.extract(ENST)[0]
    enst = enst.fillna(assoc)
    tag = rep.str.split("|").str[1].fillna("")
    g = gc.reindex(enst.fillna("").values)
    gene = meta["associated_gene"].fillna("").astype(str)
    base = pd.Series(g["gencode_name"].values, index=meta.index).fillna("")
    src = meta["source"].astype(str)
    novel = src.eq("flightcollapse").values
    name = np.where(base.eq(""), gene + " " + rep.str.replace(r"^flightcollapse:", "", regex=True),
                    np.where(novel, gene + " " + tag.where(tag.ne(""), "novel") + " (near " + base + ")", base))
    ttype = np.where(novel, "novel_" + meta["structural_category"].astype(str),
                     pd.Series(g["gencode_type"].values, index=meta.index).fillna(meta["transcript_type"]).astype(str))
    out = pd.DataFrame(dict(
        transcript_id=meta.index, transcript_name=name, associated_gene=gene.values,
        gene_id=meta["gene_id"].values, transcript_type=ttype, length=meta["length"].values,
        exons=meta["exons"].values,
        mane_select=np.where(novel, 0, g["mane"].fillna(False).astype(int).values),
        ensembl_canonical=np.where(novel, 0, g["canonical"].fillna(False).astype(int).values),
        basic=meta["basic"].values, tsl=meta["tsl"].values,
        source=src.values, structural_category=meta["structural_category"].values,
        representative=rep.values, gencode_enst=enst.values, gencode_name=base.values))
    # names must be unique within a gene for plots and tables
    dup = out.duplicated("transcript_name", keep=False)
    out.loc[dup, "transcript_name"] = out.loc[dup, "transcript_name"] + " [" + out.loc[dup, "transcript_id"].str[-6:] + "]"
    return out


def main():
    os.makedirs(ANNOT_DIR, exist_ok=True)
    gc = gencode_table(GENCODE_GTF)
    print(f"GENCODE v49: {len(gc)} transcripts")
    for group in GROUPS:
        a = annotate(group, gc)
        p = os.path.join(ANNOT_DIR, f"{group}_isoform_annotation.tsv.gz")
        a.to_csv(p, sep="\t", index=False, compression="gzip")
        print(f"{group}: {len(a)} chains, {a.source.value_counts().to_dict()}, "
              f"{(a.gencode_name != '').mean():.0%} with a GENCODE name -> {p}")


if __name__ == "__main__":
    main()
