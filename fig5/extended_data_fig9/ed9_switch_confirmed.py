"""
ed9_switch_confirmed.py
=======================
Annotated-isoform switches (nova05) restricted to those confirmed by reads that contain the diagnostic junction.

Confirmation: for each switch with a shared-site junction pair (retina-top junction vs organoid-top junction), the
organoid PSI of the retina-top junction is recomputed from spanning molecules (flightcollapse pooled junction table,
n_mols; all organoid libraries pooled); the switch is confirmed when adult retina PSI - spanning organoid PSI >=
SWITCH_DPSI (the nova05 internal-switch threshold) with >= MIN_COV molecules at the pair. Switches without a junction
pair cannot be tested.

Outputs (OUT):
  switches_spanning.tsv                          every identifiable switch (770) with category, spanning PSI, status
  genesets/genesets_B_known_switch_span_confirmed.tsv   nova07 MH test (all gene sets) of genes with a confirmed switch;
                                                 universe = nova07 B universe minus genes whose switch was not confirmed
                                                 or not testable; strata as nova07
  genesets/genesets_A_novel_organoid_biased.tsv, genesets_focus_and_celltype_programs.tsv   copied for draw_pathways
  fig5c_confirmed_switches.{pdf,png}             Fig. 5c redrawn with fig08.draw_pathways (blue = confirmed switches)
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
AN = Path(os.environ.get("ANALYSIS_DIR", ROOT / "organoid_vs_retina_all19"))
# ============================== CONFIG ======================================
CONFIG = {
    "RK_DIR": Path(os.environ.get("RK_DIR", AN / "results_known_isoforms")),
    "R4_DIR": Path(os.environ.get("R4_DIR", AN / "results")),
    "R7_DIR": Path(os.environ.get("R7_DIR", AN / "results_genesets")),
    "SCRIPTS": Path(os.environ.get("FIG5_SCRIPTS", Path(__file__).resolve().parents[1] / "scripts")),
    "SPAN": Path(os.environ.get("SPAN_JUNCTIONS", ROOT / "pooled/flightcollapse_063_dedup_no3p/organoids_pooled.junctions.tsv.gz")),
    "OUT": Path(os.environ.get("ED9_DATA", HERE / "data")),
    "FIG_DIR": Path(os.environ.get("FIG_DIR", HERE / "figures")),
    "MIN_COV": 20, "SWITCH_DPSI": 0.3, "MIN_RET_READS": 500,
}
# ============================================================================
import re
import shutil
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(CONFIG["SCRIPTS"]))
import nova07_genesets as n7  # noqa: E402

PAT = re.compile(r"(chr[^:]+):(\d+)-(\d+)\(([+-])\)")


def key(j):
    c, a, b, s = PAT.match(j).groups(); return (c, s, int(a) - 1, int(b))


def spanning_status(cfg):
    S = pd.read_csv(cfg["RK_DIR"] / "known_isoform_switches.tsv", sep="\t")
    S = S[S.identifiable_and_covered].copy()
    SP = pd.read_csv(cfg["SPAN"], sep="\t", usecols=["contig", "strand", "donor", "acceptor", "n_mols"])
    SP = pd.Series(SP.n_mols.to_numpy(float), index=pd.MultiIndex.from_arrays([SP.contig, SP.strand, SP.donor, SP.acceptor]))
    has = S.ret_top_junction.notna() & (S.ret_top_junction.astype(str) != "") & S.org_top_junction.notna()
    r = np.full(len(S), np.nan); o = np.full(len(S), np.nan)
    kr = [key(j) for j in S.ret_top_junction[has]]; ko = [key(j) for j in S.org_top_junction[has]]
    r[has.to_numpy()] = SP.reindex(pd.MultiIndex.from_tuples(kr)).fillna(0).to_numpy()
    o[has.to_numpy()] = SP.reindex(pd.MultiIndex.from_tuples(ko)).fillna(0).to_numpy()
    S["span_ret_junction"], S["span_org_junction"] = r, o
    cov = (r + o) >= cfg["MIN_COV"]
    S["psi_org_spanning"] = np.where(cov, r / np.maximum(r + o, 1), np.nan)
    S["span_status"] = np.select([~has.to_numpy(), ~cov, (S.pair_psi_ret - S.psi_org_spanning).to_numpy() >= cfg["SWITCH_DPSI"]],
                                 ["no_junction_pair", "low_coverage", "confirmed"], "not_confirmed")
    F = pd.read_csv(cfg["RK_DIR"] / "fetal/known_switches_fetal.tsv", sep="\t")[["gene_key", "fetal_side", "fetal_psi"]]
    return S.merge(F, on="gene_key", how="left")


def genesets(cfg, S):
    g5 = pd.read_csv(cfg["RK_DIR"] / "known_isoform_gene_summary.tsv.gz", sep="\t")
    gs4 = pd.read_csv(cfg["R4_DIR"] / "retina_gene_status.tsv", sep="\t")
    sym2key = dict(zip(g5.gene, g5.gene_key)); sym2key.update(dict(zip(gs4.gene, gs4.gene_key)))
    key2sym = {v: k for k, v in sym2key.items()}
    sets = n7.read_gmt(n7.CONFIG["GMT"])
    sets["HPO_RETINAL_DYSTROPHY_OR_PIGMENTARY_RETINOPATHY"] = ("HPO", {sym2key[s] for s in n7.ird_symbols(n7.CONFIG) if s in sym2key})
    main = S[S.category != "3prime_bias_risk"]
    conf = set(main.gene_key[main.span_status == "confirmed"])
    drop = set(main.gene_key) - conf
    U = g5[g5.identifiable & (g5.ret_reads >= cfg["MIN_RET_READS"]) & ~g5.gene_key.isin(drop)].copy()
    U["flag"] = U.gene_key.isin(conf).astype(int)
    E = n7.mh(U.gene_key.tolist(), U.flag.to_numpy(), n7.strata(U.n_chains, U.ret_reads), sets, n7.CONFIG)
    E["flagged_genes"] = [";".join(sorted(key2sym.get(x, x) for x in v.split(";") if x)) for v in E.flagged_genes]
    return E, dict(universe=int(len(U)), flagged=int(U.flag.sum()))


def main(cfg=CONFIG):
    out = cfg["OUT"]; gdir = out / "genesets"; gdir.mkdir(parents=True, exist_ok=True)
    S = spanning_status(cfg); S.to_csv(out / "switches_spanning.tsv", sep="\t", index=False)
    print(pd.crosstab(S.category, S.span_status, margins=True))
    E, meta = genesets(cfg, S)
    E.to_csv(gdir / "genesets_B_known_switch_span_confirmed.tsv", sep="\t", index=False)
    print(meta)
    for f in ["genesets_A_novel_organoid_biased.tsv", "genesets_focus_and_celltype_programs.tsv"]:
        shutil.copyfile(cfg["R7_DIR"] / f, gdir / f)
    # Fig. 5c with fig08's drawing code
    import fig08_isoform_fidelity as f8
    import matplotlib.pyplot as plt
    c8 = dict(f8.CONFIG); c8["R7_DIR"] = gdir; c8["FIG_DIR"] = cfg["FIG_DIR"]
    c8["PATHWAY_ANALYSES"] = {"novel": "A_novel_organoid_biased", "known": "B_known_switch_span_confirmed"}
    f8.style(c8)
    W, H = 7.2, 3.3
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([2.55 / W, 1 - (0.25 + 2.45) / H, 2.25 / W, 2.45 / H])
    f8.draw_pathways(fig, ax, c8)
    fig.text(0.0, 1 - 0.0 / H, "c", fontweight="bold", fontsize=c8["SIZES"][0] + 1, va="top")
    fig.text(0.18 / W, 1, "Gene groups carrying organoid-enriched isoforms", fontweight="bold", fontsize=c8["SIZES"][0], va="top")
    cfg["FIG_DIR"].mkdir(parents=True, exist_ok=True)
    for fmt in ["pdf", "png"]:
        fig.savefig(cfg["FIG_DIR"] / f"fig5c_confirmed_switches.{fmt}")
    shutil.move(cfg["FIG_DIR"] / "pathway_panel_values.tsv", out / "fig5c_confirmed_switches_values.tsv")
    V = pd.read_csv(out / "fig5c_confirmed_switches_values.tsv", sep="\t")
    print(V[V.analysis == "known"][["label", "n_genes", "n_flagged", "expected", "mh_odds_ratio", "q_enriched", "q_depleted"]].round(3).to_string())


if __name__ == "__main__":
    main()
