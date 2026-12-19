"""
nova10_fetal.py
===============
Step 10 (all19 organoid vs adult retina): is organoid-enriched splicing a retained FETAL program or organoid-specific?

Fetal retina: Hoshino et al. 2017 (GSE104827), recount3 SRP119766, 13 whole-retina libraries D52-D136
(stranded TruSeq, 2 x 125 bp). PSI of each junction = reads of the junction / reads of all junctions sharing its first or
last intron base (all fetal junctions, exact coordinates), pooled over libraries (all, early D52-D80, late D94-D136).

  1. nova04 novel key junctions: fetal PSI by nova04 class. Organoid-biased / early-only junctions are called
     "fetal-shared" (pooled fetal PSI >= FETAL_USED and closer to organoid than to adult retina), "organoid-only"
     (fetal PSI <= ORG_ONLY), else "intermediate"; NaN when < MIN_DEN fetal reads at the site.
  2. Gene groups: for the nova07 novel-isoform gene sets, the flagged genes split into fetal-shared vs organoid-only.
  3. Annotated-isoform switches (nova05): fetal PSI of the junction specific to the retina-dominant isoform, and whether
     fetal retina sides with organoids (developmental switch) or adult retina.
Outputs (RES_DIR/fetal): novel_key_junctions_fetal_psi.tsv.gz, fetal_class_summary.tsv, fetal_genesets.tsv,
known_switches_fetal.tsv, fetal_summary.json, fig_fetal_classes.pdf
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import splicing_correlation_maps as sc   # noqa: E402

# ============================== CONFIG ======================================
CONFIG = dict(sc.CONFIG)
CONFIG.update({
    "FETAL_PROJECT": "SRP119766", "FETAL_REGIONS": ["whole retina"], "EARLY_MAX_DAY": 80,
    "FETAL_DIR": Path(os.environ.get("FETAL_DIR", sc.CONFIG["RES_DIR"] / "fetal")),
    "R4_DIR": Path(os.environ.get("R4_DIR", sc.CONFIG["RES_DIR"].parent / "results")),
    "R7_DIR": Path(os.environ.get("R7_DIR", sc.CONFIG["RES_DIR"].parent / "results_genesets")),
    "MIN_DEN": 20, "FETAL_USED": 0.1, "ORG_ONLY": 0.02,
    "GENESETS": ["GOBP_CELL_JUNCTION_ORGANIZATION", "GOBP_FOCAL_ADHESION_ASSEMBLY", "GOBP_REGULATION_OF_CELL_SUBSTRATE_ADHESION",
                 "GOCC_SYNAPSE", "GOBP_SYNAPSE_ASSEMBLY", "REACTOME_EPH_EPHRIN_SIGNALING",
                 "GOBP_TRANSMEMBRANE_RECEPTOR_PROTEIN_TYROSINE_KINASE_SIGNALING_PATHWAY", "REACTOME_NERVOUS_SYSTEM_DEVELOPMENT",
                 "GOCC_MICROTUBULE", "GOBP_PHOTOTRANSDUCTION", "HPO_RETINAL_DYSTROPHY_OR_PIGMENTARY_RETINOPATHY"],
    "CLASSES": ["retina_supported", "partly_supported", "reduced", "organoid_biased", "early_only"],
    "SIZES": (8, 7, 6.5),
})
# ============================================================================

import re                               # noqa: E402
import numpy as np                      # noqa: E402
import pandas as pd                     # noqa: E402
from scipy.stats import fisher_exact    # noqa: E402
import matplotlib                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt         # noqa: E402


def jparse(s):
    m = re.match(r"(chr[^:]+):(\d+)-(\d+)\(([+-])\)", str(s))
    return (m.group(1), m.group(4), int(m.group(2)), int(m.group(3))) if m else None


def fetal_junctions(cfg):
    """per-junction read counts pooled over fetal libraries: all, early, late"""
    stem = cfg["RECOUNT_DIR"]; p = cfg["FETAL_PROJECT"]
    ids = pd.read_csv(stem / f"sra.junctions.{p}.ALL.ID.gz", sep="\t").rail_id.tolist()
    md = pd.read_csv(stem / f"sra.sra.{p}.MD.gz", sep="\t", usecols=["rail_id", "external_id", "sample_attributes", "sample_title"])
    md["col"] = md.rail_id.map({r: i + 1 for i, r in enumerate(ids)})
    md["region"] = md.sample_attributes.str.extract(r"region;;([^|]+)")[0].str.strip()
    md["day"] = md.sample_title.str.extract(r"D(\d+)")[0].astype(int)
    md = md[md.region.isin(cfg["FETAL_REGIONS"])]
    early = set(md[md.day <= cfg["EARLY_MAX_DAY"]].col); cols = set(md.col)
    rr = pd.read_csv(stem / f"sra.junctions.{p}.ALL.RR.gz", sep="\t", usecols=[0, 1, 2, 4], low_memory=False)
    rr.columns = ["chrom", "a", "b", "strand"]
    mm = pd.read_csv(stem / f"sra.junctions.{p}.ALL.MM.gz", sep=r"\s+", comment="%", header=None, names=["r", "c", "v"]).iloc[1:]
    mm = mm[mm.c.isin(cols)]; mm["early"] = mm.c.isin(early)
    tot = mm.groupby("r").v.sum(); ear = mm[mm.early].groupby("r").v.sum()
    J = rr.copy(); J["all"] = tot.reindex(np.arange(1, len(rr) + 1)).fillna(0).to_numpy()
    J["early"] = ear.reindex(np.arange(1, len(rr) + 1)).fillna(0).to_numpy(); J["late"] = J["all"] - J["early"]
    return J[J["all"] > 0], md


def site_psi(J, keys, col):
    don = J.groupby(["chrom", "strand", "a"])[col].sum(); acc = J.groupby(["chrom", "strand", "b"])[col].sum()
    ex = J.groupby(["chrom", "strand", "a", "b"])[col].sum()
    out = []
    for k in keys:
        if k is None:
            out.append((np.nan, np.nan)); continue
        c, s, a, b = k; n = ex.get((c, s, a, b), 0.0); d = don.get((c, s, a), 0.0) + acc.get((c, s, b), 0.0) - n
        out.append((n, d))
    return np.array(out, dtype=float)


def main(cfg=CONFIG):
    out = cfg["FETAL_DIR"]; out.mkdir(parents=True, exist_ok=True)
    J, md = fetal_junctions(cfg)
    CS = pd.read_csv(cfg["R4_DIR"] / "retina_chain_status.tsv.gz", sep="\t", low_memory=False)
    K = CS[CS.key_junction.notna() & CS.confidence.isin(["high", "medium"])].drop_duplicates("key_junction").copy()
    keys = [jparse(x) for x in K.key_junction]
    for col in ["all", "early", "late"]:
        nd = site_psi(J, keys, col)
        K[f"fetal_{col}_reads"] = nd[:, 0]; K[f"fetal_{col}_den"] = nd[:, 1]
        K[f"fetal_{col}_psi"] = np.where(nd[:, 1] >= cfg["MIN_DEN"], nd[:, 0] / np.maximum(nd[:, 1], 1e-9), np.nan)
    org = K.psi_org_adult.fillna(K.psi_org_early)
    f = K.fetal_all_psi
    K["fetal_call"] = np.select(
        [f.isna(), (f >= cfg["FETAL_USED"]) & ((f - org).abs() < (f - K.psi_ret).abs()), f <= cfg["ORG_ONLY"]],
        ["no_fetal_coverage", "fetal_shared", "organoid_only"], "intermediate")
    keep_cols = ["associated_gene", "chain_name", "key_junction", "retina_chain_class", "primary_event", "psi_org_early",
                 "psi_org_adult", "psi_ret", "fetal_all_psi", "fetal_early_psi", "fetal_late_psi", "fetal_all_den", "fetal_call", "umi"]
    K[keep_cols].to_csv(out / "novel_key_junctions_fetal_psi.tsv.gz", sep="\t", index=False)
    rows = []
    for cl in cfg["CLASSES"]:
        q = K[K.retina_chain_class == cl]; cov = q[q.fetal_call != "no_fetal_coverage"]
        rows.append(dict(cls=cl, junctions=len(q), covered=len(cov),
                         fetal_psi_gt_0_1=float((cov.fetal_all_psi > cfg["FETAL_USED"]).mean()),
                         fetal_shared=int((cov.fetal_call == "fetal_shared").sum()),
                         organoid_only=int((cov.fetal_call == "organoid_only").sum()),
                         intermediate=int((cov.fetal_call == "intermediate").sum()),
                         median_fetal_early=float(cov.fetal_early_psi.median()), median_fetal_late=float(cov.fetal_late_psi.median())))
    TAB = pd.DataFrame(rows); TAB.round(3).to_csv(out / "fetal_class_summary.tsv", sep="\t", index=False)
    # gene groups: genes with organoid-biased junctions, split by fetal call (gene = fetal_shared if any junction is)
    ob = K[K.retina_chain_class.isin(["organoid_biased"])]
    gcall = ob.groupby("associated_gene").fetal_call.agg(
        lambda v: "fetal_shared" if (v == "fetal_shared").any() else ("organoid_only" if (v == "organoid_only").any() else "other"))
    A = pd.read_csv(cfg["R7_DIR"] / "genesets_A_novel_organoid_biased.tsv", sep="\t")
    Fo = pd.read_csv(cfg["R7_DIR"] / "genesets_focus_and_celltype_programs.tsv", sep="\t")
    A = pd.concat([A, Fo[Fo.analysis == "A_novel_organoid_biased"]]).drop_duplicates("gene_set").set_index("gene_set")
    allflag = set(gcall.index)
    nf, no = int((gcall == "fetal_shared").sum()), int((gcall == "organoid_only").sum())
    U = 3107                                          # nova07 universe (genes with >= 1 testable novel junction)
    grows = []
    for gs in cfg["GENESETS"]:
        if gs not in A.index:
            continue
        r = A.loc[gs]; fg = set(str(r.flagged_genes).split(";")) & allflag; n = int(r.n_genes)
        for lab, sub, N in [("fetal_shared", "fetal_shared", nf), ("organoid_only", "organoid_only", no)]:
            a = sum(gcall.get(g) == sub for g in fg)
            orr, p = fisher_exact([[a, n - a], [N - a, U - N - (n - a)]], alternative="greater")
            grows.append(dict(gene_set=gs, subset=lab, n_genes=n, flagged=a, expected=n * N / U, odds_ratio=orr, p=p,
                              genes=";".join(sorted(g for g in fg if gcall.get(g) == sub))))
    GS = pd.DataFrame(grows); GS.round(5).to_csv(out / "fetal_genesets.tsv", sep="\t", index=False)
    # annotated-isoform switches
    SW = pd.read_csv(cfg["RES_DIR"] / "known_isoform_switches.tsv", sep="\t")
    S = SW[SW.identifiable_and_covered & SW.ret_top_junction.notna()].copy()
    nd = site_psi(J, [jparse(x) for x in S.ret_top_junction], "all")
    S["fetal_den"] = nd[:, 1]; S["fetal_psi"] = np.where(nd[:, 1] >= cfg["MIN_DEN"], nd[:, 0] / np.maximum(nd[:, 1], 1e-9), np.nan)
    S["fetal_side"] = np.select([S.fetal_psi.isna(), (S.fetal_psi - S.pair_psi_org).abs() < (S.fetal_psi - S.pair_psi_ret).abs()],
                                ["no_fetal_coverage", "organoid_like (developmental)"], "adult_like")
    S.to_csv(out / "known_switches_fetal.tsv", sep="\t", index=False)
    stats = dict(fetal_libraries=len(md), days=sorted(md.day.tolist()),
                 organoid_biased_genes_fetal_shared=nf, organoid_biased_genes_organoid_only=no,
                 switches_by_fetal_side=S.groupby(["category", "fetal_side"]).size().rename("n").reset_index().to_dict("records"))
    pd.Series(stats).to_json(out / "fetal_summary.json", indent=1)
    fig = draw(cfg, TAB, GS)
    return K, TAB, GS, S, stats, fig


def draw(cfg, TAB, GS):
    b, m, s_ = cfg["SIZES"]
    plt.rcParams.update({"font.size": b, "axes.titlesize": b, "axes.labelsize": b, "legend.fontsize": m, "xtick.labelsize": s_,
                         "ytick.labelsize": s_, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                         "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight",
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    fig = plt.figure(figsize=(7.2, 3.0))
    ax = fig.add_axes([0.07, 0.25, 0.33, 0.6])
    labs = {"retina_supported": "retina-supported", "partly_supported": "partly supported", "reduced": "reduced",
            "organoid_biased": "organoid-biased", "early_only": "early-only"}
    x = np.arange(len(TAB)); cov = TAB.covered.replace(0, np.nan)
    ax.bar(x, TAB.fetal_shared / cov * 100, color="#5B6E1E", width=0.6, label="used in fetal retina, organoid-like")
    ax.bar(x, TAB.intermediate / cov * 100, bottom=TAB.fetal_shared / cov * 100, color="#C9D59C", width=0.6, label="intermediate")
    ax.bar(x, TAB.organoid_only / cov * 100, bottom=(TAB.fetal_shared + TAB.intermediate) / cov * 100, color="#E08A2E",
           width=0.6, label="absent in fetal retina")
    ax.set_xticks(x); ax.set_xticklabels([labs[c] for c in TAB.cls], rotation=30, ha="right")
    ax.set_ylabel("Novel junctions, %"); ax.set_ylim(0, 100)
    ax.set_title("Novel junctions in fetal retina (D52–136)")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.42), ncol=1, handletextpad=0.3, borderaxespad=0)
    fig.text(0.0, 0.95, "a", fontweight="bold", fontsize=b + 1)
    ax2 = fig.add_axes([0.66, 0.2, 0.3, 0.68])
    lab2 = {"GOBP_CELL_JUNCTION_ORGANIZATION": "Cell junction organization", "GOBP_FOCAL_ADHESION_ASSEMBLY": "Focal adhesion assembly",
            "GOBP_REGULATION_OF_CELL_SUBSTRATE_ADHESION": "Cell–substrate adhesion", "GOCC_SYNAPSE": "Synapse",
            "GOBP_SYNAPSE_ASSEMBLY": "Synapse assembly", "REACTOME_EPH_EPHRIN_SIGNALING": "EPH–ephrin signalling",
            "GOBP_TRANSMEMBRANE_RECEPTOR_PROTEIN_TYROSINE_KINASE_SIGNALING_PATHWAY": "RTK signalling",
            "REACTOME_NERVOUS_SYSTEM_DEVELOPMENT": "Nervous system development", "GOCC_MICROTUBULE": "Microtubule",
            "GOBP_PHOTOTRANSDUCTION": "Phototransduction", "HPO_RETINAL_DYSTROPHY_OR_PIGMENTARY_RETINOPATHY": "Retinal dystrophy (HPO)"}
    sets = list(dict.fromkeys(GS.gene_set)); y = np.arange(len(sets))
    for sub, col, off in [("fetal_shared", "#5B6E1E", -0.17), ("organoid_only", "#E08A2E", 0.17)]:
        q = GS[GS.subset == sub].set_index("gene_set").reindex(sets)
        orr = q.odds_ratio.clip(0.12, 30).fillna(0.12)
        sig = q.p < 0.05
        ax2.scatter(orr, y + off, s=16, fc=np.where(sig, col, "white"), ec=col, lw=0.8, zorder=3)
    ax2.axvline(1, color="0.6", lw=0.6); ax2.set_xscale("log"); ax2.set_xlim(0.1, 40)
    ax2.set_xticks([0.25, 1, 4, 16]); ax2.set_xticklabels(["0.25", "1", "4", "16"]); ax2.minorticks_off()
    ax2.set_yticks(y); ax2.set_yticklabels([lab2.get(s, s) for s in sets]); ax2.set_ylim(len(sets) - 0.5, -0.5)
    ax2.tick_params(axis="y", length=0); ax2.set_xlabel("Odds ratio (filled: p < 0.05)")
    ax2.set_title("Genes with organoid-biased junctions")
    from matplotlib.lines import Line2D
    ax2.legend(handles=[Line2D([], [], marker="o", ls="", mfc=c, mec=c, ms=4, label=l) for c, l in
                        [("#5B6E1E", "junction used in fetal retina"), ("#E08A2E", "junction absent in fetal retina")]],
               loc="upper left", bbox_to_anchor=(-0.9, -0.2), ncol=1, handletextpad=0.2, borderaxespad=0)
    fig.text(0.42, 0.95, "b", fontweight="bold", fontsize=b + 1)
    for fmt in ["pdf"]:
        fig.savefig(cfg["FETAL_DIR"] / f"fig_fetal_classes.{fmt}")
    return fig


if __name__ == "__main__":
    main()
