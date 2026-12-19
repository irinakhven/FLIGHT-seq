#!/usr/bin/env python3
"""make_figures.py - vector (PDF, Illustrator-editable text) + PNG previews."""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CONFIG = {
    "GENE_CLASSES": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/gene_class_enrichment.tsv",
    "PAIR_ENR": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/pair_consequence_enrichment.tsv",
    "PAIRS": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/isoform_pairs.tsv.gz",
    "UPAIRS": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/unique_pairs_with_flags.tsv.gz",
    "OUT": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/figures",
    "REPLICATION": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/pair_replication.tsv",
    "UNIVERSE_COV": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/gene_universe_with_covariates.tsv",
}
C_CAND, C_BG, C_INC, C_SKIP = "#257de0", "#9c9c9c", "#257de0", "#f47230"
TXT, TXT2 = "#191919", "#666666"
C_STRICT = "#f47230"
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 8,
                     "axes.edgecolor": "#bdbdbd", "axes.labelcolor": TXT, "xtick.color": TXT2,
                     "ytick.color": TXT, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})
NEURONAL = ["Precursors", "Rod_photoreceptors", "Cone_photoreceptors", "Bipolar_cells",
            "Horizontal_cells", "Amacrine_cells", "Retinal_ganglion_cells"]
NON_NEURONAL = ["Progenitors", "Cycling_cells", "Glia", "Muller_glia", "RPE_cells"]


def save(fig, name):
    os.makedirs(CONFIG["OUT"], exist_ok=True)
    fig.savefig(f"{CONFIG['OUT']}/{name}.pdf", bbox_inches="tight")
    fig.savefig(f"{CONFIG['OUT']}/{name}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def forest(ax, d, label_col, title, strict=True, fdr_col="adj_fdr", strict_fdr_col="strict_adj_fdr"):
    """all-candidate adjusted OR (blue/grey circles) and strict-candidate OR (orange diamonds)"""
    y = np.arange(len(d))[::-1]
    for yi, (_, r) in zip(y, d.iterrows()):
        s1 = r[fdr_col] < 0.1
        ax.plot([r.adj_lo, r.adj_hi], [yi + 0.14, yi + 0.14], color=C_CAND if s1 else C_BG, lw=1.4,
                solid_capstyle="round")
        ax.plot(r.adj_or, yi + 0.14, "o", ms=4.5, color=C_CAND if s1 else C_BG, mec="white", mew=0.7)
        if strict and pd.notna(r.get("strict_adj_or")):
            s2 = r[strict_fdr_col] < 0.1
            ax.plot([r.strict_adj_lo, r.strict_adj_hi], [yi - 0.14, yi - 0.14],
                    color=C_STRICT if s2 else "#d9b9a3", lw=1.4, solid_capstyle="round")
            ax.plot(r.strict_adj_or, yi - 0.14, "D", ms=3.8, color=C_STRICT if s2 else "#d9b9a3",
                    mec="white", mew=0.6)
        lab = f"{int(r.n_cand)}/{int(r.n_genes)}" if "n_genes" in r else ""
        if lab:
            ax.text(1.02, yi, lab, transform=ax.get_yaxis_transform(), va="center", fontsize=6.5, color=TXT2)
    ax.axvline(1, color="#bdbdbd", lw=0.8, ls="--")
    ax.set_xscale("log")
    ax.set_yticks(y)
    ax.set_yticklabels(d[label_col], fontsize=7)
    ax.set_title(title, loc="left", fontsize=9, color=TXT)


def fig_gene_classes():
    r = pd.read_csv(CONFIG["GENE_CLASSES"], sep="\t")
    r = r.rename(columns={"adj_ci_lo": "adj_lo", "adj_ci_hi": "adj_hi",
                          "strict_adj_ci_lo": "strict_adj_lo", "strict_adj_ci_hi": "strict_adj_hi"})
    show = [
        ("UniProt subcellular location", "Golgi apparatus", "Golgi apparatus (location)"),
        ("UniProt keyword", "Protein transport", "Protein transport"),
        ("UniProt keyword", "ER-Golgi transport", "ER-Golgi transport"),
        ("UniProt subcellular location", "Endoplasmic reticulum membrane", "ER membrane (location)"),
        ("UniProt keyword", "Chromatin regulator", "Chromatin regulator"),
        ("UniProt keyword", "Spliceosome", "Spliceosome"),
        ("UniProt keyword", "mRNA processing", "mRNA processing"),
        ("UniProt keyword", "RNA-binding", "RNA-binding"),
        ("UniProt keyword", "Ribonucleoprotein", "Ribonucleoprotein"),
        ("HPA protein class", "Ribosomal proteins", "Ribosomal proteins (HPA)"),
        ("HGNC gene group", "Mitochondrial ribosomal proteins", "Mito ribosomal proteins"),
        ("HGNC gene group", "DNAJ (HSP40) heat shock proteins", "DNAJ/HSP40 chaperones"),
        ("curated", "Core essential, CRISPR (Hart 2017)", "Core essential (CRISPR)"),
        ("HPA protein class", "Enzymes", "Enzymes (HPA)"),
        ("UniProt EC class", "Any EC (enzyme)", "Any EC number"),
        ("curated", "Protein kinase (UniProt pkinfam)", "Protein kinases"),
        ("HPA protein class", "Transcription factors", "Transcription factors (HPA)"),
        ("HPA protein class", "Transporters", "Transporters (HPA)"),
        ("UniProt keyword", "Glycoprotein", "Glycoprotein"),
        ("UniProt keyword", "Signal", "Signal peptide"),
        ("UniProt keyword", "Secreted", "Secreted"),
    ]
    rows = []
    for src, c, lab in show:
        x = r[(r.source == src) & (r.cls == c)]
        if len(x):
            x = x.iloc[0].copy()
            x["label"] = lab
            rows.append(x)
    d = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(4.8, 5.8))
    ax.set_xlim(0.05, 40)
    forest(ax, d, "label", "Gene classes: isoform-specific vs other marker genes")
    ax.set_xlabel("adjusted odds ratio (95% CI), log scale")
    ax.text(1.02, 1.0, "cand/\nclass", transform=ax.transAxes, fontsize=6.5, color=TXT2, va="bottom")
    from matplotlib.lines import Line2D
    u = pd.read_csv(CONFIG["UNIVERSE_COV"], sep="\t")
    n_all, n_strict = int(u.candidate.sum()), int(u.strict_candidate.sum())
    h = [Line2D([], [], marker="o", color=C_CAND, ls="", ms=4.5, label=f"all candidates ({n_all} genes)"),
         Line2D([], [], marker="D", color=C_STRICT, ls="", ms=3.8, label=f"strict candidates ({n_strict} genes)")]
    ax.legend(handles=h, frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(0, -0.09), ncol=2)
    ax.text(0.0, -0.17, "Filled colour: FDR < 0.1 within source; pale: n.s.; strict OR missing when < 3 genes.\n"
            "Adjusted for # QC isoforms, gene UMIs, tested isoforms/events, detection, abundance, # GENCODE tx.",
            transform=ax.transAxes, fontsize=5.8, color=TXT2, va="top")
    save(fig, "figA_gene_classes_forest")


def fig_pair_consequences():
    R = pd.read_csv(CONFIG["PAIR_ENR"], sep="\t")
    a = R[R.stratum == "all"].copy()
    order = ["microexon (<=30 nt)", "cassette exon", "alt 5'/3' splice site", "intron retention",
             "alt TSS / first exon", "alt last exon / polyA", "ends_only (same intron chain)",
             "protein identical (UTR-only)", "protein: internal in-frame indel",
             "protein: internal substitution/major", "protein: N-terminal change",
             "protein: C-terminal change", "coding vs non-coding",
             "Pfam domain gained or lost", "Pfam domain lost", "Pfam domain gained", "changed residues inside a Pfam domain",
             "UniProt domain changed", "TM helix changed", "signal peptide changed",
             "terminal targeting motif changed", "UniProt disordered region changed",
             "3'UTR longer by >500 nt", "3'UTR shorter by >500 nt"]
    a = a.set_index("feature").reindex([o for o in order if o in set(a.feature)]).reset_index()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 5.2), gridspec_kw={"width_ratios": [1.2, 1]},
                                   sharey=True)
    y = np.arange(len(a))[::-1]
    h = 0.38
    ax1.barh(y + h / 2, a.cand_frac * 100, h, color=C_CAND, label="isoform-specific (candidate)")
    ax1.barh(y - h / 2, a.bg_frac * 100, h, color=C_BG, label="other marker isoforms")
    ax1.set_yticks(y)
    ax1.set_yticklabels(a.feature, fontsize=7)
    ax1.set_xlabel("% of isoform pairs")
    ax1.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(-0.6, -0.08), ncol=2)
    ax1.set_title("Cell-type isoform vs partner isoform", loc="left", fontsize=9)
    a2 = a.set_index("feature").reindex(a.feature).reset_index()
    a2["n_cand"] = np.nan
    ax2.set_xlim(0.03, 40)
    for yi, (_, r) in zip(y, a2.iterrows()):
        for off, o, lo, hi, q, col, colp, mk in [
                (0.14, r.adj_or, r.adj_lo, r.adj_hi, r.adj_fdr, C_CAND, C_BG, "o"),
                (-0.14, r.strict_adj_or, r.strict_adj_lo, r.strict_adj_hi, r.strict_adj_fdr, C_STRICT, "#d9b9a3", "D")]:
            if pd.isna(o) or o <= 0 or not np.isfinite(hi):
                continue
            c = col if q < 0.05 else colp
            ax2.plot([max(lo, 0.031), min(hi, 39)], [yi + off, yi + off], color=c, lw=1.4)
            ax2.plot(o, yi + off, mk, ms=4.5 if mk == "o" else 3.8, color=c, mec="white", mew=0.7)
    ax2.axvline(1, color="#bdbdbd", lw=0.8, ls="--")
    ax2.set_xscale("log")
    ax2.set_xlabel("adjusted OR vs background")
    from matplotlib.lines import Line2D
    ax2.legend(handles=[Line2D([], [], marker="o", color=C_CAND, ls="", label="all candidates"),
                        Line2D([], [], marker="D", color=C_STRICT, ls="", label="strict candidates")],
               frameon=False, fontsize=6.5, loc="lower right")
    ax2.set_title("filled: FDR < 0.05; adj. for mechanism,\n# isoforms, gene UMIs, partner usage",
                  loc="left", fontsize=7, color=TXT2)
    for brk in ("protein identical (UTR-only)", "Pfam domain gained or lost", "UniProt domain changed"):
        if brk in set(a.feature):
            yy = y[list(a.feature).index(brk)] + 0.5
            for ax in (ax1, ax2):
                ax.axhline(yy, color="#e5e5e5", lw=0.6)
    ax1.set_ylim(-0.7, len(a) - 0.3)
    save(fig, "figB_pair_consequences")


def fig_microexon_celltypes():
    P = pd.read_csv(CONFIG["PAIRS"], sep="\t", low_memory=False)
    P = P[P.group == "candidate"]
    rep = pd.read_csv(CONFIG["REPLICATION"], sep="\t", usecols=["cell_type", "transcript_id", "partner_id", "strict"])
    P = P.merge(rep, on=["cell_type", "transcript_id", "partner_id"], how="left")
    P["strict"] = P["strict"].fillna(False).astype(bool)
    rows = []
    for ct in [c for c in NEURONAL + NON_NEURONAL if c in set(P.cell_type)]:
        s = P[P.cell_type == ct]
        inc, skip = s.ev_microexon_inc > 0, s.ev_microexon_skip > 0
        rows.append(dict(ct=ct, n=len(s), inc=int(inc.sum()), skip=int(skip.sum()),
                         inc_s=int((inc & s.strict).sum()), skip_s=int((skip & s.strict).sum())))
    d = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(4.6, 3.6))
    y = np.arange(len(d))[::-1]
    ax.barh(y, d.inc, color="#a9c9f2", height=0.65, label="includes microexon (all candidates)")
    ax.barh(y, d.inc_s, color=C_INC, height=0.65, label="includes microexon (strict)")
    ax.barh(y, -d.skip, color="#f9c3a5", height=0.65, label="skips microexon (all candidates)")
    ax.barh(y, -d.skip_s, color=C_SKIP, height=0.65, label="skips microexon (strict)")
    for yi, r in zip(y, d.itertuples()):
        ax.text(max(r.inc, 0) + 0.4, yi, f"{r.inc + r.skip}/{r.n}", va="center", fontsize=6.5, color=TXT2)
    ax.axvline(0, color="#bdbdbd", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([c.replace("_", " ") for c in d.ct], fontsize=7)
    n_neur = sum(c in NEURONAL for c in d.ct)
    ax.axhline(y[n_neur - 1] - 0.5, color="#bdbdbd", lw=0.6, ls=":")
    ax.text(13.5, y[0] + 0.6, "neuronal", fontsize=7, color=TXT2, va="center", ha="right")
    ax.text(13.5, y[n_neur] + 0.1, "non-neuronal", fontsize=7, color=TXT2, va="center", ha="right")
    ax.set_xlim(-23, 14)
    ax.set_xticks([-20, -10, 0, 10])
    ax.set_xticklabels(["20", "10", "0", "10"])
    ax.set_xlabel("isoform-specific events with a microexon (<=30 nt) difference")
    ax.legend(frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(0.0, -0.16), ncol=2)
    ax.set_title("Microexon direction by cell type (cell-type isoform vs partner)", loc="left", fontsize=9)
    save(fig, "figC_microexon_by_celltype")


def fig_disorder():
    U = pd.read_csv(CONFIG["UPAIRS"], sep="\t", low_memory=False)
    U = U.dropna(subset=["diff_frac_disordered"])
    fig, ax = plt.subplots(figsize=(3.4, 3.0))
    data, pos, cols = [], [], []
    for k, (grp, s) in enumerate([("candidate", U.is_cand), ("background", ~U.is_cand)]):
        data += [U.loc[s, "whole_frac_disordered"], U.loc[s, "diff_frac_disordered"]]
        pos += [k * 3, k * 3 + 1]
        cols += ["#d0d0d0", C_CAND if grp == "candidate" else C_BG]
    bp = ax.boxplot(data, positions=pos, widths=0.7, patch_artist=True, showfliers=False,
                    medianprops=dict(color=TXT, lw=1))
    for p, c in zip(bp["boxes"], cols):
        p.set_facecolor(c)
        p.set_edgecolor("white")
    ax.set_xticks([0, 1, 3, 4])
    ax.set_xticklabels(["whole\nprotein", "differing\nresidues", "whole\nprotein", "differing\nresidues"], fontsize=7)
    ax.text(0.5, 1.03, f"isoform-specific (n={int(U.is_cand.sum())})", ha="center", fontsize=7, transform=ax.get_xaxis_transform())
    ax.text(3.5, 1.03, f"other markers (n={int((~U.is_cand).sum())})", ha="center", fontsize=7, transform=ax.get_xaxis_transform())
    ax.set_ylabel("fraction disordered (metapredict)")
    ax.set_title("Where the protein changes", loc="left", fontsize=9, pad=14)
    save(fig, "figD_disorder_of_changed_residues")


def fig_isoform_number_bias():
    u = pd.read_csv(CONFIG["UNIVERSE_COV"], sep="\t")
    rep = pd.read_csv(CONFIG["REPLICATION"], sep="\t")
    rep = rep[rep.group == "candidate"].merge(u[["gene", "n_qc_isoforms"]], on="gene", how="left")
    bins = [0, 1, 2, 3, 5, 8, 15, 1e9]
    labs = ["1", "2", "3", "4-5", "6-8", "9-15", ">15"]
    u["bin"] = pd.cut(u.n_qc_isoforms, bins, labels=labs)
    rep["bin"] = pd.cut(rep.n_qc_isoforms, bins, labels=labs)
    g = u.groupby("bin", observed=False).agg(n=("gene", "size"), cand=("candidate", "sum"),
                                             strict=("strict_candidate", "sum"))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.8), gridspec_kw={"wspace": 0.35})
    x = np.arange(len(labs))
    a1.bar(x - 0.2, 100 * g.cand / g.n, 0.4, color=C_CAND, label="all candidates")
    a1.bar(x + 0.2, 100 * g.strict / g.n, 0.4, color=C_STRICT, label="strict candidates")
    for xi, n in zip(x, g.n):
        a1.text(xi, -3.5, f"n={n}", ha="center", fontsize=5.5, color=TXT2)
    a1.set_xticks(x)
    a1.set_xticklabels(labs)
    a1.set_xlabel("QC-retained isoforms per gene", labelpad=10)
    a1.set_ylabel("% of genes that are candidates")
    a1.legend(frameon=False, fontsize=6.5)
    a1.set_title("Opportunity bias", loc="left", fontsize=9)
    data = [rep.loc[rep.bin == b, "all19_delta"].dropna() for b in labs]
    keep = [i for i, v in enumerate(data) if len(v) >= 3]
    bp = a2.boxplot([data[i] for i in keep], positions=[x[i] for i in keep], widths=0.6, patch_artist=True,
                    showfliers=False, medianprops=dict(color=TXT, lw=1))
    for p in bp["boxes"]:
        p.set_facecolor("#a9c9f2"); p.set_edgecolor("white")
    a2.axhline(0.2, color=C_STRICT, lw=0.8, ls="--")
    a2.text(-0.5, 0.21, "strict cut-off", fontsize=6, color=C_STRICT, ha="left", va="bottom")
    for i in keep:
        a2.text(x[i], -0.04, f"{len(data[i])}", ha="center", fontsize=5.5, color=TXT2)
    a2.set_xticks(x)
    a2.set_xticklabels(labs)
    a2.set_xlim(-0.6, len(labs) - 0.4)
    a2.set_xlabel("QC-retained isoforms per gene", labelpad=10)
    a2.set_ylabel("usage change, cell type vs rest")
    a2.set_title("Effect size of candidate events", loc="left", fontsize=9)
    save(fig, "figE_isoform_number_bias")


if __name__ == "__main__":
    fig_isoform_number_bias()
    fig_gene_classes()
    fig_pair_consequences()
    fig_microexon_celltypes()
    fig_disorder()
