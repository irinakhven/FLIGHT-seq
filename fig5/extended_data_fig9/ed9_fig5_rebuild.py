"""
ed9_fig5_rebuild.py
===================
Figure 5 reassembled with the fig08 layout and drawing code, after the spanning-read audit:
  a, b  PCA panels as before (fig08 pca_scores.tsv; axis labels and n as in the current figure)
  c     gene groups: novel organoid-biased junctions (unchanged) and annotated-isoform switches CONFIRMED by spanning
        reads (ed9_switch_confirmed.py)
  d-i   event rows; organoid PSI per library from molecules that CONTAIN the junctions (ed9_bam_event_junctions.py on the
        pooled deduplicated BAM; group = every intron sharing the event's donor or acceptor within 6 nt, as for the
        retina libraries). Switch rows: DCTN2 and CYTH1 (retina-dominant) replace KIF21A and GABBR2.
        Supply the archived BAM table or the indexed pooled BAM to regenerate it.
Outputs (FIG_DIR): fig5_rebuilt.{pdf,png}, fig5_rebuilt_event_psi.tsv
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
    "BAM_TABLE": Path(os.environ.get("BAM_TABLE", HERE / "data/fig5b_event_junctions_bam.tsv")),
    "BAM": Path(os.environ.get("BAM", ROOT / "pooled/organoids_pooled.dedup.bam")),   # used to write BAM_TABLE if missing
    "RECOMPUTE_PCA": os.environ.get("RECOMPUTE_PCA", "1") == "1",   # 1: fig08 load + pca (VM); 0: read PCA scores
    "PCA": Path(os.environ.get("PCA_SCORES", AN / "results_known_isoforms/figure_isoform_fidelity/pca_scores.tsv")),
    "PARTNERS": Path(os.environ.get("EVENT_PARTNERS", AN / "results_known_isoforms/figure_isoform_fidelity/event_partners.tsv")),
    "GENESETS": Path(os.environ.get("ED9_GENESETS", HERE / "data/genesets")),
    "FIG_DIR": Path(os.environ.get("FIG_DIR", HERE / "figures")),
    "PCA_LABELS": {"annotated": ("Annotated splice sites (n = 12.5k)", (0.42, 0.12)),
                   "novel": ("Novel splice sites (n = 1008)", (0.42, 0.12))},     # as printed in the current figure
    "EXCLUDE_LIBS": ["BD180c_ribodepleted"],
    "EVENTS": [
        dict(gene="STX3", group="novel_shared", junction="chr11:59803301-59803839(+)", what="novel 3′ splice site (−9 nt)"),
        dict(gene="SAMD11", group="novel_shared", junction="chr1:933974-935771(+)", what="novel first exon"),
        dict(gene="CAMK1D", group="novel_org", junction="chr10:12432034-12553224(+)", what="novel first exon"),
        dict(gene="CACNA2D4", group="novel_org", junction="chr12:1797536-1799999(-)", what="21-nt exon skipped"),
        dict(gene="DCTN2", group="known_switch", chain="SC_DCTN2_df28a4152488db", partner="SC_DCTN2_0702b5dd0434aa",
             junction="chr12:57535846-57546027(-)", what="annotated, ret.-dominant"),
        dict(gene="CYTH1", group="known_switch", chain="SC_CYTH1_d6014a6b1bfec2", partner="SC_CYTH1_67b660df7bde57",
             junction="chr17:78692494-78698268(-)", what="annotated, ret.-dominant"),
    ],
}
# ============================================================================
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(HERE))
import ed9_switch_examples as sx  # noqa: E402  (fig08, recount, Riepe helpers)
import ed9_fsm_check as fc  # noqa: E402

f8 = sx.f8
import matplotlib.pyplot as plt  # noqa: E402


def organoid_bam(cfg, evs):
    B = pd.read_csv(cfg["BAM_TABLE"], sep="\t")
    B = B[~B["sample"].isin(cfg["EXCLUDE_LIBS"])]
    rows = []
    for g, (c, s, ea, eb) in evs.items():
        d = B[B.gene == g]
        ex = ((d.intron_start - ea).abs() <= sx.CONFIG["SHIFT_NT"]) & ((d.intron_end - eb).abs() <= sx.CONFIG["SHIFT_NT"])
        for smp, q in d.assign(ex=ex).groupby("sample"):
            rows.append(dict(gene=g, sample=smp, reads=q.molecules[q.ex].sum(), denominator=q.molecules.sum()))
    return pd.DataFrame(rows)


def main(cfg=CONFIG):
    out = cfg["FIG_DIR"]; out.mkdir(parents=True, exist_ok=True)
    scfg = dict(sx.CONFIG)
    PR = pd.read_csv(cfg["PARTNERS"], sep="\t").set_index("gene")
    st = pd.read_csv(fc.CONFIG["NOVA_DIR"] / "chain_structures.tsv.gz", sep="\t").set_index("chain_id")
    evs = {e["gene"]: sx.jp(e["junction"]) for e in cfg["EVENTS"]}
    for e in cfg["EVENTS"]:
        if "chain" not in e:
            e["chain"], e["partner"] = PR.loc[e["gene"], "chain"], PR.loc[e["gene"], "partner"]
            e["span"] = (int(PR.loc[e["gene"], "span_start"]), int(PR.loc[e["gene"], "span_end"]))
        else:
            c, s, ea, eb = evs[e["gene"]]
            grp = [(a, b) for cid in [e["chain"], e["partner"]] for a, b in sx.chain_introns(st, cid)[3]
                   if sx.near(a, b, ea, eb, scfg["SHIFT_NT"])[0]]
            e["span"] = (min(a for a, _ in grp), max(b for _, b in grp))
    if not cfg["BAM_TABLE"].exists():
        if not cfg["BAM"].exists():
            raise FileNotFoundError(f"Supply the spanning-molecule table ({cfg['BAM_TABLE']}) "
                                    f"or the pooled alignment ({cfg['BAM']}).")
        import ed9_bam_event_junctions as bj
        bc = dict(bj.CONFIG); bc["BAM"] = cfg["BAM"]; bc["OUT"] = cfg["BAM_TABLE"]
        bc["EVENTS"] = {e["gene"]: e["junction"] for e in cfg["EVENTS"]}
        bj.main(bc)
    O = organoid_bam(cfg, evs)
    R, meta = sx.short_reads(scfg, evs)
    L = sx.isoseq(scfg, evs)
    E = pd.concat([O, R, L], ignore_index=True)
    iso = E["sample"].str.startswith("Riepe_")
    E["psi"] = np.where(E.denominator >= np.where(iso, scfg["MIN_DEN_ISOSEQ"], scfg["MIN_COV"]),
                        E.reads / E.denominator.replace(0, np.nan), np.nan)
    stage = lambda w: "early" if w <= 21 else "intermediate" if w <= 32 else "adult"   # noqa: E731
    S = pd.concat([pd.DataFrame({"sample": list(scfg["WEEK"]), "kind": "organoid", "stage": [stage(w) for w in scfg["WEEK"].values()],
                                 "week": list(scfg["WEEK"].values())}),
                   meta.assign(stage=meta.kind),
                   pd.DataFrame({"sample": [f"Riepe_s{i}" for i in (1, 2, 3)], "kind": "isoseq", "stage": "isoseq"})]).set_index("sample")
    E.merge(S, left_on="sample", right_index=True, how="left").round(4).to_csv(out / "fig5_rebuilt_event_psi.tsv", sep="\t", index=False)
    for e in cfg["EVENTS"]:
        q = E[E.gene == e["gene"]].merge(S, left_on="sample", right_index=True)
        print(e["gene"], q.groupby("stage").psi.median().round(3).to_dict())

    # ---------------- figure (fig08 main layout)
    c8 = dict(f8.CONFIG); c8["NUCLEI"] = {}; c8["FETAL"] = True; c8["R7_DIR"] = cfg["GENESETS"]; c8["FIG_DIR"] = out
    c8["PATHWAY_ANALYSES"] = {"novel": "A_novel_organoid_biased", "known": "B_known_switch_span_confirmed"}
    f8.style(c8)
    W, H = c8["FIGSIZE"]; fs = c8["SIZES"]; C = c8["COLORS"]; L_ = c8["LAYOUT"]
    fig = plt.figure(figsize=(W, H))
    ax_in = lambda x, top, w, h: fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H])   # noqa: E731
    txt = lambda x, top, t, **k: fig.text(x / W, 1 - top / H, t, **k)                      # noqa: E731
    letters = iter("abcdefghijk")
    letter = lambda x, top: txt(x, top, next(letters), fontweight="bold", fontsize=fs[0] + 1, va="top")  # noqa: E731
    t = L_["top"]
    axA = ax_in(0.42, t + 0.2, 1.85, L_["pca_h"]); axB = ax_in(2.75, t + 0.2, 1.85, L_["pca_h"])
    if cfg["RECOMPUTE_PCA"]:                       # exactly as fig08 (PCA fitted on retina + organoids, others projected)
        D = f8.load(c8); S8 = f8.sample_table(c8, D)
        PA, veA, nA = f8.pca(D, D["keep"] & ~D["nov"]); PN, veN, nN = f8.pca(D, D["keep"] & D["nov"])
        f8.draw_pca(axA, c8, S8, PA, veA, f"Annotated splice sites (n = {nA / 1000:.1f}k)")
        f8.draw_pca(axB, c8, S8, PN, veN, f"Novel splice sites (n = {nN})")
        pd.concat([PA.add_prefix("annotated_"), PN.add_prefix("novel_")], axis=1).join(S8).round(4).to_csv(out / "fig5_rebuilt_pca_scores.tsv", sep="\t")
    else:
        P = pd.read_csv(cfg["PCA"], sep="\t", index_col=0)
        SP = P[["kind", "stage", "week", "study"]]
        for ax, key in [(axA, "annotated"), (axB, "novel")]:
            PP = P[[f"{key}_PC1", f"{key}_PC2"]].rename(columns=lambda c: c.split("_")[1])
            title, ve = cfg["PCA_LABELS"][key]
            f8.draw_pca(ax, c8, SP, PP, ve, title)
    h, l = axA.get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", bbox_to_anchor=(4.85 / W, 1 - (t + 0.2) / H), handletextpad=0.2, labelspacing=0.4, borderaxespad=0)
    letter(0.0, t); letter(2.38, t)
    t += 0.2 + L_["pca_h"] + 0.5
    axC = ax_in(2.55, t + 0.25, 2.25, L_["path_h"])
    f8.draw_pathways(fig, axC, c8)
    letter(0.0, t)
    txt(0.18, t, "Gene groups carrying organoid-enriched isoforms", fontweight="bold", fontsize=fs[0], va="top")
    t += 0.25 + L_["path_h"] + 0.55; last = None; psi_axes = []; row = L_["row_h"]
    for i, ev in enumerate(cfg["EVENTS"]):
        if ev["group"] != last:
            t += 0.08 if last else 0
            txt(0.0, t, c8["GROUP_TITLES"][ev["group"]], fontweight="bold", va="top", fontsize=fs[0])
            t += 0.22; last = ev["group"]
        axs = ax_in(2.45, t + 0.06, 2.6, row - 0.16); axp = ax_in(5.75, t + 0.06, 1.42, row - 0.2)
        chrom, strand, exA = f8.chain_exons(st, ev["chain"]); _, _, exB = f8.chain_exons(st, ev["partner"])
        if ev["group"].startswith("novel"):
            cA, cB, lA, lB = C["novel"], C["known"], "novel", "annotated"
        else:
            cA, cB, lA, lB = C["retina"], C["adult"], "retina", "organoid"
        Lw = f8.draw_structure(axs, c8, chrom, strand, exA, exB, lA, lB, cA, cB, ev["span"])
        letter(0.0, t + 0.1)
        txt(0.18, t + 0.1, ev["gene"], fontstyle="italic", va="top", fontsize=fs[0])
        txt(0.18, t + 0.29, ev["what"], va="top", fontsize=fs[2], color="0.3")
        txt(0.18, t + 0.43, f"{chrom}, {Lw / 1000:.1f} kb shown", va="top", fontsize=fs[2], color="0.5")
        f8.draw_psi(axp, c8, S, E[E.gene == ev["gene"]][["sample", "reads", "denominator", "psi"]], show_x=(i == len(cfg["EVENTS"]) - 1))
        psi_axes.append(axp); t += row
    pa = psi_axes[-1]
    pa.annotate("Organoid, wk", xy=(0.9, -1.3), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=fs[1])
    pa.annotate("Fetal", xy=(3, -1.3), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=fs[1])
    pa.annotate("Adult retina", xy=(4.75, -1.3), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=fs[1])
    psi_axes[0].set_title("Event junction usage", fontsize=fs[0], pad=4)
    for fmt in ["pdf", "png"]:
        fig.savefig(out / f"fig5_rebuilt.{fmt}")
    import shutil
    if (out / "pathway_panel_values.tsv").exists():
        shutil.move(out / "pathway_panel_values.tsv", out / "fig5_rebuilt_panel_c_values.tsv")


if __name__ == "__main__":
    main()
