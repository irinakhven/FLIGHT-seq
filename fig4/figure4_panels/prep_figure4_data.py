"""Builds panel_data/ for make_figure4.py from the analysis outputs.

Inputs (CONFIG): lineages.json of the std13 lineage page (pr_audit/all/page), the per-sample microexon
index table and the H2 microexon x stage table (domain_sequence_followup). Writes plain CSV/TSV tables only.
Usage: python prep_figure4_data.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import base64
import json
import re
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter1d

HERE = Path(__file__).resolve().parent
FOLLOW = Path(f"{_FLIGHTSEQ_DATA}/"
              "isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup")
CONFIG = dict(
    lineages_json=Path(f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled_full/data/std13/pr_audit/all/page/lineages.json"),
    microexon_by_sample=FOLLOW / "tables/microexon_index_by_sample.tsv",
    h2_table=FOLLOW / "heatmaps/H2_microexons_PR_lineage_by_stage.tsv",
    h2_columns=FOLLOW / "heatmaps/H2_columns.tsv",
    exons=FOLLOW.parent / "isoform_function_export/isoform_exons.tsv.gz",
    atlas_umap=Path(f"{_FLIGHTSEQ_DATA}/all19_atlas/figures/pdf/fig3_paper/"
                    "panel_data/E_bsg_cells.csv.gz"),            # atlas isoform UMAP of Figure 3B
    out=HERE / "panel_data",
    heat_bins=30,                      # B: 120 payload bins averaged into this many
    lineages={"rod": "Rod photoreceptors (Monocle 3)", "cone": "Cone photoreceptors (Monocle 3)",
              "glia": "Muller glia (Monocle 3)"},
    # B: rows picked from the 50 top-ranked usage rows per path (switch partners kept together)
    heat_rows={
        "rod": ["BSG-203", "ATP1B2-201", "REEP6-201", "SNAP25-202", "PLEKHB1-201", "RPS24-201", "GUK1-212",
                "SKP1-202", "MYL6-207", "NME1-203", "CADM1 NIC_2 (near CADM1-201)",
                "TPD52 end5_novel_8 (near TPD52-203)", "ATP1B2 NIC_9 (near ATP1B2-203)", "GUK1-203",
                "BSG-201 [7f883d]", "MYL6-218", "PLEKHB1-202", "SNAP25-201", "RPS24-205",
                "NME1 end5_novel_1 (near NME1-203)", "ATP1B2 NNC_8 (near ATP1B2-201)", "REEP6-202", "SKP1-210"],
        "cone": ["CLTA-202", "RTN4-201", "BSG-203", "PLEKHB1-201", "GUK1-212", "TULP1 NNC_2 (near TULP1-201)",
                 "SKP1-202", "DHRS7-209", "NME1-203", "ATP1B2-201", "SNAP25-202", "MYL6-207", "CLTA-201",
                 "RTN4-205", "BSG-201 [7f883d]", "TULP1-201", "SKP1-210", "ATP1B2 NNC_8 (near ATP1B2-201)",
                 "NME1 end5_novel_1 (near NME1-203)", "SNAP25-201", "GUK1-203", "PLEKHB1-202", "DHRS7-202"],
        "glia": ["BSG-201 [7f883d]", "PLEKHB1-202", "ERGIC3-203", "GUK1-203", "DYNC1I2-204 [5854c5]", "ALDOA-206",
                 "PKM-215 [782d07]", "GPM6B NIC_8 (near GPM6B-203)", "GPM6B NIC_10 (near GPM6B-205)",
                 "WIF1 IR2 (near WIF1-201)", "SAT1 IR3 (near SAT1-204)", "ATP1B2-201", "PSAP NIC_3 (near PSAP-201)",
                 "RPS24-202", "ERGIC3-202", "BSG-203", "PLEKHB1-201", "ALDOA-219", "WIF1-201", "GPM6B-203",
                 "PKM-202", "HMGN1-204"],
    },
    example_genes=["SNAP25", "GNB5", "ATP1B2"],
    example_paths={"rod": "harmony|monocle3|L6", "cone": "harmony|monocle3|L9"},
    # E: microexons that switch between progenitors and photoreceptors (gene, microexon start-end)
    microexon_rows=["ABI2", "DCTN1", "AP1B1:29329712-29329720", "TPD52L2", "SH3GLB1", "SFT2D1", "GOPC", "SSR1",
                    "SNX2", "ERGIC3", "CHCHD3", "DCTN2:57538519-57538524", "TMEM184B", "TTC8", "RPS24",
                    "MRPL42", "RAB3GAP1", "NRBP1", "TPD52", "ATP1B2", "PAICS"],
    # F: example microexons (gene, short note shown under the example)
    microexon_examples=[("APBB1", "+2 aa in the PID domain"), ("DCTN1", "+5 aa, in frame"),
                        ("SH3GLB1", "+8 aa, in frame; novel inclusion chain"), ("SFT2D1", "frameshift: inclusion chain predicted NMD")],
)


def dec(b, dt):
    return np.frombuffer(base64.b64decode(b), dtype=dt)


def rebin(z, nb):
    e = np.linspace(0, z.shape[1], nb + 1).round().astype(int)
    r = np.stack([z[:, a:b].mean(1) for a, b in zip(e[:-1], e[1:])], 1)
    return (r - r.mean(1, keepdims=True)) / r.std(1, keepdims=True)


def main(trajectory_only=False):
    O = CONFIG["out"]
    O.mkdir(exist_ok=True)
    P = json.load(open(CONFIG["lineages_json"]))
    G = P["global_"]
    # ---- A
    gx, gy = dec(G["x_h"], np.int16) / 1000, dec(G["y_h"], np.int16) / 1000
    cells = pd.DataFrame(dict(umap1=gx, umap2=gy, cell_type=[G["cellTypes"][i] for i in dec(G["ct"], np.uint8)],
                              week=[G["weeks"][i] for i in dec(G["week"], np.uint8)],
                              sample=[G["samples"][i] for i in dec(G["sample"], np.uint8)]))
    for k in CONFIG["lineages"]:
        l_ = P["lineages"][k]
        cells[f"pos_{k}"] = np.nan
        cells.loc[dec(l_["gidx"], np.int32), f"pos_{k}"] = dec(l_["rank"], np.int16) / 254
    cells.to_csv(O / "A_umap_cells.csv.gz", index_label="cell")
    # ---- B
    nb = CONFIG["heat_bins"]
    rows, strips = [], []
    for k, sel in CONFIG["heat_rows"].items():
        l_ = P["lineages"][k]
        H = l_["heat"]["iso_usage"]
        z = dec(H["z"], np.int8).reshape(len(H["rows"]), l_["heat"]["bins"]) / 50
        r = rebin(z, nb)
        rs = uniform_filter1d(r, 5, axis=1, mode="nearest")
        w = np.clip(rs, 0, None)
        com = (w * np.arange(nb)).sum(1) / w.sum(1) / (nb - 1)
        idx = {n: i for i, n in enumerate(H["rows"])}
        for n in sel:
            i = idx[n]
            lab = re.sub(r" \[[0-9a-f]+\]", "", re.sub(r" \(near [^)]*\)", "", n))
            lab = re.sub(r"end5_novel_\d+", "novel 5′ end", lab)
            rows.append(dict(lineage=k, isoform=n, label=lab, gene=H["gene"][i],
                             novel=bool(re.search(r"NIC|NNC|IR\d|novel", n)), gene_flat=int(H["flat"][i]),
                             gene_rho=round(H["grho"][i], 3), mane=int(H["mane"][i]),
                             smooth=round(float(np.corrcoef(r[i], rs[i])[0, 1]), 3), centre=round(float(com[i]), 3),
                             **{f"b{j + 1}": round(float(v), 4) for j, v in enumerate(r[i])}))
        s = l_["heat"]["strips"]
        for j in range(len(s["week"])):
            strips.append(dict(lineage=k, bin=j + 1, week=s["week"][j], cell_type=s["cell_type"][j],
                               batch=s["batch"][j]))
    pd.DataFrame(rows).to_csv(O / "B_usage_heatmaps.csv", index=False)
    pd.DataFrame(strips).to_csv(O / "B_bin_strips.csv", index=False)
    pd.DataFrame({"batch": G["batches"]}).to_csv(O / "B_batches.csv", index=False)
    # ---- C
    cs, ss = [], []
    for g in CONFIG["example_genes"]:
        E = P["examples"][g]
        for i, n in enumerate(E["isoforms"]):
            for k, key in CONFIG["example_paths"].items():
                D_ = E["paths"][key]
                for j, (v, rd) in enumerate(zip(D_["shares"][i], D_["reads"])):
                    cs.append(dict(gene=g, isoform=n, lineage=k, bin=j + 1, share=v, gene_reads_in_bin=rd))
            t = E["tracks"][i]
            for kind in ("exons", "cds"):
                for a, b in (t.get(kind) or []):
                    ss.append(dict(gene=g, isoform=n, kind=kind.rstrip("s"), start=a, end=b, strand=E["strand"],
                                   chrom=E["chrom"], novel=t["novel"], category=t.get("category"), mane=t["mane"],
                                   ref=t.get("ref")))
    pd.DataFrame(cs).to_csv(O / "C_gene_shares.csv", index=False)
    pd.DataFrame(ss).to_csv(O / "C_structures.csv", index=False)
    if trajectory_only:
        return
    # ---- D
    shutil.copy(CONFIG["microexon_by_sample"], O / "D_microexon_index_by_sample.tsv")
    # ---- E
    h2 = pd.read_csv(CONFIG["h2_table"], sep="\t")
    cols = pd.read_csv(CONFIG["h2_columns"], sep="\t")
    keep = []
    for key in CONFIG["microexon_rows"]:
        g, _, mx = key.partition(":")
        m = (h2.gene == g) & ((h2.microexon == mx) if mx else True)
        assert m.sum() == 1, key
        keep.append(h2.index[m][0])
    e = h2.loc[keep].copy()
    e["row_key"] = CONFIG["microexon_rows"]
    e.drop(columns=["inc", "skip"]).to_csv(O / "E_microexon_rows.tsv", sep="\t", index=False)
    cols.to_csv(O / "E_columns.tsv", sep="\t", index=False)
    # ---- F: microexon arms (all chains that include / skip each microexon), examples, structures, atlas UMAP
    ex = pd.read_csv(CONFIG["exons"], sep="\t")
    arm_rows = []
    for r in h2.itertuples():
        a_, b_ = map(int, r.microexon.split("-"))
        inc, skip = [], []
        for tid, d in ex[ex.gene_key == r.gene].groupby("transcript_id"):
            d = d.sort_values("start")
            s_, e_ = d.start.to_numpy(), d.end.to_numpy()
            hit = np.where((s_ <= b_) & (e_ >= a_))[0]
            if len(hit):
                if e_[hit[0]] - s_[hit[0]] <= (b_ - a_) + 3:     # the exon is the microexon itself
                    inc.append(tid)
                continue
            if any(e_[k] < a_ and s_[k + 1] > b_ for k in range(len(s_) - 1)):   # an intron spans it
                skip.append(tid)
        arm_rows.append(dict(event=f"{r.gene}:{r.microexon}", gene=r.gene, microexon=r.microexon,
                             len_nt=r.len_nt, pair_inc=eval(r.inc)[0], pair_skip=eval(r.skip)[0],
                             inc_ids=";".join(inc), skip_ids=";".join(skip)))
    arms = pd.DataFrame(arm_rows)
    arms.to_csv(O / "F_microexon_arms.tsv", sep="\t", index=False)
    exm = []
    for g, note in CONFIG["microexon_examples"]:
        a = arms[arms.gene == g].iloc[0]
        exm.append(dict(event=a.event, gene=g, len_nt=a.len_nt, note=note, inc_chain=a.pair_inc, skip_chain=a.pair_skip))
    exm = pd.DataFrame(exm)
    exm.to_csv(O / "F_examples.tsv", sep="\t", index=False)
    st = ex[ex.transcript_id.isin(set(exm.inc_chain) | set(exm.skip_chain))]
    st.to_csv(O / "F_structures.csv", index=False)
    um = pd.read_csv(CONFIG["atlas_umap"], index_col=0, usecols=["cell_id", "umap1", "umap2", "cell_type"])
    um.round(4).to_csv(O / "F_atlas_umap_cells.csv.gz")
    print("written:", sorted(p.name for p in O.iterdir()))


if __name__ == "__main__":
    main()
