"""Payload + page for the seven-sample long-read timecourse (one artifact).

    python build_lr_page_7s.py
        (after lr_isoform_timecourse.py, replicate_new_samples.py, lr_trajectories.py,
         lr_trajectories_harmony.py, compare_harmony.py; optional: mito/cassette_exon_usage.py)

Sections the page shows, and where they come from
  samples / tiles        results/qc_per_sample.csv, SAMPLES in lr_isoform_timecourse.py
  fit + replication      results/replication/replication.json, results/sensitivity/*
  FDX2 / OPA1            pseudobulk cache, results/units/*, the reason-count tables,
                         GENCODE structures (GTF), mito/<gene>_*.tsv when the read-level step ran
  trajectories           r_export_lr[_harmony]/, trajectories[_harmony]/ (both runs, one explorer)
  Harmony comparison     trajectories_harmony/comparison/comparison.json
Writes page/lr_payload_7s.json and page/lr_isoform_trajectories_7s.html.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import gzip
import importlib.util
import json
import os
import re

import numpy as np
import pandas as pd

# =============================================================================
# CONFIG
# =============================================================================
ROOT = f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_7s"
RESULTS = os.path.join(ROOT, "results")
TEMPLATE = os.path.join(ROOT, "page", "lr_page_template_7s.html")
PAYLOAD = os.path.join(ROOT, "page", "lr_payload_7s.json")
OUT = os.path.join(ROOT, "page", "lr_isoform_trajectories_7s.html")
MITO_DIR = os.path.join(ROOT, "mito")                      # cassette_exon_usage.py output
GTF = f"{_FLIGHTSEQ_DATA}/references/gencode.v44.annotation.gtf.gz"
R_DONE = {"uncorrected": True, "harmony": True}         # flip once the R step has run
MITO_GENES = ["FDX2", "OPA1"]
MITO_UNITS = ["All_cells", "Photoreceptor_lineage", "Rod_photoreceptors", "Cone_photoreceptors",
              "Photoreceptor_precursors", "Muller_glia", "Bipolar_cells", "Amacrine_cells"]
MITO_MAX_ISOFORMS = 5
PR_GROUPS = ["Photoreceptor_precursors", "Rod_photoreceptors", "Cone_photoreceptors"]   # pooled read-level group
DEFAULT_RUN = "uncorrected"                                # which embedding the explorer opens on
SENS_UNITS = ["All_cells", "Photoreceptor_lineage", "Cone_photoreceptors", "Rod_photoreceptors",
              "Photoreceptor_precursors", "Bipolar_cells", "Muller_glia", "Progenitor_glia", "Interneurons"]
# =============================================================================

here = os.path.dirname(os.path.abspath(__file__))


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(here, fname))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


H = _load("build_lr_page_harmony", "build_lr_page_harmony.py")
B = H.B
TC = B.TC


def runs_block():
    out = {}
    for run, exp, traj in (("uncorrected", "r_export_lr", "trajectories"),
                           ("harmony", "r_export_lr_harmony", "trajectories_harmony")):
        B.EXPORT_DIR = os.path.join(ROOT, exp)
        B.TRAJ_DIR = os.path.join(ROOT, traj)
        units = {u: B.unit_block(u) for u in B.UNITS if os.path.isdir(os.path.join(B.EXPORT_DIR, u))}
        out[run] = dict(units=units, toolSummary=B.tool_summary(), rDone=R_DONE[run])
    return out


def gtf_structures(genes):
    pat = re.compile(r'gene_name "(' + "|".join(map(re.escape, genes)) + r')";')
    T = {}
    op = gzip.open if GTF.endswith(".gz") else open
    if not os.path.exists(GTF):
        return {}
    with op(GTF, "rt") as fh:
        for l in fh:
            if l.startswith("#") or not pat.search(l):
                continue
            f = l.split("\t")
            if f[2] not in ("transcript", "exon", "CDS"):
                continue
            a = f[8]
            tid = re.search(r'transcript_id "([^"]+)"', a)[1].split(".")[0]
            if f[2] == "transcript":
                T[tid] = dict(name=re.search(r'transcript_name "([^"]+)"', a)[1],
                              gene=re.search(r'gene_name "([^"]+)"', a)[1], strand=f[6], chrom=f[0],
                              type=re.search(r'transcript_type "([^"]+)"', a)[1],
                              mane='"MANE_Select"' in a, exons=[], cds=[])
            elif f[2] == "exon":
                T[tid]["exons"].append([int(f[3]), int(f[4])])
            else:
                T[tid]["cds"].append([int(f[3]), int(f[4])])
    for t in T.values():
        t["exons"].sort(); t["cds"].sort()
    return T


def mito_block():
    pb = pd.read_pickle(os.path.join(RESULTS, "cache", "pseudobulk.pkl"))
    meta = pb["meta"]
    samples = sorted(pb["ncell"].columns, key=lambda s: TC.SAMPLES[s]["week"])
    struct = gtf_structures(MITO_GENES)
    out = {}
    # read-assignment tiers per isoform and sample (whole sample)
    tiers = []
    for s in samples:
        p = TC.sample_paths(s)["iso_reason"]
        if not os.path.exists(p):
            continue
        r = pd.read_csv(p, sep="\t", index_col=0)
        r = r[r.index.isin(meta.index[meta.associated_gene.isin(MITO_GENES)])]
        for tid, row in r.iterrows():
            tiers.append(dict(sample=s, transcript_id=tid, fsm=int(row.get("fsm_exact", 0)),
                              mono=int(row.get("monoexon", 0)), bestmatch=int(row.get("fb_bestmatch", 0)),
                              total=int(row.get("total", 0))))
    tiers = pd.DataFrame(tiers)
    for g in MITO_GENES:
        tids = meta.index[meta.associated_gene == g]
        tot = pb["iso"]["All_cells"].reindex(columns=tids).fillna(0).sum(0).sort_values(ascending=False)
        top = [t for t in tot.index if tot[t] > 0][:MITO_MAX_ISOFORMS]
        gt = tiers[tiers.transcript_id.isin(tids)] if len(tiers) else tiers
        isoforms = []
        for t in top:
            k = t.split(".")[0]
            st = struct.get(k)
            tt = gt[gt.transcript_id == t] if len(gt) else gt
            isoforms.append(dict(id=t, name=str(meta.loc[t, "transcript_name"]),
                                 type=str(meta.loc[t, "transcript_type"]),
                                 mane=bool(st["mane"]) if st else False,
                                 exons=st["exons"] if st else None, cds=st["cds"] if st else None,
                                 reads=int(tot[t]),
                                 fsm=int(tt.fsm.sum()) if len(tt) else None,
                                 bestmatch=int(tt.bestmatch.sum()) if len(tt) else None,
                                 total=int(tt.total.sum()) if len(tt) else None))
        gene_tier = dict(fsm=int(gt.fsm.sum()), bestmatch=int(gt.bestmatch.sum()), mono=int(gt.mono.sum()),
                         total=int(gt.total.sum())) if len(gt) else None
        units = {}
        for u in MITO_UNITS:
            if u not in pb["iso"]:
                continue
            X = pb["iso"][u].reindex(columns=tids).fillna(0)
            ss = [s for s in samples if s in X.index]
            gene_reads = X.loc[ss].sum(1)
            share = {t: [round(float(X.loc[s, t] / gene_reads[s]), 4) if gene_reads[s] > 0 else None for s in ss]
                     for t in top}
            stats_ = {}
            f = os.path.join(RESULTS, "units", f"{u}_isoform_usage_timecourse.csv.gz")
            if os.path.exists(f):
                d = pd.read_csv(f, usecols=["transcript_id", "tier", "delta_usage_w20_w38", "p", "fdr",
                                            "gene_log2fc", "gene_status", "frac_bestmatch", "snr_vs_same_week"])
                d = d[d.transcript_id.isin(top)].set_index("transcript_id")
                stats_ = {t: dict(tier=d.loc[t, "tier"], delta=float(d.loc[t, "delta_usage_w20_w38"]),
                                  p=float(d.loc[t, "p"]), fdr=float(d.loc[t, "fdr"]),
                                  gene_lfc=float(d.loc[t, "gene_log2fc"]), gene_status=d.loc[t, "gene_status"],
                                  snr=float(d.loc[t, "snr_vs_same_week"]))
                          for t in top if t in d.index}
            units[u] = dict(samples=ss, gene_reads=[int(v) for v in gene_reads], cells=[int(pb["ncell"].loc[u, s]) for s in ss],
                            share=share, stats=stats_)
        cas = readlevel_summary(g)
        mane = next((v for v in struct.values() if v["gene"] == g and v["mane"]), None)
        out[g] = dict(isoforms=isoforms, units=units, tier=gene_tier, readlevel=cas or None,
                      strand=mane["strand"] if mane else None, chrom=mane["chrom"] if mane else None)
    return out


def _wilson(k, n, z=1.96):
    if n == 0:
        return None, None
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(float(c - h), 4), round(float(c + h), 4)


def readlevel_summary(g):
    """cassette_exon_usage.py output -> per sample x group (all cells / photoreceptors pooled):
    reads in gene, share of reads that do not reach each cassette, inclusion among reads that reach it.
    For each gene with combinations, the share of each inclusion pattern per sample."""
    p = os.path.join(MITO_DIR, f"{g}_cassette_psi.tsv")
    if not os.path.exists(p):
        return None
    d = pd.read_csv(p, sep="\t")
    d = d[d.group.isin(["all cells"] + PR_GROUPS)].copy()
    d["grp"] = np.where(d.group == "all cells", "all cells", "photoreceptors")
    rows = []
    for (s, grp, cas), x in d.groupby(["sample", "grp", "cassette"], sort=False):
        rg, rr, inc = int(x.reads_in_gene.sum()), int(x.reads_reaching.sum()), int(x.included.sum())
        lo, hi = _wilson(inc, rr)
        rows.append(dict(sample=s, week=int(x.week.iloc[0]), group=grp, cassette=cas, reads=rg, reaching=rr,
                         included=inc, psi=round(inc / rr, 4) if rr else None, lo=lo, hi=hi,
                         unreach=round(1 - rr / rg, 4) if rg else None))
    cas = pd.read_csv(os.path.join(MITO_DIR, f"{g}_cassettes.tsv"), sep="\t")
    out = dict(rows=rows, cassettes=cas.label.tolist(), groups_from=PR_GROUPS,
               samples_split=sorted(set(d[d.grp == "photoreceptors"]["sample"])))
    pc = os.path.join(MITO_DIR, f"{g}_combinations.tsv")
    if os.path.exists(pc):
        c = pd.read_csv(pc, sep="\t", dtype={"pattern": str})
        c = c[c.pattern.notna() & (c.pattern.str.len() > 0)]
        if len(c):
            n = len(str(c.cassettes.iloc[0]).split(" | "))
            c["pattern"] = c.pattern.str.zfill(n)
            c["share"] = c.reads / c.groupby("sample").reads.transform("sum")
            out["combos"] = dict(cassettes=str(c.cassettes.iloc[0]).split(" | "),
                                 rows=c[["sample", "week", "pattern", "reads", "share"]].round(4).to_dict("records"))
    return out


def replication_block():
    rep = json.load(open(os.path.join(RESULTS, "replication", "replication.json")))
    sd = os.path.join(RESULTS, "sensitivity")
    sens = pd.read_csv(os.path.join(sd, "sensitivity_summary.csv"))
    sens = sens[sens.unit.isin(SENS_UNITS)][["design", "sample_varied", "unit", "n_samples", "dtu_pi0",
                                             "dtu_isoforms_fdr", "dtu_isoforms_candidate", "usage_only_genes",
                                             "usage_only_jaccard_with_full", "genes_changing"]]
    ax4 = pd.read_csv(os.path.join(sd, "axis_positions.csv"))
    ax4["axis"] = "all four ends (w20 x2 -> w38 x2)"
    for c in ("set",):
        ax4[c] = ax4["sample"].map(lambda s: TC.SAMPLES[s].get("set"))
    rep["axis"] = rep["axis"] + ax4[["unit", "level", "sample", "week", "set", "batch", "n_features", "position",
                                     "off_axis", "axis"]].to_dict("records")
    rep["sensitivity"] = sens.to_dict("records")
    return rep


def _pct(v):
    return f"{100 * v:.0f}%"


def summary_cards(rep):
    """Short verdicts for the top of the page, written from the same tables the sections show."""
    cards = []
    ax = pd.DataFrame(rep["axis"])
    a = ax[(ax.unit == "Photoreceptor_lineage") & (ax.level == "gene")]
    on_new = a[a.axis.str.startswith("new")].set_index("sample").position
    on_orig = a[a.axis.str.startswith("original")].set_index("sample").position
    o = sorted(rep["original"], key=lambda s: TC.SAMPLES[s]["week"])
    n = sorted(rep["new"], key=lambda s: TC.SAMPLES[s]["week"])
    fits = all(on_new[o[i]] < on_new[o[i + 1]] for i in range(len(o) - 1))
    cards.append(dict(title="The new samples fit", tag=["t-ok" if fits else "t-warn", "gene level"], text=(
        "On the photoreceptor age axis set by the new samples' own ends (BD180c w20 → BD132 w38), the original "
        "three fall in week order: " + ", ".join(f"{s} {on_new[s]:.2f}" for s in o) + ". On the original axis the "
        "new ones sit at " + ", ".join(f"{s} {on_orig[s]:.2f}" for s in n) + ": the w20 sample lowest, but the middle and w38 "
        "samples less well separated, partly because that axis was picked on BD174a and BD176c alone. "
        "Isoform usage alone is noisier, see the chart.")))
    R = pd.DataFrame(rep["per_unit"]).set_index("unit")
    pr, co = R.loc["Photoreceptor_lineage"], R.loc["Cone_photoreceptors"]
    gl = R.loc[[u for u in ("Muller_glia", "Progenitor_glia") if u in R.index]]
    E = pd.DataFrame(rep["examples"])
    ex = E[E.unit == "Photoreceptor_lineage"]
    cards.append(dict(title="Photoreceptor switches replicate", tag=["t-ok", "independent sets"], text=(
        f"Of the {pr.moving_original:.0f} isoforms the original three call as moving in the photoreceptor lineage, "
        f"{_pct(pr.frac_replicated)} move the same way at p ≤ 0.05 in the new four on their own (cones "
        f"{_pct(co.frac_replicated)}; chance ≈ 2.5%). The slide isoforms keep their size: "
        + ", ".join(f"{r.transcript_name} Δ {r.delta_original:+.2f} → {r.delta_new:+.2f}" for r in ex.itertuples())
        + f". Glia do not replicate ({', '.join(_pct(v) for v in gl.frac_same_sign)} same sign).")))
    f = pd.read_csv(os.path.join(RESULTS, "units", "Photoreceptor_lineage_isoform_usage_timecourse.csv.gz"))
    f = f[f.transcript_name.isin(["FDX2-202", "FDX2-203"])].set_index("transcript_name")
    rl = {g: readlevel_summary(g) for g in MITO_GENES}
    def rlrows(g, grp, key):
        if not rl.get(g):
            return pd.DataFrame()
        d = pd.DataFrame(rl[g]["rows"])
        return d[(d.group == grp) & d.cassette.str.contains(key, regex=False)].sort_values(["week", "sample"])
    fmt_s = lambda d, col, pct=False: ", ".join(f"{r.sample} {(100 * getattr(r, col)):.0f}%" if pct else
                                                f"{r.sample} {getattr(r, col):.2f}" for r in d.itertuples())
    if len(f) == 2:
        txt = (f"In the photoreceptor lineage FDX2-203 gains {f.loc['FDX2-203', 'delta_usage_w20_w38']:+.2f} of the "
               f"gene's reads from w20 to w38 and the MANE FDX2-202 loses {abs(f.loc['FDX2-202', 'delta_usage_w20_w38']):.2f}, "
               f"with FDX2 expression flat; same direction in both sets; p {f.loc['FDX2-203', 'p']:.3f} over all seven. ")
        pr, al = rlrows("FDX2", "photoreceptors", "intron 1"), rlrows("FDX2", "all cells", "intron 1")
        if len(pr) and len(al):
            txt += ("The reads split this in two. Intron 1 retention among photoreceptor reads that cover it (new four): "
                    + fmt_s(pr, "psi", True) + "; reads stopping before intron 1, which the matrices also count as "
                    "FDX2-203: " + fmt_s(pr, "unreach", True) + ". Over all cells retention stays at "
                    f"{100 * al.psi.min():.0f}–{100 * al.psi.max():.0f}% while reads stopping short go from "
                    f"{100 * al[al.week == al.week.min()].unreach.mean():.0f}% (w20) to "
                    f"{100 * al[al.week == al.week.max()].unreach.mean():.0f}% (w38). So part of the photoreceptor "
                    "shift is real intron-1 retention, part is shorter reads.")
            tag = ["t-warn", "partly real"]
        else:
            txt += "FDX2-203 keeps intron 1, so 5'-truncated reads can look like it: the read-level step settles that."
            tag = ["t-warn", "candidate"]
        cards.append(dict(title="FDX2 shifts towards intron-1 retention", tag=tag, text=txt))
    e4b, e5b = rlrows("OPA1", "all cells", "(54 nt)"), rlrows("OPA1", "all cells", "(111 nt)")
    p5b = rlrows("OPA1", "photoreceptors", "(111 nt)")
    if len(e4b):
        cards.append(dict(title="OPA1 splicing does not change with age", tag=["t-mut", "no switch"], text=(
            f"Most reads do reach the alternative exons ({100 * (1 - e5b.unreach.mean()):.0f}% of OPA1 reads cover exon 5b), "
            "so the matrices' best-match placement does not come from reads stopping short of them; it is the full "
            f"intron chain that rarely matches one annotated isoform. Read level, exon 4b (54 nt) is included in {100 * e4b.psi.min():.0f}–{100 * e4b.psi.max():.0f}% "
            f"and exon 5b (111 nt) in {100 * e5b.psi.min():.0f}–{100 * e5b.psi.max():.0f}% of reads in every sample, with "
            "no order by week" + (f"; in photoreceptors (new four) 5b is " + fmt_s(p5b, "psi") if len(p5b) else "")
            + ". BD70 has the lowest 5b inclusion.")))
    else:
        cards.append(dict(title="OPA1 cannot be read from the matrices", tag=["t-bad", "unresolved"], text=(
            "Most OPA1 reads are placed by the best-match tier, so its isoform shares follow read length rather "
            "than splicing. cassette_exon_usage.py measures exon inclusion on the reads directly.")))
    S = pd.DataFrame(rep["sensitivity"])
    g = lambda d, m: S[(S.unit == "Photoreceptor_lineage") & (S.design == d) & (S.sample_varied == m)].dtu_isoforms_fdr
    full, drop70, keep70 = g("full", "none"), g("drop_one_middle", "BD70"), g("keep_one_middle", "BD70")
    if len(full) and len(drop70):
        cards.append(dict(title="BD70 is the sample that pulls against the trend", tag=["t-warn", "SSIV"], text=(
            f"FDR-level isoforms in the photoreceptor lineage: {full.iloc[0]:.0f} with all seven, "
            f"{drop70.iloc[0]:.0f} without BD70, {keep70.iloc[0]:.0f} when BD70 is the only middle sample. "
            "Dropping BD117c or BD154 instead loses hits, so the new middle samples carry the trend and BD70 "
            "(the only SSIV library) adds noise against it.")))
    return cards


CAVEATS = [
    "<p><b>Seven samples, six organoid batches, five weeks.</b> w20 (BD180c LU-37, BD174a LU-36) and w38 "
    "(BD176c LU-34, BD132 batch-W38-A) each have two samples from different batches, which gives the "
    "first same-week noise floor in this dataset. BD154 (w32) shares batch LU-34 with BD176c (w38), the only "
    "within-batch age contrast. BD70 is still the only SSIV sample.</p>",
    "<p><b>Replication is between independent sample sets</b>: the original three (BD174a, BD70, BD176c) and "
    "the new four (BD180c, BD117c, BD154, BD132), tested separately with the same models. The new set spans "
    "w20 to w38 on its own, so it can confirm or contradict the original direction of change without sharing "
    "a sample with it.</p>",
    "<p><b>OPA1 isoforms are not resolved by the matrices.</b> About 80% of OPA1 reads match no full GENCODE "
    "intron chain and are placed by the best-match tier, so the isoform shares in the chart are shown for "
    "completeness only. The read-level step (cassette_exon_usage.py) counts inclusion of each alternative exon on "
    "the reads that cover it. By length, MANE exons 4, 5 and 7 (108, 54, 111 nt) are the classic OPA1 exons 4, 4b "
    "and 5b.</p>",
    "<p><b>FDX2-203 is assigned by intron chain.</b> It differs from the MANE transcript by keeping the 92-nt first "
    "intron. A read that stops before intron 1 has exactly FDX2-203's intron chain, so the matrices count it there. "
    "The read-level step separates the two: retention among reads that cover intron 1, and the share of reads that "
    "stop before it.</p>",
    "<p><b>Read level, cell types only for the new four.</b> Their reads are matched to cells through the barcode "
    "tables. For the original three no deduplicated BAMs or barcode tables were found; their read-level numbers use "
    "the non-deduplicated aligned BAMs and all reads, so they appear in the all-cells panels only.</p>",
]


CAVEATS_R = [
    "<p><b>Harmony with seven samples.</b> Two samples at w20 and two at w38 come from different batches, so "
    "correcting by sample no longer removes age wholesale at the ends of the series; the middle weeks are still "
    "one sample each (w31 and w32 are close enough to read as one stage). A lower ρ with week after Harmony is "
    "expected either way; the within-sample test is the batch-free check.</p>",
    "<p><b>Which R runs are shown.</b> Uncorrected: Slingshot on the exported PCA (results/), Monocle3 from "
    "scratch (results_fromscratch/, its own PCA and UMAP), as on the earlier pages. Harmony: both tools on the "
    "exported Harmony PCA and UMAP (results/). The from-scratch Harmony run is on the VM but not used here, so "
    "that both Harmony tools see the same corrected embedding.</p>",
    "<p><b>Branch names change between runs.</b> L1, L2 ... are numbered by each fit. In the photoreceptor "
    "lineage, Slingshot and Monocle3 branches are paired between the two embeddings by the cells they share "
    "(mutual best match, Jaccard ≥ 0.5); unpaired branches are in the explorer but not in the comparison.</p>",
]
CAVEATS_R_PENDING = [
    "<p><b>Slingshot and Monocle3 are not in yet.</b> They need R on the VM (run_lr_trajectories.sh, then "
    "run_lr_trajectories_harmony.sh). Until then both embeddings show DPT only, and the before/after comparison "
    "pairs the DPT runs. Once R has run, its branches are added to the explorer and matched between the two "
    "embeddings by cell-type make-up.</p>",
]


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    qc = pd.read_csv(os.path.join(RESULTS, "qc_per_sample.csv")).set_index("sample")
    samples = sorted([s for s in TC.SAMPLES if s in qc.index], key=lambda s: TC.SAMPLES[s]["week"])
    C = json.load(open(os.path.join(ROOT, "trajectories_harmony", "comparison", "comparison.json")))
    H.EXPORT_UNCORR = os.path.join(ROOT, "r_export_lr")
    H.EXPORT_HARMONY = os.path.join(ROOT, "r_export_lr_harmony")
    payload = dict(
        samples=[dict(id=s, week=TC.SAMPLES[s]["week"], batch=TC.SAMPLES[s]["batch"], chem=TC.SAMPLES[s]["chem"],
                      set=TC.SAMPLES[s].get("set"), cells=int(qc.loc[s, "cells"]), excluded=False, available=True)
                 for s in samples],
        runs=runs_block(),
        compare=H.compare_block(C),
        replication=replication_block(),
        mito=mito_block(),
        defaultRun=DEFAULT_RUN)
    json.dump(B.clean(payload), open(PAYLOAD, "w"), separators=(",", ":"), allow_nan=False)
    print(f"payload {os.path.getsize(PAYLOAD) / 1e6:.2f} MB -> {PAYLOAD}")
    t = open(TEMPLATE).read()
    p = open(PAYLOAD).read().replace("</", "<\\/")
    inject = ("<script>window.__CAVEATS__ = " + json.dumps(CAVEATS + (CAVEATS_R if all(R_DONE.values()) else CAVEATS_R_PENDING)).replace("</", "<\\/") + ";\n"
              "window.__SUMMARY__ = " + json.dumps(summary_cards(payload["replication"])).replace("</", "<\\/")
              + ";</script>\n")
    t = t.replace('<script id="payload"', inject + '<script id="payload"', 1)
    open(OUT, "w").write(t.replace("__PAYLOAD__", p))
    print(f"-> {OUT} ({os.path.getsize(OUT) / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
