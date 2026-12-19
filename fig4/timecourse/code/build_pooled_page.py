"""Page for the pooled hybrid-catalogue timecourse: one artifact, std11 / std13 / std19 switch.

    python build_pooled_page.py
        (after lr_isoform_timecourse.py, lr_trajectories.py, lr_trajectories_harmony.py and
         compare_harmony.py for every group, and compare_groupings.py)

Writes PAGE_DIR/
    lr_pooled_timecourse.html      template + the cross-group payload (inline)
    <group>.json                   one payload per group, fetched by the page when selected
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import importlib.util
import json
import os
import re
import gzip

import numpy as np
import pandas as pd

# =============================================================================
# CONFIG
# =============================================================================
ROOT = f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled"
CODE = os.path.dirname(os.path.abspath(__file__))
GROUPS = ["std11", "std13", "std19"]
GROUP_LABEL = {"std11": "std11 · selected", "std13": "std13 · standard chemistry",
               "std19": "std19 · all samples"}
DEFAULT_GROUP = "std13"
PAGE_DIR = os.path.join(ROOT, "page")
TEMPLATE = os.path.join(CODE, "page", "lr_pooled_template.html")
GENCODE_GTF = f"{_FLIGHTSEQ_DATA}/oranoids_matrices/gencode.v49.tx_exon_cds.gtf.gz"   # exon / CDS structures
R_DONE = {g: {"uncorrected": True, "harmony": True} for g in GROUPS}
MITO_GENES = ["FDX2", "OPA1"]
MITO_UNITS = ["All_cells", "Photoreceptor_lineage", "Rod_photoreceptors", "Cone_photoreceptors",
              "Photoreceptor_precursors", "Muller_glia", "Bipolar_cells", "Amacrine_cells"]
MITO_MAX_ISOFORMS = 5
SENS_UNITS = ["All_cells", "Photoreceptor_lineage", "Cone_photoreceptors", "Rod_photoreceptors",
              "Photoreceptor_precursors", "Bipolar_cells", "Muller_glia", "Progenitor_glia", "Interneurons"]
AXIS_UNITS = ["All_cells", "Photoreceptor_lineage", "Rod_photoreceptors", "Cone_photoreceptors",
              "Photoreceptor_precursors", "Muller_glia", "Bipolar_cells", "Interneurons", "Progenitor_glia"]
# =============================================================================


def _load(name, path, env=None):
    if env:
        os.environ.update(env)
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


B = _load("build_lr_page", os.path.join(CODE, "build_lr_page.py"))
H = _load("build_lr_page_harmony", os.path.join(CODE, "build_lr_page_harmony.py"))
H.B = B


def tc_for(g):
    return _load(f"tc_{g}", os.path.join(CODE, "lr_isoform_timecourse.py"), {"LR_GROUP": g})


def gencode_structures(enst_ids):
    want = set(enst_ids)
    T = {}
    if not want or not os.path.exists(GENCODE_GTF):
        return T
    with gzip.open(GENCODE_GTF, "rt") as fh:
        for l in fh:
            m = re.search(r'transcript_id "(ENST\d+)', l)
            if not m or m.group(1) not in want:
                continue
            f = l.split("\t")
            k = m.group(1)
            if f[2] == "transcript":
                T[k] = dict(strand=f[6], chrom=f[0], exons=[], cds=[], mane='"MANE_Select"' in f[8])
            elif f[2] == "exon" and k in T:
                T[k]["exons"].append([int(f[3]), int(f[4])])
            elif f[2] == "CDS" and k in T:
                T[k]["cds"].append([int(f[3]), int(f[4])])
    for t in T.values():
        t["exons"].sort(); t["cds"].sort()
    return T


def mito_block(TC, res):
    pb = pd.read_pickle(os.path.join(res, "cache", "pseudobulk.pkl"))
    meta = pb["meta"]
    ann = TC.annotation()
    samples = sorted(pb["ncell"].columns, key=lambda s: TC.SAMPLES[s]["week"])
    tiers = []
    for s in samples:
        p = TC.sample_paths(s)["iso_reason"]
        if os.path.exists(p):
            r = pd.read_csv(p, sep="\t", index_col=0)
            r = r[r.index.isin(meta.index[meta.associated_gene.isin(MITO_GENES)])]
            r["sample"] = s
            tiers.append(r)
    tiers = pd.concat(tiers) if tiers else pd.DataFrame()
    out = {}
    for g in MITO_GENES:
        tids = meta.index[meta.associated_gene == g]
        tot = pb["iso"]["All_cells"].reindex(columns=tids).fillna(0).sum(0).sort_values(ascending=False)
        top = [t for t in tot.index if tot[t] > 0][:MITO_MAX_ISOFORMS]
        struct = gencode_structures([str(ann.loc[t, "gencode_enst"]) for t in top
                                     if isinstance(ann.loc[t, "gencode_enst"], str)])
        gt = tiers[tiers.index.isin(tids)] if len(tiers) else tiers
        isoforms = []
        for t in top:
            st = struct.get(str(ann.loc[t, "gencode_enst"]))
            tt = gt[gt.index == t] if len(gt) else gt
            isoforms.append(dict(id=t, name=str(ann.loc[t, "transcript_name"]), type=str(ann.loc[t, "transcript_type"]),
                                 source=str(ann.loc[t, "source"]), mane=bool(ann.loc[t, "mane_select"]),
                                 exons=st["exons"] if st and ann.loc[t, "source"] != "flightcollapse" else None,
                                 cds=st["cds"] if st and ann.loc[t, "source"] != "flightcollapse" else None,
                                 reads=int(tot[t]),
                                 fsm=int(tt.fsm_exact.sum()) if len(tt) else None,
                                 bestmatch=int(tt.fb_bestmatch.sum()) if len(tt) else None,
                                 total=int(tt.total.sum()) if len(tt) else None))
        gene_tier = dict(fsm=int(gt.fsm_exact.sum()), bestmatch=int(gt.fb_bestmatch.sum()),
                         mono=int(gt.monoexon.sum()), total=int(gt.total.sum())) if len(gt) else None
        units = {}
        for u in MITO_UNITS:
            if u not in pb["iso"]:
                continue
            X = pb["iso"][u].reindex(columns=tids).fillna(0)
            ss = [s for s in samples if s in X.index]
            gr = X.loc[ss].sum(1)
            share = {t: [round(float(X.loc[s, t] / gr[s]), 4) if gr[s] > 0 else None for s in ss] for t in top}
            stats_ = {}
            f = os.path.join(res, "units", f"{u}_isoform_usage_timecourse.csv.gz")
            if os.path.exists(f):
                d = pd.read_csv(f, usecols=["transcript_id", "tier", "delta_usage_w20_w38", "p", "fdr",
                                            "gene_log2fc", "gene_status"])
                d = d[d.transcript_id.isin(top)].set_index("transcript_id")
                stats_ = {t: dict(tier=d.loc[t, "tier"], delta=float(d.loc[t, "delta_usage_w20_w38"]),
                                  p=float(d.loc[t, "p"]), fdr=float(d.loc[t, "fdr"]),
                                  gene_lfc=float(d.loc[t, "gene_log2fc"]), gene_status=d.loc[t, "gene_status"])
                          for t in top if t in d.index}
            units[u] = dict(samples=ss, gene_reads=[int(v) for v in gr],
                            cells=[int(pb["ncell"].loc[u, s]) for s in ss], share=share, stats=stats_)
        strand = next((v["strand"] for v in struct.values()), None)
        out[g] = dict(isoforms=isoforms, units=units, tier=gene_tier, readlevel=None, strand=strand)
    return out


def group_payload(g):
    TC = tc_for(g)
    gd = os.path.join(ROOT, g)
    res = os.path.join(gd, "results")
    B.TC = TC
    B.RESULTS_DIR = res
    qc = pd.read_csv(os.path.join(res, "qc_per_sample.csv")).set_index("sample")
    cells = pd.read_csv(os.path.join(res, "cells.csv.gz"), index_col=0)
    comp = pd.crosstab(cells["sample"], cells["cell_type"])
    samples = sorted([s for s in TC.SAMPLES if s in qc.index], key=lambda s: (TC.SAMPLES[s]["week"], s))
    P = dict(group=g, label=GROUP_LABEL[g],
             samples=[dict(id=s, week=TC.SAMPLES[s]["week"], stage=TC.SAMPLES[s]["stage"],
                           batch=TC.SAMPLES[s]["batch"], chem=TC.SAMPLES[s]["chem"],
                           std=TC.SAMPLES[s]["chem"] == "STD", test=bool(TC.SAMPLES[s].get("test", True)),
                           cells=int(qc.loc[s, "cells"]), barcodes=int(qc.loc[s, "barcodes"]),
                           median_umi=float(qc.loc[s, "median_iso_umi"]), median_iso=float(qc.loc[s, "median_isoforms"]),
                           excluded=False, available=True) for s in samples],
             composition=dict(types=list(comp.columns), samples=list(comp.index),
                              counts=comp.values.tolist()))
    summ = pd.read_csv(os.path.join(res, "summary_per_unit.csv"))
    P["calls"] = summ[summ.tested == True][["unit", "n_samples", "cells", "genes_tested", "genes_changing",
                                             "dtu_isoforms_tested", "dtu_pi0", "dtu_isoforms_fdr",
                                             "dtu_isoforms_candidate", "usage_only_genes", "switch_genes"]].to_dict("records")
    sd = os.path.join(res, "sensitivity")
    if os.path.exists(os.path.join(sd, "sensitivity_summary.csv")):
        s = pd.read_csv(os.path.join(sd, "sensitivity_summary.csv"))
        P["sensitivity"] = s[s.unit.isin(SENS_UNITS)][["design", "sample_varied", "unit", "n_samples", "dtu_pi0",
                                                        "dtu_isoforms_fdr", "dtu_isoforms_candidate",
                                                        "usage_only_genes", "genes_changing"]].to_dict("records")
        a = pd.read_csv(os.path.join(sd, "axis_positions.csv"))
        P["axis"] = a[a.unit.isin(AXIS_UNITS)].to_dict("records")
    # trajectories, both embeddings
    runs = {}
    for run, exp, traj in (("uncorrected", "r_export_lr", "trajectories"),
                           ("harmony", "r_export_lr_harmony", "trajectories_harmony")):
        B.EXPORT_DIR = os.path.join(gd, exp)
        B.TRAJ_DIR = os.path.join(gd, traj)
        if not os.path.isdir(B.EXPORT_DIR):
            continue
        units = {u: B.unit_block(u) for u in B.UNITS if os.path.exists(os.path.join(B.EXPORT_DIR, u, "unit.json"))}
        runs[run] = dict(units=units, toolSummary=B.tool_summary(), rDone=R_DONE[g][run])
    P["runs"] = runs
    cj = os.path.join(gd, "trajectories_harmony", "comparison", "comparison.json")
    if os.path.exists(cj) and len(runs) == 2:
        H.EXPORT_UNCORR = os.path.join(gd, "r_export_lr")
        H.EXPORT_HARMONY = os.path.join(gd, "r_export_lr_harmony")
        P["compare"] = H.compare_block(json.load(open(cj)))
    P["mito"] = mito_block(TC, res)
    tj = os.path.join(ROOT, "comparison", "tracked_isoforms.json")
    if os.path.exists(tj):
        T = pd.read_json(tj)
        P["tracked"] = T[T.group == g].drop(columns="group").to_dict("records")
    P["defaultRun"] = "uncorrected"
    return P


def root_payload(groups):
    cd = os.path.join(ROOT, "comparison")
    out = dict(groups={g: dict(label=GROUP_LABEL[g], samples=[s["id"] for s in P["samples"]],
                               test=[s["id"] for s in P["samples"] if s["test"]],
                               cells=sum(s["cells"] for s in P["samples"])) for g, P in groups.items()},
               defaultGroup=DEFAULT_GROUP if DEFAULT_GROUP in groups else next(iter(groups)),
               callsByGroup={g: P["calls"] for g, P in groups.items()})
    for f, k in (("calls_per_group.csv", "calls"), ("pairwise_replication.csv", "pairs")):
        p = os.path.join(cd, f)
        if os.path.exists(p) and os.path.getsize(p) > 2:
            out[k] = pd.read_csv(p).to_dict("records")
    return out


def main():
    os.makedirs(PAGE_DIR, exist_ok=True)
    groups = {}
    for g in GROUPS:
        if not os.path.exists(os.path.join(ROOT, g, "results", "summary_per_unit.csv")):
            continue
        P = group_payload(g)
        groups[g] = P
        p = os.path.join(PAGE_DIR, f"{g}.json")
        json.dump(B.clean(P), open(p, "w"), separators=(",", ":"), allow_nan=False)
        print(f"{g}: {os.path.getsize(p) / 1e6:.2f} MB -> {p}")
    R = root_payload(groups)
    S = summary_cards(groups, R)
    t = open(TEMPLATE).read()
    inject = ("<script>window.__CAVEATS__ = " + json.dumps(CAVEATS) + ";\nwindow.__SUMMARY__ = "
              + json.dumps(S) + ";</script>\n").replace("</s" + "cript>\n<", "</s" + "cript>\n<")
    inject = inject.replace("</script>\n", ";window.__FOOT__ = " + json.dumps(FOOT) + ";</script>\n", 1)
    t = t.replace('<script id="payload"', inject + '<script id="payload"', 1)
    t = t.replace("__PAYLOAD__", json.dumps(B.clean(R), separators=(",", ":")).replace("</", "<\\/"))
    out = os.path.join(PAGE_DIR, "lr_pooled_timecourse.html")
    open(out, "w").write(t)
    print(f"-> {out} ({os.path.getsize(out) / 1e6:.2f} MB)")


FOOT = (f"Built in {_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled from prefilter_hybrid.py (cell calling), "
        "build_isoform_annotation.py (chain names), lr_isoform_timecourse.py (clustering, labels, pseudobulk tests, "
        "sensitivity), lr_trajectories.py and lr_trajectories_harmony.py (export, DPT, heatmaps), compare_harmony.py, "
        "compare_groupings.py and build_pooled_page.py · counts: FlightCollapse 0.6.3 pooled per grouping, hybrid "
        "GENCODE v49 splice-chain catalogue, UMI-corrected · labels: hybrid_chain_std13_vs_all19_comparison run 19a9f8e5b8.")

CAVEATS = [
    "<p><b>One catalogue per grouping.</b> Each grouping was pooled and collapsed on its own, so the same "
    "transcript can be one chain in std13 and split into two in std19, and chain ids never match. The comparison "
    "matches chains by gene and the GENCODE name they carry; novel chains only match when their names agree, so "
    "they are under-counted in the cross-grouping replication.</p>",
    "<p><b>The groupings are not independent.</b> std11 and std13 sit inside std19 and share most of their "
    "samples. Agreement between them is partly the same cells counted twice; the useful signal is what changes "
    "when samples are added or removed, and the leave-one-out table within each grouping.</p>",
    "<p><b>Chains ignore ends.</b> A splice chain is an intron chain; alternative first or last exons that change "
    "the chain are kept apart, but alternative TSS or polyA sites inside the same terminal exon are merged. "
    "Mono-exonic and partial (ISM suffix, fragment) assignments are tracked as tiers; a high partial share in "
    "the FDX2/OPA1 table (†) means the call leans on reads that do not cover the whole chain.</p>",
    "<p><b>Labels come from the notebook.</b> Cells the notebook labelled exactly keep their label; others take a "
    "kNN vote in this grouping's Harmony space and are left out of the tests when the vote is below 0.6. "
    "Cell-type boundaries therefore match the earlier std13 / all19 comparison, not a fresh annotation.</p>",
    "<p><b>Chemistry is confounded with week in std19.</b> The non-standard samples are not spread evenly over "
    "the weeks, so a sample that sits off the age axis may be chemistry or batch, not development. The "
    "ribodepleted sample is embedded with the others but never tested.</p>",
    "<p><b>Week is the only design variable.</b> Tests are pseudobulk per sample (quasi-Poisson for genes, "
    "limma-trend on the empirical logit for usage) with week as a continuous covariate; most weeks have one "
    "sample, so a single odd sample can move many calls, which is what the leave-one-out table shows.</p>",
]


def summary_cards(groups, R):
    cards = []
    get = lambda g, u: next((r for r in groups[g]["calls"] if r["unit"] == u), None)
    u = "Photoreceptor_lineage"
    have = [g for g in groups if get(g, u)]
    if have:
        parts = [f"{g}: <b>{int(get(g, u)['dtu_isoforms_fdr'])}</b> FDR / {int(get(g, u)['dtu_isoforms_candidate'])} candidate "
                 f"(π0 {get(g, u)['dtu_pi0']:.2f})" for g in have]
        cards.append(dict(title="Photoreceptor isoform switches", tag=["t-ok", f"{len(have)} groupings"],
                          text="Isoforms changing their share of the gene from w20 to w38 in the photoreceptor lineage. "
                               + "; ".join(parts) + "."))
    pr = [r for r in R.get("pairs", []) if r["unit"] == u and r["moving_a_tested_in_b"]]
    if pr:
        ss = [r["same_sign_in_b"] / r["moving_a_tested_in_b"] for r in pr]
        lo, hi = min(ss), max(ss)
        txt = ", ".join(f"{r['a']}→{r['b']} {100 * r['same_sign_in_b'] / r['moving_a_tested_in_b']:.0f}%" for r in pr)
        cards.append(dict(title="Direction holds across groupings",
                          tag=["t-ok" if lo >= 0.9 else "t-warn", f"{100 * lo:.0f}–{100 * hi:.0f}%"],
                          text="Of the moving photoreceptor isoforms of one grouping that are found in another, the share "
                               "that move the same way there: " + txt + "."))
    pulls = []
    for g, P in groups.items():
        S = pd.DataFrame(P.get("sensitivity", []))
        if S.empty:
            continue
        full = S[(S.design == "full") & (S.unit == u)].dtu_isoforms_fdr
        if not len(full):
            continue
        f = float(full.iloc[0])
        d = S[S.design.isin(["drop_one_middle", "drop_one_end"]) & (S.unit == u)].copy()
        if d.empty:
            continue
        d["rel"] = (d.dtu_isoforms_fdr - f) / max(f, 10)
        top = d.sort_values("rel", ascending=False).iloc[0]
        if top.rel >= 0.25:
            pulls.append(f"{g}: without <b>{top.sample_varied}</b> {int(f)} → {int(top.dtu_isoforms_fdr)}")
    if pulls:
        cards.append(dict(title="Samples that work against the trend", tag=["t-warn", f"{len(pulls)} groupings"],
                          text="Leaving these out raises the photoreceptor FDR count by a quarter or more: "
                               + "; ".join(pulls) + ". See the leave-one-out table and the age axis."))
    # samples far from their age on the photoreceptor axis, in every grouping that has them
    off = {}
    for g, P in groups.items():
        for a in P.get("axis", []):
            if a["unit"] == u and a["level"] == "isoform_usage" and abs(a["position"] - a["expected"]) > 0.25:
                off.setdefault(a["sample"], []).append((g, a["position"], a["expected"], a["week"]))
    if off:
        chem = {s["id"]: s for P in groups.values() for s in P["samples"]}
        txt = "; ".join(f"<b>{s}</b> (w{v[0][3]}, {'standard' if chem[s]['std'] else esc(chem[s]['chem'])}) sits at "
                        f"{v[0][1]:.2f} where its week predicts {v[0][2]:.2f}" + (f", in {len(v)} groupings" if len(v) > 1 else f" in {v[0][0]}")
                        for s, v in sorted(off.items(), key=lambda kv: -abs(kv[1][0][1] - kv[1][0][2])))
        cards.append(dict(title="Samples off their age", tag=["t-warn", f"{len(off)} samples"],
                          text="On the photoreceptor isoform-usage axis (0 = w20, 1 = w38): " + txt
                               + ". The non-standard chemistries otherwise sit with the standard samples of their week and batch."))
    # cell groups with calls in only one grouping
    solo = []
    units = {r["unit"] for P in groups.values() for r in P["calls"]}
    for un in sorted(units):
        n = {g: int(next((r["dtu_isoforms_fdr"] for r in P["calls"] if r["unit"] == un), 0)) for g, P in groups.items()}
        hi = [g for g in n if n[g] >= 15]
        if len(hi) == 1 and all(n[g] <= 3 for g in n if g not in hi):
            solo.append(f"{un.replace('_', ' ')}: {n[hi[0]]} in {hi[0]}, " + ", ".join(f"{n[g]} in {g}" for g in n if g != hi[0]))
    if solo:
        cards.append(dict(title="Calls in one grouping only", tag=["t-warn", "check"],
                          text="; ".join(solo) + ". Calls that appear only when samples are added usually ride on those "
                               "samples (or on the end samples, see the leave-one-out table) rather than on a shared trend."))
    return cards


def esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


if __name__ == "__main__":
    main()
