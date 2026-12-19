"""
ed9_fsm_audit.py
================
Follow-up of ed9_fsm_check.py: which claims of the Fig. 5 text and panels depend on reads that do not span the
junction they are credited with? Junction counts per library come from the assignment-reason tables (ALL = every
spliced assigned read, FSM = full-length reads only), as in ed9_fsm_check.py.

  1. Fig. 5b events: event-junction PSI (reads of the event junction / reads of all junctions sharing its donor or
     acceptor, 6-nt tolerance) per organoid stage, ALL vs FSM.
  2. Annotated-isoform switches (nova05, 588 non-3'-bias): share of the organoid-dominant isoform among organoid-top +
     retina-top reads in w26-38 libraries, ALL vs FSM; a switch holds when the organoid top still has >= 50%.
  3. Text numbers restricted to organoid-biased key junctions that stay organoid-biased with FSM reads:
     fetal absence (73%), fetal organoid-like use (4%), Iso-Seq use (11%).
Outputs (OUT): fig5b_events_fsm.tsv, switches_fsm.tsv, text_numbers_fsm.json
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
    "CHECK": Path(os.environ.get("ED9_CHECK", HERE / "data/fsm_check")),
    "RK_DIR": Path(os.environ.get("RK_DIR", AN / "results_known_isoforms")),
    "RH_DIR": Path(os.environ.get("RH_DIR", AN / "results_highlights")),
    "R4_DIR": Path(os.environ.get("R4_DIR", AN / "results")),
    "STAGES": {"early": ["BD174a", "BD180c", "BD201c"], "adult": ["BD132", "BD176c", "BD178b", "BD209c"]},
    "SWITCH_LIBS_EXCLUDE": ["BD174a", "BD180c", "BD201c"],        # nova05 organoid shares are w26-38
    "SHIFT_NT": 6,
    "EVENTS": {"STX3": "chr11:59803301-59803839(+)", "SAMD11": "chr1:933974-935771(+)",
               "CAMK1D": "chr10:12432034-12553224(+)", "CACNA2D4": "chr12:1797536-1799999(-)",
               "KIF21A": "chr12:39311554-39318072(-)", "GABBR2": "chr9:98389005-98394174(-)"},
}
# ============================================================================
import json
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(HERE))
import ed9_fsm_check as fc  # noqa: E402

PAT = re.compile(r"(chr[^:]+):(\d+)-(\d+)\(([+-])\)")


def parse(j):
    c, a, b, s = PAT.match(j).groups(); return c, int(a), int(b), s


def site_groups(cfg, events):
    """all chain introns sharing the donor or acceptor (within SHIFT_NT) of each event junction"""
    st = pd.read_csv(fc.CONFIG["NOVA_DIR"] / "chain_structures.tsv.gz", sep="\t")
    ev = {g: parse(j) for g, j in events.items()}
    chroms = {v[0] for v in ev.values()}
    st = st[st.chrom.isin(chroms)]
    groups = {g: set() for g in events}
    for r in st.itertuples():
        s = [int(x) for x in str(r.starts).split(",")]; e = [int(x) for x in str(r.ends).split(",")]
        ex = sorted(zip(s, e))
        for i in range(len(ex) - 1):
            a, b = ex[i][1] + 1, ex[i + 1][0] - 1
            for g, (c, ea, eb, es) in ev.items():
                if r.chrom == c and r.strand == es and (abs(a - ea) <= cfg["SHIFT_NT"] or abs(b - eb) <= cfg["SHIFT_NT"]):
                    groups[g].add(f"{c}:{a}-{b}({es})")
    return groups


def stage_of(lib, cfg):
    return next((s for s, ls in cfg["STAGES"].items() if lib in ls), "intermediate")


def events(cfg):
    groups = site_groups(cfg, cfg["EVENTS"])
    needed = set().union(*groups.values())
    C = fc.junction_counts(fc.CONFIG, needed)
    C["stage"] = [stage_of(l, cfg) for l in C.lib]
    rows = []
    for g, j in cfg["EVENTS"].items():
        ev = parse(j)
        near = {x for x in groups[g] if abs(parse(x)[1] - ev[1]) <= cfg["SHIFT_NT"] and abs(parse(x)[2] - ev[2]) <= cfg["SHIFT_NT"]}
        for stg, d in C[C.junction.isin(groups[g])].groupby("stage"):
            for arm in ["ALL", "FSM"]:
                num = d[d.junction.isin(near)][arm].sum(); den = d[arm].sum()
                rows.append(dict(gene=g, junction=j, stage=stg, arm=arm, event_reads=num, site_reads=den,
                                 psi=num / den if den >= 20 else np.nan))
    return pd.DataFrame(rows)


def switches(cfg):
    S = pd.read_csv(cfg["RK_DIR"] / "known_isoform_switches.tsv", sep="\t")
    S = S[S.identifiable_and_covered & (S.category != "3prime_bias_risk")]
    libs = [l for l in fc.CONFIG["LIBS"] if l not in cfg["SWITCH_LIBS_EXCLUDE"]]
    tabs = []
    for lib in libs:
        t = pd.read_csv(fc.CONFIG["SAMPLES_DIR"] / lib / f"{lib}_joint_isoform_reason_counts.tsv", sep="\t",
                        usecols=["transcript_id"] + fc.CONFIG["SPLICED_REASONS"]).set_index("transcript_id")
        tabs.append(pd.DataFrame({"ALL": t[fc.CONFIG["SPLICED_REASONS"]].sum(axis=1), "FSM": t.fsm_exact}))
    T = sum(t.reindex(sorted(set().union(*[x.index for x in tabs]))).fillna(0) for t in tabs)
    out = S[["gene", "category", "org_top", "ret_top", "org_top_share", "ret_share_of_org_top"]].copy()
    for arm in ["ALL", "FSM"]:
        o = T[arm].reindex(out.org_top).fillna(0).to_numpy(); r = T[arm].reindex(out.ret_top).fillna(0).to_numpy()
        out[f"org_top_{arm}"] = o; out[f"ret_top_{arm}"] = r
        out[f"org_frac_{arm}"] = np.where(o + r >= 20, o / np.maximum(o + r, 1), np.nan)
    out["holds_FSM"] = out.org_frac_FSM >= 0.5
    return out


def text_numbers(cfg):
    P = pd.read_csv(cfg["CHECK"] / "fsm_check_junctions.tsv.gz", sep="\t")
    K = pd.read_csv(cfg["RK_DIR"] / "fetal/novel_key_junctions_fetal_psi.tsv.gz", sep="\t")
    I = pd.read_csv(cfg["RH_DIR"] / "novel_chains_isoseq_check.tsv.gz", sep="\t")
    nm = pd.read_csv(cfg["R4_DIR"] / "chain_names.tsv", sep="\t").set_index("chain_name").chain_id
    K["chain_id"] = K.chain_name.map(nm)
    K = K.merge(I[["chain_id", "isoseq_key_psi", "isoseq_key_denominator"]], on="chain_id", how="left")
    K = K.merge(P[["junction", "cls_FSM", "psi_FSM"]], left_on="key_junction", right_on="junction", how="left")
    out = {}
    for nm_, sel in [("nova04_biased", K.retina_chain_class == "organoid_biased"),
                     ("biased_and_FSM_biased", (K.retina_chain_class == "organoid_biased") & (K.cls_FSM == "organoid_biased"))]:
        d = K[sel]; f = d[d.fetal_call != "no_fetal_coverage"]
        iso = d[d.isoseq_key_denominator >= 10]
        out[nm_] = dict(n=int(len(d)), fetal_covered=int(len(f)),
                        fetal_absent=round(float((f.fetal_all_psi <= 0.02).mean()), 3),
                        fetal_organoid_like=round(float((f.fetal_call == "fetal_shared").mean()), 3),
                        isoseq_covered=int(len(iso)), isoseq_used=round(float((iso.isoseq_key_psi > 0.1).mean()), 3))
    return out


def main(cfg=CONFIG):
    out = cfg["CHECK"]; out.mkdir(parents=True, exist_ok=True)
    E = events(cfg); E.to_csv(out / "fig5b_events_fsm.tsv", sep="\t", index=False)
    print(E.pivot_table(index=["gene", "stage"], columns="arm", values="psi").round(3).to_string())
    W = switches(cfg); W.to_csv(out / "switches_fsm.tsv", sep="\t", index=False)
    cov = W[W.org_frac_FSM.notna()]
    sw = dict(switches=int(len(W)), fsm_covered=int(len(cov)), holds=int(cov.holds_FSM.sum()),
              holds_frac=round(float(cov.holds_FSM.mean()), 3),
              by_category=cov.groupby("category").holds_FSM.mean().round(3).to_dict())
    print(json.dumps(sw, indent=1))
    print(W[W.gene.isin(["KIF21A", "GABBR2"])].round(3).to_string())
    T = text_numbers(cfg); print(json.dumps(T, indent=1))
    json.dump(dict(switches=sw, text=T), open(out / "text_numbers_fsm.json", "w"), indent=1)


if __name__ == "__main__":
    main()
