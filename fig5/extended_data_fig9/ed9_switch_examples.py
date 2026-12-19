"""
ed9_switch_examples.py
======================
Fig. 5b bottom row, redrawn with switches between annotated isoforms that hold when organoid junctions are counted
from reads that contain them (ed9_span_audit.py): PSAP, DCTN2, CYTH1. Same drawing code as fig08_isoform_fidelity.py
(draw_structure, draw_psi); event = junction specific to the retina-dominant isoform; PSI = reads of the event junction /
reads of all junctions sharing its donor or acceptor (6-nt tolerance), per library.

Organoid PSI per library comes from FULL-LENGTH reads (fsm_exact, assignment-reason tables of the joint chain matrix):
a full-length read contains every junction of its chain, so no junction is credited to a read that does not span it.
(Per-library counts of all spanning reads are not written by the pipeline; the pooled spanning-read PSI is reported
next to it for comparison.) Retina RNA-seq and fetal retina: recount3 junction reads; Iso-Seq: Riepe 2024 models x counts.
Outputs (FIG_DIR): fig5b_switch_examples.{pdf,png}, fig5b_switch_examples_psi.tsv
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
    "SWITCHES": Path(os.environ.get("SWITCHES", AN / "results_known_isoforms/known_isoform_switches.tsv")),
    "SCRIPTS": Path(os.environ.get("FIG5_SCRIPTS", Path(__file__).resolve().parents[1] / "scripts")),
    "RECOUNT_DIR": Path(os.environ.get("RECOUNT_DIR", f"{_FLIGHTSEQ_DATA}/retina_shortread_validation/recount3")),
    "RETINA_LIBS": Path(os.environ.get("RETINA_LIBS", f"{_FLIGHTSEQ_DATA}/all19_retina_validation/retina_libraries.tsv")),
    "RIEPE_GTF": Path(os.environ.get("RIEPE_GTF", f"{_FLIGHTSEQ_DATA}/references/riepe2024/isoquant_aln.sorted.transcript_models.gtf")),
    "RIEPE_COUNTS": Path(os.environ.get("RIEPE_COUNTS", f"{_FLIGHTSEQ_DATA}/references/riepe2024/isoquant_aln.sorted.transcript_model_grouped_counts.tsv")),
    "SPAN": Path(os.environ.get("SPAN_JUNCTIONS", ROOT / "pooled/flightcollapse_063_dedup_no3p/organoids_pooled.junctions.tsv.gz")),
    "FIG_DIR": Path(os.environ.get("FIG_DIR", HERE / "figures")),
    "GENES": ["PSAP", "DCTN2", "CYTH1"],
    "STUDIES": ["SRP015336", "SRP098761", "SRP222833"], "FETAL_PROJECT": "SRP119766",
    "WEEK": {"BD174a": 20, "BD180c": 20, "BD201c": 21, "BD67": 26, "BD14": 27, "BD166b": 28, "BD206a": 28, "BD207a": 28,
             "BD208a": 28, "BD70": 28, "BD45_FS_ctrl": 29, "BD46": 29, "BD117c": 31, "BD154": 32, "BD132": 38, "BD176c": 38,
             "BD178b": 38, "BD209c": 38},
    "SHIFT_NT": 6, "MIN_COV": 20, "MIN_DEN_ISOSEQ": 10,
}
# ============================================================================
import re
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, str(CONFIG["SCRIPTS"])); sys.path.insert(0, str(HERE))
import fig08_isoform_fidelity as f8  # noqa: E402
import ed9_fsm_check as fc  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

PAT = re.compile(r"(chr[^:]+):(\d+)-(\d+)\(([+-])\)")


def jp(j):
    c, a, b, s = PAT.match(j).groups(); return c, s, int(a), int(b)


def chain_introns(st, cid):
    r = st.loc[cid]; ex = sorted(zip(map(int, r.starts.split(",")), map(int, r.ends.split(","))))
    return r.chrom, r.strand, ex, [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)]


def near(a, b, ea, eb, t):
    return (abs(a - ea) <= t) or (abs(b - eb) <= t), (abs(a - ea) <= t) and (abs(b - eb) <= t)


def organoid(cfg, evs, st):
    """per-library full-length-read PSI; group = chain introns sharing a site with the event junction"""
    groups = {}
    for g, (c, s, ea, eb) in evs.items():
        sub = st[(st.chrom == c) & (st.strand == s)]
        js = set()
        for cid in sub.index:
            for a, b in chain_introns(st, cid)[3]:
                if near(a, b, ea, eb, cfg["SHIFT_NT"])[0]:
                    js.add(f"{c}:{a}-{b}({s})")
        groups[g] = js
    C = fc.junction_counts(fc.CONFIG, set().union(*groups.values()))
    rows = []
    for g, (c, s, ea, eb) in evs.items():
        d = C[C.junction.isin(groups[g])]
        for lib, q in d.groupby("lib"):
            ex = [near(*jp(j)[2:], ea, eb, cfg["SHIFT_NT"])[1] for j in q.junction]
            rows.append(dict(gene=g, sample=lib, reads=q.FSM[ex].sum(), denominator=q.FSM.sum()))
    return pd.DataFrame(rows)


def short_reads(cfg, evs):
    libs = pd.read_csv(cfg["RETINA_LIBS"], sep="\t")
    stem = cfg["RECOUNT_DIR"]; p = cfg["FETAL_PROJECT"]
    ids = pd.read_csv(stem / f"sra.junctions.{p}.ALL.ID.gz", sep="\t").rail_id.tolist()
    md = pd.read_csv(stem / f"sra.sra.{p}.MD.gz", sep="\t", usecols=["rail_id", "external_id", "sample_attributes", "sample_title"])
    md["matrix_col"] = md.rail_id.map({r: i + 1 for i, r in enumerate(ids)})
    md["region"] = md.sample_attributes.str.extract(r"region;;([^|]+)")[0].str.strip()
    md["age_days"] = md.sample_title.str.extract(r"D(\d+)")[0].astype(int)
    fet = md[md.region == "whole retina"]
    libs = pd.concat([libs[["external_id", "project", "matrix_col"]],
                      pd.DataFrame({"external_id": fet.external_id, "project": p, "matrix_col": fet.matrix_col})])
    rows = []
    for proj in cfg["STUDIES"] + [p]:
        st_ = stem / f"sra.junctions.{proj}.ALL"
        rr = pd.read_csv(f"{st_}.RR.gz", sep="\t", usecols=[0, 1, 2, 4], low_memory=False); rr.columns = ["chrom", "start", "end", "strand"]
        hits = {}
        for g, (c, s, ea, eb) in evs.items():
            m = (rr.chrom == c) & (rr.strand == s) & (((rr.start - ea).abs() <= cfg["SHIFT_NT"]) | ((rr.end - eb).abs() <= cfg["SHIFT_NT"]))
            for r in np.where(m)[0]:
                hits.setdefault(r + 1, []).append((g, near(rr.start.iat[r], rr.end.iat[r], ea, eb, cfg["SHIFT_NT"])[1]))
        mm = pd.read_csv(f"{st_}.MM.gz", sep=r"\s+", comment="%", header=None, names=["r", "c", "v"]).iloc[1:]
        mm = mm[mm.r.isin(hits)]
        col2id = dict(zip(libs[libs.project == proj].matrix_col, libs[libs.project == proj].external_id))
        acc = defaultdict(lambda: [0.0, 0.0])
        for r, c_, v in mm.itertuples(index=False):
            if c_ in col2id:
                for g, exact in hits[r]:
                    acc[(g, col2id[c_])][1] += v
                    if exact:
                        acc[(g, col2id[c_])][0] += v
        rows += [dict(gene=g, sample=s_, reads=n, denominator=d) for (g, s_), (n, d) in acc.items()]
    for proj in cfg["STUDIES"]:   # libraries without reads at the site
        for e in libs[libs.project == proj].external_id:
            for g in evs:
                rows.append(dict(gene=g, sample=e, reads=0.0, denominator=0.0))
    R = pd.DataFrame(rows).groupby(["gene", "sample"], as_index=False).sum()
    meta = pd.concat([pd.DataFrame({"sample": libs[libs.project.isin(cfg["STUDIES"])].external_id, "kind": "retina"}),
                      pd.DataFrame({"sample": fet.external_id, "kind": "fetal", "week": fet.age_days / 7})])
    return R, meta


def isoseq(cfg, evs):
    tx = {}
    pt = re.compile(r'transcript_id "([^"]+)"')
    with open(cfg["RIEPE_GTF"]) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if f[2] == "exon":
                tx.setdefault(pt.search(f[8]).group(1), [f[0], f[6], []])[2].append((int(f[3]), int(f[4])))
    cnt = pd.read_csv(cfg["RIEPE_COUNTS"], sep="\t").rename(columns={"#feature_id": "transcript_id"}).set_index("transcript_id")
    acc = defaultdict(lambda: [0.0, 0.0])
    for t, (c, s, ex) in tx.items():
        ex = sorted(ex)
        for a, b in [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)]:
            for g, (ec, es, ea, eb) in evs.items():
                if c == ec and s == es:
                    grp, exact = near(a, b, ea, eb, cfg["SHIFT_NT"])
                    if grp and t in cnt.index:
                        for k, col in enumerate(["s1", "s2", "s3"]):
                            v = float(cnt.loc[t].iloc[k])
                            acc[(g, f"Riepe_{col}")][1] += v
                            if exact:
                                acc[(g, f"Riepe_{col}")][0] += v
    return pd.DataFrame([dict(gene=g, sample=s_, reads=n, denominator=d) for (g, s_), (n, d) in acc.items()])


def pooled_span(cfg, evs):
    S = pd.read_csv(cfg["SPAN"], sep="\t", usecols=["contig", "strand", "donor", "acceptor", "n_mols"])
    out = {}
    for g, (c, s, ea, eb) in evs.items():
        q = S[(S.contig == c) & (S.strand == s)]
        a, b = q.donor + 1, q.acceptor
        grp = ((a - ea).abs() <= cfg["SHIFT_NT"]) | ((b - eb).abs() <= cfg["SHIFT_NT"])
        ex = ((a - ea).abs() <= cfg["SHIFT_NT"]) & ((b - eb).abs() <= cfg["SHIFT_NT"])
        out[g] = (q.n_mols[ex].sum(), q.n_mols[grp].sum())
    return out


def main(cfg=CONFIG):
    out = cfg["FIG_DIR"]; out.mkdir(parents=True, exist_ok=True)
    SW = pd.read_csv(cfg["SWITCHES"], sep="\t").set_index("gene")
    evs = {g: jp(SW.loc[g, "ret_top_junction"]) for g in cfg["GENES"]}
    st = pd.read_csv(fc.CONFIG["NOVA_DIR"] / "chain_structures.tsv.gz", sep="\t").set_index("chain_id")
    O = organoid(cfg, evs, st)
    R, meta = short_reads(cfg, evs)
    L = isoseq(cfg, evs)
    E = pd.concat([O, R, L], ignore_index=True)
    iso = E["sample"].str.startswith("Riepe_")
    E["psi"] = np.where(E.denominator >= np.where(iso, cfg["MIN_DEN_ISOSEQ"], cfg["MIN_COV"]), E.reads / E.denominator.replace(0, np.nan), np.nan)
    stage = lambda w: "early" if w <= 21 else "intermediate" if w <= 32 else "adult"   # noqa: E731
    S = pd.concat([pd.DataFrame({"sample": list(cfg["WEEK"]), "kind": "organoid", "stage": [stage(w) for w in cfg["WEEK"].values()],
                                 "week": list(cfg["WEEK"].values())}),
                   meta.assign(stage=meta.kind),
                   pd.DataFrame({"sample": [f"Riepe_s{i}" for i in (1, 2, 3)], "kind": "isoseq", "stage": "isoseq"})]).set_index("sample")
    E.merge(S, left_on="sample", right_index=True, how="left").round(4).to_csv(out / "fig5b_switch_examples_psi.tsv", sep="\t", index=False)
    sp = pooled_span(cfg, evs)
    for g in cfg["GENES"]:
        q = E[(E.gene == g) & E["sample"].isin(cfg["WEEK"])]
        print(f"{g}: organoid full-length PSI median {q.psi.median():.3f} (pooled {q.reads.sum() / q.denominator.sum():.3f}); "
              f"pooled spanning {sp[g][0] / sp[g][1]:.3f} ({sp[g][0]:.0f}/{sp[g][1]:.0f}); "
              f"retina median {E[(E.gene == g) & E['sample'].isin(S.index[S.kind == 'retina'])].psi.median():.3f}; "
              f"fetal median {E[(E.gene == g) & E['sample'].isin(S.index[S.kind == 'fetal'])].psi.median():.3f}; "
              f"Iso-Seq {E[(E.gene == g) & iso].psi.round(3).tolist()}")
    # ---------------- figure: fig08 layout of one event group
    cfg8 = dict(f8.CONFIG); cfg8["NUCLEI"] = {}; cfg8["FETAL"] = True
    f8.style(cfg8)
    W, H = 7.2, 0.4 + 0.62 * len(cfg["GENES"]) + 0.55
    fig = plt.figure(figsize=(W, H)); fs = cfg8["SIZES"]; C = cfg8["COLORS"]
    ax_in = lambda x, top, w, h: fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H])   # noqa: E731
    txt = lambda x, top, t, **k: fig.text(x / W, 1 - top / H, t, **k)                      # noqa: E731
    txt(0.0, 0.0, cfg8["GROUP_TITLES"]["known_switch"], fontweight="bold", va="top", fontsize=fs[0])
    t = 0.22; row = 0.62; axes = []
    for i, g in enumerate(cfg["GENES"]):
        r = SW.loc[g]
        chrom, strand, exA, _ = chain_introns(st, r.ret_top); _, _, exB, _ = chain_introns(st, r.org_top)
        c_, s_, ea, eb = evs[g]
        grp = [(a, b) for cid in [r.ret_top, r.org_top] for a, b in chain_introns(st, cid)[3] if near(a, b, ea, eb, cfg["SHIFT_NT"])[0]]
        span = (min(a for a, b in grp), max(b for a, b in grp))
        axs = ax_in(2.45, t + 0.06, 2.6, row - 0.16); axp = ax_in(5.75, t + 0.06, 1.42, row - 0.2)
        Lw = f8.draw_structure(axs, cfg8, chrom, strand, exA, exB, "retina", "organoid", C["retina"], C["adult"], span)
        txt(0.18, t + 0.1, g, fontstyle="italic", va="top", fontsize=fs[0])
        what = "organoid: new combination of\nannotated junctions" if str(r.org_top_class).startswith("fc_") else "annotated, ret.-dominant"
        txt(0.18, t + 0.29, what, va="top", fontsize=fs[2], color="0.3")
        txt(0.18, t + 0.43 + (0.12 if "\n" in what else 0), f"{chrom}, {Lw / 1000:.1f} kb shown", va="top", fontsize=fs[2], color="0.5")
        f8.draw_psi(axp, cfg8, S, E[E.gene == g][["sample", "reads", "denominator", "psi"]], show_x=(i == len(cfg["GENES"]) - 1))
        axes.append(axp); t += row
    axes[0].set_title("Event junction usage", fontsize=fs[0], pad=4)
    pa = axes[-1]
    pa.annotate("Organoid, wk", xy=(0.9, -1.3), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=fs[1])
    pa.annotate("Fetal", xy=(3, -1.3), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=fs[1])
    pa.annotate("Adult retina", xy=(4.75, -1.3), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=fs[1])
    for fmt in ["pdf", "png"]:
        fig.savefig(out / f"fig5b_switch_examples.{fmt}")


if __name__ == "__main__":
    main()
