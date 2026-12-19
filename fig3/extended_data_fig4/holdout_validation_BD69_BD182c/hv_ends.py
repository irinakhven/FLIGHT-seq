#!/usr/bin/env python3
"""Stage `ends`: re-score the all19 3'-end decisions with hold-out molecules only.

The all19 filter decided every model end from in-sample molecules (end_decisions.tsv.gz). Here each
hold-out read (dedup, untrimmed BAM) is parsed exactly as evaluate_fc_terminal_ends.py parses reads
(same linker search, non-templated A count, absorbed genomic A-tract), assigned to the nearest decided
end on its strand within END_MATCH_BP, and every end with >= END_MIN_MOL hold-out molecules gets
frac_long / frac_oligo / frac_bc and a verdict from the evaluator's own verdict() (the genomic A-tract
flag is a property of the position, taken from end_decisions).

Positions where models with different decisions share an end are reported as 'mixed' and left out of
the comparison. Writes to ends/:
  <S>_ends.tsv.gz          one row per decided end position with hold-out molecules
  ends_summary.tsv         per hold-out x all19 decision: ends, molecules, median frac_long, verdict mix
  molecule_share.tsv       share of matched molecules on kept / removed_IP / removed_unsupported ends,
                           hold-outs next to the in-sample pool (n_molecules in end_decisions)
"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from hv_config import CONFIG, PATHS  # noqa: E402

sys.path.insert(0, os.path.dirname(CONFIG["END_EVALUATOR"]))
import evaluate_fc_terminal_ends as ev  # noqa: E402

E = ev.CONFIG                                       # evaluator constants (LONG_NT, OLIGO_DT, ...)
CLASS_OF = {"keep": "kept", "not_evaluated_kept": "kept", "remove_IP": "removed_IP",
            "remove_unsupported": "removed_unsupported"}


def decided_ends(path):
    d = pd.read_csv(path, sep="\t", usecols=["model_id", "contig", "strand", "mode_end", "decision", "verdict",
                                             "up_tract", "dn_tract", "asnr10_pm20", "frac_long", "n_molecules"],
                    low_memory=False)
    d = d[d.decision.isin(CLASS_OF) & d.mode_end.notna()].copy()
    d["mode_end"] = d.mode_end.astype(np.int64)
    d["cls"] = d.decision.map(CLASS_OF)
    d["tract_end"] = (np.maximum(d.up_tract, d.dn_tract) >= E["TRACT_MIN"]) | (d.asnr10_pm20 == 1)
    g = d.groupby(["contig", "strand", "mode_end"])
    pos = g.agg(n_models=("model_id", "size"), cls=("cls", lambda s: s.iloc[0] if s.nunique() == 1 else "mixed"),
                tract_end=("tract_end", "max"), insample_molecules=("n_molecules", "sum"),
                insample_frac_long=("frac_long", "median"),
                insample_verdict=("verdict", lambda s: s.mode().iloc[0])).reset_index()
    return d, pos


def parse_contig(args):
    """Hold-out reads on one contig -> per-read (end3, strand, nt, bc, absorbed) as in ev.parse_contig."""
    bam_path, contig, fasta = args
    fa = pysam.FastaFile(fasta)
    if contig not in fa.references:
        return contig, None
    L = fa.get_reference_length(contig)
    G = fa.fetch(contig).upper()
    bam = pysam.AlignmentFile(bam_path, "rb")
    if contig not in bam.references:
        return contig, None
    from array import array
    rec = dict(end3=array("i"), strand=array("b"), nt=array("h"), bc=array("b"), absorbed=array("h"))
    tcache = {}
    for aln in bam.fetch(contig):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        rev = aln.is_reverse
        end3 = aln.reference_start if rev else aln.reference_end
        cig = aln.cigartuples or []
        seq = aln.query_sequence or ""
        if rev:
            k = cig[0][1] if cig and cig[0][0] == 4 else 0
            clip = ev.revcomp(seq[max(0, k - E["CLIP_SCAN"]):k]) if k else ""
        else:
            k = cig[-1][1] if cig and cig[-1][0] == 4 else 0
            clip = seq[len(seq) - k:len(seq) - k + E["CLIP_SCAN"]] if k else ""
        u = ev.find_umi_start(clip, E["LINKER_MAX_MM"]) if clip else -1
        nt = u if u >= 0 else ev.leading_a(clip)
        key = (end3, rev)
        if key not in tcache:
            up, _ = ev.sense_context(G, L, end3, "-" if rev else "+", E["TRACT_MAX_LEN"] + 4, 0)
            tcache[key] = ev.tract_ending_at(up, E["TRACT_NONA_FRAC"], E["TRACT_MAX_LEN"])
        rec["end3"].append(end3)
        rec["strand"].append(1 if rev else 0)
        rec["nt"].append(min(nt, 32000))
        rec["bc"].append(1 if u >= 0 else 0)
        rec["absorbed"].append(tcache[key])
    out = {k: np.frombuffer(v, dtype={"i": np.int32, "b": np.int8, "h": np.int16}[v.typecode]).copy()
           for k, v in rec.items()}
    return contig, out


def match_reads(reads, pos_contig, bp):
    """Nearest decided end position (same strand) within bp -> index into pos_contig, else -1."""
    idx = np.full(len(reads["end3"]), -1, dtype=np.int64)
    for s_code, s in ((0, "+"), (1, "-")):
        p = pos_contig[pos_contig.strand == s]
        if p.empty:
            continue
        order = np.argsort(p.mode_end.to_numpy())
        ppos = p.mode_end.to_numpy()[order]
        pidx = p.index.to_numpy()[order]
        sel = np.nonzero(reads["strand"] == s_code)[0]
        e = reads["end3"][sel].astype(np.int64)
        j = np.clip(np.searchsorted(ppos, e), 1, len(ppos)) if len(ppos) > 1 else np.zeros(len(e), dtype=int)
        if len(ppos) > 1:
            left, right = ppos[j - 1], ppos[np.minimum(j, len(ppos) - 1)]
            use_right = np.abs(right - e) < np.abs(e - left)
            jj = np.where(use_right, np.minimum(j, len(ppos) - 1), j - 1)
        else:
            jj = np.zeros(len(e), dtype=int)
        ok = np.abs(ppos[jj] - e) <= bp
        idx[sel[ok]] = pidx[jj[ok]]
    return idx


def score(reads, idx, pos):
    lo, hi = E["OLIGO_DT"] - E["OLIGO_TOL"], E["OLIGO_DT"] + E["OLIGO_TOL"]
    m = idx >= 0
    df = pd.DataFrame(dict(pos=idx[m], nt=reads["nt"][m].astype(int), bc=reads["bc"][m],
                           tot=reads["nt"][m].astype(int) + reads["absorbed"][m].astype(int)))
    df["long"] = df.nt >= E["LONG_NT"]
    df["oligo"] = (df.tot >= lo) & (df.tot <= hi)
    a = df.groupby("pos").agg(n_mol=("nt", "size"), frac_bc=("bc", "mean"), frac_long=("long", "mean"),
                              frac_oligo=("oligo", "mean"), nt_med=("nt", "median"))
    out = pos.loc[a.index].join(a)
    out["holdout_verdict"] = [ev.verdict(n, b, fl, fo, te, dict(E, MIN_MOL=CONFIG["END_MIN_MOL"]))
                              for n, b, fl, fo, te in zip(out.n_mol, out.frac_bc, out.frac_long,
                                                          out.frac_oligo, out.tract_end)]
    return out


def main():
    os.makedirs(PATHS["ends"], exist_ok=True)
    d, pos = decided_ends(CONFIG["END_DECISIONS"])
    print(f"[ends] {len(d):,} decided model ends at {len(pos):,} positions "
          f"({(pos.cls == 'mixed').sum():,} mixed)", flush=True)
    summaries, shares = [], []
    ins = pos[pos.cls != "mixed"].groupby("cls").insample_molecules.sum()
    shares.append((ins / ins.sum()).rename("in_sample_pool"))
    for s, h in CONFIG["HOLDOUTS"].items():
        out_path = f"{PATHS['ends']}/{s}_ends.tsv.gz"
        if os.path.exists(out_path):
            print(f"[ends] {s}: exists, reusing {out_path}")
            res = pd.read_csv(out_path, sep="\t")
        else:
            parts = []
            jobs = [(h["bam_dedup"], c, CONFIG["FASTA"]) for c in CONFIG["CONTIGS"]]
            with ProcessPoolExecutor(max_workers=CONFIG["END_WORKERS"]) as ex:
                for contig, reads in ex.map(parse_contig, jobs):
                    if reads is None:
                        continue
                    pc = pos[pos.contig == contig]
                    idx = match_reads(reads, pc, CONFIG["END_MATCH_BP"])
                    parts.append(score(reads, idx, pos))
                    print(f"[ends] {s} {contig}: {len(reads['end3']):,} reads, {(idx >= 0).sum():,} at decided ends",
                          flush=True)
            res = pd.concat(parts)
            res.to_csv(out_path + ".partial", sep="\t", index=False, compression="gzip")
            os.replace(out_path + ".partial", out_path)
        r = res[res.cls != "mixed"]
        ev_ = r[r.holdout_verdict != "low_information"]
        for cls, g in ev_.groupby("cls"):
            vc = g.holdout_verdict.value_counts(normalize=True)
            summaries.append(dict(holdout=s, all19_decision=cls, ends=len(g), molecules=int(g.n_mol.sum()),
                                  median_frac_long=g.frac_long.median(),
                                  median_insample_frac_long=g.insample_frac_long.median(),
                                  share_internal_priming=vc.get("internal_priming", 0),
                                  share_oligo_only=vc.get("oligo_only_no_tract", 0),
                                  share_IP_mixture=vc.get("real_with_IP_mixture", 0),
                                  share_supported=vc.get("supported", 0), share_ambiguous=vc.get("ambiguous", 0)))
        mol = r.groupby("cls").n_mol.sum()
        shares.append((mol / mol.sum()).rename(s))
    pd.DataFrame(summaries).to_csv(f"{PATHS['ends']}/ends_summary.tsv", sep="\t", index=False, float_format="%.4f")
    pd.concat(shares, axis=1).to_csv(f"{PATHS['ends']}/molecule_share.tsv", sep="\t", float_format="%.4f")
    print(pd.DataFrame(summaries).to_string(index=False))
    print(f"[ends] done -> {PATHS['ends']}")


if __name__ == "__main__":
    main()
