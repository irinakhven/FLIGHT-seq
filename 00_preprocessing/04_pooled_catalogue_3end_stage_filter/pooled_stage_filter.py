#!/usr/bin/env python3
"""Stage-reproducibility filter for the pooled flightcollapse run (step 3).

The pooled run's cell barcodes carry their sample (``BD67:<barcode>``), so every
pooled model's molecules can be split back by sample from the UMI matrix.

A model is PRESENT in a sample when it has >= MIN_UMI molecules there.
A model PASSES a stage when it is present in >= ceil(STAGE_FRAC * n) of that
stage's samples (early 2/2, intermediate 6/8, adult 2/3 for the current set).
RULE="any": keep a model passing at least one stage (stage-specific isoforms
survive). RULE="all": it must pass every stage.

Outputs (in the pooled run directory, prefixed <PREFIX>.stagefilt):
  .presence.tsv.gz   per model: category, gene, per-sample UMIs, per-stage n, pass flags
  .keep.txt          kept model ids
  .gtf               the pooled GTF restricted to kept models
  _umi_corrected_isoform_matrix.mtx / _isoforms.txt / _cells.txt
                     the pooled matrix restricted to kept models (WRITE_MATRIX)
  .summary.md        kept vs dropped by category and by sample molecule share

Run:  python pooled_stage_filter.py [--set KEY=VALUE ...]
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))

CONFIG = dict(
    SAMPLES_TSV=os.path.join(HERE, "samples.tsv"),
    RUN_DIR=os.path.join(HERE, "pooled", "flightcollapse_063_dedup"),
    PREFIX="organoids_pooled",
    MIN_UMI=2,
    STAGE_FRAC=2 / 3,
    RULE="any",                  # "any" | "all"
    BARCODE_SEP=":",
    WRITE_MATRIX=True,
    CHUNK=20_000_000,
)


def log(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)


def _coerce(v: str, cur):
    if isinstance(cur, bool):
        return v.lower() in ("1", "true", "yes")
    if isinstance(cur, int):
        return int(v)
    if isinstance(cur, float):
        if "/" in v:
            a, b = v.split("/", 1)
            return float(a) / float(b)
        return float(v)
    return v


def read_mtx_chunks(path: str, chunk: int):
    """Yield (row0, col0, val) int arrays from a MatrixMarket coordinate file."""
    with open(path) as fh:
        n_header = 0
        for line in fh:
            n_header += 1
            if not line.startswith("%"):
                dims = tuple(int(x) for x in line.split())
                break
    reader = pd.read_csv(path, sep=" ", header=None, skiprows=n_header, names=["r", "c", "v"],
                         dtype={"r": np.int64, "c": np.int64, "v": np.int64}, chunksize=chunk)
    yield dims
    for df in reader:
        yield df.r.to_numpy() - 1, df.c.to_numpy() - 1, df.v.to_numpy()


def md_table(df: pd.DataFrame) -> str:
    out = ["| " + " | ".join(map(str, df.columns)) + " |", "|" + "---|" * df.shape[1]]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r.values) + " |")
    return "\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    args = ap.parse_args()
    cfg = dict(CONFIG)
    for ov in args.set:
        k, v = ov.split("=", 1)
        if k not in cfg:
            sys.exit(f"unknown CONFIG key {k}")
        cfg[k] = _coerce(v, cfg[k])
    if cfg["RULE"] not in ("any", "all"):
        sys.exit("RULE must be any or all")
    log("CONFIG", cfg)

    st = pd.read_csv(cfg["SAMPLES_TSV"], sep="\t")
    samples = st["sample"].tolist()
    stage_of = dict(zip(st["sample"], st["stage"]))
    stages = list(dict.fromkeys(st.stage))
    members = {s: [x for x in samples if stage_of[x] == s] for s in stages}
    need = {s: math.ceil(cfg["STAGE_FRAC"] * len(m) - 1e-9) for s, m in members.items()}
    log("stages", {s: f"{need[s]}/{len(m)}" for s, m in members.items()})

    base = os.path.join(cfg["RUN_DIR"], cfg["PREFIX"])
    cells = [l.rstrip("\n") for l in open(base + "_cells.txt")]
    isos = [l.rstrip("\n") for l in open(base + "_isoforms.txt")]
    meta = pd.read_csv(base + "_isoform_metadata.txt", sep="\t", dtype=str).set_index("isoform")
    s_index = {s: i for i, s in enumerate(samples)}
    sep = cfg["BARCODE_SEP"]
    cell_sample = np.array([s_index.get(c.split(sep, 1)[0], -1) for c in cells], dtype=np.int64)
    n_unk = int((cell_sample < 0).sum())
    if n_unk:
        log(f"WARNING: {n_unk:,} matrix rows have no recognisable sample prefix; ignored")
    log(f"{len(cells):,} cells x {len(isos):,} models")

    nS, nI = len(samples), len(isos)
    umi = np.zeros(nS * nI, dtype=np.int64)
    ncell = np.zeros(nS * nI, dtype=np.int64)
    it = read_mtx_chunks(base + "_umi_corrected_isoform_matrix.mtx", cfg["CHUNK"])
    dims = next(it)
    if dims[0] != len(cells) or dims[1] != nI:
        sys.exit(f"matrix dims {dims[:2]} do not match cells/isoforms ({len(cells)}, {nI})")
    for r, c, v in it:
        sm = cell_sample[r]
        ok = sm >= 0
        flat = sm[ok] * nI + c[ok]
        umi += np.bincount(flat, weights=v[ok], minlength=nS * nI).astype(np.int64)
        ncell += np.bincount(flat, minlength=nS * nI)
    umi = umi.reshape(nS, nI).T
    ncell = ncell.reshape(nS, nI).T

    pres = umi >= cfg["MIN_UMI"]
    tab = pd.DataFrame(index=pd.Index(isos, name="model_id"))
    tab = tab.join(meta[["gene_name", "category", "associated_transcript", "n_exons"]])
    tab["total_umi"] = umi.sum(axis=1)
    tab["n_samples"] = pres.sum(axis=1)
    passes = []
    for s in stages:
        cols = [s_index[x] for x in members[s]]
        tab[f"n_{s}"] = pres[:, cols].sum(axis=1)
        tab[f"pass_{s}"] = (tab[f"n_{s}"] >= need[s]).astype(np.int8)
        passes.append(tab[f"pass_{s}"].to_numpy().astype(bool))
    keep = np.logical_or.reduce(passes) if cfg["RULE"] == "any" else np.logical_and.reduce(passes)
    tab["keep"] = keep.astype(np.int8)
    for i, s in enumerate(samples):
        tab[f"umi_{s}"] = umi[:, i]
    for i, s in enumerate(samples):
        tab[f"cells_{s}"] = ncell[:, i]
    out = base + ".stagefilt"
    tab.to_csv(out + ".presence.tsv.gz", sep="\t")
    kept_ids = set(tab.index[keep])
    with open(out + ".keep.txt", "w") as fh:
        fh.write("\n".join(tab.index[keep]) + "\n")
    log(f"kept {keep.sum():,} / {nI:,} models (RULE={cfg['RULE']}, MIN_UMI={cfg['MIN_UMI']})")

    # filtered GTF
    gtf_in = base + ".gtf"
    n_tx = 0
    with open(gtf_in) as fi, open(out + ".gtf", "w") as fo:
        for line in fi:
            if line[0] == "#":
                fo.write(line)
                continue
            a = line.split("\t", 8)[8] if line.count("\t") >= 8 else ""
            i = a.find('transcript_id "')
            tid = a[i + 15:a.find('"', i + 15)]
            if tid in kept_ids:
                fo.write(line)
                n_tx += line.split("\t", 3)[2] == "transcript"
    log(f"filtered GTF: {n_tx:,} transcripts -> {out}.gtf")

    if cfg["WRITE_MATRIX"]:
        newcol = np.full(nI, -1, dtype=np.int64)
        newcol[keep] = np.arange(int(keep.sum()))
        it = read_mtx_chunks(base + "_umi_corrected_isoform_matrix.mtx", cfg["CHUNK"])
        next(it)
        body = out + "_umi_corrected_isoform_matrix.mtx.body"
        nnz = 0
        with open(body, "w") as fb:
            for r, c, v in it:
                m = newcol[c] >= 0
                pd.DataFrame({"r": r[m] + 1, "c": newcol[c[m]] + 1, "v": v[m]}).to_csv(
                    fb, sep=" ", header=False, index=False)
                nnz += int(m.sum())
        with open(out + "_umi_corrected_isoform_matrix.mtx", "w") as fh, open(body) as fb:
            fh.write("%%MatrixMarket matrix coordinate integer general\n")
            fh.write(f"{len(cells)} {int(keep.sum())} {nnz}\n")
            shutil.copyfileobj(fb, fh, 64 << 20)
        os.remove(body)
        ent = range(nnz)
        with open(out + "_isoforms.txt", "w") as fh:
            fh.write("\n".join(np.array(isos)[keep]) + "\n")
        with open(out + "_cells.txt", "w") as fh:
            fh.write("\n".join(cells) + "\n")
        meta.loc[np.array(isos)[keep]].to_csv(out + "_isoform_metadata.txt", sep="\t")
        log(f"filtered matrix: {len(ent):,} entries")

    # summary
    cat = tab.groupby("category").agg(models=("keep", "size"), kept=("keep", "sum"))
    cat["kept_frac"] = (cat.kept / cat.models).round(3)
    cat = cat.sort_values("models", ascending=False).reset_index()
    stage_tab = pd.DataFrame([{"stage": s, "samples": len(members[s]), "need": need[s],
                               "models_passing": int(tab[f"pass_{s}"].sum())} for s in stages])
    combo = tab[[f"pass_{s}" for s in stages]].astype(str).agg("".join, axis=1)
    combo = combo.value_counts().rename_axis("pass_" + "".join(x[0] for x in stages)).reset_index(name="models")
    share = pd.DataFrame([{"sample": s, "stage": stage_of[s], "umi_total": int(umi[:, i].sum()),
                           "umi_kept_frac": float(umi[keep, i].sum() / max(umi[:, i].sum(), 1)),
                           "models_present": int(pres[:, i].sum())} for i, s in enumerate(samples)])
    md = ["# Pooled flightcollapse run: stage-reproducibility filter", "",
          f"Present = >= {cfg['MIN_UMI']} UMIs in a sample; a stage passes at "
          f"ceil({cfg['STAGE_FRAC']:.3f} * n); RULE={cfg['RULE']}.", "",
          f"Kept {int(keep.sum()):,} of {nI:,} pooled models.", "",
          "## Per stage", "", md_table(stage_tab), "",
          "## Stage-pass combinations (order " + ", ".join(stages) + ")", "", md_table(combo), "",
          "## By flightcollapse category", "", md_table(cat), "",
          "## Per sample", "", md_table(share), ""]
    with open(out + ".summary.md", "w") as fh:
        fh.write("\n".join(md))
    log("done:", out + ".summary.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
