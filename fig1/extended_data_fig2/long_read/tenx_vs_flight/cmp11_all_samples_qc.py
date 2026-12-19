#!/usr/bin/env python3
"""
cmp11_all_samples_qc.py - numbers behind Supplementary Fig. 1 B and E for every retinal-organoid long-read library.

Same method as October (15 libraries): lr01_call_cells.process(), cmp03_qc.process(), cmp05_length.load()/part_a()/thin() and
cmp08_exact_isoforms.counts() are imported and used unchanged; only the sample list is longer and the joint embedding
(cmp02, cell-type labels) is skipped because B and E do not use it.

  cells    knee on gene UMIs (10x: every upstream-called barcode) -> 200-10k genes, 300-50k UMIs, <= 25% MT -> scrublet
  B top    median genes / isoforms per cell after drawing every cell to 3,000 UMIs (cells below 3,000 are left out)
  E        isoforms per cell at 3,000 UMIs, all UMIs vs the expected number from splice-chain reads only (fsm_exact + monoexon)
  B left   multi-exon isoforms: share of reads assigned by an exact GENCODE v49 splice chain, by annotated transcript length
  B right  called-cell UMIs thinned to THIN_TOTAL; isoforms with >= 10 exact-chain UMIs, by length

Put it next to cmp01-cmp10 in data/BD_SR_analysis/LR_embedding_explorer/tenx_vs_flight, then
    conda activate scanpy
    python cmp11_all_samples_qc.py              # every sample in SAMPLES that is not done yet, then the tables
    python cmp11_all_samples_qc.py BD182c       # the same, and BD182c again
To add a library: one line in SAMPLES, then run it again.
Writes OUT_DIR/{per_sample.csv, assignment_by_length.csv, detection_by_length.csv}; build_suppl_fig1.py reads these.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import sys
import json
import shutil
import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.dirname(HERE)]

# =============================================================================
# CONFIG
# =============================================================================
OUT_DIR = os.environ.get("CMP11_OUT", os.path.join(HERE, "all_samples"))
PATH_REMAP = json.loads(os.environ.get("LR_PATH_REMAP", "{}"))
M2 = f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2"
ROOTS = {
    "oranoids": f"{_FLIGHTSEQ_DATA}/oranoids_matrices/{{s}}",
    "oct07": M2 + "/postprocess_merged_20261007/samples/{s}/matrices",
    "tenx": M2 + "/postprocess_10x_20261012/samples/{s}/matrices",
    "nov16": M2 + "/postprocess_BD69_BD182c_BD186a_1419_20261116/samples/{s}/matrices",
    "pb601": M2 + "/postprocess_PB601_9samples_20261121/samples/{s}/matrices",
}
# sample: (matrix root, platform, Kinnex kit, note). Nuclei (1419, BD186a) are left out, as in the rest of the paper.
SAMPLES = {
    **{s: ("oranoids", "FLIGHT-seq", "v1", "") for s in ("BD14", "BD45", "BD46", "BD67", "BD70", "BD166b", "BD174a", "BD176c", "BD178b")},
    **{s: ("oct07", "FLIGHT-seq", "v1", "") for s in ("BD117c", "BD132", "BD154", "BD180c")},
    "BD69": ("nov16", "FLIGHT-seq", "v1", ""),
    "BD182c": ("nov16", "FLIGHT-seq", "v1", ""),
    "BD201c": ("pb601", "FLIGHT-seq", "v2", "w21"),
    "BD206a": ("pb601", "FLIGHT-seq", "v2", "w28"),
    "BD207a": ("pb601", "FLIGHT-seq", "v2", "w28, SuperScript V"),
    "BD208a": ("pb601", "FLIGHT-seq", "v2", "w28, SuperScript V + 2.5% PEG"),
    "BD209c": ("pb601", "FLIGHT-seq", "v2", "w38"),
    "BD180c_ribodepleted": ("pb601", "FLIGHT-seq", "v2", "same cDNA as BD180c"),
    "10x_SC": ("tenx", "10x", "v1", "w28, same cDNA as 10x_FL"),
    "10x_FL": ("tenx", "10x", "v1", "w28, same cDNA as 10x_SC"),
    "Lib1450": ("pb601", "10x", "v2", "w20"),
    "Lib1471": ("pb601", "10x", "v2", "w28"),
    "Lib1472": ("pb601", "10x", "v2", "w38"),
}
DEPTH = 3000
THIN_TOTAL = 10_568_222       # October value (smallest of the 15 libraries). Smaller libraries get no detection-by-length line.
                              # None = thin everything to the smallest library that is done.
SEED = 0

# =============================================================================
os.environ["CMP_OUT"] = OUT_DIR
import lr01_call_cells as L          # noqa: E402
import cmp03_qc as Q                 # noqa: E402   (imports bd_retorg.downsample)
import cmp05_length as LEN           # noqa: E402
import cmp08_exact_isoforms as X8    # noqa: E402

for mod in (L, Q, LEN, X8):
    mod.OUT_DIR = OUT_DIR
L.PATH_REMAP, L.MATRIX_ROOTS = PATH_REMAP, ROOTS
L.SAMPLES = {s: (v[0], s) for s, v in SAMPLES.items()}
L.MANUAL_UMI_CUT = {s: 1 for s, v in SAMPLES.items() if v[1] == "10x"}
Q.DEPTHS = [DEPTH]
EXACT = X8.EXACT_REASONS


def run_sample(s):
    """cell calling + everything that needs the matrices; small per-sample results go to OUT_DIR/parts"""
    import anndata as ad
    import scanpy as sc
    sc.settings.n_jobs = max(1, min(4, os.cpu_count() or 1))      # scrublet fails when this exceeds the machine's cores
    root, plat, kinnex, note = SAMPLES[s]
    qc = L.process(s)
    dst = os.path.join(OUT_DIR, "assignment"); os.makedirs(dst, exist_ok=True)
    name = f"{s}_gencode_isoform_reason_counts.tsv"
    if not os.path.exists(os.path.join(dst, name)):
        shutil.copy(os.path.join(L.remap(ROOTS[root].format(s=s)), "gencode", name), dst)
    df, _ = Q.process(s, plat, pd.Series(dtype=object))
    a = ad.read_h5ad(os.path.join(OUT_DIR, "cells", f"{s}_iso.h5ad"))
    X = sp.csr_matrix(a.X)
    Xd, _ = X8.downsample_to_target(X, DEPTH, seed=SEED)
    ok = np.asarray(X.sum(1)).ravel() >= DEPTH
    c = X8.counts(Xd[ok], X8.exact_share(s, a.var_names), X8.gene_indicator(a.var["associated_gene"].values))
    t, r = LEN.load(s)
    row = dict(sample=s, platform=plat, kinnex=kinnex, note=note, cells=len(df), cells_at_depth=int(ok.sum()), doublets_removed=qc["predicted_doublets"],
               median_gene_umi=df.gene_umi.median(), median_iso_umi=df.iso_umi.median(), median_pct_mt=df.pct_mt.median(),
               genes_at_3000=df[f"genes_at_{DEPTH}"].median(), isoforms_at_3000=float(np.median(c["isoforms_all"])),
               isoforms_exact_at_3000=float(np.median(c["isoforms_exact"])), frac_umi_exact=df.frac_umi_exact.median(), iso_umi_total=float(t.umi.sum()))
    parts = os.path.join(OUT_DIR, "parts"); os.makedirs(parts, exist_ok=True)
    t[["length", "exons", "umi", "exact_share"]].to_csv(os.path.join(parts, f"{s}_isoforms.csv.gz"))
    r[["total"] + EXACT + LEN.BESTMATCH].to_csv(os.path.join(parts, f"{s}_reasons.csv.gz"))
    json.dump(row, open(os.path.join(parts, f"{s}.json"), "w"), default=float)          # last: marks the sample as done


def tables():
    P = lambda s, e: os.path.join(OUT_DIR, "parts", f"{s}{e}")
    done = [s for s in SAMPLES if os.path.exists(P(s, ".json"))]
    per = pd.DataFrame([json.load(open(P(s, ".json"))) for s in done])
    per.to_csv(os.path.join(OUT_DIR, "per_sample.csv"), index=False)
    T = {s: pd.read_csv(P(s, "_isoforms.csv.gz"), index_col=0) for s in done}
    var = pd.concat([t[["length", "exons"]] for t in T.values()]); var = var[~var.index.duplicated()]
    LEN.MULTI_EXON = set(var.index[var.exons > 1])
    A, C = [], []
    total = THIN_TOTAL or int(per.iso_umi_total.min())
    for s in done:
        plat = SAMPLES[s][1]
        A += [x for x in LEN.part_a(s, plat, pd.read_csv(P(s, "_reasons.csv.gz"), index_col=0), var.length) if x["isoforms"] == "multi-exon"]
        t = T[s]
        if t.umi.sum() < total:
            print(f"{s}: {t.umi.sum():,.0f} isoform UMIs in called cells, below {total:,}: not in detection_by_length")
            continue
        n = LEN.thin(t.umi, total, np.random.default_rng(SEED)) * t.exact_share
        for b, v in (n >= LEN.DETECT_MIN).groupby(LEN.lbin(t.length), observed=False).sum().items():
            C.append(dict(sample=s, platform=plat, bin=b, thinned_total=total, detected_exact=int(v)))
    pd.DataFrame(A).to_csv(os.path.join(OUT_DIR, "assignment_by_length.csv"), index=False)
    pd.DataFrame(C).to_csv(os.path.join(OUT_DIR, "detection_by_length.csv"), index=False)
    print(per.groupby("platform")[["genes_at_3000", "isoforms_at_3000", "isoforms_exact_at_3000", "frac_umi_exact"]].agg(["count", "min", "median", "max"]).round(2).T.to_string())


if __name__ == "__main__":
    redo = set(sys.argv[1:])
    assert redo <= set(SAMPLES), f"not in SAMPLES: {redo - set(SAMPLES)}"
    for s in SAMPLES:
        if s in redo or not os.path.exists(os.path.join(OUT_DIR, "parts", f"{s}.json")):
            run_sample(s)
    tables()
