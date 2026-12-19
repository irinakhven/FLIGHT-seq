"""Summarise the per-cell tables in data/ into data/summary.json, the single source of every number in the figures,
tables and report.

Per method (FLIGHT-seq = three libraries pooled) and per depth: number of QC-passed cells, share of them that have
enough reads, and the 5/25/50/75/95th percentiles of each per-cell metric. Two depth definitions:
  exact: every cell cut to exactly N raw reads;  mean: every cell keeps the same share of its reads, mean N per cell.
"""
import csv
import glob
import json
import re

import numpy as np
import pandas as pd
import polars as pl

from percell import metrics
from pipeline_config import CFG, METHODS

D = CFG["DATA"]
Q = [5, 25, 50, 75, 95]
SHARES = ["unique_pct", "multi_pct", "unmapped_pct", "exonic_pct", "intronic_pct", "ambiguous_pct", "nogene_pct"]   # shares of raw reads
MET = ["genes_exon", "genes_exonintron", "umis_exon", "umis_exonintron", "dup_exon", "dup_exonintron", "unique_pct", "multi_pct",
       "unmapped_pct", "exonic_pct", "intronic_pct", "ambiguous_pct", "nogene_pct", "mito_pct", "ribo_pct", "total_reads"]


def by_depth(df, n_ref):
    out = {}
    for (d,), g in df.group_by("depth", maintain_order=True):
        if g.height < 20:
            continue
        out[str(d)] = dict(n=g.height, frac=round(g.height / n_ref, 4),
                           q={m: [round(float(x), 3) for x in np.percentile(g[m].to_numpy(), Q)] for m in MET},
                           # share of all raw reads of these cells (mean over cells; the shares add up to 100)
                           share={m: round(float(g[m].mean()), 3) for m in SHARES},
                           by_lib={lib: dict(n=h.height, **{m: round(float(h[m].median()), 3) for m in MET})
                                   for (lib,), h in g.group_by("lib", maintain_order=True)})
    return out


def csv_row(path, start):
    lines = open(path).read().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith(start))
    return dict(zip(next(csv.reader([lines[i]])), next(csv.reader([lines[i + 1]]))))


def num(x):
    return float(str(x).replace(",", "").replace("%", ""))


def star(lib, key):
    return float(re.search(re.escape(key) + r" \|\s*([\d.]+)", open(f"{D}/library/{lib}.STAR.Log.final.out").read()).group(1))


S = dict(methods=METHODS, percentiles=Q, metrics=MET, libraries=[], exact={}, mean={}, exact_called={}, exact_paper={},
         celltype={}, genebody={}, vendor={})
for M in METHODS:
    ex_all, mean_all, called_all, nqc = [], [], [], 0
    for lib in M["libs"]:
        called = metrics(pl.read_parquet(f"{D}/percell/{lib}.called.exact.parquet")).with_columns(pl.lit(lib).alias("lib"))
        qc = np.loadtxt(f"{D}/cells/{lib}.qc_cells.txt", dtype=np.int64)
        ex = called.filter(pl.col("cell").is_in(qc.tolist()))
        mean = metrics(pl.read_parquet(f"{D}/percell/{lib}.qc.mean.parquet")).with_columns(pl.lit(lib).alias("lib"))
        ex_all.append(ex); mean_all.append(mean); called_all.append(called); nqc += len(qc)
        full, fq = called.filter(pl.col("depth") == 0), ex.filter(pl.col("depth") == 0)
        if lib == "flash_w18":
            prep = json.load(open(f"{D}/library/{lib}.prep_summary.json"))
            raw = {r["cell_index"]: r["raw_pairs"] for r in prep}
            pairs = valid = reads_called = sum(raw.values())
            raw_qc = np.array([raw[c] for c in qc.tolist()])
            umi_share = sum(r["umi_in_r1"] + r["umi_in_r2"] for r in prep) / sum(r["kept_pairs"] for r in prep)
        else:
            tags = json.load(open(f"{D}/library/{lib}.barcode_extraction.json"))
            pairs, valid = sum(t["pairs"] for t in tags), sum(t["valid"] for t in tags)
            reads_called = int(full["total_reads"].sum())
            raw_qc = fq["total_reads"].to_numpy(); umi_share = None
        S["libraries"].append(dict(
            lib=lib, method=M["id"], pairs=pairs, valid=valid, called=full.height, reads_in_called=reads_called, reads_in_qc=int(raw_qc.sum()),
            qc=json.load(open(f"{D}/cells/{lib}.qc_summary.json")), median_raw_reads_qc=float(np.median(raw_qc)), mean_raw_reads_qc=float(raw_qc.mean()),
            umi_read_share=umi_share, star_unique=star(lib, "Uniquely mapped reads %"), star_multi=star(lib, "% of reads mapped to multiple loci"),
            genes_full_exon=float(fq["genes_exon"].median()), genes_full_exonintron=float(fq["genes_exonintron"].median())))
        # cross-check against the vendor pipeline: same called cells, all reads
        if lib != "flash_w18":
            mine = dict(cells=full.height, **{k: float(full[k].median()) for k in ("genes_exon", "genes_exonintron", "umis_exon", "umis_exonintron", "umis_exonintron_raw", "umis_exon_raw")})
            if lib.startswith("flight"):
                r = csv_row(glob.glob(f"{D}/vendor/BD_174{lib[-1]}Library_*_Metrics_Summary.csv")[0], "Putative_Cell_Count")
                v = dict(pipeline="BD Rhapsody pipeline 3.0", genes=num(r["Median_Bioproducts_per_Cell"]), umis=num(r["Median_Molecules_per_Cell"]), cells=num(r["Putative_Cell_Count"]))
            else:
                f = "cellranger6.1.1_10x_v3.1_W18" if lib == "tenx_v3_w18" else "cellranger9.0.1_1450_10x_v4"
                r = csv_row(f"{D}/vendor/{f}_metrics_summary.csv", "Estimated Number of Cells")
                v = dict(pipeline="Cell Ranger 6.1.1" if lib == "tenx_v3_w18" else "Cell Ranger 9.0.1", genes=num(r["Median Genes per Cell"]),
                         umis=num(r["Median UMI Counts per Cell"]), cells=num(r["Estimated Number of Cells"]))
            S["vendor"][lib] = dict(vendor=v, mine=mine)
    ex_all, mean_all, called_all = pl.concat(ex_all), pl.concat(mean_all), pl.concat(called_all)
    S["exact"][M["id"]] = by_depth(ex_all, nqc)
    S["mean"][M["id"]] = by_depth(mean_all, nqc)
    S["exact_called"][M["id"]] = by_depth(called_all, called_all.filter(pl.col("depth") == 0).height)
    # the cells kept in the 2022 paper (2022 libraries only)
    pc_file = f"{D}/cells/{M['libs'][0]}.paper_cells.csv"
    if len(M["libs"]) == 1 and glob.glob(pc_file):
        pc = pd.read_csv(pc_file)
        S["exact_paper"][M["id"]] = by_depth(called_all.filter(pl.col("cell").is_in(pc["cell"].tolist())), len(pc))
    # cell classes
    ct = pd.concat([pd.read_csv(f"{D}/celltype/{lib}.csv", index_col=0).assign(lib=lib) for lib in M["libs"]])
    ct["cell"] = ct.index.astype(np.int64)
    j = ex_all.join(pl.from_pandas(ct[["cell", "lib", "cell_class", "broad_class"]]), on=["cell", "lib"], how="inner")
    S["celltype"][M["id"]] = dict(
        composition={k: int(v) for k, v in ct["cell_class"].value_counts().items()},
        broad_composition={k: int(v) for k, v in ct["broad_class"].value_counts().items()},
        by_broad={str(b): {str(d): dict(n=h.height, **{m: round(float(h[m].median()), 3) for m in ("genes_exon", "genes_exonintron", "umis_exonintron", "mito_pct")})
                            for (d,), h in g.group_by("depth", maintain_order=True) if h.height >= 20}
                  for (b,), g in j.group_by("broad_class", maintain_order=True)})

# agreement of the marker-based broad classes with the labels of the 2022 paper (apoptotic cells of the paper left out)
BROAD = {"Rods": "Photoreceptors", "Rod Fate": "Photoreceptors", "Cone Fate": "Photoreceptors", "Photoreceptor/Bipolar Fate": "Photoreceptors",
         "Bipolar Cells (ON)": "Bipolar", "Bipolar Cells (OFF)": "Bipolar", "Bipolar Fate": "Bipolar", "Müller Cells": "Muller glia / progenitors",
         "Müller Fate": "Muller glia / progenitors", "Glia": "Muller glia / progenitors", "Proliferating Cells": "Muller glia / progenitors",
         "Amacrine Cells (GABA)": "Amacrine / horizontal", "Amacrine Fate": "Amacrine / horizontal", "Amacrine/Horizontal Fate": "Amacrine / horizontal",
         "Horizontal Cells": "Amacrine / horizontal", "Apoptotic Cells": None}
S["class_agreement"] = {}
for lib in ("flash_w18", "tenx_v3_w18"):
    ct = pd.read_csv(f"{D}/celltype/{lib}.csv", index_col=0); ct["cell"] = ct.index
    j = ct.merge(pd.read_csv(f"{D}/cells/{lib}.paper_cells.csv"), on="cell")
    j["paper"] = j["cell_type"].map(BROAD)
    j = j[j["paper"].notna()]
    S["class_agreement"][lib] = dict(cells=len(j), agree_pct=round(100 * float((j["paper"] == j["broad_class"]).mean()), 1))

# gene body coverage: mean of per-transcript profiles (each scaled to its own average), over the transcripts that have
# at least 100 assigned reads in the 8 M read sample of every library
GB_BINS = {"all": (0, 1e9), "len_lt1500": (0, 1500), "len_1500_3000": (1500, 3000), "len_3000_5000": (3000, 5000), "len_gt5000": (5000, 1e9)}
prof = {}
for f in sorted(glob.glob(f"{D}/genebody/*.profile.npz")):
    lib, which = f.split("/")[-1].split(".")[:2]
    prof[(lib, which)] = np.load(f)
main = [k for k in prof if k[1] == "all"]
common = np.all([prof[k]["reads"] >= 100 for k in main], axis=0)
length = prof[main[0]]["length"]
S["genebody_n"] = {b: int((common & (length >= lo) & (length < hi)).sum()) for b, (lo, hi) in GB_BINS.items()}
S["genebody_reads"] = {f"{lib}.{which}": dict(on_canonical_transcripts=int(d["reads"].sum()), on_shared_transcripts=int(d["reads"][common].sum())) for (lib, which), d in prof.items()}
for (lib, which), d in prof.items():
    for b, (lo, hi) in GB_BINS.items():
        p = d["profile"][common & (length >= lo) & (length < hi)]
        p = p[p.sum(1) > 0]
        S["genebody"].setdefault(lib, {}).setdefault(which, {})[b] = [round(float(x), 4) for x in (p / p.mean(1, keepdims=True)).mean(0)]
S["validation"] = json.load(open(f"{D}/validation_fastq_downsampling.json"))
json.dump(S, open(f"{D}/summary.json", "w"))
print("written", f"{D}/summary.json")
