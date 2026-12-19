"""Supplementary tables (CSV, and one Excel file with a sheet per table), all from data/summary.json."""
import json

import pandas as pd

from pipeline_config import CFG, LIBINFO, METHODS, PKG

S = json.load(open(f"{CFG['DATA']}/summary.json"))
OUT = f"{PKG}/tables"
LAB = {m["id"]: m["label"] for m in METHODS}
ORDER = [m["id"] for m in METHODS]


def q(v, metric, dec=0):
    """median [25th to 75th percentile]"""
    a = v["q"][metric]
    return f"{a[2]:,.{dec}f} [{a[1]:,.{dec}f} to {a[3]:,.{dec}f}]"


# 1. libraries
rows = []
for L in S["libraries"]:
    i, qc, flash = LIBINFO[L["lib"]], L["qc"], L["lib"] == "flash_w18"
    rows.append({
        "Library": i["name"], "Organoids": i["organoids"], "Sequencer": i["sequencer"], "Read layout (nt)": i["layout"], "Sequencing run": i["run"],
        "Read pairs sequenced": L["pairs"], "Read pairs with a valid barcode (%)": "n/a (one FASTQ pair per well)" if flash else round(100 * L["valid"] / L["pairs"], 1),
        "Called cells (wells for FLASH-seq)": L["called"], "Barcoded reads in called cells (%)": "n/a" if flash else round(100 * L["reads_in_called"] / L["valid"], 1),
        "Fewer than 2,500 reads": qc["failed"]["too_few_reads"], "Low gene count": qc["failed"]["low_genes"], "Low exonic share": qc["failed"]["low_exonic"],
        "High mitochondrial share": qc["failed"]["high_mito"], "QC-passed cells": qc["kept"],
        "QC thresholds (genes; exonic %; mitochondrial %)": f"{qc['thresholds']['min_genes']:.0f}; {qc['thresholds']['min_exonic_pct']:.1f}; {qc['thresholds']['max_mito_pct']:.1f}",
        "Read pairs in QC-passed cells (% of sequenced)": round(100 * L["reads_in_qc"] / L["pairs"], 1), "Median raw reads per QC-passed cell": round(L["median_raw_reads_qc"]),
        "Uniquely mapped (%, all aligned reads, STAR)": L["star_unique"],
        "Median genes per QC-passed cell, all reads (exonic)": round(L["genes_full_exon"]), "Median genes per QC-passed cell, all reads (exonic + intronic)": round(L["genes_full_exonintron"]),
        "Note": i.get("note", ""),
    })
T1 = pd.DataFrame(rows)

# 2. per-cell statistics at exactly N raw reads per cell
rows = []
for d in ("2500", "5000", "10000", "20000"):
    for m in ORDER:
        v = S["exact"][m].get(d)
        if not v:
            continue
        umi = m != "flash"
        rows.append({
            "Raw reads per cell": int(d), "Method": LAB[m], "Cells": v["n"], "Cells (% of QC-passed)": round(100 * v["frac"], 1),
            "Genes, exonic reads": q(v, "genes_exon"), "Genes, exonic + intronic reads": q(v, "genes_exonintron"),
            "UMIs, exonic reads": q(v, "umis_exon") if umi else "n/a", "UMIs, exonic + intronic reads": q(v, "umis_exonintron") if umi else "n/a",
            "Duplicate reads (% of gene-assigned)": q(v, "dup_exonintron", 1) if umi else "n/a",
            "Mitochondrial (% of exonic reads)": q(v, "mito_pct", 1), "Ribosomal protein (% of exonic reads)": q(v, "ribo_pct", 1),
            "Exonic (% of raw reads)": q(v, "exonic_pct", 1), "Intronic (% of raw reads)": q(v, "intronic_pct", 1),
            "No gene (% of raw reads)": q(v, "nogene_pct", 1), "Multi-mapped (% of raw reads)": q(v, "multi_pct", 1), "Unmapped (% of raw reads)": q(v, "unmapped_pct", 1),
        })
        if m == "flight":
            for lib, b in v["by_lib"].items():
                rows.append({"Raw reads per cell": int(d), "Method": f"  replicate {LIBINFO[lib]['name'][-4:]}", "Cells": b["n"],
                             "Genes, exonic reads": f"{b['genes_exon']:,.0f}", "Genes, exonic + intronic reads": f"{b['genes_exonintron']:,.0f}",
                             "UMIs, exonic reads": f"{b['umis_exon']:,.0f}", "UMIs, exonic + intronic reads": f"{b['umis_exonintron']:,.0f}",
                             "Duplicate reads (% of gene-assigned)": f"{b['dup_exonintron']:.1f}", "Mitochondrial (% of exonic reads)": f"{b['mito_pct']:.1f}"})
T2 = pd.DataFrame(rows)

# 3. same mean depth, every QC-passed cell kept
rows = []
for d in ("2500", "5000", "10000", "20000"):
    for m in ORDER:
        v = S["mean"][m].get(d)
        if v:
            rows.append({"Mean raw reads per cell": int(d), "Method": LAB[m], "Cells": v["n"], "Genes, exonic reads": q(v, "genes_exon"),
                         "Genes, exonic + intronic reads": q(v, "genes_exonintron"), "UMIs, exonic + intronic reads": q(v, "umis_exonintron") if m != "flash" else "n/a"})
T3 = pd.DataFrame(rows)

# 4. does the choice of cells change the answer
rows = []
for d in ("5000", "10000"):
    for m in ORDER:
        r = {"Raw reads per cell": int(d), "Method": LAB[m]}
        for blk, name in (("exact", "Uniform QC (figure)"), ("exact_called", "All called cells"), ("exact_paper", "Cells kept in Hahaut et al. 2022")):
            v = S[blk].get(m, {}).get(d)
            r[f"{name}: cells"] = v["n"] if v else "n/a"
            r[f"{name}: genes, exonic"] = round(v["q"]["genes_exon"][2]) if v else "n/a"
            r[f"{name}: genes, exonic + intronic"] = round(v["q"]["genes_exonintron"][2]) if v else "n/a"
        rows.append(r)
T4 = pd.DataFrame(rows)

# 5. cross-check against the vendor pipelines (same called cells, all reads, median cell)
rows = []
for lib, v in S["vendor"].items():
    rows.append({"Library": LIBINFO[lib]["name"], "Vendor pipeline": v["vendor"]["pipeline"], "Called cells": int(v["vendor"]["cells"]),
                 "Vendor: genes": v["vendor"]["genes"], "Vendor: molecules": v["vendor"]["umis"],
                 "This analysis: genes, exonic": v["mine"]["genes_exon"], "This analysis: genes, exonic + intronic": v["mine"]["genes_exonintron"],
                 "This analysis: UMIs, exonic": v["mine"]["umis_exon"], "This analysis: UMIs, exonic + intronic": v["mine"]["umis_exonintron"],
                 "This analysis: UMIs before correction, exonic + intronic": v["mine"]["umis_exonintron_raw"]})
T5 = pd.DataFrame(rows)

# 6. cell classes
CL = ["Photoreceptors", "Bipolar", "Muller glia / progenitors", "Amacrine / horizontal", "Other"]
rows = []
for m in ORDER:
    c = S["celltype"][m]; tot = sum(c["broad_composition"].values())
    for k in CL:
        v = c["by_broad"].get(k, {}).get("5000")
        rows.append({"Method": LAB[m], "Cell class": k.replace("Muller", "Müller"), "QC-passed cells": c["broad_composition"].get(k, 0),
                     "Share of QC-passed cells (%)": round(100 * c["broad_composition"].get(k, 0) / tot, 1),
                     "Cells with 5,000 raw reads": v["n"] if v else "fewer than 20", "Genes at 5,000 raw reads, exonic": round(v["genes_exon"]) if v else "n/a",
                     "Genes at 5,000 raw reads, exonic + intronic": round(v["genes_exonintron"]) if v else "n/a"})
T6 = pd.DataFrame(rows)

TABLES = [("1_libraries_and_QC", T1), ("2_statistics_at_fixed_raw_reads", T2), ("3_statistics_at_same_mean_depth", T3),
          ("4_choice_of_cells", T4), ("5_vendor_pipeline_crosscheck", T5), ("6_cell_classes", T6)]
with pd.ExcelWriter(f"{OUT}/supplementary_tables.xlsx") as xl:
    for name, t in TABLES:
        t.to_csv(f"{OUT}/table_{name}.csv", index=False)
        t.to_excel(xl, sheet_name=name[:31], index=False)
        print("table", name, t.shape)
