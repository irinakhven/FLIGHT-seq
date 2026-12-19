"""Table of every input file: inputs/input_files.tsv (one row per FASTQ file, with size, md5 and read pairs) and
inputs/other_inputs.tsv (vendor pipeline outputs, objects of the 2022 paper, reference and whitelists).
The md5 sums come from inputs/md5.txt (md5sum over PROJECT/fastq, written by run_all.sh)."""
import csv
import json
import os
import re

from pipeline_config import CFG, LIBINFO, PKG

D, P = CFG["DATA"], CFG["PROJECT"]
def source(rel):
    """Report input provenance using the project-relative FASTQ layout."""
    folder = rel.split("/")[1]
    study = "Hahaut et al. (2022), PRJNA816486" if folder in {"flash_w18_raw", "tenx_v3_w18"} else "FLIGHT-seq study"
    return f"{study} / {rel}"


LIB_OF = {"flight_w20": None, "tenx_v4_w20": "tenx_v4_w20", "tenx_v3_w18": "tenx_v3_w18", "flash_w18_raw": "flash_w18"}
pairs = {}
for lib in ("flight_174a", "flight_174b", "flight_174c", "tenx_v4_w20", "tenx_v3_w18"):
    for c in json.load(open(f"{D}/library/{lib}.barcode_extraction.json")):
        r1 = os.path.basename(c["r1"])
        pairs[r1] = pairs[r1.replace("_R1", "_R2")] = (lib, c["pairs"])
well = {r["cell"]: r["raw_pairs"] for r in json.load(open(f"{D}/library/flash_w18.prep_summary.json"))}
rows = []
for line in open(f"{PKG}/inputs/md5.txt"):
    md5, rel = line.split()
    f = os.path.basename(rel)
    if f in pairs:
        lib, n = pairs[f]
    else:
        lib, n = "flash_w18", well[re.sub(r"_S\d+_R[12]_001.fastq.gz", "", f)]
    read = "R1" if re.search(r"_R1(_001)?\.fastq\.gz$", f) else "R2"
    content = "cDNA" if lib == "flash_w18" else ("cell barcode and UMI" if read == "R1" else "cDNA")
    rows.append(dict(library=lib, method=LIBINFO[lib]["name"], file=f, read=read, content=content, read_pairs=n,
                     bytes=os.path.getsize(f"{P}/{rel}"), md5=md5, source=source(rel), local_path=rel))
rows.sort(key=lambda r: (list(LIBINFO).index(r["library"]), r["file"]))
with open(f"{PKG}/inputs/input_files.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)

OTHER = [
    ("BD Rhapsody pipeline 3.0 output of 174a, 174b, 174c: putative cells (*_cells.txt) and *_Metrics_Summary.csv", CFG["BD_CALLS"], "cell calls for FLIGHT-seq; cross-check of genes and molecules per cell"),
    ("BD Rhapsody Enhanced V2 bead whitelist, Rhapsody_cellBarcodeEnhV2.whitelist.txt (384^3 barcodes)", CFG["BD_WHITELIST"], "the three 384-entry barcode lists and their order (BD cell index)"),
    ("Cell Ranger 6.1.1 output of the 2022 10x lane: filtered_feature_bc_matrix.h5, metrics_summary.csv", CFG["PAPER2022"], "cell calls for 10x v3.1; cross-check"),
    ("Cell Ranger 9.0.1 output of sample 1450 (run for this analysis, reference GRCh38-2024-A, --create-bam=false)", "work/cellranger/1450_HsOrg_W20/outs/ in the working folder", "cell calls for 10x v4; cross-check"),
    ("Seurat object of the 2022 FLASH-seq organoid cells, ORGANOIDS.all.ssce.rds (1,281 cells)", f"{CFG['PAPER2022']}/ORGANOIDS.all.ssce.rds", "cells kept in the paper and their cell type labels"),
    ("Seurat object of the 2022 10x organoid cells, ORGANOIDS_10x.processed.rds (5,561 cells)", f"{CFG['PAPER2022']}/ORGANOIDS_10x.processed.rds", "cells kept in the paper and their cell type labels"),
    ("10x reference refdata-gex-GRCh38-2024-A: genome.fa and genes.gtf (GENCODE v44, 38,606 genes)", "10x Genomics download", "genome and annotation for every library"),
    ("STAR index built from that genome and GTF (sjdbOverhang 74)", CFG["STAR_INDEX"], "alignment"),
    ("10x barcode whitelists 3M-february-2018 (v3.1) and 3M-3pgex-may-2023 (v4)", "shipped with Cell Ranger 9.0.1", "barcode correction for the 10x libraries"),
    ("Lexogen SIRV Set 4 sequences (SIRV isoforms, ERCC, long SIRVs), SIRV_ERCC_longSIRV_multi-fasta_20250402.fasta", CFG["SIRV_FASTA"], "check that the non-human reads of sample 1450 are its spike-ins"),
    ("PBMC test of the two FLIGHT-seq protocol versions (libraries 218a to c and 220a to c, Pool282): BD pipeline metrics and matched-depth medians", CFG["PBMC_PROTOCOL_TEST"], "note on the protocol version of 174a to c"),
]
with open(f"{PKG}/inputs/other_inputs.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["input", "source", "used_for"]); w.writerows(OTHER)
by = {}
for r in rows:
    b = by.setdefault(r["library"], dict(files=0, bytes=0, pairs=0)); b["files"] += 1; b["bytes"] += r["bytes"]; b["pairs"] += r["read_pairs"] if r["read"] == "R1" else 0
json.dump(by, open(f"{PKG}/inputs/summary.json", "w"), indent=1)
for lib, b in by.items():
    print(f"{lib:12s} {b['files']:5d} files {b['bytes'] / 1e9:7.1f} GB {b['pairs']:>13,} read pairs")
