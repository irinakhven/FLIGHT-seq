"""Copy the small result files from the working folder into the package (data/), so that summary, figures, tables and
report can be rebuilt without the FASTQs, BAMs and per-read tables."""
import glob
import importlib
import json
import os
import shutil
import subprocess
import sys

from pipeline_config import CFG, LIBRARIES

W, R, D = CFG["WORK"], CFG["RESULTS"], CFG["DATA"]
for sub in ("percell", "cells", "library", "genebody", "celltype", "vendor", "ref"):
    os.makedirs(f"{D}/{sub}", exist_ok=True)


def cp(src, dst):
    shutil.copyfile(src, dst)


for lib, method, kind, chem in LIBRARIES:
    cp(f"{R}/{lib}.called.exact.parquet", f"{D}/percell/{lib}.called.exact.parquet")   # per cell and depth, called cells
    cp(f"{R}/{lib}.qc.mean.parquet", f"{D}/percell/{lib}.qc.mean.parquet")             # same-mean-depth, QC-passed cells
    for f in ("called_cells.txt", "qc_cells.txt", "qc_summary.json"):
        cp(f"{W}/{lib}/{f}", f"{D}/cells/{lib}.{f}")
    if os.path.exists(f"{W}/{lib}/paper_cells.csv"):
        cp(f"{W}/{lib}/paper_cells.csv", f"{D}/cells/{lib}.paper_cells.csv")
    cp(f"{R}/celltype/{lib}.csv", f"{D}/celltype/{lib}.csv")
    cp(f"{W}/{lib}/star/Log.final.out", f"{D}/library/{lib}.STAR.Log.final.out")
    cp(f"{W}/{lib}/table_summary.json", f"{D}/library/{lib}.table_summary.json")
    for f in glob.glob(f"{W}/{lib}/genebody/*.profile.npz"):
        cp(f, f"{D}/genebody/{lib}.{os.path.basename(f)}")
    if kind == "flash":
        cp(f"{W}/{lib}/prep/prep_summary.json", f"{D}/library/{lib}.prep_summary.json")
    else:
        chunks = sorted(glob.glob(f"{W}/{lib}/tag/chunk*.json"))
        json.dump([json.load(open(c)) for c in chunks], open(f"{D}/library/{lib}.barcode_extraction.json", "w"), indent=1)
for f in glob.glob(f"{CFG['BD_CALLS']}/BD_174*_Metrics_Summary.csv"):
    cp(f, f"{D}/vendor/{os.path.basename(f)}")
cp(f"{CFG['PAPER2022']}/metrics_summary.csv", f"{D}/vendor/cellranger6.1.1_10x_v3.1_W18_metrics_summary.csv")
cp(f"{CFG['CELLRANGER_1450']}/metrics_summary.csv", f"{D}/vendor/cellranger9.0.1_1450_10x_v4_metrics_summary.csv")
cp(f"{W}/validate_v4/result.json", f"{D}/validation_fastq_downsampling.json")
cp(f"{W}/tenx_v4_w20/spikein_check.json", f"{D}/spikein_check_1450.json")

# FLIGHT-seq protocol versions, PBMC test (BD pipeline metrics and matched-depth medians of an earlier analysis):
# libraries 218a/b/c = PCR primers present during reverse transcription (as in 174a/b/c), 220a/b/c = primers added after it
pb = json.load(open(CFG["PBMC_PROTOCOL_TEST"]))
arm = lambda tag: [k for k in pb["bd"] if f"_{tag}" in k]
avg = lambda xs: sum(float(x) for x in xs) / len(xs)
note = {"source": CFG["PBMC_PROTOCOL_TEST"], "sequenced_reads_per_cell": 20000}
for name, tag in (("primers_in_rt", "218"), ("primers_after_rt", "220")):
    libs = arm(tag); at = [pb["mols"][l]["all_gene_reads"]["by_sequenced_reads_per_cell"]["20000"] for l in libs]
    note[name] = dict(libraries=libs, pct_reads_with_bead_barcode=round(avg([pb["bd"][l]["Pct_CellLabel_UMI"] for l in libs]), 1),
                      pct_reads_useful=round(avg([pb["bd"][l]["Pct_Reads_Useful"] for l in libs]), 1),
                      median_molecules=round(avg([a["median_mols"] for a in at])), median_genes=round(avg([a["median_genes"] for a in at])))
json.dump(note, open(f"{D}/protocol_version_pbmc_test.json", "w"), indent=1)
cp(f"{CFG['REF']}/genes.tsv", f"{D}/ref/genes.tsv")
cp(f"{CFG['REF']}/canonical_pc.tsv", f"{D}/ref/canonical_pc.tsv")


def version(cmd):
    try:
        out = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=60)
        return (out.stdout + out.stderr).strip().splitlines()[-1].strip()
    except Exception:
        return "not found"


V = {"STAR": version("STAR --version"), "featureCounts": version(f"{CFG['FEATURECOUNTS']} -v 2>&1 | grep -i featureCounts"),
     "samtools": version("samtools --version | head -1"), "seqtk": version("seqtk 2>&1 | grep -i version"), "pigz": version("pigz --version"),
     "Cell Ranger (sample 1450)": version("cellranger --version"), "R": version("R --version | head -1"),
     "Seurat (R)": version("Rscript -e 'cat(as.character(packageVersion(\"Seurat\")))'"), "Python": sys.version.split()[0]}
for mod in ("numpy", "polars", "pandas", "scipy", "pysam", "h5py", "anndata", "scanpy", "matplotlib"):
    V[mod] = importlib.import_module(mod).__version__
json.dump(V, open(f"{D}/software_versions.json", "w"), indent=1)
n = sum(len(fs) for _, _, fs in os.walk(D))
size = sum(os.path.getsize(os.path.join(p, f)) for p, _, fs in os.walk(D) for f in fs)
print(f"data/: {n} files, {size / 1e6:.0f} MB")
