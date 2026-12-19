# Extended Data Fig. 7

[ed7_cellcycle_isoforms.py](ed7_cellcycle_isoforms.py) runs the 13-library long-read time-course analysis. It generates PDF panels a–d, a combined PDF and PNG, and separate CSVs for cell-cycle calls, transcript model coordinates and phase-level UMI counts, shares and bootstrap intervals.

## Compact reviewer rerun

From the reviewer folder, run `python run.py ed7 --out ../results/ed7`. The [compact workflow](../../reviewer/ed7.py) checks all 33,884 std13 cell IDs against the fitted time-course roster. Excluding 649 doublet-like and 481 low-confidence cells leaves 32,754. It reapplies thresholds to the original Scanpy scores, renders the archived structures and recalculates shares and bootstraps using 62 joint isoform features across the five genes. All 30 shares and 60 bounds agree with the archived table. The feature matrix and scores in `figure4/ED7/` came from the full run below. The standalone H5AD uses a different feature set.

## Full analysis from joint matrices

Supply the original analysis files with the options below. The verified environment used Python 3.12, NumPy 2.2.6, SciPy 1.16.0, pandas 2.3.0, Scanpy 1.11.2, AnnData 0.11.4 and Matplotlib 3.10.3.

| Input | Contents | Size |
|---|---|---:|
| `--matrix-dir` | One folder per library in the script's 13-sample roster. Each contains `<sample>_joint_umi_corrected_isoform_matrix.mtx`, `<sample>_joint_isoforms.txt` and `<sample>_joint_cells.txt`. | 1.66 GB across 39 files |
| `--cells-csv` | `cells.csv.gz` from the std13 time-course result, indexed by sample and barcode. Supplies the cell labels and exact UMAP coordinates. The copy under `figure4/std13/results/` in the reviewer package is byte-identical. | 1.67 MB |
| `--annotation` | `std13_isoform_annotation.tsv.gz`, mapping joint isoform IDs to genes and named transcripts. | 10.65 MB |
| `--gtf` | `gencode.v49.chr_patch_hapl_scaff.annotation.gtf` for the ten displayed transcript models. | 3.45 GB |

The scoring depends on the feature set and original gene order of the joint per-library matrices.

```bash
python ed7_cellcycle_isoforms.py --out results/ED7 \
  --matrix-dir /path/to/samples \
  --cells-csv /path/to/cells.csv.gz \
  --annotation /path/to/std13_isoform_annotation.tsv.gz \
  --gtf /path/to/gencode.v49.chr_patch_hapl_scaff.annotation.gtf
```

Use a fresh output directory for each audit run. The optional `--cache` flag saves and reuses the joined counts in that directory for identical matrix and cell inputs.

## Verification

| Panel | Replayed result |
|---|---|
| a | 32,754 cells, with 31,445 G1, 854 S and 455 G2/M display calls, matching the PDF. |
| b | 690 Müller glia, 408 cycling-cluster cells, 85 progenitors and 126 other cells among the 1,309 S/G2/M display calls. |
| c | All 151 exon and CDS intervals for the ten transcripts match the archived GENCODE structures. The script draws the compressed-intron layout. |
| d | All 30 pooled shares, 60 interval bounds and the gene-expressing cell counts match the author's table at its reported precision. The revised PDF uses the full-precision values. The earlier semifinal artwork differs by up to 2.97 percentage points at an interval endpoint. |

The rerun uses Scanpy's `score_genes_cell_cycle` with the gene lists and seed in the script. It calls phases on non-rod cells using median plus three scaled MADs (MAD × 1.4826), with cutoffs of approximately 0.153 for S and 0.099 for G2/M. If both scores pass, the larger excess over its cutoff determines the phase. The earlier legend describes Seurat and a raw-score tie-break. Panels a and b display rods, photoreceptor precursors and cones in G1. Panel d excludes rods and uses the strict phase calls without the display override.

Panel d reports percentile 95% intervals from 200 resamples of cells with replacement (seed 0). The script uses cells with at least one UMI for the gene in each phase and omits the interval when fewer than five cells are available. The [frozen panel D table](panel_D_shares.csv) gives the point estimates, bounds, expressing-cell counts and UMI totals used in the revised figure. The regenerated PDF draws the intervals from this table.

Run the following from this directory to redraw panel d from the included table. For new intervals use either the compact reviewer command or the full joint-matrix workflow above.

```bash
MPLBACKEND=Agg python - <<'PY'
import matplotlib.pyplot as plt
import pandas as pd
from ed7_cellcycle_isoforms import CONFIG, panel_d

plt.rcParams.update({"font.size": CONFIG["FONT_SIZE"], "pdf.fonttype": 42})
fig, axes = plt.subplots(len(CONFIG["PAIRS"]), 1, figsize=(2.3, 3.6), sharex=True)
panel_d(axes, CONFIG, pd.read_csv("panel_D_shares.csv"))
fig.savefig("panel_D.pdf", bbox_inches="tight")
plt.close(fig)
PY
```

The [versioned structures](gencode_v49_transcript_structures.json), [pooled std13 read-structure results](pooled_std13_pair_summary.tsv), [supporting reader](isoform_read_structure.py) and [fixture](test_read_structure_groundtruth.py) are also included. The reader accepts `--gtf` for GENCODE v49, `--bam` for the indexed pooled std13 deduplicated alignment and `--out` for its results.
