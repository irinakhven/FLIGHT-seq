# bd_retorg — multi-depth QC and axis-of-variability analysis

Runs the retinal-organoid short-read samples in `data/BD_SR_master/samples`
through the full scanpy pipeline at four sequencing depths, then asks what
actually separates the samples: organoid age, organoid batch, RT enzyme,
experiment date, or something technical.

## Sample factors

The local factor cache belongs at `$FLIGHTSEQ_DATA/BD_SR_analysis/sample_metadata.csv`.
The [header template](sample_metadata.example.csv) gives the expected columns.
Use an authorised, de-identified study table with one row per sample. Keep batch
and experiment-day groups consistent across samples. The original workbook
and cache are excluded from this repository. See the [data guide](../../DATA_SOURCES.md).

## Install

```bash
pip install --user scanpy leidenalg igraph harmonypy openpyxl
```

`scanpy>=1.10`, `harmonypy`, `leidenalg`, `openpyxl`. Everything else
(numpy/scipy/pandas/matplotlib/seaborn/scikit-learn) comes with scanpy.

## Run

```bash
source setup.sh
cd fig1/short_read_atlas
python -m bd_retorg.run_analysis --dry-run          # what would run
python -m bd_retorg.run_analysis --depths raw --joint-only   # rerun only the join
python -m bd_retorg.run_analysis                    # everything, 4 depths
python -m bd_retorg.run_analysis --depths raw 3000  # a subset
python -m bd_retorg.run_analysis --samples BD_45 BD_46 --depths raw
python -m bd_retorg.run_analysis --skip-joint       # per-sample + comparison only
```

Depths are `raw`, 5000, 3000 and 1000 UMIs/cell. Each is a complete,
independent output tree, so you can run one now and the rest later. A sample
whose `_processed.h5ad` already exists is skipped — set `config.OVERWRITE=True`
to force a redo.

Start with one depth and a handful of samples to check the runtime on your
machine before launching all four.

## Memory

The joint step is the only place where all samples are in RAM at once. Measured
peak, 97 samples x 45k genes, through PCA:

| joint cells | peak RSS |
|---|---|
| 80,000  | 4.6 GB |
| 100,000 | 5.7 GB |
| 194,000 (97 x 2000) | ~12 GB expected |

Per-sample processing never holds more than one sample. If the joint step is
still too large, in order of effect:

- `--joint-max-cells 120000` — caps total joint cells; the per-sample quota is
  reduced to fit and the reduction is printed.
- `--joint-cells 1000` — halves the per-sample quota directly.
- `config.JOINT_SAVE_H5AD = False` — skips the joint h5ad.

After PCA the dense scaled matrix is released (`JOINT_FREE_DENSE_AFTER_PCA`),
because neighbours, UMAP and leiden all read `X_pca`. `joint.X` is then the
sparse log1p-normalised HVG matrix — smaller to hold and to save, and it keeps
gene expression available for colouring the interactive UMAP.

`--joint-only` rebuilds the joint object from the source matrices and runs only
the joint analysis, so a joint-step failure costs minutes rather than a full
re-run of every sample. It reproduces the same numbers as the in-run join.

## Output

```
data/BD_SR_analysis/
  sample_metadata.csv                   local sample-factor cache
  raw/  ds5000/  ds3000/  ds1000/
    samples/<BD_id>/
      <id>_qc_prefilter.png             genes, counts, %MT, %ribo, the two scatters
      <id>_umap_overview.png            leiden / predicted cell type / %MT
      <id>_dotplot_markers.png          key retinal markers by cluster
      <id>_markers.csv                  rank_genes_groups, all clusters
      <id>_cell_metadata.csv            per-cell obs + UMAP coordinates
      <id>_processed.h5ad
    comparison/
      samples_summary.csv               one row per sample, QC + every factor
      qc_metrics_comparison.png         9 QC panels across all samples
      saturation_curves.png / .csv      median genes/cell vs depth
      cell_type_comparison.png / .csv   composition per sample
      qc_by_factor/qc_by_<factor>.png   each QC metric split by each factor
      joint/
        joint_pca_by_factor.png         PC1/PC2 coloured by every factor
        umap_uncorrected_by_factor.png  the batch effect as it is
        umap_harmony_by_factor.png      what survives Harmony
        pseudobulk_pca_by_factor.png    one point per sample
        factor_ranking_percell.png/.csv     ranked factors, per cell
        factor_ranking_pseudobulk.png/.csv  ranked factors, per sample
        pc_factor_heatmap_*.png         variance in each PC by each factor
        factor_collinearity.csv         which factors are confounded
        neighbourhood_mixing.csv        purity per factor, uncorrected vs Harmony
        pseudobulk_log1p_cpm.csv.gz     the pseudobulk matrix
        joint_embedding.csv.gz          one row per cell: both UMAPs, PC1-10,
                                        leiden, QC and every factor
        joint_processed.h5ad            X = sparse log1p-normalised HVG matrix;
                                        obsm carries X_pca, X_pca_harmony,
                                        X_umap_uncorrected, X_umap_harmony
```

## How the "main axis" question is answered

Three views, deliberately redundant:

**Per-cell.** Up to 2000 cells per sample (`JOINT_CELLS_PER_SAMPLE`) are
concatenated on a common gene space, normalised, HVG-selected, and put through
PCA/UMAP. For every one of the top 20 PCs and every factor, the fraction of
that PC's variance explained by the factor is computed — eta² for categorical
factors, R² for numeric ones. Weighting each by the PC's own share of variance
and summing gives the ranking.

**Pseudobulk.** One log1p-CPM profile per sample, PCA over the 96 points, same
association maths. With 96 observations instead of ~190k cells this is the
conservative view, and it is the one to quote.

**Mixing.** Neighbourhood purity per factor on the joint graph: the share of a
cell's neighbours carrying the same factor level, before and after Harmony.
Above ~0.8 means cells sit with their own group; near the level's base rate
means the factor doesn't structure the data.

**Read `factor_collinearity.csv` before believing any ranking.** In this design
several factors move together — organoid age is encoded in `Cell type`, batch
LU-33 was mostly one age, an enzyme change coincides with a date. A pair
scoring near 1.0 there cannot be separated by this data, only by the experiment.

## Configuration

Everything lives in `bd_retorg/config.py`:

- `INPUT_DIR`, `OUTPUT_ROOT`, `SAMPLE_SHEET`
- `DEPTH_LEVELS`, `FULL_PIPELINE_LEVELS`, `MIN_ELIGIBLE_PCT`
- QC thresholds — unchanged from `batch_scanpy_analysis_retorg_dbscript.py`
  (`MIN_GENES` 200, `MAX_GENES` 10000, `MIN_COUNTS` 300, `MAX_COUNTS` 50000,
  `MAX_PCT_MT` 25) so the numbers stay comparable with the earlier pool runs
- `FACTORS` — sheet column → short name → numeric/categorical. Add a row here
  and it flows into every plot and every test automatically. Factors that turn
  out constant across the loaded samples are dropped and reported.
- `JOINT_CELLS_PER_SAMPLE`, `RUN_HARMONY`, `VARIANCE_N_PCS`

## Modules

| file | what it does |
|---|---|
| `config.py` | every path, threshold, factor and colour |
| `io_utils.py` | sample discovery, mtx/txt loading, id normalisation, output tree |
| `metadata.py` | reads the xlsx (including row fill colour → `seq_platform`), types and tidies the factors |
| `downsample.py` | sparse multinomial downsampling, saturation curves |
| `qc.py` | QC metrics, filtering, the pre-filter figure |
| `persample.py` | full per-sample pipeline at one depth |
| `comparison.py` | cross-sample QC figures and tables |
| `joint.py` | joint PCA/UMAP, Harmony, factor association, pseudobulk, mixing |
| `run_analysis.py` | orchestration and CLI |

## Notes

- **Downsampling is sparse.** The earlier scripts densified the whole matrix and
  looped over cells in Python; here the multinomial draw touches only a cell's
  non-zero genes. Same statistic, far less time and memory — which is what makes
  4 depths × 96 samples feasible.
- **Cells below the target pass through unchanged**, as before. The share that
  qualified is recorded as `pct_cells_above_target`; below `MIN_ELIGIBLE_PCT`
  (25%) the level is flagged in the log and in the QC panel, because most cells
  were untouched and the level is not really a depth-matched comparison.
- **A sample with no row in the sheet** (e.g. `BD_46_ribodpl`) still runs; its
  factors are blank and it is excluded from factor tests.
- **`seq_platform`** comes from the row fill colour: blue = short reads, pink =
  long reads (short reads done first), grey = discarded.
- Per-sample failures are caught, logged with a traceback, and recorded in
  `samples_summary.csv` with `status=failed`; the run continues.
