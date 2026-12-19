# BD_SR_mofa_liana — MOFAcell and LIANA on the short-read FLIGHT-seq libraries

This extends the variance-decomposition analysis behind Fig. 1c
(`data/BD_SR_analysis`, experiment day 64 % > cell type 43 % > organoid batch
40 % > RT enzyme 20 %) with two multi-sample methods:

- **MOFAcell** (MOFA2 run with cell types as views, as in Ramirez Flores et al.)
  decomposes library-to-library variation into *multicellular programmes*.
  It tells you which cell types carry each programme and which experimental
  variable tracks it. Chemistry effects are measured *inside* an experiment
  day, so the day confound is controlled.
- **LIANA** (consensus ligand-receptor rank aggregate, per library) asks
  whether inferred cell-cell communication depends on chemistry. It does
  this two ways: the overlap of each library's top interactions, and a
  MOFA model over the interaction scores (LIANA+ `lrs_to_views`).

Every step runs in two **versions**:

| version | labels used to pseudobulk / run LIANA | expression given to MOFAcell |
|---|---|---|
| `nonint` | marker calls corrected on the **uncorrected** joint PCA kNN graph | mean log-normalised expression |
| `harmony` | marker calls corrected on the **Harmony** kNN graph (key = sample, as in bd_retorg) | same, plus the Harmony shift projected back to gene space: x + σ·(Z_harmony − Z)·Vᵀ |

Harmony corrects an embedding, not counts. So for pseudobulk tools it can act
in two places only: through the labels (which cells get grouped together) and
through a corrected expression matrix. The harmony version uses both. LIANA
always scores *uncorrected* expression: communication scores need real
expression values, and the LIANA authors advise against using batch-corrected
expression. Its harmony version therefore differs only in its labels.

The cells are exactly the 210,002 cells of the bd_retorg joint object (up to
2,000 post-QC cells per library, 113 libraries), so the numbers sit on the same
cells as the embedding explorer and Fig. 1c. The joint PCA is recomputed here
from raw counts with the same settings (3,000 Seurat-flavour HVGs, scaled,
50 PCs). It reproduces the existing joint PCs, with |r| = 1.00 for PC1–3 and
≥ 0.95 for PC4–5.

## Results already computed

The full analysis was run once (raw depth and 3,000 UMI/cell, both versions)
before handing over. `FINDINGS.md` (this folder) is the interpretation and the
suggested panels for Fig. 1 / Supp. Fig. 1. The result tables and figures are
packed, without the large intermediate files, in two archives:

```bash
cd data/BD_SR_mofa_liana
tar xzf results_snapshot_20261010.tar.gz   # results/ and results_ds3000/: REPORT.md, all CSVs, figures
tar xzf mofa_models_raw_20261010.tgz       # MOFA .hdf5 models (raw depth)
tar xzf mofa_models_ds3000_20261010.tgz    # MOFA .hdf5 models (3,000 UMI/cell)
```

The archive leaves out the per-sample caches, `embedding.npz`/`cells.csv.gz`,
the pseudobulk `.h5ad` files and the per-library LIANA tables. `run_all.sh`
regenerates all of them, with identical numbers (seeds are fixed).

## Setup (once)

```bash
conda activate scanpy                       # the env that already has scanpy
pip install -r data/BD_SR_mofa_liana/requirements.txt
```

Tested with scanpy 1.12.4, muon 0.2.0, mofapy2 0.7.5, liana 1.10.0,
harmonypy 2.1.0 (Python 3.13). MOFA trains on the CPU and needs no GPU.

## Run

```bash
cd data/BD_SR_mofa_liana
bash run_all.sh                        # everything, ~1 h on 2 cores
STEPS="s04 s05 s06" bash run_all.sh    # rerun only some steps
python -m mofaliana.s04_mofacell harmony   # one step, one version
```

| step | module | what it does | time (2 cores) |
|---|---|---|---|
| s01 | `s01_cache` | reads each library's `*_RSEC_MolsPerCell_MEX.zip` from `data/BD_SR_master/samples/<id>/`, keeps the joint cells and caches them in `results/_cache/` (1.2 GB) | 8 min |
| s02 | `s02_embed` | streams the caches: HVGs → scaled PCA → Harmony → kNN label correction per version | 6 min |
| s03 | `s03_pseudobulk` | library × cell-type profiles (counts, mean expression, Harmony-corrected expression) | 1 min |
| s04 | `s04_mofacell` | MOFAcell per version, plus associations, attribution, within-day contrasts and figures | 2 min |
| s05 | `s05_liana` | LIANA per library per version (cached), reproducibility, core interactions, LR-MOFA | 25 min |
| s06 | `s06_report` | `results/REPORT.md`, comparison tables, candidate figure panel | <1 min |

Steps s01 and s05 skip libraries already done. Set `OVERWRITE = True` in
`config.py` to redo them.

## Configuration

Everything is in `config.py`: input paths, the two versions, label correction
(`LABEL_KNN_K`, `LABEL_KNN_MIN_OWN`), view filters (`MIN_CELLS_PB`,
`MIN_SAMPLES_PER_VIEW`, `VIEW_N_FEATURES`), MOFA settings, LIANA settings, the
covariates tested, and the chemistry variables used for within-day contrasts.
Library metadata comes from `data/BD_SR_analysis/raw/comparison/samples_summary.csv`,
which already carries the `patch_factors` corrections (weeks for BD_81–88,
BD_123, BD_132–136). Further fixes go in `FACTOR_OVERRIDES`. The STD set is
`data/BD_SR_analysis/std_samples.txt` (31 libraries).

**Depth matching.** `DOWNSAMPLE_TO = 3000` downsamples every cell above
3,000 UMIs to exactly 3,000, using the same multinomial scheme as
bd_retorg's ds3000; cells below pass unchanged. Give each depth its own
`OUT_ROOT`. The easiest way is one overrides file per depth, named with
`MOFALIANA_CONFIG` (`config_ds3000.py` is included):

```bash
MOFALIANA_CONFIG=fig1/extended_data_fig2/variance_and_protocol/config_ds3000.py bash run_all.sh
```

A file named `config_local.py` next to `config.py` is picked up without the
variable, which is how to point the code at other paths (`SAMPLE_MANIFEST`
lists a count file per sample). Derived paths follow `OUT_ROOT` and
`BD_RETORG_ROOT` automatically.

`GENE_GTF` (default `data/references/gencode.v44.annotation.gtf.gz`) is used
to test whether each factor's loadings follow gene length. Set it to `None`
to skip the test.

## Methods, in the order they run

1. **Labels.** The start is the joint object's per-cell marker-score call
   (`predicted_cell_type`, 12 retinal types). On each version's 15-NN graph
   (30 PCs), a cell whose label is shared by fewer than 20 % of its neighbours
   (≤ 2 of 15) takes the neighbourhood majority. This fixes isolated calls
   without dissolving rare types: cones keep 4.6k of 5.5k cells, whereas a
   plain majority vote would have absorbed them into photoreceptor precursors.
   Microglia (17 cells) and Unknown are dropped.
2. **Pseudobulk.** Each library × cell type with ≥ 20 cells gives one profile:
   the mean log1p(CP10k) over the 3,000 joint HVGs. In the harmony version,
   each cell's Harmony shift (Z_h − Z), projected back through the PCA
   loadings and rescaled by each gene's SD, is added before averaging.
3. **MOFAcell.** A cell type becomes a view if it has profiles in ≥ 20
   libraries. That gives 10 views; horizontal cells, RPE and progenitors are
   present in only 32–49 libraries and enter as partially missing views. Each
   view keeps genes with mean expression > 0.05, then its 1,000 most variable
   genes (or fewer), z-scored. Every view therefore has about the same weight.
   The model has 10 factors, union of samples, medium convergence, seed 1.
4. **Associations.** Each factor's library scores are tested against every
   covariate: ANOVA η² for categorical covariates, R² with a Spearman p for
   numeric ones, BH FDR. Effect sizes are chance-corrected (ε², adjusted R²),
   because η² of an 18-level day or a 47-level condition label over 113
   libraries is large by construction.
5. **Attribution.** For a cell type v and covariate c:
   Σ_f R²(v,f) · ε²(f,c). This is the share of that cell type's variance
   tracked by c through the factors. Covariates overlap (a day carries its
   batch, its age and its processing), so rows do not add up.
6. **Day decomposition.** For each factor, the share of score variance that
   lies between experiment days.
7. **Within-day contrasts.** Each non-STD library minus the mean of its own
   day's STD libraries, in factor SDs. STD libraries are contrasted
   leave-one-out against the other STDs of their day, which gives the
   replicate noise floor. This tests chemistry with the day held fixed, the
   same logic as the Fig. 1c forest plot.
8. **LIANA.** `rank_aggregate` (consensus resource, expr_prop 0.1, ≥ 20 cells
   per type) runs per library, without permutations (`LIANA_N_PERMS = None`),
   so the ranking uses magnitude. Set `LIANA_N_PERMS = 100` to also get
   specificity p-values (about 10× slower). Reproducibility is the Jaccard
   overlap of the top-250 interactions for every pair of libraries, grouped by
   how the pair relates. `jaccard_shared` first restricts both libraries to
   the sender→receiver pairs they share, so composition differences do not
   count. LR-MOFA uses sender&receiver pairs as views and 1 − magnitude_rank
   as the score.

## Output

```
results/            (results_ds3000/ has the same layout)
  REPORT.md                      all headline numbers, both versions (auto)
  figures/candidate_panel_mofacell_liana.{png,pdf,svg}
  comparison/                    view_summary_both, attribution_both, factor_annotation_both, lr_factor_annotation_*
  _embedding/                    cells.csv.gz (labels + PC1-10/PCh1-10 per cell), embedding.npz,
                                 label tables, gene_features.csv (gene span / exonic length)
  nonint/  harmony/
    pb_<v>.h5ad, pb_counts_<v>.h5ad, composition_<v>.csv
    mofacell/
      views.csv  factor_scores.csv  r2_per_view_factor.csv  view_summary.csv
      association.csv  attribution.csv  day_decomposition.csv
      within_day_contrasts.csv  contrast_summary.csv  variable_effects.csv
      within_day_condition.csv   share of within-day variance explained by the condition
      loading_vs_gene_length.csv Spearman of loadings vs log10 gene span / intron fraction
      loadings.csv.gz  top_loadings.csv  multicellular_signatures.csv
      mofa_model.hdf5            open with mofax or MOFA2::load_model in R
      figures/                   r2 heatmap, association, attribution, day bars, contrasts, F1/F2 scatters
    liana/
      per_sample/<id>.csv.gz     full LIANA result per library
      reproducibility_pairs.csv  reproducibility_summary.csv  core_interactions.csv
      lr_*                       LR-MOFA scores, R2, associations, contrasts, loadings
      figures/
```

PDF and SVG figures keep their text as text, so they can be edited in Illustrator.

## Caveats

- Experiment day contains the organoid batch, the age, the dissociation and
  the processing of that day. Between-day variance cannot be split further
  with this design. Only within-day contrasts isolate chemistry.
- Several days have no STD library (05.11.2025, 10.11.2025, 10.12.2025,
  02.03.2026, 22.05.2026). Their libraries enter MOFA but not the contrasts.
- BD_46 and BD_46_ribodpl are the same material. BD_46_ribodpl is treated as
  a condition of BD_46's day.
- The grey (discarded) LU-31 libraries BD_81–88 are included. To drop them,
  list them in `EXCLUDE_SAMPLES` and rerun from s02.
