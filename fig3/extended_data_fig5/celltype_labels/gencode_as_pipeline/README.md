# GENCODE isoform / alternative-splicing analysis — all long-read samples

Generalises `BD67_gencode_splicing_events_analysis.ipynb` to any sample with a
GENCODE isoform matrix. Same QC, clustering, annotation, PSI definition, thresholds
and `SingleCellASAnalyzer` class; the AS scripts are the ones in
`data/scripts_longreads` (`alternative_splicing_detector_gencode.py`,
`sc_alternative_splicing_analysis.py`), used unmodified.

## Files

| file | what |
|---|---|
| `gencode_as_core.py` | engine: sample discovery, the three stages, analyzer load + audit. All thresholds in `CONFIG` |
| `gencode_as_run.py` | one sample, from env vars (`SAMPLE`, `STAGES`, `FORCE`) |
| `run_gencode_as_all.sh` | every sample (or `SAMPLES=`), `JOBS` in parallel, logs in `logs/` |
| `gencode_as_plots.py` | gene/isoform UMAP + IGV-track figure, per-gene event table, cross-sample overlap |
| `gencode_isoform_analysis.ipynb` | universal notebook: set `SAMPLE`, run all |

## Samples

Found automatically (first root wins; `bash run_gencode_as_all.sh list` shows them):

| root | layout | samples (Oct 2026) |
|---|---|---|
| `data/oranoids_matrices` | `<S>/gencode`, `<S>/gene` | BD14 BD45 BD46 BD67 BD70 BD166b BD174a BD176c BD178b |
| `data/retinal_organoid_minimap2/postprocess_merged_20261007/samples` | `<S>/matrices/{gencode,gene}` | BD117c BD132 BD154 BD180c |
| `data/retinal_organoid_minimap2/postprocess_10x_20261012/samples` | `<S>/matrices/{gencode,gene}` | 10x_FL 10x_SC |

New delivery folder: add it to `SAMPLE_ROOTS` in `gencode_as_core.py`, or
`GENCODE_AS_ROOTS=/path/a:/path/b bash run_gencode_as_all.sh`.

All these matrices were built against `gencode.v49.chr_patch_hapl_scaff.annotation.gtf`,
which is `GENCODE_GTF` here. The detect stage stops if < 99% of the matrix isoforms are
found in the GTF (wrong reference).

BD67/BD70 here are the v49 `oranoids_matrices` matrices. The earlier v44 products in
`data/retinal_organoids_gencode_v0118/runs/<S>/analysis/as/` are not touched or reused.

## Stages (per sample, outputs in `<sample dir>/gencode_as/`)

| stage | does | writes |
|---|---|---|
| `detect` | detector on the FULL matrix, `--min-umi 1` (as for BD67) | `as/<S>_gencode_<TYPE>_events.tsv`, `_all_events`, `_gene_summary`, `_statistics.txt`, `_detect.done.json` |
| `matched` | sclr QC (500-50k counts, 200-10k features, MT < 25%, isoform in >= 20 cells) -> common cells -> gene Leiden 0.8 + `annotate_cell_types` -> `match_modalities` -> photoreceptor refinement v2 -> isoform Leiden 0.8 | `<S>_gene_gencode_matched.h5ad`, `<S>_iso_gencode_matched.h5ad`, `_annotation_summary.tsv` |
| `analyzer` | events reconciled to QC'd isoforms (both arms present, >= 50 UMIs), per-cell PSI in sparse batches (>= 20 cells), cluster PSI + differential events on isoform `leiden` (dPSI >= 0.2, >= 20 cells/cluster) | `as/<S>_gencode_analyzer.pkl`, `as/<S>_gencode_sc_{differential_events,cluster_psi}.tsv`, `_heatmap.png`, `_top_genes.png` |

`<S>_gencode_as_status.json` records counts and timings per stage. Isoform obs carries
`leiden` (= `iso_leiden`), `gene_leiden`, `cell_type_simplified` (refined),
`cell_type_harmonized`, plus `X_umap_gene`.

## Run

```bash
cd data/oranoids_matrices/gencode_as_pipeline
PY=/path/to/scanpy/python nohup bash run_gencode_as_all.sh > run.log 2>&1 &
```

- `SAMPLES="BD117c BD132"` subset; `SKIP="10x_SC"` exclude.
- `STAGES=detect` events only (no scanpy work); later runs pick up from there.
- `JOBS=2` samples in parallel. Memory scales with the matrix (BD-sized: roughly 8-12 GB per job).
- `FORCE=analyzer` redo a stage and everything downstream; `FORCE=all` redo all.
- `PICKLE_EMBED_ADATA=0` leaves the AnnData out of the pickle (~0.3-0.5 GB less per
  sample). The notebook reattaches the h5ad anyway; older notebooks that expect
  `analyzer.adata` inside the pickle need the default (`1`).
- Finished stages are skipped, so a killed run can be restarted as is.
- `bash run_gencode_as_all.sh summary` rewrites `gencode_as_sample_summary.tsv`.

Disk: the BD67 v44 pickle was 1.9 GB; plan on 1-2.5 GB per BD sample in total.

## Notebook

`gencode_isoform_analysis.ipynb`: set `SAMPLE`, restart, run all. Missing stages are
built in the kernel (`BUILD_MISSING`), cached ones are loaded and audited (a pickle
whose event tables, cells or matrix changed is refused, not silently reused).
`ANALYSIS_CLUSTER_KEY = "cell_type_simplified"` re-aggregates PSI by cell type in
memory only. `GENES_OF_CHOICE` takes a list. Section 10 compares differential-event
genes across all processed samples (Jaccard + recurrent genes) into `cross_sample/`.
Figures and tables go to `<sample dir>/gencode_as/figures/`.

Imports `nb_modules` from `data/retinal_organoids_v0118` and `sclr` from
`data/sclr_project` (`GENCODE_AS_NB_MODULES_ROOT`, `GENCODE_AS_SCLR_PATH` override).
