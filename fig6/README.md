# Spatial FLIGHT-seq figures

See [Extended Data Fig. 10](extended_data_fig10/README.md) for placement, the Visium components, Myl6, Psap and App.

`fig6_spatial_figures.py` is the supplied renderer for Fig. 6a–d and spatial Extended Data a, b and d–f. Its Extended Data panel c draws the earlier held-out log-loss plot. For the submitted panel c, the authors assembled the anterior and posterior TrkB-FL and TrkB-T1 Visium maps manually in Illustrator. `analysis/BD113_Visium_MERFISH_cell_type_projection.ipynb` calculates these projections and draws the component maps with `draw_visium`.

## Replay from saved results

The renderer accepts a configuration dictionary. Run it from this directory with NumPy, pandas, SciPy and Matplotlib. Set `OUTPUTS_DIR` to the spatial analysis outputs, `ANNOT_DIR` to the directory containing `atlas_labels.csv`, and `MATRIX_DIR` to the strict BD113 matrix directory. Use a separate `OUT_DIR` for the two PDFs and the cerebellar screen CSV.

```bash
python -c 'from fig6_spatial_figures import CONFIG, main; main({**CONFIG, "OUT_DIR": "/absolute/path/to/replay"})'
```

| Panels | Inputs under `OUTPUTS_DIR` |
|---|---|
| Fig. 6b | `BD113_results/tables/04_nuclei_labels_qc_coordinates.tsv` and `BD113_BD114_native_results/tables/07_BD114_mapped_cluster_labels.tsv` |
| Fig. 6c | `Figure_6/source_data/05_measured_usage_by_source_cluster.tsv` and `12_chain_exons.tsv` |
| Fig. 6d | `BD113_cell_type_atlas_results/tables/08_MERFISH_native_sections_coverage.tsv` and `09_MERFISH_native_bin_projections.tsv.gz` |
| Spatial ED a–b | `Figure_6/source_data/01_nucleus_and_spatial_match_counts.tsv`, `02_barcode_match_audit.tsv.gz` and `03_reviewed_position_multiplicity.tsv`. The multiplicity counts are transcribed in the renderer. |
| Spatial ED c, Visium | `BD113_cell_type_atlas_results/tables/04_Visium_Anterior_spots.tsv.gz` and `04_Visium_Posterior_spots.tsv.gz`. Use the `x` and `y` columns and the projected chain columns `SC_Ntrk2_b8426c0dfd831a` (TrkB-FL) and `SC_Ntrk2_0b0994ee8a1a30` (TrkB-T1). The corresponding `V1_Mouse_Brain_Sagittal_{Anterior,Posterior}_spatial.tar.gz` archives under `spatial/work/visium/` supply the H&E and spot-diameter scale. The download links are in [Data sources](../DATA_SOURCES.md). Both spot tables reproduced exactly from the original Visium inputs and the rebuilt strict matrix and donor labels. |
| Earlier ED c, log loss | `BD113_MERFISH_results/tables/06_BD113_heldout_chain_fraction_benchmark.tsv`. The supplied renderer currently also requires this table. |
| Spatial ED d | `BD114_spatial_isoform_usage_screen/tables/08_plotted_GTF_exons.tsv` and `12_candidate_nucleus_projections.tsv.gz`, the strict matrix and the BD114 display coordinates |
| Spatial ED e–f | Strict BD113 matrix, atlas label table, BD113 QC and spatial coordinates, and BD114 display coordinates. The renderer computes measured Psap/App usage and projected rates. |

The strict matrix consists of the Matrix Market counts and matching `cells.txt`, `isoforms.txt` and `isoform_metadata.txt` files sharing the configured prefix. It uses full splice match, incomplete splice match and contiguous partial rescue. The Myl6 screen uses the legacy best-match projections and the strict matrix for sensitivity. MERFISH and Visium colors represent atlas projections. The BD113 UMI panels use measured counts.

## Saved short-read inputs

Place the three saved exports below in `$FLIGHTSEQ_DATA/spatial/source_tables/`. They supply the short-read labels, Trekker positions and Allen annotations. The scripts that write them from the reads and the count matrices are in [`upstream_workflow/`](upstream_workflow/README.md).

| File | Role | SHA-256 |
|---|---|---|
| `nuclei_table.csv` | BD113 and BD114 nucleus IDs, short-read cluster and QC labels, and reviewed spatial positions. The BD113 matrix launcher checks its 2,335 barcodes and 1,348 reviewed single positions against this table. | `c4eff923ec2a21499211b307557a7ed82cecf588129aa242517a39bead5e8f67` |
| `atlas_labels.csv` | Allen class, subclass, cluster and confidence fields keyed by nucleus ID. Used by the spatial renderer and atlas projection and annotation notebooks. | `c6e20b3e225f66c92783ffc126b2560e400a645dfe9907e049f2e0f88e587ad3` |
| `check1_positions_vs_doublets.csv` | Reviewed position-count source in `Figure_6_analysis.ipynb` for spatial ED a. The BD113 entries are 560 without a position, 1,348 with one position and 427 with multiple positions. | `296ced9bcabc36241343ab5a872317fbe7c094891d564432dbcf2449c7d54ad0` |

## Rebuild the strict BD113 matrix

`analysis/run_bd113_hybrid.py` is the original BD113 launcher with repository-relative paths to the shared merge, collapse and count tools in `00_preprocessing/05_hybrid_splice_chain_matrix/`. It uses GRCm39, GENCODE vM33 and the BD113 FlightCollapse 0.6.3 models and deduplicated untrimmed BAM. The historical producer for the BAM and models is `run_BD113_ctrl_minimap2_fc063.sh` in the BD113 sample directory configured as `BASE`. Set the input path constants in the launcher for a different installation. The `--nuclei` argument selects the saved short-read table.

```bash
python analysis/run_bd113_hybrid.py check --nuclei /path/to/final/nuclei_table.csv
python analysis/run_bd113_hybrid.py run --nuclei /path/to/final/nuclei_table.csv --threads 8 --out /path/to/BD113_hybrid_fsm_ism_partial
```

The default assignment uses `3p_trunc` and `internal` contiguous rescue after full and incomplete splice matching. Reserve `--legacy-bestmatch` for replaying the separately archived sensitivity matrix. Set the renderer's `MATRIX_DIR` to the strict output directory.

A rebuild from the archived BAM, barcode index and FlightCollapse models reproduced the matrix, its axes and the assignment reports byte-for-byte. The matrix has 82,357 features, 2,335 nuclei and 3,373,771 UMI-corrected counts.

## Rebuild the BD113 donor cluster labels

`analysis/bd113_gene_expr_analysis.py` is the gene-expression pipeline that produces `BD113_ctrl_filtered_annotated.h5ad` from the saved `BD113_ctrl_gene_count_matrix_*` inputs in its configured `data_dir`. `Figure_6_analysis.ipynb` and `BD113_Visium_MERFISH_cell_type_projection.ipynb` use that H5AD's `leiden` and `cell_type` fields for donor groups. The separate short-read `atlas_labels.csv` supplies Allen atlas annotations.

From `fig6/analysis/`, run the original script with a separate output directory. Set `data_dir` in the same configuration to read the gene-count matrix from another location.

```bash
python -c 'from bd113_gene_expr_analysis import CONFIG, main; main({**CONFIG, "out_dir": "/path/to/BD113_ctrl_gene_expr_analysis"})'
```

The tested run with Scanpy 1.11.2 reproduced the archived Leiden IDs, cell-type assignments and UMAP coordinates for all 3,072 cells in the H5AD.

## Analysis notebooks

| Notebook in `analysis/` | Role |
|---|---|
| `BD113_spatial_isoform_atlas.ipynb` | BD113 QC, positions, cell labels and spatial isoform summary |
| `BD113_BD114_spatial_followup.ipynb` | Companion BD114 section, cerebellum regions and BD113 mapping inputs |
| `BD113_BD114_native_cell_type_profiles.ipynb` | Native-section maps and BD114 display labels |
| `BD113_MERFISH_atlas_integration.ipynb` | Allen crosswalk and held-out projection benchmark |
| `BD113_Visium_MERFISH_cell_type_projection.ipynb` | Visium spot and MERFISH native-bin projections and plot functions |
| `BD114_direct_cell_type_imputation.ipynb` | Legacy best-match predicted rates at BD114 nuclei, used by the Myl6 screen |
| `BD114_spatial_isoform_usage_screen.ipynb` | Myl6 shortlist, assignment sensitivity and projected rates |
| `Figure_6_analysis.ipynb` | Tag placement, measured usage, exons and the original source-table export. The notebook also contains an earlier figure layout. |

The notebooks read the strict and legacy matrices, annotation and coordinate exports, and public atlas files under `$FLIGHTSEQ_DATA/spatial/`. The intermediate result directories in the table above go under `spatial/processed/`. Start the notebook server in the environment where you sourced `setup.sh`.
