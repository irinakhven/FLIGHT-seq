# Extended Data Fig. 5

## Panels a and b

From the extracted package run `python run.py ed5 --out ../results/ed5`. The [reviewer script](ed5_markers.py) generates a two-panel PDF and PNG, raw group summaries, unclipped row z-scores and the candidate table. It checks ordered rows, values and structural labels against the archived references in `figure3/ED5/`. The reference values are used for validation only.

The last code cell of [01_build_atlas](../all19_atlas/01_build_atlas.ipynb) calls [comparison_markers](../all19_atlas/flight_atlas/comparison_markers.py). The original PDF exports are under `figures/pdf/01_atlas_original_style/all19/` in that workflow.

- **a** Use the expression half of `curated_gene_expression_and_detection.pdf`. The gene lists in `marker_panels.json` come from `uns/gene_annotation/marker_panels` in the original annotation reference. Sum retained chain counts by gene in each cell, normalize to 10,000 retained UMIs, apply log1p and average within cell type. Sort within target and panel by decreasing target z-score. Genes used in multiple panels recur, giving 71 rows. The check table uses the original all19 gene expression matrix in the PDF row order.
- **b** Use `cell_type_isoform_expression_markers_zscore.pdf`. Starting from the all19 normalized layer and counts, recompute the expression-marker screen using the notebook settings, including the sample consistency filter. Check the first 25 qualifying rows for each type against `marker_candidates.tsv`. Score each chain by log1p of the mean per-cell CP10k, then use [diagonal_order](../isoform_markers_atlas_compare/atlas_heatmaps.py) with a minimum 0.15 gap on the row’s 0–1 scale and up to four genes per column. The 43 chain IDs and values match `cell_type_isoform_expression_markers_heatmap_values.tsv`. Structural labels are regenerated and checked against the 180-mm plate, including the GENCODE reference CRISPLD1 and two mono-exonic fragments.

Both panels use 11 cell types and population standard deviation across columns. The final 180-mm plate uses coolwarm with limits ±2.5 in both panels. The earlier standalone b export used ±2. The reviewer script follows the final plate. The two normalization orders above reproduce the source analyses. Cell labels and curated gene sets are supplied.

## Panel c

Run `python run.py figure3 --out ../results/figure3`. The [catalogue renderer](../figure3_panels/make_figure3_CG_v2.py) uses `C_catalogue_category_composition.tsv` and `C_assigned_reads_by_class.csv`. The latter sums to 371,201,318 assigned reads before cell-level QC. See also the [cell-type annotation packages](celltype_labels/).
