# Figure 3 and Extended Data Figure 5 source tables

Use the archived panel data directory from the all19 figure analysis. The historical table prefixes identify the source exports. C is now ED5c, D is now Fig. 3c, and H is now Fig. 3d.

- `C_catalogue_category_composition.tsv` and `C_assigned_reads_by_class.csv` are the pooled and per-library catalogue/assignment panels.
- `D_isoform_markers.csv` contains the 11-type selection τ values and the expression data for the 10 displayed types. The `D_all_passing_*` screening exports include the cycling type.
- `E_bsg_*` holds expression, exon 2 PSI, usage and exact GENCODE exon/chain-member geometry for the BSG examples.
- `F_SE_events.csv` contains the 16 selected cassette exons.
- `H_gene_class_strict.csv` contains the seven adjusted gene-class odds ratios and confidence intervals.
- `V3_miniature_cells.csv.gz`, `V3_miniature_structures.csv`, `V3_event_arms.json` and `V3_chain_labels.json` supply the four CLTA, CD47, DYNC1I2 and CHCHD3 miniatures.

The current biotype panel and generator are in [Extended Data Fig. 6](../../extended_data_fig6/README.md). The component renderers use archival page coordinates.

## Figure 3c specificity scores

The gene and isoform τ scores in `D_isoform_markers.csv` are the original selection scores across all 11 cell types, including Cycling_cells. The expression columns used for the heatmap show the 10 displayed types. The selected rows, their order and the displayed expression values were carried over from the semifinal input table.

`D_all_passing_isoform_markers_celltype.csv` records the 85 chains from the 11-type screen. The 16 displayed chains in `D_isoform_markers.csv` all pass Δτ ≥ 0.25 on those scores.
