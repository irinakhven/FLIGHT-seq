# Figure 3: all19 isoform atlas

- [Four all19 notebooks](all19_atlas/README.md) cover atlas construction, marker analysis and splicing. The final cell of notebook 01 generates the original ED5a,b heatmaps.
- `figure3_panels/`: analytical component renderers and the retained source cells for Fig. 3c–f and Extended Data Fig. 5c.
- [ED6f cassette-exon screen](extended_data_fig6/README.md) uses the same within-library comparisons as Fig. 3f.
- `extended_data_fig5/celltype_labels/`: transfer of the long-read reference labels, the `sclr` package, and the GENCODE AS core.
- `isoform_markers_atlas_compare/`: the FlightCollapse atlas core and the hybrid atlas comparison.
- `gene_class_enrichment_domains/`: isoform-specific gene classes, Pfam scans, pair statistics and switch panels. The entry point is `run_all_latest.sh`.
- `std13_vs_all19_matrix_comparison/`: a comparison notebook.
- `extended_data_fig4/holdout_validation_BD69_BD182c/`: validation of the hold-out libraries against the all19 catalogue.

Extended Data Fig. [4](extended_data_fig4/README.md) covers construction and validation, [5](extended_data_fig5/README.md) covers cell-type annotation and the catalogue, and [6](extended_data_fig6/README.md) covers isoform detail. Fig. 3c and d use the inputs historically labelled D and H, respectively.
