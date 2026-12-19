# all19 analysis notebooks

For the ED5 heatmaps, run `python run.py ed5 --out ../results/ed5` in the extracted reviewer package. This uses the released cell labels and counts. The [ED5 guide](../extended_data_fig5/README.md) explains the inputs and colour scales.

| Notebook | Purpose |
|---|---|
| [01_build_atlas](01_build_atlas.ipynb) | Build and annotate the atlas. The final code cell generates the original marker heatmaps and their source tables. |
| [02_markers_and_genes](02_markers_and_genes.ipynb) | Inspect individual marker genes, splice chains, embeddings and usage. |
| [03_alternative_splicing](03_alternative_splicing.ipynb) | Inspect selected events, marker screens and read support. |
| [all19_splicing_events](all19_splicing_events.ipynb) | Explore the event catalogue, cell-type and subtype analyses and the ATP1B3 example. |

Use [environment.yml](environment.yml) with a Jupyter frontend. Launch from the repository root or this folder. For the full notebooks, set `FLIGHTSEQ_ROOT` to the repository and `FLIGHTSEQ_DATA` to the upstream data tree. Work in a writable copy. The notebooks write local release, result and figure files.

The [atlas build](flight_atlas/build.py) uses the per-library hybrid chain matrices, a cached QC atlas, a cell-label audit, the std13 design and the original annotation reference. Gene tracks and event checks use reference structures, event matrices and aligned reads as indicated in the notebooks. The compact reviewer package skips atlas construction and does not contain every upstream file. The four notebooks passed format, syntax and import checks. The ED5 workflow was tested separately. The [plotting modules](../isoform_markers_atlas_compare/) are included here with the analysis code.
