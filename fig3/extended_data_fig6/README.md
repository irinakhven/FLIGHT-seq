# Extended Data Fig. 6

Run `python run.py ed6 --out ../results/ed6` from the reviewer root for panels a–e. The [compact calculation](../../reviewer/ed6.py) calls the [panel code](ed6_panels_a_e.py). The 180-mm figure puts Nogo-C by library in **d** and domain switches in **e**. The 9 December source script used the opposite letters. The release follows the 180-mm labels and excludes the RGC row from the displayed usage bars.

- **a–b** Select the five most abundant RTN4 chains across all19. Their totals are 147,932, 99,813, 47,205, 10,611 and 9,269 UMIs. Use supplied exon structures, then pool chain counts within each cell type and divide by all RTN4 UMIs. The original annotation of provisional RGCs is retained to match the full usage table before the later label review.
- **c** Use the saved integrated isoform coordinates, log1p counts per 10,000 retained UMIs and the two event arms in `nogoC_arms.json`. Per-cell PSI requires at least two informative UMIs. Recomputed values agreed with the 51,923-cell source export within 5 × 10⁻⁷.
- **d** Use the reviewed analysis labels. Recompute the same event in each library and cell type with at least 20 cells and 20 informative UMIs. All 187 eligible groups agree with the original counts. Nine displayed types contribute 155 points. The reference table determines the drawing order.
- **e** From `H1_domain_switches_by_celltype.tsv`, keep the 20 rows marked `shown` and `strict`. Compute the first chain’s share within each pair for 11 cell types. All 220 totals and corresponding shares agree, including masking below 20 pair UMIs. Domain changes, row selection and switch directions are supplied. Their producer is [pr_lineage_heatmaps.py](../../fig4/extended_data_fig8/microexons/pr_lineage_heatmaps.py).

### Native rebuild

Set `ALL19_POOL` to the pooled run, `ALL19_ATLAS` to the atlas directory containing `release/` and `results/`, `ED6_INPUT` to the supplied ED6 input directory and `ED6_OUT` to a fresh output directory. Run `python ed6_panels_a_e.py`. This route uses the original hybrid matrices, membership, model coordinates, cached RTN4 Ensembl structures and event tables. It reproduced the four RTN4 tables. The reviewer command avoids the large matrix files.

### Remaining panels

- **f** The [cassette-exon screen](ed6f_cassette_exons.py) uses the same criteria as [Fig. 3f, cell 11](../figure3_panels/panel_data/figure3_analysis_cells.py). See the [archived panel](EDFig6f_cassette_exons_fig3f.pdf) and [bar counts](panel_f_counts_fig3f.csv).
- **g** The all19 raw count layer and the bundled [GENCODE v49 biotype table](gencode_chain_biotypes.tsv.gz) reproduce the non-protein-coding UMI bar chart and four UMAP overlays.

```bash
python plot_biotypes.py --atlas /path/to/all19_final_atlas.h5ad --out /path/to/results
```

The annotation-only table contains chain ID, source and transcript type. It uses the original hybrid matrix annotation with GENCODE transcript types filled from the archived annotation lookup where needed. The all19 H5AD `var.transcript_type` field encodes structural categories for this build. The rerun matched all 51,923 rows of the archived table of per-cell counts and reproduced the figure’s colour limits.

## Panel f · 577 cassette-exon events

The archived panel title uses “exons” as shorthand for **577 distinct cassette-exon events**. The [event definition](../all19_atlas/flight_atlas/events.py) includes the central exon and both flanking splice sites. Counting by chromosome, strand and the two central exon boundaries gives 563 distinct intervals. Of those, 549 occur in one context and [14 occur in two contexts](shared_exon_intervals_fig3f.tsv). The interval table uses zero-based starts and exclusive ends.

The bars count **1,135 event–cell-type hits** because an event may pass in more than one type. Higher and lower refer to the sign of the median within-library ΔPSI for the target type. For example, Müller glia have 334 lower and 109 higher hits. All 16 selected Fig. 3f examples pass this screen.

### Run from the reviewer package

```bash
python run.py cassettes --out ../results/ed6f
```

The [reviewer check](../../reviewer/cassettes.py) rebuilds the two UMI matrices using `atlases/all19/all19_final_atlas.h5ad` and `figure3/panel_data/cassette_screen.tsv.gz`. The latter fixes the inclusion and exclusion chain IDs for 15,964 candidate events. The original [pseudobulk function](../all19_atlas/flight_atlas/events.py) sums retained counts by library and analysis cell type. Both reconstructed matrices matched every entry of the native cassette-exon matrices across 247 groups before filtering.

The reviewer check compares all 1,135 rows to the [reference hit table](cassette_exon_hits_fig3f.csv.gz), including ΔPSI, directional consistency, library and batch support, coordinates and arm sources. It also checks the 14 bar counts and the 16 Fig. 3f examples. The output folder contains the panel PDF and PNG, hit and bar-count CSVs, a TSV of intervals with multiple events and `summary_panel_f.json`. The archived PDF preserves the original layout. Font metrics and margins can vary slightly across Matplotlib versions.

### Shared screen for Fig. 3f and ED6f

1. Use the 18 independent libraries after excluding BD180c_ribodepleted. For each of seven target types, retain library × type measurements with ≥20 informative UMIs for the event. There is no separate minimum number of cells. PSI is inclusion UMIs divided by inclusion plus exclusion UMIs.
2. Within each library subtract the unweighted mean PSI of the other measured types from the target PSI. Require at least three other types among the seven. Exclude that library for this event and target if fewer are measured.
3. Require at least four paired libraries across at least three organoid batches, |median ΔPSI| ≥0.20 and at least 80% of paired libraries with the same sign as the median. The effect threshold applies to the median across libraries.

### Alternative inputs and sensitivity check

From the repository root, redraw the panel from the saved hits with `--plot-only` or use the four native atlas outputs with `--atlas-results`. The latter directory contains `events.tsv.gz`, `pseudobulk_groups.tsv`, `inclusion_umi.npz` and `exclusion_umi.npz`. The reviewer package reconstructs the required counts without distributing the two full matrices.

```bash
script=fig3/extended_data_fig6/ed6f_cassette_exons.py
python "$script" --plot-only --out results/ed6f-plot
python "$script" --atlas-results /path/to/all19_atlas/results --out results/ed6f-native
python "$script" --data /path/to/FLIGHT-seq_reviewer_package --rules both --out results/ed6f-comparison
```

The default `fig3f` setting produces the release panel alone. The optional `ed6f_printed` setting reproduces the earlier 9 December version for comparison. The `both` option writes separate outputs and their hit overlap.

| Minimum other types | Minimum cells per group | Distinct events | Event–type hits |
|---:|---:|---:|---:|
| 3 | None · release | 577 | 1,135 |
| 3 | 20 | 577 | 1,130 |
| 1 | None | 808 | 1,542 |
| 1 | 20 · earlier version | 808 | 1,537 |

The release and earlier screens share 1,049 hits, with 86 unique to the release and 488 unique to the earlier screen. At either minimum number of other types, adding the cell filter reduces the net hit count by five without changing the unique-event total. With the three-type rule, 13 hits leave and eight enter. With the one-type rule, 12 leave and seven enter.
