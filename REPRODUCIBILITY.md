# Reproduction guide

Create the `flightseq-paper` environment in the [README](README.md) for figure rendering and the common Python analysis. Run the following commands from the checkout root. Output directories can be outside the checkout.

## Redraw from included source data

```bash
mkdir -p results/fig1d
python fig1/isoform_classification/fig1d.py plot \
  fig1/isoform_classification/fig1d_source_data.tsv results/fig1d/fig1d.pdf \
  --analysis archived_v44 --measure flnc_support

benchmark=fig2/platform_comparison/sirv_newsamples_callers
python "$benchmark/pages/make_platform_figures.py" \
  --bench "$benchmark/build/bench.json" --out results/fig2g

FIG_DIR="$FLIGHTSEQ_ROOT/results/fig5" python fig5/extended_data_fig9/ed9_fig5_layout.py
FIG_DIR="$FLIGHTSEQ_ROOT/results/ed9" python fig5/extended_data_fig9/ed9_figure.py
```

The Fig. 5 layout command uses the archived tables in `fig5/extended_data_fig9/figures/`. Use `FIG5_TABLES` to select an alternate input table directory.

The [Extended Data Fig. 7 guide](fig4/extended_data_fig7/README.md) has a short command to redraw panel d from the bootstrap table. The reviewer workflow reassigns phases from saved scores and recomputes intervals from a compact joint-count slice. Rescoring genes requires the original joint matrices. Other analysis entry points and their inputs are in the [panel map](PANEL_COVERAGE.tsv).

## Redraw from the study figure tables

Fig. 3 uses the [all19 figure exports](fig3/figure3_panels/panel_data/README.md). Place these tables together with the released `D_isoform_markers.csv`, which has the 11-type specificity scores. Fig. 4 uses the `figure4/panel_data/` directory of the reviewer data package.

```bash
FIG3_TABLES=/path/to/figure3/panel_data FIG3_OUT=results/fig3 \
  python fig3/figure3_panels/make_figure3_CG_v2.py
FIG3_TABLES=/path/to/figure3/panel_data FIG3_OUT=results/fig3 \
  python fig3/figure3_panels/make_figure3_v3_additions.py
FIG4_TABLES=/path/to/figure4/panel_data FIG4_OUT=results/fig4 \
  python fig4/figure4_panels/make_figure4.py
```

The Fig. 3 commands generate analytical component overlays. The final plate also uses the manuscript UMAPs and layout.

## Recompute from sequencing and atlas inputs

- **Long-read preprocessing and atlases.** Use the [shared preprocessing guide](00_preprocessing/README.md). Install the PacBio versions listed in the [Iso-Seq environment](fig2/sirv_benchmark/sirv-collapse-benchmark/envs/isoseq.yml). With the analysis environment active, install [FlightCollapse 0.6.3](00_preprocessing/04_pooled_catalogue_3end_stage_filter/flightcollapse_release/README.md) with `python -m pip install --no-deps 00_preprocessing/04_pooled_catalogue_3end_stage_filter/flightcollapse_release/flightcollapse-0.6.3-py3-none-any.whl`. Stage the all19 and std13 inputs separately.
- **Fig. 1 and Extended Data Figs. 1–2.** See the [Fig. 1 guide](fig1/README.md) and the [short-read QC configuration](fig1/extended_data_fig1/short_read/config.sh). Use the matching Cell Ranger, BD Rhapsody or STAR installation for the upstream step. Resolve the study paths in the BD Rhapsody job YAMLs with `python 00_preprocessing/materialize_inputs.py <job.yml> > <resolved-job.yml>` before running them. Extended Data Fig. 2 variance decomposition uses its [MOFAcell requirements](fig1/extended_data_fig2/variance_and_protocol/requirements.txt) in a separate environment.
- **Fig. 2 and Extended Data Fig. 3.** Use the [SIRV benchmark guide](fig2/sirv_benchmark/sirv-collapse-benchmark/README.md). The [caller environment specifications](fig2/sirv_benchmark/sirv-collapse-benchmark/envs/) separate Bambu, FLAIR, FLAMES, IsoQuant, Isosceles, Iso-Seq/Pigeon and FlightCollapse. Fig. 2c,e also needs the archived FlightCollapse 0.5.1 native outputs or the matching historical tool installation. Fig. 2g uses [its own configuration](fig2/platform_comparison/sirv_newsamples_callers/config.sh).
- **Figs. 3–4.** Use the [atlas notebooks](fig3/all19_atlas/) and the [time-course guide](fig4/timecourse/README.md). The top-level Python environment covers the plotted Python workflows. The lineage fits use the [trajectory environment](fig4/timecourse/environment.trajectories.yml) with R 4.3.3 and Monocle 3 1.3.1. The launchers accept `RSCRIPT` for that installation.
- **Fig. 5 and Extended Data Fig. 9.** Download the external retina inputs from [Data sources](DATA_SOURCES.md) and use the [Fig. 5 guide](fig5/README.md). Use the [resource download script](fig5/resources/download_resources.sh) for HPO v2026-09-01 and the MSigDB 7.5.1 export. An exact native enrichment rerun requires the study's identifier mapping, as described in [Data sources](DATA_SOURCES.md#retina-and-spatial-comparisons).
- **Fig. 6 and Extended Data Fig. 10.** Use the released [spatial analysis and component plotting code](fig6/README.md) with the study's positioned nuclei, crosswalks, and count and projection tables. The Allen and Visium inputs have public source links. The final Visium composite was assembled in Illustrator.


## Reviewer reruns and outstanding inputs

See the [reviewer instructions](reviewer/README.md) and [89-panel table](reviewer/PANEL_RERUNS.tsv) for workflow names, archived inputs, verified quantities and remaining requirements. The table distinguishes a fresh calculation from a redraw using summaries. The reviewer launcher uses new output folders.

| Panel | Workflow | Verification boundary |
|---|---|---|
| [Fig. 1b](fig1/README.md) | `figure1b` | Recompute cell labels, stage counts and marker summaries on the published unintegrated embedding. |
| [ED2a,b](fig1/extended_data_fig2/README.md) | `protocol` | Recompute PC associations and protocol contrasts from frozen short-read scores and library data. |
| [Fig. 2a,c,e](fig2/README.md) | `sirv` | Rebin target counts and rescore predictions including all three masked transcript folds. |
| [ED3a–f](fig2/extended_data_fig3/README.md) | `ed3` | Reconstruct the panels from browser reads, model sets, reference sequence and four matched organoid tallies. The final panel d stacking was manual. |
| [ED4h,k,l](fig3/extended_data_fig4/README.md) | `ed4-reads` | Recompute read fractions and medians from three per-library summary tables. The BAM scans are separate. |
| [ED5a,b](fig3/extended_data_fig5/README.md) | `ed5` | Recompute both all19 marker heatmaps, including the isoform screen, and check row order, values and classes. |
| [ED6a–e](fig3/extended_data_fig6/README.md) | `ed6` | Recompute RTN4 usage, Nogo-C PSI and selected pair shares from all19. Structures and Pfam calls are fixed. |
| [ED4m](fig3/extended_data_fig4/README.md) | `ed4m` | Recompute both similarity matrices from all-barcode counts before stage filtering. |
| [ED6f](fig3/extended_data_fig6/README.md) | `cassettes` | Rebuild inclusion and exclusion counts from all19, check all 1,135 hits against the archived table and draw the 577-event panel. The same rule selects the 16 examples in Fig. 3f. |
| [ED7a–d](fig4/extended_data_fig7/README.md) | `ed7` | Recompute calls, shares and percentile bounds from saved scores and a five-gene slice. Draw the transcript models from saved GENCODE coordinates. |
| [ED8a–c](fig4/extended_data_fig8/README.md) | `ed8-examples` | Classify candidate pairs from functional flags and reconstruct both event PSI series from all19. |
| [ED8d,e](fig4/extended_data_fig8/README.md) | `microexons` or `ed8` | Rebuild regulator UMIs and indices from all19 and the saved pair list or use the compact tables. |
| [ED1a](fig1/extended_data_fig1/README.md) | Deferred | The scNoiseMeter run and its outputs are outside this audit. |
| [Fig. 6 and ED10](fig6/README.md) | Deferred | Spatial source tables are unavailable. The upstream short-read, Trekker and Allen-label processing is in [`fig6/upstream_workflow/`](fig6/upstream_workflow/README.md). Visium composite layout is manual. |

Fig. 2d,f data displays use the included `bench_062_tables.tar.gz`. A rerun starting with alignments also requires the historical caller adapters described in the [whole-genome benchmark guide](fig2/cross_caller_reproducibility/bench_harness/README.md). Study accessions are pending in [Data sources](DATA_SOURCES.md).
