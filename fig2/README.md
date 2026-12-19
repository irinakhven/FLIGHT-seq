# Figure 2 · Isoform callers and SIRV benchmarks

| Panels | Analysis | What is included |
| --- | --- | --- |
| 2a,c,e | [BD144 SIRV benchmark](sirv_benchmark/sirv-collapse-benchmark/README.md) | Five plots, summary data, interactive views and scripts for the full, masked and unannotated comparisons |
| 2b | [FlightCollapse logic](../00_preprocessing/04_pooled_catalogue_3end_stage_filter/flightcollapse_release/flightcollapse_logic_v0.6.3.pdf) | Algorithm overview for the schematic |
| 2d,f | [Cross-caller reproducibility](cross_caller_reproducibility/bench_harness/README.md) | [FlightCollapse 0.6.2 run](cross_caller_reproducibility/bench_062.sh) and the [tables used to draw the panels](cross_caller_reproducibility/bench_062_tables.tar.gz) |
| 2g | [FLIGHT-seq and 10x in retinal organoids](platform_comparison/sirv_newsamples_callers/README.md) | Matched week-28 and week-38 libraries, plotting input and code |
| Extended Data 3 | [SIRV reads and models](extended_data_fig3/README.md) | Panel definitions, required study inputs and verification checks |

See the [version comparison](version_check_060_vs_063/compare_060_063.tsv) for the settings used to reproduce the BD144 run with FlightCollapse 0.6.3.

## Reviewer checks for Fig. 2d,f

The following checks use a separate reviewer data package. Run them from its root, or see the [reviewer guide](../reviewer/README.md) to use the launcher in this repository.

The reviewer command `python run.py callers --out ../results/callers` reads the archive directly. Fig. 2d uses the `r20_c20` grid for Bambu, FlightCollapse and Iso-Seq + Pigeon. Fig. 2f uses model counts for BD144_kin, displayed as within-caller percentages over 15 structural categories. The reconstructed bars use explicit caller names. In the revised figure key the open cross denotes Iso-Seq collapse and the filled cross denotes Iso-Seq + Pigeon. For the SIRV precision–recall plots, open and filled FLAIR pentagons distinguish correct + collapse and transcriptome modes.

## Reviewer checks for Fig. 2a,c,e

Run `python run.py sirv --out ../results/sirv` at the reviewer root. The [reviewer script](../reviewer/sirv_holdout.py) uses the original scoring functions. It checks every recalculated result against the saved plotting input before generating the figures.

- **a** Sum exact reads and all reads by library and original length bin, using the BD144 `evaluation/read_fidelity/*.by_target.tsv` exports. The 27 fractions agree with the archived values. ED3a uses different bins and displayed reads.
- **c** The decoded browser records contain the conventional SIRV1–7 models and truth. Score each native prediction set with both annotation arms at ±5 bp for junctions and ±50 bp for ends. Preserve the published matching conventions. All 57 metric records agree, including null controls.
- **e** `holdout_models.zip` contains SIRV1–7 records from `results/holdout/<sample>/<fold>/runs/reference_supplied/` in the archived BD144 benchmark. The package uses the original fold list to reconstruct reduced annotations for scoring, with 14, 13 and 12 distinct masked targets. These are transcript holdouts, separate from the two atlas holdout libraries. The 99 prediction files span 11 caller configurations, three folds and three libraries. The recomputed plotting JSON agrees with the archive across all four archived support settings. For FlightCollapse at N = 500, all three libraries recover 37 of 39 hidden targets at native support.

The archive starts after caller execution. For upstream processing see [the SIRV pipeline](sirv_benchmark/sirv-collapse-benchmark/README.md). The historical `bench_050` directory is the whole-genome caller harness used by the comparison in d and f. Those two component plots use `bench_062` tables. The [ED3 guide](extended_data_fig3/README.md) covers the six SIRV components.
