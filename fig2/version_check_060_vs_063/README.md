# FlightCollapse 0.6.0 vs 0.6.3 on the BD144 SIRV benchmark (Fig. 2b-e)

0.6.0-0.6.3 share the 0.5.1 model construction and second pass; they differ only in the final
consolidation (0.6.3: default 3' tolerance 200 bp instead of 500, 5' window off instead of 100 bp).
Both settings were applied with the 0.6.3 posthoc module to each sample's 0.5.1 native output
(0.6.3 with posthoc.end5_window=100 reproduces 0.6.0 exactly), at the figure's N = 200 / 500.

- compare_060_063.tsv  legs 1 and 3 (Fig. 2c), 69 conventional SIRVs, native output, exact + chain
- holdout_060_063.tsv  leg 2 (Fig. 2e), every sample x fold; stored 0.6.0 values alongside as a check

Result: identical everywhere except BD144_ND, no annotation: one extra model
(N=200 exact P 0.682 -> 0.674, F1 0.753 -> 0.748; N=500 exact P 0.817 -> 0.806, F1 0.829 -> 0.823;
recall unchanged). Hold-out: identical in all 18 sample x fold x N runs.

Install the [FlightCollapse 0.6.3 wheel](../../00_preprocessing/04_pooled_catalogue_3end_stage_filter/flightcollapse_release/README.md). Use the archived native results and truth files with `compare_060_063.py --results <benchmark-results> --truth <SIRV-truth-gtf>`. Use `holdout_060_063.py --help` for the expected fold directory, truth set and full Set 4 annotation.
