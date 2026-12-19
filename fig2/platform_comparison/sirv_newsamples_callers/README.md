# Figure 2g · SIRV caller comparison in matched organoid cell libraries

The paper comparison uses the two organoid cell pairs shown in [Extended Data Fig. 3f](../../extended_data_fig3/README.md). The [plotting summary](build/bench.json) is included. See the [quick start](../../../README.md#redraw-fig-2g) to redraw the paper panels.

| Organoid stage | FLIGHT-seq, standard chemistry | 10x Genomics |
|---|---|---|
| Week 28 | BD206a | Lib1471 |
| Week 38 | BD209c | Lib1472 |

The BD144 caller settings and scoring are used, with FlightCollapse 0.6.3 at N = 200 and 500. The selected SIRV reads are used before UMI deduplication for all callers.

Callers: FlightCollapse 0.6.3 (annotation / none), Bambu (annotation / de novo),
IsoQuant (annotation / none), FLAIR correct+collapse (annotation) and FLAIR 3
transcriptome with long-read junctions (none), FLAMES, Isosceles min1 / min50, plus
FLAMES / Isosceles against a null GTF (their annotation-free outcome).

Reads (`READ_SOURCE=primary`, default): every read in
`SIRV_Set4_recovery/<S>/<S>.Set4.primary_alignments.bam`, then the benchmark's own
selection: spliced screen against the SIRV genome, GRCh38 + SIRV check, transcript-level
assignment with aligned >= min(300, 0.8 x target) and identity >= 0.95. This replaces the
recovery screen's high-confidence set, which was biased against SIRVs with short exons.
`READ_SOURCE=fltnc` starts from the whole FLNC BAMs instead (slow).

Use new working and export directories for the matched-cell analysis so the earlier
depth-matched subsets can be preserved.

```bash
export WORK=/path/to/matched_cells_work
export EXPORT=/path/to/matched_cells_export
bash run.sh --check
bash run.sh
bash run.sh downsample
python pages/build_dash_data.py --export "$EXPORT" --out build/bench.json
python pages/make_platform_figures.py --bench build/bench.json --out figures/platform
```

The Fig. 2g panels can be redrawn directly from the [frozen benchmark data](build/bench.json)
using the last command above with Matplotlib and the Liberation Sans font. The current panels
are `fig2_caller_f1_platform.pdf` and `fig2_read_fidelity_platform.pdf`.

Outputs include the working reads and alignments in `$WORK` and small source tables in `$EXPORT`:
per sample `evaluation/*.summary.json` (native and ≥1/2/5/10/20/50
reads), models (gzipped), read-fidelity tables, caller failures; across samples
`comparison_long.tsv` and `comparison_native.tsv` (P / R / F1, 69 conventional SIRVs, exact).
A failing caller is logged to `$WORK/<S>/caller_failures.tsv` and scored as zero models.

## Depth-matched rerun

`bash run.sh downsample` selects **299,720** reads per 10x library with seed 1. The target is the
rounded median of the two FLIGHT-seq selected-read counts (262,789 and 336,650).
The caller runs on these subsets supply the depth-matched markers. The per-sample
`input/extraction_summary.tsv` records the parent, target and seed.

## Replay checks

All eight settings with the reference supplied produced model GTFs for both new 10x subsets.
FLIGHT-seq has higher mean exact-model F1 in six settings and ties for Bambu and Isosceles min50
at both depths. For the native libraries, the largest mean exact-read difference is in the
1.5–3 kb bin (82.6% for FLIGHT-seq and 42.6% for 10x).


## Extended SIRV views

The [retina and organoid read browser](https://claude.ai/artifact/BBdakeTEEgugM3DbApXbnN) and [platform benchmark](https://claude.ai/artifact/XHn5g1TeFhwUGbSNQ4bXMv) cover nine libraries, including retinal nuclei. Select week 28 or week 38 to compare organoid libraries. The extended analysis subsamples each 10x library to 285,873 selected SIRV reads. Fig. 2g uses the two pairs above and a target of 299,720.

The [BD144 HEK293T benchmark](../../sirv_benchmark/sirv-collapse-benchmark/README.md) covers the separate caller and hold-out comparisons.
