# SIRV benchmark in BD144 HEK293T libraries

Three libraries prepared from the same HEK293T cDNA (BD144_kin, BD144_HM and BD144_ND) test how well isoform callers reconstruct known spike-ins. The benchmark compares FlightCollapse with Bambu, FLAIR, FLAMES, IsoQuant, Isosceles and Iso-Seq collapse with Pigeon.

[Figure 2 guide](../../README.md) · [Extended Data Fig. 3](../../extended_data_fig3/README.md) · [Organoid platform comparison](../../platform_comparison/sirv_newsamples_callers/README.md)

## Explore the results

| Interactive view | What to examine |
| --- | --- |
| [Read browser](https://claude.ai/artifact/Ag9bS5cmB5zYLQB3NpPzrj) | Individual reads, reference transcripts and caller models at each SIRV locus |
| [Collapse benchmark](https://claude.ai/artifact/8vcRxQmtg7jg5VaoNpwAKM) | Precision and recall by library, annotation, match criterion and read support |
| [Hold-out benchmark](https://claude.ai/artifact/LH53CpxKYyMwK4L5QWZcHq) | Recovery of individual transcripts omitted from the annotation |

These links open the public interactive views on Claude. The [FlightCollapse release](https://github.com/irinakhven/flightcollapse/blob/v0.6.3/docs/sirv/README.md) also provides offline copies of the benchmark dashboards.

## Redraw the five plots

Use the [paper environment](../../../environment.yml) and run these commands from the **FLIGHT-seq repository root**. The inputs are [bench.json](build/bench.json) and [holdout.json](build/holdout.json). These are plotting summaries, so this step requires neither sequencing reads nor a reference download.

```bash
cd fig2/sirv_benchmark/sirv-collapse-benchmark
python figures/make_pub_figures.py --out figures/pub
python pages/assemble_dash.py
python pages/assemble_holdout.py
```

The [plotting script](figures/make_pub_figures.py) writes PNG, SVG and PDF files under `figures/pub/`. Install Source Sans 3 for the original typography. Open `build/sirv_collapse_benchmark.html` and `build/sirv_holdout_benchmark.html` in a browser to explore the summaries.

## How to read the plots

The reference contains 69 conventional SIRVs and 15 long constructs. The model scores below use the 69 conventional SIRVs at native caller support. Each prediction can match at most one reference transcript. An exact model must match every junction within 5 bp and both ends within 50 bp. The 3′ tolerance used to consolidate models is a separate parameter.

### Read fidelity

Read fidelity is measured before collapsing reads into models. The fraction of exact reads decreases with transcript length.

![Proportion of exact and imperfect reads by SIRV length](docs/figures/fig1_read_fidelity_by_length.png)

### Full annotation

With the complete reference supplied, a caller can recover a model that the annotation already describes.

![Precision and recall with the full annotation](docs/figures/fig2_leg1_full_annotation_pr.png)

### Hidden transcripts

The [three folds](reference/holdout_folds.tsv) hide 14, 13 and 12 distinct transcripts. Across three libraries this gives 117 recovery tests. FlightCollapse recovered 111 at both the 200 bp and 500 bp consolidation tolerances.

![Recovery of hidden transcripts by caller and type of novelty](docs/figures/fig3_holdout_recovery.png)

### No annotation

This comparison tests reconstruction from reads without the true transcript annotation. Callers that require a GTF use a null control.

![Precision and recall without the SIRV annotation](docs/figures/fig4_leg3_no_annotation_pr.png)

### FlightCollapse settings

The BD144 analysis used FlightCollapse 0.5.1 models with 0.6.0 consolidation. When reproducing those settings with [FlightCollapse 0.6.3](https://doi.org/10.5281/zenodo.25417801), use a 100 bp 5′ window and match the original 3′ tolerance. See [the version comparison](../../version_check_060_vs_063/compare_060_063.tsv) and [hold-out comparison](../../version_check_060_vs_063/holdout_060_063.tsv).

![Effect of consolidation settings on FlightCollapse precision and recall](docs/figures/fig5_flightcollapse_configurations.png)

## Rerun the callers

The full workflow needs Linux, conda or mamba, the study BAMs and separately obtained references. See [data sources](../../../DATA_SOURCES.md). Download the SIRV-Set 4 sequence and correct annotation for Iso Mix E0, ERCC and long SIRVs from [Lexogen](https://www.lexogen.com/sirvs/download/). Neither the reference sequences nor the individual read records are included here.

1. From the repository root, set `FLIGHTSEQ_DATA` to your absolute study-data directory and run `source setup.sh`. Change into this benchmark directory.
2. Copy [config.local.example.sh](config.local.example.sh) to `config.local.sh` and set the input paths. BD144_HM and BD144_ND use whole-library FLNC BAMs. BD144_kin uses a [preselected read set](legacy/kin_read_set/).
3. Install the [caller environments](envs/setup_envs.sh), including the [v0.5.1](https://github.com/irinakhven/flightcollapse/tree/v0.5.1) and [v0.6.0](https://github.com/irinakhven/flightcollapse/tree/v0.6.0) tags. Supply the paths to the downloaded files below.

```bash
bash envs/setup_envs.sh
bash reference/prepare_reference.sh \
  --gtf /path/to/SIRV_Set4.gtf --fasta /path/to/SIRV_Set4.fasta \
  --grch38 /path/to/GRCh38.primary_assembly.genome.fa
bash run_all.sh
bash 05_holdout.sh
bash 04_collect_results.sh
bash 04_collect_results.sh --holdout
```

The [reference preparation script](reference/prepare_reference.sh) checks [reference checksums](reference/checksums.md5). The collection commands create `results/` locally. Check `caller_failures.tsv` and `missing_outputs.tsv` in the sample outputs before interpreting the scores. Failed callers may be scored as zero models.

To rebuild the plotting summaries from those local results, run the following in this directory. The commands replace the two example JSON files, so use a separate checkout if you want to compare runs.

```bash
source config.sh
"$(env_bin "$FC060_ENV" python)" pages/build_bench_data.py \
  --truth "$REFDIR/set4_structural_truth.gtf"
python pages/build_holdout_data.py
```

The [read-browser builder](pages/build_browser_data.py) separately needs aligned reads and per-read assignments. After creating the three per-library bundles, run [assemble_browser.py](pages/assemble_browser.py). Keep those bundles and the generated read browser in the data archive.
