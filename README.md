# FLIGHT-seq

**[Version 1.0.1](https://github.com/irinakhven/FLIGHT-seq/releases/tag/v1.0.1)** · [Zenodo archive (all versions)](https://doi.org/10.5281/zenodo.25418188)

Analysis code for the six main figures and ten Extended Data figures of the FLIGHT-seq study. The workflows cover short- and long-read processing, isoform discovery, retinal organoid development, comparisons with human retina and spatial analysis in mouse brain.

The [Fig. 1b rerun](fig1/README.md) uses the released short-read atlas of **246,309 cells from 132 libraries**.

[Panel map](PANEL_COVERAGE.tsv) · [Data sources](DATA_SOURCES.md) · [Reproduction guide](REPRODUCIBILITY.md) · [SIRV benchmarks](fig2/sirv_benchmark/sirv-collapse-benchmark/README.md)

## Redraw Fig. 2g

From the repository root, run the following commands to compare SIRV recovery in matched FLIGHT-seq and 10x organoid libraries. The plotting data are included.

```bash
conda env create -f environment.yml
conda activate flightseq-paper
source setup.sh

benchmark=fig2/platform_comparison/sirv_newsamples_callers
python "$benchmark/pages/make_platform_figures.py" \
  --bench "$benchmark/build/bench.json" --out results/fig2g
```

Open the plots in `results/fig2g/`. The [BD144 benchmark](fig2/sirv_benchmark/sirv-collapse-benchmark/README.md) also includes the summaries needed to redraw all five benchmark plots.

## Find an analysis

| Main figure | Extended Data | Analysis |
| --- | --- | --- |
| [Fig. 1](fig1/README.md) | [1](fig1/extended_data_fig1/README.md), [2](fig1/extended_data_fig2/README.md) | Protocol, short-read atlas and read classification |
| [Fig. 2](fig2/README.md) | [3](fig2/extended_data_fig3/README.md) | SIRV benchmarks and comparisons between isoform callers |
| [Fig. 3](fig3/README.md) | [4](fig3/extended_data_fig4/README.md), [5](fig3/extended_data_fig5/README.md), [6](fig3/extended_data_fig6/README.md) | Cell types and marker isoforms in the 19-library atlas |
| [Fig. 4](fig4/README.md) | [7](fig4/extended_data_fig7/README.md), [8](fig4/extended_data_fig8/README.md) | Developmental trajectories, cell cycle and microexons |
| [Fig. 5](fig5/README.md) | [9](fig5/extended_data_fig9/README.md) | Organoids compared with fetal and adult retina |
| [Fig. 6](fig6/README.md) | [10](fig6/extended_data_fig10/README.md) | Spatial FLIGHT-seq and atlas projections |

For upstream processing, start with the [preprocessing guide](00_preprocessing/README.md). The [panel rerun table](reviewer/PANEL_RERUNS.tsv) distinguishes recalculation from redraws and lists the inputs needed for each panel.

## Data and citation

The repository includes analysis scripts, notebooks and selected plotting tables. Raw reads, individual read-browser records, sample sheets and licensed reference files are separate. [Data sources](DATA_SOURCES.md) lists downloads and pending study accessions. For workflows that need external data, set `FLIGHTSEQ_DATA` to the data directory before sourcing `setup.sh`. The default is `data/` in this checkout. See the [reviewer guide](reviewer/README.md) for commands that require the separate reviewer package.

For the analysis code, cite Irina Khven, Mariana M. Ribeiro, Bérengère Renault, Sara Crausaz and Simone Picelli (2026). *FLIGHT-seq maps full-length isoforms across cell types of human retinal organoids* (v1.0.1) [Computer software]. Zenodo. The [release notes](https://github.com/irinakhven/FLIGHT-seq/releases/tag/v1.0.1) give the DOI for this version. [Citation metadata](CITATION.cff) is available for reference managers.

The isoform caller has its own release, [FlightCollapse v0.6.3](https://doi.org/10.5281/zenodo.25417801). The original analysis code is available under the [MIT licence](LICENSE).
