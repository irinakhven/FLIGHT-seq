# Figure 5: organoids vs adult and fetal retina

The semifinal renderers, spanning-read updates and frozen inputs are documented in the [Figure 5 and Extended Data Fig. 9 guide](extended_data_fig9/README.md). Start there when redrawing either current figure.

- `scripts/` contains the retina comparisons, correlation maps and fidelity panels. `run_retina.sh` launches the main retina comparison. `scripts/corr_fetal.py` adds the fetal libraries to the splice-site correlation tables and writes a separate `corr_with_fetal.json`. Set `BASE_JSON` to an archived adult-retina correlation JSON to compare the original sample correlations.
- `resources/` has the [resource downloader](resources/download_resources.sh). See [Data sources](../DATA_SOURCES.md#retina-and-spatial-comparisons) for the MSigDB identifier mapping and HPO files.
- `results*/`: the summary markdowns only; the data tables were not copied.
- `upstream_novel_isoforms_all19/`: nova00-nova03, which produce the novel-isoform classification these steps consume.
