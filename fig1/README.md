# Figure 1 and read quality control

Fig. 1b uses the [short-read atlas](short_read_atlas/), Fig. 1c the [read-length analysis](read_length/) and Fig. 1d the [GENCODE v44 classification workflow and counts](isoform_classification/README.md). Fig. 1e–f use the [read-assignment renderer](read_assignability/fig_protocol_comparison.py) with the nine FLIGHT-seq and two 10x libraries in the semifinal PDF. See [Extended Data Fig. 1](extended_data_fig1/README.md) and [Extended Data Fig. 2](extended_data_fig2/README.md).

## Fig. 1b from the compact package

Run `python run.py figure1b --out ../results/figure1b` at the reviewer root. The [reviewer script](../reviewer/short_reads.py) calls the [atlas plotting functions](short_read_atlas/make_atlas_panels.py) and the original photoreceptor and RGC reviews. It uses the unintegrated UMAP, including the original row order. The separate integrated Harmony view remains in the upstream workflow.

The source is `BD_SR_analysis/raw/comparison/joint/`. The reviewer tables contain 246,309 cells in 132 libraries from the released short-read matrix, with the original unintegrated coordinates, cell scores and marker expression in matching cell order. The early, intermediate and late stages contain 34,307 / 177,391 / 34,611 cells, respectively. The printed panel contains 2,000 more cells than this rerun. Fig. 1b and ED2a,b use the same [list of released libraries](short_read_libraries.txt) for reruns. The marker plot uses 36 genes from the scoring layer. See [ED2](extended_data_fig2/README.md) for the protocol analysis.

## Short-read replay

Stages 00–14 of the short-read workflow process FASTQ input, gene assignment, cell QC, depth matching, coverage and validation. Their inputs and references are configured in `short_read/config.sh`. A full rerun uses the original FASTQ, reference and vendor outputs.

To replot from the existing derived tables, copy `extended_data_fig1/short_read/` to a dedicated run directory and copy the `data/` directory from `data/SupplFig1_FLASH_FLIGHT_10x_comparison` into that copy. The summary step writes into the copied data directory.

```bash
python scripts/22_summarise.py
python scripts/23_figures.py
```

These commands produce the plots and `source_data/`. All seven `SF1C` source CSVs reproduced byte-for-byte against the originals. ED1c is tracked at the component level. The source tables used by the plots are in `data/SupplFig1_FLASH_FLIGHT_10x_comparison/source_data/`.

| ED1c plot | Exact source CSV | Plotted values and code |
|---|---|---|
| Genes detected by raw-read depth | `SF1C_1_genes_vs_raw_reads.csv` | `median` by `raw_reads_per_cell` and method, filtered to `counting == "Exonic reads"`. Drawn by `panel_c` in `build_suppl_fig1_v4.py`. |
| Genes from exonic reads at 5,000 raw reads per cell | `SF1C_2_genes_at_5000_raw_reads.csv` | `genes_exon` by method. `genes_violins` in `short_read/scripts/23_figures.py` exports both gene plots together as `SF1C_2_genes_at_5000_raw_reads.pdf`. |
| Genes from exonic and intronic reads at 5,000 raw reads per cell | `SF1C_2_genes_at_5000_raw_reads.csv` | `genes_exonintron` by method, in the same `genes_violins` export. |
| Molecules detected at 5,000 raw reads per cell | `SF1C_3a_umis_per_cell.csv` | `umis_exonintron` for FLIGHT-seq, 10x v4 and 10x v3.1. Drawn by `umis_and_duplicates` in `23_figures.py` and by `panel_c` in `build_suppl_fig1_v4.py`. |
| 5′–3′ coverage of transcripts shorter than 5 kb | `SF1C_6_coverage_by_transcript_length.csv` | `panel_c` pools the `< 1.5 kb`, `1.5 to 3 kb` and `3 to 5 kb` classes (3,464 transcripts). It weights `relative_coverage` by `transcripts` within each `series` and `position_pct`. |

ED1b uses `SF1C_4_read_fate.csv` from the same directory.

For the supplementary tables and local HTML report, also copy the original `inputs/` directory and run `bash run_all.sh figures` with openpyxl installed. The collected driver initializes its output directories.

## Long-read QC and print assembly

`cmp11_all_samples_qc.py` uses the GENCODE v49 matrices and read-assignment reason counts listed by its `ROOTS` and `SAMPLES` settings. Set `BD_RETORG_DIR` to the collection's `fig1/short_read_atlas` directory, which already contains the `bd_retorg` downsampling code. `CMP11_OUT` selects the output location. The saved production tables are in `data/BD_SR_analysis/LR_embedding_explorer/tenx_vs_flight/all_samples`.

The print assembly requires NumPy, pandas, Matplotlib, pikepdf and the original Illustrator PDF. `SF1_PI` is the short-read package root containing `source_data/`. `SF1_LR` is the directory containing the three long-read QC tables. Set `SF1_OUT` to a separate destination.

```bash
SF1_ORIG=/absolute/path/to/suppl_fig1_flightseq.pdf \
SF1_PI=/absolute/path/to/short-read-replay \
SF1_LR=/absolute/path/to/long-read-tables \
SF1_OUT=/absolute/path/to/ED1_replay.pdf \
SF1_UPDATE_BE=1 python build_suppl_fig1_v4.py
```

The short-read package provides the source workflows for Extended Data Fig. 1b–c. The [data sources](../DATA_SOURCES.md) list the public and study inputs for each workflow.
