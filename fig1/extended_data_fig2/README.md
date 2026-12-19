# Extended Data Fig. 2

- **a–b** The [variance and protocol workflow](variance_and_protocol/mofaliana/) includes `fig1c_panel.py`. It reads the 133-library atlas, the same-day standard reaction comparisons and the MOFAcell exports.
- **c** The [long-read QC producer](long_read/tenx_vs_flight/cmp11_all_samples_qc.py) supplies the matched-depth genes and isoforms and both length plots for 21 FLIGHT-seq and five 10x libraries.
- **d** [Exact-chain counts](long_read/tenx_vs_flight/cmp08_exact_isoforms.py) and the same long-read QC tables supply the paired per-cell estimates.

`panel_b` and `panel_e` in the [original Supplementary Fig. 1 assembly](../build_suppl_fig1_v4.py) draw the components now labelled c and d. The [Figure 1 guide](../README.md) identifies the archived sources.

## Reviewer checks for a and b

Run `python run.py protocol --out ../results/ed2` from the reviewer root. The [reviewer script](../../reviewer/short_reads.py) uses the [original association functions](../short_read_atlas/bd_retorg/joint.py) and [protocol contrasts](variance_and_protocol/mofaliana/fig1c_panel.py). The historical name `fig1c` predates the move to ED2. Only the variance and forest plots are required here.

- **a** The 133-library pseudobulk table and variance ratios come from `BD_SR_analysis/raw/comparison/joint/`. For each covariate, weight the per-PC association by the variance explained by that PC and divide by the summed variance of the 20 PCs. The eight percentages are 66, 44, 41, 24, 22, 17, 17 and 15. Factors can overlap. The age bar uses categorical `cell_type_sheet` with 12 labels covering 10 nominal weeks. Week 30 has a separate multiple-lines label and week 38 has an RA label.
- **b** Library columns come from `raw/comparison/samples_summary.csv` and `ds3000/comparison/samples_summary.csv`. The non-integrated 133-library MOFAcell export supplies `factor_scores.csv`, `r2_per_view_factor.csv` and `view_summary.csv`. The calculation uses the saved scores and mean factor weights across views. It retains the original standard library list, exceptions and same-day reference rules. The 88 comparisons produce 27 rows. The two non-commercial RT labels follow the figure. Reference exceptions are recorded in the output notes.

Refitting the embedding, PCA or MOFAcell model requires the original upstream expression data.
