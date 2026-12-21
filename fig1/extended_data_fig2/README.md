# Extended Data Fig. 2

- **a–b** The [variance and protocol workflow](variance_and_protocol/mofaliana/) includes `fig1c_panel.py`. It reads the 132 released libraries, the same-day standard reaction comparisons and the MOFAcell exports.
- **c** The [long-read QC producer](long_read/tenx_vs_flight/cmp11_all_samples_qc.py) supplies the matched-depth genes and isoforms and both length plots for 21 FLIGHT-seq and five 10x libraries.
- **d** [Exact-chain counts](long_read/tenx_vs_flight/cmp08_exact_isoforms.py) and the same long-read QC tables supply the paired per-cell estimates.

`panel_b` and `panel_e` in the [original Supplementary Fig. 1 assembly](../build_suppl_fig1_v4.py) draw the components now labelled c and d. The [Figure 1 guide](../README.md) identifies the archived sources.

## Reviewer checks for a and b

Run `python run.py protocol --out ../results/ed2` from the reviewer root. The [reviewer script](../../reviewer/short_reads.py) uses the [original association functions](../short_read_atlas/bd_retorg/joint.py) and [protocol contrasts](variance_and_protocol/mofaliana/fig1c_panel.py). The historical name `fig1c` predates the move to ED2. Only the variance and forest plots are required here.

- **a** The rerun uses the 132 released libraries and the original 20 pseudobulk PC scores and variance ratios. Each association is weighted by the variance explained by its PC and divided by the summed variance of all 20 PCs. The top eight shares are 65, 41, 38, 25, 18, 18, 16 and 13 percent. The printed panel used 133 libraries (66, 44, 41, 24, 22, 17, 17 and 15 percent). Compare by factor name because the ranking changes. The released age covariate has 11 labels across 10 nominal weeks.
- **b** The rerun uses the retained rows from the raw and depth-matched summaries and the original non-integrated MOFAcell fit. All 88 same-day comparisons in 27 rows are retained. The gene and cDNA contrasts are unchanged. Standardizing the factor scores across 132 libraries changes the mean shifts by at most 0.00235. The reviewer package includes the original aggregate ranking and forest plot values in `figure1/protocol/printed/` for comparison.

Refitting the embedding, PCA or MOFAcell model requires the original upstream expression data.
