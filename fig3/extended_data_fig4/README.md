# Extended Data Fig. 4 · Catalogue and validation

Run `python run.py WORKFLOW --out ../results/WORKFLOW` from the reviewer package root, replacing both instances of `WORKFLOW` with a name below.

| Panels | Workflow | Inputs and scope |
|---|---|---|
| a–b | `catalogue` | Saved 3′-end decision totals, model presence and merge verdicts. The four stages retain 630,877, 315,363, 169,869 and 138,317 models. Panel b uses molecule counts. |
| c–g | `atlas` | The two all19 chain UMAPs, week, batch and per-cell QC. Panel g uses the raw UMI and chain fields among QC-passing cells. |
| h, k, l | `ed4-reads` | [Recalculate the comparisons](ed4_panels_h_k_l.py) from the three per-library classification tables in `figure3/ED4/`. |
| i | `holdout-figure` or `holdout-projection` | Redraw the saved coordinates or repeat the projection of BD69 and BD182c from their separate sparse matrices. The latter matched 7,424 labels, confidence scores and coordinates at saved precision. |
| j | `assignment` | Read-level assignment percentages from `holdouts/panel_data/assignment.tsv`, averaging the 19 library percentages for the in-sample bar. The three rates round to 87%, 89% and 88%. |
| m | `ed4m` | Whole-library pseudobulks computed before stage filtering and cell QC. |

For earlier processing, see the [pooled catalogue build](../../00_preprocessing/04_pooled_catalogue_3end_stage_filter/), [all19 atlas](../all19_atlas/) and [hold-out pipeline](holdout_validation_BD69_BD182c/).

## Panels h, k and l

The [scanner](../../fig1/read_assignability/read_catalogue_compare_scan.py) compares reads against GENCODE v49, the 169,869-model pooled FlightCollapse 0.6.3 catalogue and the hybrid catalogue with a 5 bp splice-site tolerance. The [summary step](../../fig1/read_assignability/read_catalogue_compare_summary.py) produces the three tables in the reviewer package. Rescanning requires the original BAMs and catalogues. The [synthetic test](../../fig1/read_assignability/test_read_catalogue_compare_groundtruth.py) exercises the scanner without study BAMs.

- **h** Average category fractions over libraries, with all admitted reads as denominator. The 180-mm plate keeps 19 FLIGHT-seq cell libraries, BD69 and BD182c as a separate group, and five 10x cell libraries. The purple percentages sum the FlightCollapse-only rescue fractions within each library before averaging, yielding 5.8%, 5.9% and 4.2%. The two nuclei groups in the older export are omitted.
- **k** Take the median across cell libraries for each aligned-length bin of spliced reads. A single chain unit means an exact chain or a truncation contained in exactly one longer chain. Hybrid medians in the longest bin are 76.853% and 53.507%.
- **l** Use all 26 cell libraries across three catalogues. Filled points are the 19 discovery libraries. Open points include the two FLIGHT-seq hold-outs and the five 10x libraries. The bars show medians. Point jitter uses seed 1.

The PDF, PNG and three CSVs cover only the displayed comparisons. Panel spacing follows the plotting code and can differ from the assembled plate.

## Panel m

The [consistency script](sample_consistency_qc.py) reads `figure3/ED4m/presence.tsv.gz` and `atlases/all19/sample_design.tsv`. The 315,363 rows correspond to pooled FlightCollapse transcript models after the 3′-end filter, including models that later failed the stage filter. Each `umi_<sample>` column includes all barcodes, including ambient counts. Differences in library composition contribute to both metrics. The retained single-cell H5AD cannot substitute for these totals.

- **Lower triangle** Sum models by gene, omit MT- genes and calculate CPM. Of 9,744 genes with mean CPM ≥10, retain the 2,000 with the greatest variance in log₂(CPM + 1) and correlate libraries by Pearson r.
- **Upper triangle** Require ≥50 gene UMIs in every library and at least two models with ≥5% pooled usage each. For 7,984 genes and 26,142 models, calculate half the sum of absolute usage differences within each gene and take the unweighted mean across genes. Models differing only at the 3′ end count separately. Models below 5% still contribute to gene totals, so the distance can be lower than full TVD.

Both 19 × 19 output tables matched the archived TSVs byte for byte. Across 171 pairs, r spans 0.4196–0.9892 and mean TVD spans 0.0344–0.1372. The same-cDNA pair BD180c and BD180c_ribodepleted gives r = 0.9519 and TVD = 0.0344. `ED4m_similarity.pdf` reconstructs the combined triangles in sample-sheet order. The original separate heatmaps and PCA plots are also produced.
