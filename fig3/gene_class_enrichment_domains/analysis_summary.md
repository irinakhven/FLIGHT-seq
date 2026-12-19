# Updated isoform-specific gene analysis: latest all19 atlas

## What changed in this rerun

This rerun uses the most recent marker table and H5ADs from:

`data/all19_atlas/release`

The model now explicitly includes:

1. the number of expressed/retained atlas isoforms assigned to each gene;
2. global mean gene expression from `all19_gene_atlas.h5ad`;
3. in the full sensitivity model, the number of isoforms and isoform × cell-type events entering the marker table, gene detection, and maximum isoform abundance.

The **core model** adjusts for the first two variables and directly addresses the two biases in the question. The **full model** adds the marker-table opportunity/detectability covariates.

## Dataset summary

- 554 isoform × cell-type candidate events
- 402 unique candidate isoforms
- 305 candidate genes
- 4,012 marker-eligible background genes
- 11 cell types represented in the current marker table

The previous table had 601 events, 420 isoforms, 317 genes, and 13 cell types. Retinal ganglion and vascular groups are not present in the new comparison marker table, reflecting the updated atlas annotations.

## The opportunity bias is real

In the core candidate-probability model, per one-standard-deviation increase:

- full-atlas isoform count: OR 2.37, 95% CI 2.03–2.77, FDR 8.1e-28;
- global gene expression: OR 1.82, 95% CI 1.62–2.03, FDR 1.8e-25.

Thus, genes with more atlas isoforms and higher overall expression are substantially more likely to produce at least one isoform-specific marker. Functional enrichment should not be interpreted without this adjustment.

## Revised biological conclusion

### Robustest remaining theme: trafficking and intracellular logistics

Vesicle-mediated transport remains enriched after both adjustment schemes:

- crude OR 1.88, FDR 0.0127;
- core-adjusted OR 1.85, 95% CI 1.22–2.81, p = 0.0039, FDR = 0.070;
- full-adjusted OR 1.88, 95% CI 1.19–2.95, p = 0.0063, FDR = 0.113.

Cytoskeleton organization and molecular adaptor activity show similar but weaker nominal signals. Their confidence intervals remain above one in the core/full models, although neither survives correction across all 18 broad functional hypotheses.

The recurrent genes (`CLTA`, `DCTN1/2/4`, `ADD1`, `ERGIC3`, `SNX2`, `SSR1`, and related genes) independently support a trafficking–cytoskeleton–adaptor interpretation.

### RNA processing is not independent of opportunity/expression

RNA processing is strongly enriched before adjustment (OR 3.11, FDR 9.9e-5), but the effect becomes:

- core-adjusted OR 1.35, 95% CI 0.82–2.23, p = 0.240;
- full-adjusted OR 1.03, 95% CI 0.58–1.83, p = 0.926.

Therefore, the earlier RNA-processing signal is largely explained by RNA-processing genes being highly expressed and/or having more isoforms and marker-testing opportunities. GO/Reactome still returns RNA-binding and splicing terms with low enrichment FDR, but those results use a custom eligible-gene background rather than gene-specific regression adjustment; they should be treated as descriptive rather than independent evidence.

### Enzymes are not preferentially represented

Enzyme/catalytic activity is depleted rather than enriched:

- core-adjusted OR 0.69, 95% CI 0.52–0.92, p = 0.0119, FDR = 0.099;
- full-adjusted OR 0.80, 95% CI 0.58–1.10, p = 0.169.

The depletion is not fully robust to the expanded sensitivity model, but there is no evidence that enzymes are preferentially isoform-specific.

## Structural classes

Among the 402 candidate isoforms:

- 181 are GENCODE-exact;
- 130 are GENCODE-compatible FSMs with a novel end;
- 54 have FlightCollapse-discovered novel splicing;
- 37 have incomplete/other structures.

FlightCollapse novel-splicing isoforms remain enriched among isoform-specific markers relative to other marker isoforms: OR 1.65, FDR 0.0078. Within this structural subset, spliceosomal/RNA-binding terms are prominent, but the gene-level opportunity caveat still applies.

## Recommended interpretation

The most defensible unifying principle is now narrower: **isoform-specific markers preferentially involve intracellular transport, vesicle handling, adaptor functions, and cytoskeletal organization**. The previously observed RNA-processing enrichment is real descriptively but is not independent of gene expression and isoform-number bias.

No broad class passes 5% FDR in the fully adjusted 18-class analysis. The trafficking result is nevertheless consistent across crude, core, full, recurrent-gene, and pathway-level analyses, making it the strongest hypothesis for follow-up rather than a definitive class-wide discovery.
