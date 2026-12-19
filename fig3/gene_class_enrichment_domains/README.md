# Isoform-specific gene analysis

## Definition and universe

A candidate event satisfies `is_marker == True` and `isoform_specific == True` in the atlas marker table.
The primary gene universe is every gene represented in that prefiltered table; this avoids comparing against genes that had no realistic opportunity to pass the upstream isoform screen.
Broad-class regression additionally adjusts for tested isoform/event counts, gene detection, maximum isoform abundance, and—when H5ADs are supplied—the full-atlas expressed-isoform count and global gene expression.

- Candidate events: 554
- Candidate isoforms: 402
- Candidate genes: 305
- Eligible background genes: 4,012
- Cell types with candidates: 11

## Important interpretation

These are associations among isoforms that passed the marker-table prefilter, not a genome-wide causal test.
GO classes overlap, and enrichment does not imply that every candidate gene belongs to the enriched process.
The `GENCODE-compatible (novel end)` class represents an FSM splice chain with an alternative end; novel splice chains are kept separate.

## Files

- `candidate_isoform_events.tsv`: one candidate isoform × cell-type event.
- `candidate_genes.tsv`: candidate genes with recurrence and maximum specificity gain.
- `celltype_summary.tsv`: counts and effect summaries by cell type.
- `structural_mechanism_enrichment.tsv`: transcript-level Fisher tests.
- `opportunity_bias_model.tsv`: direct candidate-probability model for isoform opportunity and expression covariates.
- `broad_go_class_enrichment.tsv`: crude and adjusted broad-class tests.
- `gprofiler_enrichment.tsv`: GO/Reactome results with custom backgrounds.
- `overall_enrichment_term_modules.tsv`: overlapping overall terms grouped by shared genes.
- `figure_*.pdf`: Illustrator-editable vector plots; PNG counterparts are previews.
