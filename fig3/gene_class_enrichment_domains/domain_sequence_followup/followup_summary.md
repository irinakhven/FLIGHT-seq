# Isoform-specific markers on the latest all19 atlas: gene classes, isoform pairs, domains, UTRs

This reruns the corrected analysis from `isoform_specific_functional_analysis/domain_sequence_followup` (same code, same adjustments) on the latest atlas:
- Atlas `all19_atlas/release/all19_final_atlas.h5ad` under `FLIGHTSEQ_DATA`, with labels from `obs['cell_type']`.
- marker table: `release/comparison_marker_tables/all19_cell_type_isoform_markers.tsv.gz`.

Candidates are `is_marker & isoform_specific`: 554 events, 402 isoforms, 305 genes, against a background of 4,012 marker-table genes. Cells, isoform IDs and catalogue are identical to the previous atlas; only the labels changed.

Following the atlas marker code, `Unresolved`, `RGC-like` and `Vascular` cells are excluded from every cell type vs rest comparison (pairing, replication, panels), and RGC no longer exists as a group. std13 replication uses the `in_std13` cells of the same atlas.

## 1. Opportunity bias (`figures/figE_*`)

The chance that a gene yields an isoform-specific marker rises steeply with the number of QC-retained isoforms it has:

| QC isoforms per gene | Candidate rate |
|---|---|
| 1 | 0% |
| 2 | 0.4% |
| 4–5 | 4.6% |
| 9–15 | 17.6% |
| more than 15 | 29.6% |

Gene pseudobulk UMIs are the strongest predictor of being a candidate (+2.6 log-odds per SD, joint model).

Candidate events are nonetheless reproducible: 94% pass a sign test across samples (p < 0.05; median 18 informative samples), and 99.5% go the same direction in the std13 subset. Effect size shrinks with isoform number (median Δusage 0.26 for ≤3 isoforms vs 0.14 for more than 15).

All models below therefore adjust for log(# QC isoforms) and log(gene UMIs). Every result is also reported for **strict candidates**: Δusage ≥ 0.2 and sign-test p < 0.001, giving 203 events in 113 genes.

## 2. Gene classes (`tables/gene_class_enrichment.tsv`, `figures/figA_*`)

Covariates: # QC isoforms, gene UMIs, tested isoforms and events, detection, abundance and # GENCODE transcripts. FDR is computed within each annotation source.

| class | all candidates: adj. OR (FDR) | strict: adj. OR (FDR) |
|---|---|---|
| Golgi apparatus (location) | 2.4 (0.045) | 4.0 (0.005) |
| protein transport | 1.7 (n.s.) | 3.3 (0.03) |
| ER–Golgi transport | 3.9 (n.s.) | 8.2 (0.04) |
| ER membrane | 1.7 (n.s.) | 2.6 (0.05) |
| secreted (UniProt) | 0.21 (0.01) | 0.14 (0.03) |
| signal peptide | 0.43 (0.045) | 0.46 (n.s.) |
| HPA transcription factors | 0.37 (0.10) | – |
| spliceosome / mRNA processing / RNA-binding / RNP | 1.4–2.8 (n.s.) | 0.4–0.7 (n.s.) |
| ribosomal proteins (HPA) | 1.0 (n.s.) | – |
| core essential (CRISPR) | 1.4 (n.s.) | 0.8 (n.s.) |
| enzymes (any EC / HPA) | 0.73 / 0.81 (n.s.) | 0.72 / 0.92 (n.s.) |
| mito ribosomal proteins / DNAJ | 5.9 / 17 (FDR < 0.1) | absent (4–5 genes) |

Robust: membrane trafficking / Golgi–ER is enriched, and secreted proteins are depleted. Not robust: the RNA-processing and translation signal, which is explained by expression and isoform number. Mito-ribosomal and DNAJ rest on 4–5 genes each.

## 3. Cell-type isoform vs partner isoform (`tables/pair_consequence_enrichment.tsv`, `figures/figB_*`)

The partner is the isoform of the same gene used most in all other (marker) cell types. This gives 407 unique candidate pairs and 4,271 background pairs. ORFs use the GENCODE v49 start codon when present, otherwise the longest ATG ORF of at least 100 aa. Domains come from Pfam (pyhmmer, gathering cut-offs), and disorder from metapredict.

Adjusted ORs control for mechanism class, # isoforms, gene UMIs and partner usage. The CMH column is a Mantel–Haenszel OR stratified by isoform-number quintile.

| feature | candidate | background | adj. OR | strict adj. OR | CMH by # isoforms |
|---|---|---|---|---|---|
| **microexon (≤30 nt)** | **16.2%** | **2.5%** | **8.1** (FDR 8e-31) | **18.5** | 5.9 |
| cassette exon | 38% | 29% | 1.7 | 1.9 | 1.5 |
| alt 5′/3′ splice site | 9% | 18% | 0.42 | 0.21 | 0.43 |
| intron retention | 7% | 13% | 0.46 | 0.13 | 0.58 |
| protein identical (UTR-only) | 18% | 22% | 0.68 | 0.31 | 0.80 |
| internal in-frame indel | 36% | 30% | 1.3 | 1.9 | 1.3 |
| internal substitution / major | 16% | 9% | 2.1 | 2.6 | 1.8 |
| Pfam domain gained or lost | 22% | 31% | 0.74 (FDR 0.07) | 0.57 (FDR 0.05) | 0.65 |
| Pfam domain gained | 6% | 19% | 0.48 | 0.54 | 0.34 |
| alt TSS, alt last exon, 3′UTR ±500 nt, TM, signal peptide, targeting motifs | | | n.s. | n.s. | |

**Microexon program** (`figures/figC_*`):
- 66 candidate pairs in 50 genes, e.g. APBB1, DCTN1/2/4, VPS29, SNX2, EWSR1, MEAF6, RPS24, TPD52/TPD52L2, ERGIC3, SSR1, AP1S2, PICALM, PACSIN2, GOPC.
- Direction follows cell class:
  - neuronal types (precursors, rods, cones, bipolar, horizontal, amacrine): 33 of 39 events are **inclusion**;
  - non-neuronal types (progenitors, cycling, glia, Müller, RPE): 79 of 80 are **skipping**;
  - Fisher p = 4e-22.
- The signal holds within GENCODE-exact (OR 10) and novel-end (OR 13) candidates.

**Disorder:** the residues that differ within a pair are more disordered than the rest of the protein:
- candidate pairs: median 0.37 vs 0.28 for the whole protein;
- background pairs: 0.25 vs 0.22;
- candidate vs background: p = 0.007.

**UTRs and NMD:**
- The cell-type isoform's 5′UTR is slightly longer, with more uATGs and uORFs (p 0.0004–0.05, small effects).
- 3′UTR length, ARE, Musashi and CPE motifs do not differ.
- NMD-sensitive cell-type isoforms are enriched only in the novel-end class (9.6% vs 3.3%, FDR 0.009). These are mostly RNA-binding-protein autoregulation.

## 4. Interpretation

Isoform-specific markers are broadly expressed genes, enriched (after adjustment) for Golgi/ER membrane trafficking and depleted for secreted proteins. Cell types tune them mainly through frame-preserving internal edits:
- above all the neuronal microexon program (included in neurons, skipped in glia, RPE and progenitors);
- cassette exons and in-frame indels;
- rather than gaining or losing whole domains, targeting signals or 3′UTR sequence.

The results match the previous atlas almost one-to-one (previous: microexon OR 7.8, strict 16.9).

## Status / caveats

- **Pfam top-up pending:** 24 proteins from 12 genes new to this marker table (e.g. DPYSL4, SPOP, KPNA5) had no Pfam scan when these tables were made. They are treated as domain-less, so the domain columns for these few pairs are provisional. Running `scripts/run_all_latest.sh` after `pfam_hits_delta2.tsv.gz` exists refreshes everything.
- Partner = the dominant isoform elsewhere, so each event gets one comparison.
- ORFs for novel isoforms without an annotated start are longest-ATG calls.
- UniProt features are transferred only when the MANE and UniProt protein lengths agree (3,009 genes).
- Sashimi tracks in the panels are junction/exon usage aggregated from isoform UMIs, not read pileups.
- The gene-level test (maximum isoform Δusage per gene, sample sign-flip null) has not been run yet. It would remove the isoform-number bias at its source.

## Files

- `scripts/`: CONFIG-driven, with workstation paths.
  1. `export_isoform_function_inputs_v2.py`: export (labels from h5ad obs; std13 = `in_std13`).
  2. `run_pfam_scan_latest.py`: Pfam for proteins not scanned before (optional args: `<fasta> <out>`).
  3. `run_all_latest.sh`: features, replication, statistics, gene classes, figures, per-gene panels.
- `tables/`
  - `isoform_features.tsv.gz`, `isoform_pairs.tsv.gz`, `unique_pairs_with_flags.tsv.gz`
  - `pair_consequence_enrichment.tsv`, `pair_continuous_deltas.tsv`, `pair_disorder_test.tsv`
  - `pair_replication.tsv`: std13, per-sample sign test, `strict` flag
  - `gene_class_enrichment.tsv` (with `strict_*` columns), `gene_class_membership.tsv.gz`, `gene_universe_with_covariates.tsv`
  - `pfam_hits_merged.tsv.gz`
- `figures/`: figA–figE as PDF (editable text) plus PNG.
- `switch_panels/`: written by `run_all_latest.sh`.
- `cache/disorder.tsv.gz`: metapredict cache, so the workstation run does not need metapredict.
