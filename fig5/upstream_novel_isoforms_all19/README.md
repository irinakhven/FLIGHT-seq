# Novel splice chains in the all19 atlas

Matrix: `hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial` (GENCODE v49 + pooled flightcollapse 0.6.3 on 19
libraries, collapsed to splice-chain units, FSM/ISM/contiguous-partial counting). Cells: the 51,923 QC'd atlas cells
(`all19_atlas/release/final_cell_annotations.tsv.gz`), reviewed cell types. All chains are kept (the released h5ad
drops chains seen in < 20 cells).

```bash
cd data/flightcollapse_dev/organoid_pooled_all19_063/novel_isoforms_all19
PY=python nohup bash run_novel_all19.sh > run.log 2>&1 &
```

| step | script | what |
|---|---|---|
| structures | nova00_structures.py | exon structures of all chain units (from the 3 GB chain GTF) |
| counts | nova01_counts.py | one matrix pass on atlas cells: library x cell-type pseudobulk, cells per library, per-cell UMIs by chain class |
| novel | nova02_novel.py (+ nova_classify.py) | novel chains, splicing events, reproducibility, cell-type specificity, stage shifts, coding impact, gene tiers |
| export | nova03_export.py | per-cell data of the selected genes for the atlas page |

## Definitions

- Novel chain: chain unit with no GENCODE member (source_class flightcollapse) and flightcollapse category NIC or NNC.
  fc-only ISM (fragments of GENCODE chains), fusions and intergenic/genic models are reported, not analysed.
- Event: the novel chain is compared with its closest annotated chain of the same gene (most shared junctions,
  fewest extra ones, then shared splice sites and expression). Each differing segment is typed as exon inclusion,
  exon skipping, alternative 5'/3' site, alternative first/last exon, intron retention or complex, and marked novel
  (unannotated junction / exon not overlapping any annotated exon) or known-parts-in-a-new-context. The primary
  event follows a fixed priority (novel cassette exon > novel first exon > novel last exon > novel 5'/3' site >
  novel skipping > ... > known combinations). Microexon: included/skipped exon <= 30 nt.
- Confidence: high = every unannotated junction canonical and short-read supported, no alt site shift <= 6 bp without
  short reads, splice-match read share >= 0.5; for chains made of known junctions: full-splice-match share >= 0.3
  and splice-match share >= 0.5. Medium = canonical and (short-read supported or lFDR <= 0.05).
- Observed in a library: >= 5 UMIs in >= 3 cells. Reproducible in a stage: observed in >= ceil(2/3 n) replicate
  libraries (early 2/3, intermediate 8/11, adult 3/4). BD180c_ribodepleted is never a replicate.
- Cell-type specific: PSI (chain / gene UMIs) in the target cell type vs the other cell types of the same library
  (Unresolved excluded); >= 20 gene UMIs in both arms, >= 4 libraries from >= 3 organoid batches, median |dPSI| >= 0.2,
  >= 80% of libraries in the same direction. Targets exclude Unresolved, RGC-like, Vascular.
- Stage shift within a cell type: median library PSI in one stage minus another (>= 2 libraries each, gene >= 20 UMIs),
  dPSI >= 0.2 and >= 80% of library pairs ordered the same way.
- Gene tier per library: A/B = top chain novel and novel share >= 0.5 with raw and splice-match-weighted counts
  (A: top novel chain high confidence); C = one mode only.

## Outputs

`novel_chains.tsv`, `novel_events.tsv`, `novel_junctions.tsv`, `gene_novelty.tsv`, `celltype_psi.tsv.gz`,
`class_summary.tsv`, `SUMMARY.md`, `page/` (atlas page data).

## Step 4 — adult human retina comparison (`nova04_retina.py`, `bash run_novel_all19.sh retina`)

Inputs: `RV_DIR` (all19_retina_validation: recount3 junction counts of 43 adult neural-retina libraries + evidence tables),
`resources/msigdb_7.5.1_go_reactome_kegg_ensembl.gmt.gz` (MSigDB 7.5.1 GO/Reactome/KEGG by Ensembl gene),
`resources/hpo/` (HPO 2026-09-01: hp.obo, genes_to_phenotype.txt, phenotype.hpoa; gzipped).
Per novel junction: PSI vs its annotated shared-site partner in retina and organoids (pooled, per stage, composition-matched).
Classes: organoid_biased (retina < 1/4 of min(matched, w38) organoid PSI, binomial BH q < 0.05), early_only, reduced,
retina_supported (retina >= 1/2), untestable_*. Chains/genes inherit the worst class of their novel junctions.
Outputs in `retina/`: retina_novel_junction_fidelity.tsv.gz, retina_annotated_pair_baseline.tsv.gz, retina_chain_status.tsv.gz,
retina_gene_status.tsv, retina_geneset_enrichment.tsv, retina_focus_sets.tsv, retina_ird_genes.tsv,
retina_detection_calibration.tsv.gz, retina_summary.json, SUMMARY_retina.md.
