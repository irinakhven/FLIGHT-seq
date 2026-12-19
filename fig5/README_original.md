# Organoid vs adult human retina — novel splice junctions (all19 atlas)

Do the novel (NIC/NNC) splice junctions of the all19 organoid atlas behave like adult human retina?
and the Retina column / filter / detail table in the catalogue.

## Layout
```
run_retina.sh                 runs the steps below (names | retina | page)
scripts/nova_names.py         GENE_NIC1 / GENE_NNC2 names (rank by atlas UMIs within gene x category) -> results/chain_names.tsv
scripts/nova04_retina.py      the comparison (CONFIG at the top)
scripts/nova_classify.py      shared helper (chain structures -> introns), same as in novel_isoforms_all19
scripts/build_retina_data.py  page/retina.json for the atlas page (needs the page's core.json)
resources/                    MSigDB 7.5.1 GO BP/CC/MF + Reactome + KEGG by Ensembl gene (from conda-forge r-msigdbr 7.5.1);
                              HPO release 2026-09-01 (hp.obo, genes_to_phenotype.txt, phenotype.hpoa), gzipped
results/                      tables (below) + SUMMARY_retina.md + retina_summary.json
page/                         index.html (atlas page, current version) + retina.json
```

## Inputs (read in place, not copied)
- `../novel_isoforms_all19/`: chains.tsv.gz, chain_structures.tsv.gz, pb_lib_celltype.npz (+ groups), novel_chains.tsv
- `RV_DIR` = data/all19_retina_validation: recount3 junction counts of
  43 adult neural-retina bulk libraries (SRP015336, SRP098761, SRP222833) and the per-junction / per-chain evidence tables

## Method
- PSI of each novel junction against its annotated shared-site partner, in retina (summed reads, >= 20) and in organoids
  (junction UMIs of all chains in atlas cells): pooled, per stage (w20-21 / w26-32 / w38) and composition-matched to adult
  retina (rods .70, bipolar .10, Muller .07, amacrine .07, cones .04, horizontal .01; per-cell rates, w26-38 libraries).
- Reference organoid PSI = min(composition-matched, w38). Classes per junction:
  organoid_biased (retina PSI < 1/4 reference, one-sided binomial, BH q < 0.05), early_only (biased only vs w20),
  retina_supported (retina >= 1/2 reference), reduced, untestable_* (partner not covered, organoid PSI < 5%, no partner).
- Baseline: the same on annotated alternative pairs (two GENCODE junctions sharing a site).
- Chains / genes take the worst class of their novel junctions. Known-junction-only chains use the diagnostic-path
  co-observation from the validation folder (known_path_*).
- Gene sets: organoid-biased genes among genes with >= 1 testable junction, Mantel-Haenszel stratified by number of
  testable junctions x organoid expression quartile. Retinal disease genes: HPO Retinal dystrophy (HP:0000556) or
  Pigmentary retinopathy (HP:0000580) and descendants.

## Results (tables in results/)
| file | content |
|---|---|
| retina_novel_junction_fidelity.tsv.gz | per novel junction: organoid PSI by stage / matched, retina PSI (total, per study), class, q |
| retina_annotated_pair_baseline.tsv.gz | same for annotated alternative pairs |
| retina_chain_status.tsv.gz | per novel chain (with chain_name): retina class, key junction, event, coding, specificity |
| retina_gene_status.tsv | per gene: testable / biased / supported junctions |
| retina_geneset_enrichment.tsv | all gene sets, MH odds ratio, enrichment / depletion p and q |
| retina_focus_sets.tsv | pre-specified cilia / photoreceptor sets, gene- and junction-level |
| retina_ird_genes.tsv | retinal-disease genes: every novel junction with class, PSIs, chain, disease names |
| retina_detection_calibration.tsv.gz | retina detection vs organoid UMIs, novel vs annotated |
| chain_names.tsv | chain_id -> GENE_NIC1-style name |
| SUMMARY_retina.md, retina_summary.json | headline numbers |

Headlines: PSI Spearman organoid vs retina 0.55 (novel) vs 0.74 (annotated pairs); of 4,774 testable novel junctions
58% used in retina, 16% organoid-biased (annotated baseline 2.9%), 5.6% early-organoid only. Organoid-biased isoforms
concentrate in cell-junction / adhesion, synapse, EPH-ephrin and neurodevelopment genes (MH OR 2.7-4.5, q < 1e-8);
cilium / IFT / BBSome / transition zone / outer-segment genes are not enriched. IRD genes with organoid-biased isoforms
at >= 10% of w38 use: CACNA2D4, PCDH15, ODAD2, IFT88, CCDC40, RBP4, PITPNM3, SCAPER, LARGE1, SLC7A14, FSD1L, RP1, OPN1MW.

Caveats: bulk post-mortem adult retina vs developing organoids (w20-w38); fixed composition weights; junctions to
unannotated first / last exons are most often biased and can partly reflect 5'/3' capture differences between
single-cell long reads and bulk short reads; known-junction-only chains are not PSI-tested.
