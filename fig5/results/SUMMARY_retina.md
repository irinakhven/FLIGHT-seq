# Organoid vs adult human retina (nova04_retina.py)

Retina: recount3 junction reads, 43 adult neural-retina bulk libraries (SRP015336, SRP098761, SRP222833). PSI = novel junction / (novel + annotated shared-site partner), >= 20 reads. Organoid PSI from junction UMIs of all chains in atlas cells; reference PSI = min(composition-matched [rod-weighted, w26-38], w38 organoids).

## Fidelity

- PSI Spearman organoid vs retina: novel 0.55 (n=9281), annotated alternative pairs 0.74 (n=7385). By stage (novel): w20 0.47, w26-32 0.54, w38 0.52.
- Retina detection (>=3 reads in one library, >=2 studies) vs organoid UMIs, novel / annotated: [20.0, 50.0): 19% / 43%; [50.0, 100.0): 31% / 58%; [100.0, 300.0): 52% / 74%; [300.0, 1000.0): 72% / 92%; [1000.0, inf): 84% / 99%
- Testable novel junctions 4774: used in retina 58%, reduced 21%, early-organoid only 5.6%, organoid-biased 16%. Annotated alternative junctions: organoid-biased 2.9% of 5603.
- Chains: {'untestable': 9734, 'known_path_coobserved': 6474, 'retina_supported': 3080, 'known_path_not_coobserved': 2434, 'reduced': 1193, 'organoid_biased': 934, 'partly_supported': 317, 'early_only': 304}

## Gene sets (organoid-biased genes, MH stratified by testable junctions x expression)

606 of 3107 genes with a testable junction carry an organoid-biased junction.

| set | genes | biased obs/exp | MH OR | q |
|---|---|---|---|---|
| GOBP_CELL_JUNCTION_ORGANIZATION | 106.0 | 52/19.8 | 4.49 | 5e-13 |
| GOBP_CELL_JUNCTION_ASSEMBLY | 72.0 | 38/13.6 | 5.06 | 9.4e-11 |
| GOCC_ANCHORING_JUNCTION | 116.0 | 52/22.1 | 3.79 | 3.1e-10 |
| GOBP_BIOLOGICAL_ADHESION | 183.0 | 71/35.2 | 2.96 | 1.3e-09 |
| GOBP_CELLULAR_COMPONENT_MORPHOGENESIS | 141.0 | 59/27.4 | 3.23 | 1.3e-09 |
| GOBP_REGULATION_OF_CELL_ADHESION | 94.0 | 44/18.3 | 4.03 | 1.7e-09 |
| GOBP_REGULATION_OF_CELL_SUBSTRATE_ADHESION | 36.0 | 23/7.2 | 8.11 | 3.2e-09 |
| GOCC_SYNAPSE | 209.0 | 76/39.4 | 2.74 | 3.3e-09 |
| GOCC_CELL_CELL_JUNCTION | 76.0 | 38/15.0 | 4.40 | 3.7e-09 |
| REACTOME_NERVOUS_SYSTEM_DEVELOPMENT | 86.0 | 39/15.8 | 3.97 | 9.6e-09 |
| GOBP_FOCAL_ADHESION_ASSEMBLY | 18.0 | 14/3.4 | 16.89 | 1.6e-08 |
| GOBP_REGULATION_OF_CELL_MORPHOGENESIS | 60.0 | 31/11.8 | 4.80 | 2e-08 |
| GOBP_REGULATION_OF_ANATOMICAL_STRUCTURE_MORPHOGENESIS | 126.0 | 52/24.4 | 3.19 | 2e-08 |
| GOCC_POSTSYNAPSE | 112.0 | 47/21.5 | 3.29 | 4.2e-08 |
| GOBP_TRANSMEMBRANE_RECEPTOR_PROTEIN_TYROSINE_KINASE_SIGNALING_PATHWAY | 97.0 | 42/18.3 | 3.52 | 4.4e-08 |

Pre-specified cilia / photoreceptor sets:

| set | genes | biased obs/exp | MH OR | p (enriched) | junctions biased / used |
|---|---|---|---|---|---|
| GOCC_CILIUM | 129 | 23/26.0 | 0.85 | 0.75 | 12% / 64% |
| GOBP_CILIUM_ORGANIZATION | 86 | 13/16.2 | 0.76 | 0.82 | 12% / 62% |
| GOCC_CILIARY_BASAL_BODY | 30 | 6/5.9 | 1.01 | 0.49 | 14% / 67% |
| GOCC_CILIARY_TRANSITION_ZONE | 15 | 1/2.7 | 0.34 | 0.87 | 5% / 70% |
| GOCC_CILIARY_TIP | 10 | 2/1.9 | 1.09 | 0.46 | 20% / 67% |
| REACTOME_INTRAFLAGELLAR_TRANSPORT | 9 | 1/1.6 | 0.57 | 0.69 | 17% / 58% |
| GOCC_PHOTORECEPTOR_CONNECTING_CILIUM | 9 | 1/1.6 | 0.59 | 0.69 | 8% / 77% |
| GOCC_PHOTORECEPTOR_OUTER_SEGMENT | 21 | 5/4.5 | 1.14 | 0.39 | 12% / 60% |
| GOCC_PHOTORECEPTOR_INNER_SEGMENT | 12 | 3/2.4 | 1.34 | 0.32 | 15% / 60% |
| GOCC_CENTROSOME | 95 | 23/17.3 | 1.45 | 0.062 | 20% / 51% |
| GOBP_DETECTION_OF_LIGHT_STIMULUS | 20 | 7/4.1 | 2.09 | 0.05 | 21% / 58% |
| GOCC_SYNAPSE | 209 | 76/39.4 | 2.74 | 6.7e-12 | 33% / 42% |
| GOBP_CELL_CYCLE | 216 | 50/40.8 | 1.33 | 0.046 | 20% / 50% |
| GOCC_MITOCHONDRION | 240 | 39/44.5 | 0.84 | 0.83 | 14% / 57% |

All other testable junctions: 16% biased / 57% used. Annotated alternative junctions show no adhesion/synapse/neurodevelopment enrichment (same test).

## Inherited retinal disease genes (HPO 2026-09-01: Retinal dystrophy / Pigmentary retinopathy + descendants)

163 IRD genes with novel junctions; junction classes {'untestable_low_organoid_psi': 160, 'retina_supported': 85, 'untestable_no_partner': 26, 'reduced': 23, 'organoid_biased': 22, 'early_only': 7, 'untestable_retina_coverage': 2}; IRD genes vs others, biased: Fisher OR 1.17, p=0.57.

| gene | junction | type | PSI w20 / w26-32 / w38 / matched | retina PSI (reads) | disease |
|---|---|---|---|---|---|
| CACNA2D4 | chr12:1797536-1799999(-) | exon_skipping | 0.76 / 0.70 / 0.75 / 0.71 | 0.15 (655/4433) | Cone rod dystrophy; Retinal cone dystrophy 4 |
| PCDH15 | chr10:54062221-54066756(-) | novel_exon_junction | 0.66 / 0.61 / 0.61 / 0.60 | 0.06 (60/1036) | Usher syndrome type 1; Usher syndrome, type ID; Usher syndrome, type I |
| ODAD2 | chr10:27961716-27971107(-) | exon_skipping | 0.58 / 0.62 / 0.58 / 0.60 | 0.03 (2/78) | Primary ciliary dyskinesia |
| IFT88 | chr13:20625850-20628020(+) | novel_exon_junction | 0.17 / 0.27 / 0.41 / 0.51 | 0.01 (6/576) | Retinitis pigmentosa |
| IFT88 | chr13:20628030-20631015(+) | novel_exon_junction | 0.17 / 0.27 / 0.41 / 0.51 | 0.01 (8/578) | Retinitis pigmentosa |
| CCDC40 | chr17:80065607-80066223(+) | alt_3ss | 0.25 / 0.27 / 0.31 / 0.26 | 0.00 (2/504) | Primary ciliary dyskinesia |
| RBP4 | chr10:93601047-93612153(-) | novel_exon_junction | 0.19 / 0.26 / 0.24 / 0.24 | 0.01 (1/131) | Retinal dystrophy, iris coloboma, and comedogenic acne syndrome |
| PITPNM3 | chr17:6456266-6457593(-) | novel_exon_junction | 0.32 / 0.26 / 0.23 / 0.25 | 0.01 (3/490) | Cone rod dystrophy; Cone-Rod dystrophy 5 |
| CACNA2D4 | chr12:1843387-1844401(-) | novel_exon_junction | 0.27 / 0.27 / 0.22 / 0.24 | 0.03 (123/4579) | Cone rod dystrophy; Retinal cone dystrophy 4 |
| SCAPER | chr15:76504975-76514230(-) | novel_exon_junction | 0.08 / 0.15 / 0.26 / 0.21 | 0.01 (38/3234) | Bardet-Biedl syndrome; Intellectual developmental disorder and retinit |
| LARGE1 | chr22:33650669-33757079(-) | novel_exon_junction | 0.18 / 0.19 / 0.20 / 0.22 | 0.00 (0/2540) | Congenital muscular dystrophy with intellectual disability; Muscular d |
| SLC7A14 | chr3:170570594-170585910(-) | alt_3ss | 0.24 / 0.22 / 0.16 / 0.19 | 0.02 (20/1170) | Retinitis pigmentosa; Retinitis pigmentosa 68 |
| FSD1L | chr9:105512937-105549136(+) | alt_3ss | 0.16 / 0.18 / 0.22 / 0.15 | 0.01 (15/1338) | Cone rod dystrophy; Retinitis pigmentosa; Retinitis pigmentosa 109 |
| CCDC40 | chr17:80065607-80065923(+) | alt_3ss | 0.14 / 0.18 / 0.16 / 0.12 | 0.01 (4/506) | Primary ciliary dyskinesia |
| RP1 | chr8:54621582-54624669(+) | exon_skipping | 0.14 / 0.11 / 0.10 / 0.11 | 0.01 (80/11922) | Retinitis pigmentosa; Retinitis pigmentosa 1 |
| OPN1MW | chrX:154190223-154191264(+) | alt_3ss | - / 0.09 / 0.14 / 0.10 | 0.01 (11/1775) | Cone rod dystrophy |
| LARGE1 | chr22:33761559-33900366(-) | novel_exon_junction | 0.16 / 0.08 / 0.08 / 0.10 | 0.00 (0/1299) | Congenital muscular dystrophy with intellectual disability; Muscular d |
| FKTN | chr9:105558166-105563474(+) | novel_exon_junction | 0.09 / 0.06 / 0.08 / 0.07 | 0.00 (0/278) | Walker-Warburg syndrome |
| RCBTB1 | chr13:49544864-49545514(-) | novel_exon_junction | 0.02 / 0.06 / 0.08 / 0.06 | 0.00 (9/2132) | Retinal dystrophy with or without extraocular anomalies |
| POMGNT2 | chr3:43090610-43093031(-) | novel_exon_junction | 0.08 / 0.07 / 0.07 / 0.06 | 0.00 (0/765) | Walker-Warburg syndrome |
| INVS | chr9:100104628-100112012(+) | novel_exon_junction | 0.05 / 0.05 / 0.05 / 0.07 | 0.00 (2/820) | Senior-Loken syndrome |
| RGR | chr10:84245170-84252856(+) | exon_skipping | 0.09 / 0.07 / 0.05 / 0.07 | 0.00 (217/45407) | Retinitis pigmentosa; Retinitis pigmentosa 44 |

Caveats: bulk adult retina (post-mortem, 3 studies) vs developing organoids (w20-w38); composition matching uses fixed adult-retina weights; unannotated first/last-exon junctions are most often biased and can partly reflect 5'/3' capture differences between single-cell long reads and bulk short reads; known-junction-only chains are not tested by PSI (diagnostic paths need phasing).
