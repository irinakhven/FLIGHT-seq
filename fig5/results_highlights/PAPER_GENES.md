# Genes and gene groups for the organoid-vs-retina isoform section

Inputs: nova04 (novel junction PSI, recount3 adult retina, 43 libraries), nova05 (dominant known isoform, junction-mixture EM),
nova07 (gene-set enrichment, MH-stratified by isoform complexity x expression), nova08 (independent Iso-Seq check, Riepe et al. 2024,
3 adult retinas; Iso-Seq PSI = reads of the novel key junction / reads of all Iso-Seq junctions sharing its donor or acceptor, exact coordinates).

## 1. Iso-Seq check of the novel-junction classes (key junctions, high/medium confidence, Iso-Seq denominator >= 10)

| nova04 class | junctions | Iso-Seq PSI > 0.1 |
|---|---|---|
| retina_supported | 1437 | 31.8% |
| partly_supported | 70 | 41.4% |
| reduced | 574 | 13.4% |
| organoid_biased | 533 | 11.3% |
| early_only | 194 | 4.6% |

Spearman of key-junction PSI: Iso-Seq vs short-read retina 0.42, Iso-Seq vs organoid 0.29 (n = 5,991).
The short-read classes are confirmed by an orthogonal long-read retina dataset; ~11% of organoid-biased junctions are nevertheless
used in Iso-Seq (e.g. DCAF1, RASSF2, CEP57, PRKN) and should not be called organoid-specific.

## 2. Gene groups (nova07)

Novel organoid-biased junctions (606 of 3,107 testable genes): 903 sets at FDR 5%, none depleted.
Leading collapsed terms: cell junction organization (52 vs 20 expected, MH OR 4.4), biological adhesion (OR 2.9), synapse (OR 2.7),
Reactome nervous system development / axon guidance (OR 3.9), regulation of cell-substrate adhesion (OR 8.0), focal adhesion assembly
(14/18 genes, OR 15.6), EPH-ephrin signalling (14/19, OR 12.6), RTK signalling (OR 3.5), actin, growth regulation, vesicle transport.
Robust to removing the 56 genes whose organoid-biased junction is used in Iso-Seq (all ORs stay 2.1-12, p < 1e-5).
  EPH-ephrin genes: ARHGEF7 EFNA5 EFNB2 EPHA10 EPHA2 EPHA6 EPHB2 FYN KALRN LYN MYH11 PTK2 RASA1 SDC2
  Focal adhesion: ARHGEF7 CLASP1 CLASP2 COL16A1 CORO2B EFNA5 EPB41L5 FMN1 PTK2 PTK2B PTPRA PTPRJ SORBS1 TAOK2
Not enriched: phototransduction (5/2.4, q 0.10), outer segment, connecting cilium, cilium, HPO retinal dystrophy (18/16.1, OR 1.16),
any organoid cell-type program, mitochondrion.

Known dominant-isoform switches (588 of 12,864 genes, 3'-bias-risk calls excluded): 117 sets at FDR 5%, weaker and more scattered:
microtubule / motor / tubulin binding (OR 2.4-4.6), neuron projection, distal axon, syntaxin binding (OR 4.2), synapse (OR 1.7),
cell junction organization (OR 1.8). Photoreceptor, phototransduction, outer segment, connecting cilium, IRD genes (12 vs 18.7) and
Müller glia program are under-represented (not significant).

Combined (1,115 of 13,418 genes): junction assembly, synapse, neuron projection, ephrin signalling, focal adhesion, cation channel
complex, RTK signalling at q < 1e-4; cone program OR 2.2 (q 0.008). Depleted: translation (4 vs 23), ribonucleoprotein complex,
RNA binding, RNA metabolism, mitochondrial envelope, small-molecule metabolism (q 0.002-0.04) - housekeeping isoform usage is the
best-reproduced part of the transcriptome.

Suggested wording: "Organoid-specific transcript structures are concentrated in genes for cell-junction and cell-substrate adhesion,
synapse organisation and axon-guidance signalling (EPH/ephrin, focal adhesion, receptor tyrosine kinase pathways), whereas
phototransduction, photoreceptor cilium and inherited-retinal-disease genes are not over-represented and housekeeping
(translation, RNA processing, mitochondrial) genes are depleted. Isoform-dependent studies of adhesion, synaptogenesis and
ephrin/RTK signalling in retinal organoids should therefore be checked against adult retina transcript models."
Caveat: organoids are developing tissue (w20-38) and these are developmentally regulated programs, so part of the difference is
developmental stage, not organoid artefact; the analysis cannot separate the two without fetal retina.

## 3. Genes worth naming

Conserved novel isoforms (organoid = retina, confirmed by Iso-Seq):
- STX3 NNC (novel 3'ss, -9 nt): PSI 1.00 organoid / 1.00 short-read retina / 0.56 Iso-Seq (546 reads at the site). Dominant STX3 isoform. Holds.
- SAMD11 NNC1 (novel first exon): 0.90 / 0.76 / 0.97 Iso-Seq. Holds.
- INVS NNC1 (alt 3'ss): 0.88 / 0.39 / 0.72 Iso-Seq. Present in retina, lower in short reads.
- FSD1L NNC1: 0.82 / 0.63 / 0.72. CFAP418 NNC1 (novel cassette): 0.15 / 0.26 / 0.40 (retina-enriched; previous "negative" call no longer holds).
- IMPDH1 NIC (17-nt exon), PRCD NIC, CNNM4 NIC: whole chain found in Iso-Seq (867, 167, 210 reads).
- IFT140 NNC1 (novel cassette): 0.37 / 0.51 / 0.22 (36 reads).

Organoid-specific novel isoforms in retinal-disease genes (short-read retina ~0, Iso-Seq PSI 0 with >= 50 site reads):
- CACNA2D4 exon skipping 0.75 organoid vs 0.15 retina, Iso-Seq 0/325; novel last exon 0.22 vs 0.03, Iso-Seq 0/174.
- RP1 exon skipping 0.11 vs 0.007, Iso-Seq 0/296.
- IFT88 novel cassette exon 0.41 vs 0.01, Iso-Seq 0/108.
- OPN1MW alt 3'ss 0.14 vs 0.006, Iso-Seq 0/342.
- SCAPER novel first exon 0.26 vs 0.01, Iso-Seq 0/537. RCBTB1, POMGNT2 novel first exons (Iso-Seq 0/286, 0/168).
- PITPNM3 novel last exon 0.23 vs 0.006, Iso-Seq 0/82. CCDC40 alt 3'ss 0.31 vs 0.004, Iso-Seq 0/48.
- RGR exon skipping 0.05 vs 0.005, Iso-Seq 0/5,179 (low PSI, but clean).
- Non-IRD, earlier list: NCAM1 exon skipping 0.82 vs 0 (0/74), XRCC4 novel first exon 0.85 vs 0 (0/51), SATB1, STXBP5L. Hold.
- Not resolvable in Iso-Seq (too few reads): RAX (0.72 vs 0.04), ODAD2, LARGE1, SLC7A14, PCDH15, CAMKMT.

Reversed or weakened claims:
- DCAF1 NNC1 (novel first exon, 0.94 organoid, 0 in short-read retina) is used in Iso-Seq retina at PSI 0.46 (255 site reads):
  not organoid-specific; the short-read absence is likely a coverage/alignment issue at this site.
- TULP1 NNC1 (novel last exon) looked retina-enriched in short reads (0.19 vs 0.85) but Iso-Seq gives 0.14: 3'-end bias, do not claim.
- CACNA1F NIC1 exon skipping: short-read retina 0.37, Iso-Seq 0/272 - discordant, drop.
- OPN1SW NICs: early_only (0.33 vs 0.07), Iso-Seq 0.03 - organoid/early-enriched, consistent.
- WHRN exon 7B, USH2A, RBP4: no Iso-Seq coverage; short-read evidence only.

Known-isoform switches worth naming (nova05, Iso-Seq supports retina top): PDC alternative first exon (organoid 2% vs retina 93%);
internal switches KBTBD11 (also an organoid-biased novel chain), SIRT1, TBC1D12, N4BP1, WHAMM, ATF5, CPAP, ARSK; DCAF1 internal switch.
IMPDH1 and TULP1 dominant-isoform differences are 3'-bias-risk / organoid-supported in Iso-Seq: same isoform in both tissues.

Files: paper_gene_evidence.tsv (one row per gene, all evidence), novel_chains_isoseq_check.tsv.gz (every novel chain),
novel_key_junction_class_vs_isoseq_psi.tsv, ../genesets/genesets_*.tsv.
