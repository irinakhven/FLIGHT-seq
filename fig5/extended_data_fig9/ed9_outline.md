# Extended Data Fig. 9 — outline (approved 2026-12-15)

Format: Extended Data, 180 mm wide, ~140 mm high. Adult retinal nuclei (BD186a, 1419) not shown.

**Message:** Organoid–retina splicing differences are not explained by sequencing technology, developmental age or the
way junctions are classified.
**Story line:** organoids stay apart from adult retina at every age and platform (a) → the novel key junctions split
into retina classes (b) → the classes hold in an independent long-read adult retina (c) → organoid-biased junctions are
not used in fetal retina (d) → annotated-isoform switches are confirmed by Iso-Seq and fetal retina (e) → the
gene-group result survives alternative definitions (f).

**a** PC1 by age
- Role: "neither technology nor age explains this".
- Shows: annotated-site PC1 of Fig. 5a; 13 fetal retina libraries (D52–136, projected), 18 organoid libraries
  (w20–38); adult references: 43 RNA-seq libraries, 3 Iso-Seq retinas (projected).
- Plot: PC1 (y) vs age in weeks (x, linear) for fetal and organoids; adult references in a narrow axes on the right,
  same y. Marks as Fig. 5a.
- Source: data/pc1_by_age.tsv (fig10_fidelity_panels.py → fidelity_pc1_by_age.tsv).

**b** Novel key-junction classes — n per class (4,338 key junctions, one per novel isoform). Horizontal bars.
**c** Adult retina Iso-Seq — % of key junctions used (PSI > 0.1, >= 10 reads at the site) per class, n covered.
**d** Fetal retina — fetal use per class (used >= 0.1 / low 0.02–0.1 / absent <= 0.02), % of covered key junctions.
- b–d share the class rows. Source: data/key_junction_classes.tsv (nova10, nova08 tables).

**e** Annotated-isoform switches — per category (internal, internal unresolved, alt first exon, alt last exon,
3′-bias risk), Iso-Seq verdict (supports retina / tie / supports organoid isoform) and fetal side
(adult-like / organoid-like), % of covered switches. Source: data/switches.tsv (nova05, nova10).

**f** Gene groups under alternative definitions — Fig. 5c rows (novel organoid-biased), MH odds ratio for: main,
fetal-used genes removed, Iso-Seq-used genes removed, terminal novel exons excluded, depleted in every study.
Filled = FDR < 0.05. Source: data/geneset_robustness.tsv (ed9_data.py, nova07 functions).
