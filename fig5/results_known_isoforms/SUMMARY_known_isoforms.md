# Known isoforms: organoid vs adult human retina (nova05_known_isoforms.py)

Retina isoform shares estimated from junction reads alone (recount3, 43 adult neural-retina bulk libraries, 3 studies;
Poisson junction-mixture EM over GENCODE v49 + organoid splice chains). Organoid shares composition-matched to adult
retina (w26-38). Junctions within 6 nt merged; truncated GENCODE / fc_ISM fragments of organoid-supported chains
merged into their parents (30,061 fragments). Independent check: Riepe et al. 2024 PacBio Iso-Seq of
3 adult retinas (IsoQuant models + counts, Zenodo 10371395; 3,251,852 of
3,606,207 reads matched to candidate chains).

## Concordance

- Genes analysed 14,199; junction-identifiable (EM on organoid junctions recovers the organoid top chain
  and its share within 0.1): 95.7%. Identifiable with >= 500 retina junction reads: 12,864.
- Same dominant isoform organoid vs retina (short reads): 73.0%
  (76.4% when the organoid top is a known isoform).
- Isoform shares (chains >= 5% in organoids): Pearson organoid vs retina 0.82 (n=36,847);
  with long-read coverage (n=24,433): retina short-read vs long-read 0.81,
  organoid vs long-read 0.81.
- Long-read top isoform (genes with >= 20 Iso-Seq reads, n=8,905): equals organoid top 78.7%,
  equals short-read retina top 75.5%; 89.3% when short-read retina and organoid agree.

## Dominant-isoform switches (770: organoid top >= 0.4, retina top >= 0.4, organoid top <= 0.2 in retina, retina top in >= 2/3 studies)

Categories: internal_switch = internal difference with a shared-site junction pair (retina PSI - organoid PSI >= 0.3);
internal_unresolved = internal difference without such a pair; alt_first_exon / alt_last_exon = differences confined to the
5' / 3' end (kept separate: developmental promoter / polyA use); 3prime_bias_risk = retina top is a junction subset of the
organoid top (expected from 3' bias of post-mortem bulk RNA).

Long-read verdict per switch (Iso-Seq share of retina top vs organoid top, >= 20 reads):

| category | no_longread_coverage | supports_organoid_top | supports_retina_top | tie |
|---|---|---|---|---|
| internal_switch | 69 | 26 | 75 | 5 |
| internal_unresolved | 34 | 10 | 19 | 8 |
| alt_first_exon | 81 | 45 | 39 | 2 |
| alt_last_exon | 63 | 20 | 88 | 4 |
| 3prime_bias_risk | 73 | 93 | 12 | 4 |

- 3prime_bias_risk switches are mostly rejected by long reads (as expected for an artefact class).
- Long-read-supported internal switches (top by Iso-Seq reads): PSAP, CYTH1, APBB1, VDAC3, KIF21A, SUCO, ADAR, DCTN2, KBTBD11, PRP4K, SUDS3, PHF20.
- Long-read-supported alternative last exon: PLEKHB2, OGA, GFM1, SSR1, ATP2A2, ZFR, PIK3R3, BCLAF1, CEP57, AFF4, BTAF1, ARHGAP29.
- Long-read-supported alternative first exon: IGF1R, SLC7A5, TSC22D3, SLC6A9, ANKH, ARID1A, NOL3, FGF9, APBB2, SPATA20, BSCL2, RFTN1.

## Caveats

Retina shares are junction-based (no phasing); first/last-exon calls depend on 5'/3' completeness of both bulk short reads
and Iso-Seq; organoid junction usage is derived from chain assignment (5-nt fuzzy catalogue, ~7% ISM/3'-truncation
recovery), hence the 6-nt merge and fragment handling; fixed adult composition weights; Riepe data are 3 donors.
Fragment detection is structural (no GENCODE mRNA_start_NF/end_NF tags used).
