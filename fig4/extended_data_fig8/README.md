# Extended Data Fig. 8 · Microexons

## Panels a–c

From the extracted package run `python run.py ed8-examples --out ../results/ed8-examples`. The [panel script](ed8_panels_a_c.py) writes a PDF, PNG, three CSVs and a JSON summary. Inputs under `figure4/ED8/examples/` retain the 19 relevant columns of all 4,678 pair records, the Pfam and exon rows for the four illustrated chains, the two full event definitions and the original pseudobulk group order.

**a** Keep candidate pairs with the microexon flag (≤30 nt). In order, classify internal in-frame changes of at most ten residues within a Pfam hit, the remaining such in-frame changes, frameshifts with a predicted NMD-sensitive partner on either side, then all remaining pairs. Counts are 18, 16, 4 and 28 pairs in 13, 14, 4 and 21 genes, respectively. All 66 directed pairs agree with the inclusion-index analysis. The flags, domain calls and protein lengths come from the upstream functional analysis.

**b and c** Sum all retained event-arm chain counts in each library and analysis cell type. ERGIC3 has one inclusion and two exclusion chains. SFT2D1 has two inclusion and one exclusion chain. Require ≥20 cells and ≥20 informative UMIs and omit BD180c_ribodepleted. The 160 ERGIC3 and 133 SFT2D1 points agree with the native event matrices. The two chains drawn per example illustrate the protein change.

ERGIC3 has a 15-nt insertion at the codon for residue 229, after coding nucleotide 685. The JSON reports the integer one-based codon. The protein lengths are 388 and 383 aa. SFT2D1 shifts frame after residue 21 and has a predicted stop at 41. Got1 spans residues 34–144 of the 159-aa protein. The script checks schematic positions against exon coordinates, fixed GENCODE v49 coding starts and supplied protein annotations.

For a separate native-matrix check, set `FLIGHTSEQ_DATA` to the extracted package and `ALL19_RESULTS` to the original event folder, then run the panel script directly in a new output directory. The reviewer launcher always uses the compact all19 route.

## Panels d and e

From the reviewer package root, choose either command.

```bash
python run.py ed8 --out ../results/ed8
python run.py microexons --out ../results/microexons
```

The first command runs [the panel script](ed8_panels_d_e.py) on saved per-cell regulator counts and two inclusion tables. The second [recomputes those inputs](../../reviewer/microexons.py) from all19 `layers/counts` and the 66 directed candidate pairs in `figure4/ED8/candidate_pairs.tsv`. It checks all 51,923 cells, the two indices and the Fig. 4e heatmap, then generates panels d and e from the new values. Both commands produce PDFs, PNGs, CSVs and a checked summary.

The candidate pairs cover 52 events with microexons of at most 30 nt. The upstream [pair and domain analysis](../../fig3/gene_class_enrichment_domains/domain_sequence_followup/) defines the candidates. Repeating the original regulator extraction from per-sample hybrid matrices is optional. The H5AD route uses the retained chains directly.

## Panel d

For the nine displayed regulators, dot area represents the fraction of cells with ≥1 UMI. Colour is log1p of pooled counts per 10,000 retained UMIs, scaled to 0–1 per gene over 11 types. The key says “pooled” to distinguish the value from a mean of cell-level log expression. The pooled inclusion index counts each directed pair once, including repeated use of a chain in different pairs. The rows follow this index.

## Panel e and Fig. 4d–e

The [library-level analysis](microexons/microexon_index_by_sample.py) counts each chain once, giving inclusion precedence where a chain has both roles. Groups with ≥20 cells and ≥200 informative UMIs yield 188 library × cell-type rows. Restricting to the 11 displayed types and excluding BD180c_ribodepleted gives 161 points in e. SRRM3 and SRRM4 counts are summed before the log transform. Spearman ρ is 0.6886 for SRRM3+4 and −0.6832 for PTBP1. Fig. 4e also excludes the second cDNA aliquot before pooling the 18 independent libraries by stage.
