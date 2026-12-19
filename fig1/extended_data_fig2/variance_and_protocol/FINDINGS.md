# What MOFAcell and LIANA add to the short-read story (Fig. 1 / Supp. Fig. 1)

Data: 113 short-read libraries, the 210,002 cells of the joint object (≤2,000
per library), 10 cell types with enough cells to be MOFA views. Numbers are
from the **non-integrated** run unless marked; the Harmony run and a
depth-matched run (3,000 UMIs/cell) are given where they matter. Full tables
are in `results/REPORT.md` (and `results_ds3000/REPORT.md`).

## 1. The headline: day dominates, chemistry is a minority and specific

MOFAcell's 10 factors capture 44–77 % of each cell type's library-to-library
variance (mean 61 %). Of that captured variance:

| | nonint | harmony | nonint, 3,000 UMI/cell |
|---|---|---|---|
| between experiment days (raw η², R²-weighted) | **75 %** (71–78 % across cell types) | 77 % | 72 % |
| same, chance-corrected | 71 % | 73 % | 67 % |
| explained by the condition **within** a day (ε², error term = same-day replicates) | **15 %** (13–19 %) | 14 % | 19 % |

In absolute terms (nonint, mean over cell types), the 61 % of variance the
factors capture splits into about 46 % between days, 9 % chemistry within the
day and 6 % replicate-level residual.

This is the cell-type-resolved version of the Fig. 1c decomposition (64 % day
on the pseudobulk PCA). The improvement is that the chemistry share is
estimated with the day held fixed, so it is not confounded. It also holds in
every one of the 10 cell types, at matched depth, and after Harmony.

Suggested sentence: *"Across ten retinal cell types, ~75 % of reproducible
library-to-library variation lay between experiment days; the chemistry
tested within a day accounted for ~15 %, concentrated in two factors
specific to the RT enzyme and to betaine (below)."*

## 2. Which chemistry does what (within-day contrasts, factor SDs vs same-day STD)

Replicate noise floor: STD libraries differ from their same-day STD mean by
0.05–0.31 SD (median per factor). Condition libraries are further away for
8/10 factors (FDR < 0.05). The large deviations come from a few specific
changes:

- **Factor 5: RT enzyme / RNase inhibitor** (ε² RI 62 %, RT enzyme 48 %; 46 % of its
  variance is within-day). All three DBscript Turbo 3.0 libraries on
  09.07.2026 (BD_151/153/155) sit +3.3 to +3.6 SD from their STD, and the two
  on 11.08.2026 (BD_169/171) +1.3 to +1.4. The loadings rise with gene length
  (median Spearman ρ = 0.29 against log gene span), so DBscript libraries gain
  long genes and lose short immediate-early/stress transcripts (DUSP1, CITED2,
  DDIT3, MALAT1). That fits the longer DBscript cDNA on TapeStation and in BD147.
- **Factor 7: betaine / 2× Maxima** (61 % within-day). Every betaine-containing
  library sits −2.5 to −3.9 SD from its STD (BD_67, BD_62, BD_119b, BD_134,
  BD_107), about 45× the replicate floor.
- **Factor 2: a gene-length / sensitivity axis.** Its loadings follow gene span
  (ρ = 0.39; NRXN1/3, NRG1, AUTS2, TENM2, MAGI2, MACROD2), and it correlates
  with genes/cell (ρ = 0.62). Within a day, the aCat715 libraries of 30.03.2026
  sit 1.0–1.8 SD below their STD. Between days, the grey LU-31 titration day
  (02.03.2026) is lowest (−3.8 mean) and the 11.08.2026 day (LU-35 w28,
  2,500 cells loaded) is highest (+2.8; the LU-35 w32 day, 07.09.2026, is −0.3).
  **Possible lead:** this technical axis separates
  the LU-35 w28 day from LU-35 w32. It may contribute to the unexplained
  LU-35 "backwards" pseudotime in the timecourse, because neuronal maturation
  genes are long. Testable by regressing F2 out before the timecourse.
- **Factor 4 is maturation, and chemistry does not touch it.** Its variance is
  96 % between days, with age R²adj 42 % and batch 55 %. Glial/cone maturation
  genes: VIM, HES1, ARR3, GUCA1B/C, PDE6H, CLU, ZIC1. The condition explains 0 %
  of its within-day variance (FDR 0.55). So the biological ageing programme is
  not distorted by any chemistry tested.

The remaining factors are mostly batch/day programmes: F3 and F8 have batch
ε² 66–88 %, and F8 is a Müller glia ID3/SPARC/TF/CRYAB programme.

Gene-length signatures vanish in the Harmony version (|ρ| ≤ 0.14 for every
factor). Integration absorbs the length axis into its correction, so the
clearest chemistry readout is visible only without integration.

## 3. Harmony: what changes and what does not

- Harmony (key = sample) lowers the variance MOFAcell captures by about a third
  (mean 61 % → 44 %). The *proportions* stay the same: about 77 % between
  days and 14 % chemistry within day. At the library level, integration does
  not remove the day structure; it shrinks all variation fairly evenly.
- Labels hardly move: 95.9 % of cells carry the same label in both versions.
  LIANA results are therefore nearly identical between versions
  (Jaccard medians within ±0.01).
- Recommendation: report the non-integrated numbers, and show Harmony as the
  sensitivity check (ED 9 "Harmony sensitivity" fits).

## 4. LIANA: chemistry does not change inferred communication; depth does

Overlap of each library's top-250 interactions (median Jaccard; the second
value restricts both libraries to the sender→receiver pairs they share, so
composition does not count):

| pair of libraries | nonint | composition-controlled |
|---|---|---|
| same day, STD vs STD (replicates) | 0.51 | 0.58 |
| same day, condition vs STD | **0.48** | **0.55** |
| same week, different day | 0.21 | 0.40 |
| different week | 0.18 | 0.39 |

A different chemistry on the same day is almost as close to STD as a
replicate is. A different day is far away, and the same organoid age on
another day is no closer than a different age. Communication profiles are
therefore set by the day's sample (batch, dissociation), not by chemistry.

LR-MOFA (73 sender&receiver views, 6 factors): the main communication factor
(Factor 1, 19 % mean variance) tracks **detection depth**: genes/cell
ε² 81 %, UMIs/cell 73 %. Chemistry within day explains 7 % of LR variance.
Magnitude-based communication scores scale with sensitivity. That cuts both
ways for the paper: it argues that sensitivity matters downstream, and it
means CCC comparisons between protocols must be depth-matched. The
depth-matched run (`results_ds3000/`) is that control:
at 3,000 UMIs/cell the depth factor disappears (the largest LR factor
drops to 7 % and none tracks UMIs/cell), and a condition library becomes
exactly as close to its same-day STD as replicates are to each other
(Jaccard 0.37 vs 0.37; composition-controlled 0.46 vs 0.45). Different days
stay far apart (0.17–0.19; composition-controlled 0.30–0.33). So once depth is
matched, nothing in the tested chemistry changes the communication calls.

Core interactions found in ≥ 100 of 113 libraries include the
photoreceptor→Müller lactate shuttle BSG–SLC16A1 (109/113), Müller TIMP1–CD63,
PKM/VIM/SPP1–CD44, PTN–NCL and CADM3–CADM1 adhesion. These make a sanity
anchor showing that known retinal signalling is recovered in every chemistry.

## 5. What to put where

**Fig. 1c.** Keep the forest plot. Replace or augment the PCA variance bar
with a per-cell-type stacked bar from MOFAcell: between-day / chemistry
within day / replicate residual / uncaptured
(`results/nonint/mofacell/view_summary.csv`). It carries the same message
with cell-type resolution and an unconfounded chemistry estimate.

**Supp. Fig. 1, new panels:**
- MOFAcell R² heatmap (cell types × factors) with factor annotation
  (`nonint/mofacell/figures/r2_per_view_factor`, `comparison/factor_annotation_both.csv`).
- Within-day contrasts: chemistry vs replicate noise per factor, with
  DBscript (F5) and betaine (F7) labelled
  (`nonint/mofacell/figures/within_day_contrasts`).
- Gene-length signature of the factors (`figures/loading_vs_gene_length`).
  Pairs naturally with the scNoiseMeter intronic panel (Supp. Fig. 1g) and
  with the read-length story.
- LIANA reproducibility (`nonint/liana/figures/reproducibility_jaccard_shared`):
  "chemistry does not change inferred communication".
- A draft multi-panel is in `results/figures/candidate_panel_mofacell_liana.pdf`.
  Its text is editable.

**ED 3 (protocol optimisation)** can take the variable-effects table
(`variable_effects.csv`: median shift per chemistry variable relative to the
replicate floor). **ED 9 (Harmony sensitivity)** can take the
nonint-vs-harmony comparison table.

## 6. Caveats to state

- Between-day variance mixes organoid batch, age, dissociation and processing.
  Only the within-day estimates isolate chemistry.
- Five days have no STD library (05.11.2025, 10.11.2025, 10.12.2025,
  02.03.2026, 22.05.2026). Those libraries inform MOFA but not the contrasts.
- Cell types come from marker scores corrected on the kNN graph, not a
  reference atlas (P0-4 would replace them).
- LIANA was run on magnitude ranks without permutations. Rerun with
  `LIANA_N_PERMS = 100` if specificity p-values are needed for a figure.
- The grey LU-31 libraries (BD_81–88) are included, as in Fig. 1c.
