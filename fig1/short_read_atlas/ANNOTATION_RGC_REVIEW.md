# Cell-type annotation: what changed and how to run it

> Historical annotation notes describe the original fit. For the 132-library release and its cell totals, see the [Fig. 1b guide](../README.md).

Two corrections to the panel-score labels, each touching exactly one source
label and leaving everything else alone, so they compose:

1. **Photoreceptor precursor rescue** — precursor markers stay on in committed
   photoreceptors, so argmax over-calls `Photoreceptor_precursors`. Cells it
   called precursors are re-examined against their own rod and cone module
   scores. Moves 36,892 cells.
2. **RGC review** — organoids make very few retinal ganglion cells, so a
   panel-score `Retinal_ganglion_cells` call is a claim to check. Moves 3,969
   cells to `Unresolved` and keeps 288.

Neither needs a rescore: both read module scores that `cell_type_scores.csv.gz`
already carries, so `python refine_explorer_labels.py` is the whole run.

Scope, as agreed: **no reference label transfer from the long-read atlas.** That
would need the reference and the short-read query co-embedded in a shared gene
space first, since exact cell-ID matching does not carry across assays, and
every label could move rather than the two handled here.

---

## First: the score files on disk are stale

The rebuild and the refine ran concurrently, not in sequence:

```
13:53  rescore  -> raw/.../cell_type_scores.csv.gz          113 samples
14:04  rescore  -> ds3000/.../cell_type_scores.csv.gz       113 samples
14:08  rescore  -> _std raw + ds3000                        113 samples
14:10  refine   -> embedding_explorer_combined_v3.html      113 samples
14:57  rebuild  -> raw/.../joint_embedding.csv.gz           133 samples
17:05  rebuild  -> _std raw/.../joint_embedding.csv.gz       37 samples
17:28  rebuild  -> embedding_explorer_combined.html         133 samples
```

So `embedding_explorer_combined.html` is the good 133-sample page, and
`embedding_explorer_combined_v3.html` is a 113-sample leftover. All four
`cell_type_scores.csv.gz` describe the old cell set — the raw one has 210,002
rows against the embedding's 248,309, which is 38,307 cells with no score row.

My run order caused this: it said `nohup bash rebuild_explorer.sh &` and then
listed the next step without saying to wait. `refine_explorer_labels.py` now
fails with a message naming the fix instead of carrying on, but the real fix is
the sequence below.

---

## Run it

One sequence, in this order, waiting for each to finish:

```bash
cd data/BD_SR_analysis
conda activate scanpy

python tests/test_photoreceptor_percell.py   # 26 checks on the precursor rule
python tests/test_rgc_review.py              # 29 checks on the RGC rule
python tests/test_refine_integration.py      # 25 checks on the wiring

python refine_explorer_labels.py
```

`rescore_joint_celltypes.py` only has to run again if the joint objects change —
both label stages read module scores that `cell_type_scores.csv.gz` already
holds, and the palette is applied at page-build time.

`rescore` now also records raw-UMI detection for the review panel while it has
the raw matrix in memory, so the review costs no second rebuild. It writes
`det_<GENE>` columns into `cell_type_scores.csv.gz` and a
`raw_panel_coverage.json` beside it saying which panel genes the assay carries.

Final page, as before: `embedding_explorer_combined_v3.html`.

To see the page without the review: `python refine_explorer_labels.py
--no-rgc-review`.

---

## The photoreceptor precursor step

Transferred from the long-read branch. That recipe has two steps; **step 1 is
already in place here** — the short-read labels are per-cell `sc.tl.score_genes`
predictions with the 0.10 cutoff, not Leiden-cluster majorities, and the stored
labels reproduce that argmax for **100.00%** of cells. So only step 2 is new.

Applied only to cells the per-cell prediction called `Photoreceptor_precursors`.
With R, C, P their rod, cone and precursor module scores:

```
Rod   if R >= 0.10 and 1.5 * R > P and R >= C
Cone  if C >= 0.10 and 1.5 * C > P and C >  R
else  stay Photoreceptor_precursors
```

Exact rod/cone ties go to rods. `Retinal_progenitors` is not touched. The 1.5×
is what makes it work: a precursor call has to be clearly better, not merely
higher, because CRX/OTX2/NEUROD1/RCVRN/AIPL1 stay on after a photoreceptor
commits.

| label | per-cell | after rescue | change |
|---|---|---|---|
| `Photoreceptor_precursors` | 100,920 | **64,028** | −36,892 |
| `Rod_photoreceptors` | 25,883 | **53,097** | +27,214 |
| `Cone_photoreceptors` | 3,185 | **12,863** | +9,678 |
| `Retinal_progenitors` | 4,606 | 4,606 | 0 |

Of the 100,920 considered, 13,115 had no module score clearing 0.10 and 50,913
still had the precursor score dominating.

**It lands where the long-read reference lands.** Split across the three labels:
49.3 / 40.8 / 9.9% here against 47.4 / 38.2 / 14.4% in the long-read atlas after
the same step. Same rule, different assay, nearly the same lineage composition.

**And it respects developmental stage**, which is the real check that it is not
just bulk-converting precursors. Rods by nominal week, before → after:

| week | 20 | 21 | 26 | 28 | 30 | 32 | 38 |
|---|---|---|---|---|---|---|---|
| before | 0.5% | 0.8% | 13.7% | 11.7% | 13.2% | 8.5% | 15.9% |
| after | 3.2% | 3.4% | 28.2% | 25.2% | 27.7% | 16.6% | 31.0% |

w20 and w21 barely move — those organoids genuinely have few committed rods yet
— while w26 onward roughly doubles. LU-36 (w20) and LU-38 (w21) stay
precursor-heavy at 52% and 37%.

The comparisons are plain float with no tolerance, because the point is to
reproduce the long-read labels rather than improve on them. Note the boundary is
representation-dependent: `1.5 * 0.20` is `0.30000000000000004` and clears 0.30,
while `1.5 * 0.50` is exactly 0.75 and does not. An epsilon here would move
cells the reference did not.

Switch it off with `--no-photoreceptor-step`. The older cluster-level
`refine_photoreceptor_labels()` is still in the file but superseded; turning both
on raises rather than silently applying two answers to one question.

Written per dataset:

```
celltype_refinement/photoreceptor_percell_<dataset>.csv            outcome counts
celltype_refinement/photoreceptor_percell_by_sample_<dataset>.csv  by library
celltype_refinement/photoreceptor_percell_cells_<dataset>.csv.gz   per cell
```

The per-cell file holds both label columns — `label_percell` and
`label_refined` — plus the three module scores, for every considered cell, so
you can see which change resolves the precursor excess.

---

## The RGC rule

Applied only to cells whose label is `Retinal_ganglion_cells`. A gene counts as
detected at **one or more raw UMIs**.

| requirement | genes | threshold |
|---|---|---|
| RGC anchor | RBPMS, POU4F1, POU4F2, ~~POU4F3~~ | at least 1 |
| combined RGC support | the anchors plus SLC17A6, SNCG | at least 2 distinct — the anchor counts toward the two |
| competing amacrine signal | TFAP2A, TFAP2B, GAD1, GAD2, SLC6A9 | fewer than 2 |

Pass → `RGC_like_provisional`. Fail → `Unresolved`.

**All eleven panel genes are present**, POU4F3 included — `raw_panel_coverage.json`
reports `panel_missing: []` for every dataset. An earlier draft of this note
said POU4F3 was absent from the BD WTA reference; that was wrong, generalised
from BD_206a's gene list, where it genuinely is missing. The joint object is an
outer join across 133 samples, so it has the gene from the others.

POU4F3 is nonetheless detected in **2 of 4,257** reviewed cells, so it is close
to absent biologically rather than technically. The mechanism that would have
mattered is still worth knowing: a gene missing from one sample's reference is
zero-filled by the outer join, so for cells from that sample it reads as "not
detected" rather than "not measured". With POU4F3 at 2 cells this changes
nothing; it would matter for a gene the rule leans on.

I did not carry over all19's confidence criterion. There it was the kNN transfer
confidence, and there is no transfer here — the labels come from panel scores.
The per-cell record below keeps `max_score` so you can gate on it afterwards if
you want, and `rgc_review.min_support` / `max_amacrine` in the CONFIG block are
the knobs if you want the rule itself stricter.

## What the labels become

`Retinal_ganglion_cells` disappears from the legend — every cell carrying it is
reviewed, so it ends up empty, and an empty type is dropped rather than left as
a zero-height bar. In its place:

- **`RGC_like_provisional`**, a muted version of the RGC blue (`#2b7fa8`), so
  the survivors read as related to the type they came from. The name carries the
  caution into the figure, which is the point — it says *this is as far as the
  markers go*, not *these are RGCs*.
- **`Unresolved`**, blue-grey (`#7e97a6`), distinct from `Unknown`'s neutral
  grey. `Unknown` still means "no panel scored above the cutoff"; `Unresolved`
  means "something scored, and the review did not sustain it".

Net: 13 types become 14.

## What gets written

```
celltype_refinement/rgc_review_<dataset>.csv            counts per outcome
celltype_refinement/rgc_review_cells_<dataset>.csv.gz   one row per reviewed cell
<joint_dir>/raw_panel_coverage.json                     panel genes found / absent
```

The per-cell file is the preservation the handoff asks for: original label,
revised label, source, `max_score`, the three clause counts, the outcome
(`kept` / `unresolved`) and every `det_<GENE>` flag. Leiden clusters stay in
their own columns in `cell_type_scores.csv.gz`.

The page also carries an `annotation` block recording the version, the counts,
the gene sets actually used and the missing ones — so the page itself says how
its labels were made.

## Results

`raw|all`, 133 samples, 248,309 cells:

| | n | share |
|---|---|---|
| reviewed | 4,257 | 1.7% of cells |
| `RGC_like_provisional` | **288** | 0.12% of cells, 6.8% of reviewed |
| `Unresolved` | 3,969 | 1.6% of cells |

Failures break down as no anchor 3,629, thin combined support 321, amacrine
signature 19. all19 kept 5.5% of its inherited calls; 6.8% here, on a different
assay and a different labelling route, is independent agreement.

**`Unresolved` does not concentrate.** 0.4–2.3% across batches, 0.9–2.3% across
weeks, per-sample median 1.6% over a 0.15–3.77% range. It is not an artefact of
one pool or one timepoint.

**The survivors form a coherent island.** Median nearest-neighbour distance in
the Harmony UMAP is 0.069 for the 288 kept cells, against 0.466 for 288 random
cells — seven times tighter, and tighter than Cycling cells (0.087) or
Horizontal cells (0.148). A rule passing cells at random would not do that.
Their nearest non-reviewed neighbours are Amacrine (29%), Horizontal (23%) and
Müller glia (16%), which is the company early-born inner retinal neurons keep.

### The caveat: this tracks library sensitivity

Detection-based rules reward depth. Same cells at ds3000 keep **120** instead of
288, and of the 225 raw-kept cells also reviewed there only **96** survive.
Detection roughly halves on every panel gene (POU4F2 13.6% → 9.8%, RBPMS
2.6% → 1.4%).

21 samples have no POU4F2 detection at all among their reviewed cells, and that
list includes the whole BD_81–88 set — the weak LU-31 libraries at 1,288–1,697
genes/cell. LU-31 keeps 11 `RGC_like` cells from 34,000; LU-37 keeps 71 from
32,000.

So: do not compare `RGC_like_provisional` counts between samples of different
depth, and the lower count on the ds3000 sheet is downsampling, not biology.

### One gene is doing the work

Detection among reviewed cells: POU4F2 12.9%, RBPMS 2.4%, POU4F1 0.09%,
POU4F3 0.05%. The anchor clause is effectively "POU4F2 detected" in this data.
That is not wrong, but the rule rests on one gene rather than four, which
belongs in a methods sentence.

## Palette

The cell-type colours are a fixed, specified palette (matplotlib named colours),
so a figure made outside the explorer matches it. `ct_light` is that list
exactly. `ct_dark` cannot be: against the page's `#131210` background,
darkmagenta and saddlebrown sit near 2.6:1 and black at 1.12:1 — invisible
rather than dark. Each colour below 4.5:1 is blended toward white by the least
amount that clears it, so hues and family relationships survive; five are
unchanged, nine move (1–9% for most, 20–36% for the three dark ones), and black
inverts to white, still the maximum-contrast category.

Two mappings differ in name from the source list, and one placeholder is carried:

- **Other glia (teal `#008080`) → `Microglia`**, the only non-Müller glia these
  panels detect.
- **`Unknown` → dimgray `#696969`**, not in the source list. It means no panel
  cleared `UNKNOWN_SCORE_CUTOFF`, a different claim from `Unresolved`, so it
  does not share silver.
- **`Vascular_provisional`** is kept in `ct_order` with slategray so the palette
  stays aligned with the long-read scheme; no panel here produces it.

`Retinal_ganglion_cells` shares black with `RGC_like_provisional`. The two are
never both present — the first only exists with `--no-rgc-review` — and the
shared colour says "the same cells, reviewed or not".

Changing the palette needs only `python refine_explorer_labels.py`, not a
rescore: the colours are applied at page-build time.

## Not done

The `all19_atlas` folder
(`data/all19_atlas`) is not
readable from this session — the access dialog timed out. The rule above is
implemented from your written spec, not checked against the all19 code. If you
re-approve the folder I can diff the two; the clause I would most want to verify
is whether all19 counts the anchor toward the two combined genes, which is how I
read "The anchor counts toward the two" and how it is implemented here.
