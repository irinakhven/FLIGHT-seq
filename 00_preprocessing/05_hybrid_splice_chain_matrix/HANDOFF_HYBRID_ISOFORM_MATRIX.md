# Handoff: pooled organoid isoform matrices and GENCODE/FlightCollapse assignment choices

Last checked: 2026-11-17 (Europe/Rome).

## 1. Scientific question still to decide

The remaining decision is not a technical blocker. It is which annotation and
assignment philosophy should be used for the biological analysis:

1. **GENCODE only**: easiest to interpret and compare across studies, but it
   cannot represent genuinely novel FlightCollapse splice chains or transcript
   ends.
2. **Source-neutral hybrid**: combine GENCODE and filtered FlightCollapse
   models; use exact splice-chain evidence first and deterministic transcript-end
   tie-breaking. This retains novel models, but a large fraction of reads have
   compatible models in both catalogues.
3. **FlightCollapse-prioritized hybrid**: retain every 3'-filtered
   FlightCollapse model and prefer FlightCollapse whenever both sources have a
   candidate at the same evidence tier. This was implemented and run, but the
   priority dominates the result (about 90.35% of final molecules are assigned
   to FlightCollapse).
4. **3'-filtered + stage-filtered, source-neutral hybrid**: use the external
   3'-end filter, retain stage-reproducible FlightCollapse models, remove models
   redundant with GENCODE, and apply no source priority. This was also run and
   gives a source split close to the original hybrid matrix (about 59.41%
   GENCODE / 40.59% FlightCollapse molecules). One acceptance/accounting check
   remains unresolved; see section 8.

No literal two-database cascade was implemented. In particular, the current
`--source-priority flightcollapse` mode is **tier preserving**:

- exact splice-chain candidates are evaluated before bestmatch;
- if exact FlightCollapse candidates exist, only those candidates are ranked;
- if no exact FlightCollapse model exists but an exact GENCODE model does, the
  GENCODE model wins;
- bestmatch is used only when neither source has an exact structural match;
- within bestmatch, FlightCollapse is preferred if it has an overlapping
  candidate.

Thus an approximate FlightCollapse bestmatch does not displace an exact GENCODE
splice-chain match. A literal “run the complete FlightCollapse assignment first,
then send only its failures to GENCODE” cascade would behave differently and
would allow approximate FlightCollapse overlaps to absorb reads with exact
GENCODE structures.

## 2. Main working directory and documentation

All custom pooled-hybrid code is in:

`00_preprocessing/04_pooled_catalogue_3end_stage_filter`

Documentation already present:

- `README.md`: original pooled workflow, barcode feasibility, run commands,
  output conventions and atlas-cell filtering.
- `hybrid_matrix_assignment_summary.md`: detailed statistics for the original
  completed stage-filtered hybrid matrix, including assignment method, source
  split, ambiguity and transcript-end tie-breaking.
- `HANDOFF_HYBRID_ISOFORM_MATRIX.md`: this handoff.

The single-sample algorithm that the pooled work originally adapted is in:

`00_preprocessing/05_hybrid_splice_chain_matrix`

Relevant original files:

- `README.md`
- `NEXT_SAMPLES.md`
- `build_merged_catalogue.py`
- `isoform_matrix_builder_gencode.py`
- `isoform_matrix_builder_joint.py`
- `umi_corrected_gene_matrix_builder_bestmatch.py`
- `run_all_matrices.sh`
- `start_bd14_bd45_bd46.sh`
- `samples.tsv`
- `samples_bd14_bd45_bd46.tsv`

The original directory was treated as a reference; pooled changes were made in
the 2026-10-21 pipeline directory rather than overwriting it.

## 3. Core pooled-hybrid source files and their roles

All paths below are relative to the main working directory in section 2.

### Catalogue and assignment engine

- `build_merged_catalogue.py`
  - Reads GENCODE plus a FlightCollapse GTF.
  - Snaps FlightCollapse donor/acceptor sites to nearby GENCODE sites within
    `--fuzzy 5`.
  - The normal merge removes a FlightCollapse model if a GENCODE transcript has
    the same snapped intron chain and both ends are within 50 bp.
  - Same chain with different ends is retained as `alternative_ends`.
  - Writes a source-annotated merged GTF, per-model verdict table and report.
  - `--keep-redundant` retains all FlightCollapse models, including those
    redundant with GENCODE.

- `isoform_matrix_builder_gencode.py`
  - Main read-to-isoform and UMI-collapse engine.
  - Accepts both the older barcode index and FlightCollapse 0.6.3 native
    `MoleculeIndex` (`blake2b` hashes; `read_hash/cell_id/umi_code/barcodes`).
  - Pass 1: exact snapped intron-chain match; optional ISM is off in these runs.
  - Mono-exon reads use a separate mono-exon-only track.
  - Pass 2: historical bestmatch, only for reads not placed by pass 1.
  - Added `--source-priority SOURCE`, source validation and
    `source_priority_decision` reporting.
  - Writes assignment, per-isoform reason and source reports.

- `isoform_matrix_builder_joint.py`
  - Convenience wrapper for catalogue merge followed by assignment.
  - Passes catalogue filters, `--keep-redundant`, source tie preference and
    `--source-priority` to the underlying tools.

### Memory-safe 13-sample orchestration

- `run_pooled_hybrid.sh`
  - Generic preflight/catalogue/count wrapper.
  - Supports `stagefilt`, `all`, or a custom catalogue supplied via environment
    variables.
  - Important variables: `FC_GTF`, `FC_MODELS`, optional `FC_SUPPORT`,
    `CELL_UNIVERSE`, `OUT_ROOT`, `MERGED_PREFIX`, `KEEP_REDUNDANT` and
    `SOURCE_PRIORITY`.

- `run_pooled_hybrid_by_sample.sh`
  - Shell wrapper with a non-blocking `flock` run lock.
  - Builds the merged catalogue when absent, then delegates to Python.

- `run_pooled_hybrid_by_sample.py`
  - Scans the 13 source BAMs sequentially against the same pooled catalogue.
  - Uses one isolated contig worker (`-t 1 --isolate-contigs`) to release large
    molecule sets between contigs and avoid OOM failures.
  - Completed sample checkpoints are skipped on restart.
  - Passes `SOURCE_PRIORITY` into the counter.

- `prepare_sample_cells.py`
  - Splits the namespaced pooled cell universe into sample-local cell lists.

- `merge_sample_matrices.py`
  - Streams the per-sample MatrixMarket matrices into one pooled
    isoform-by-cell matrix.
  - Preserves canonical pooled cell order.
  - Aggregates isoform metadata, reason counts, assignment reports and source
    reports across samples.

- `write_cell_metadata.py`
  - Writes exact matrix-column metadata including raw/namespaced barcode,
    sample identity, normalized sample ID, week/timepoint, batch and condition.

- `start_pooled_hybrid.sh`
  - Generic detached launcher using `nohup`/`setsid`; writes PID and main log.

### Biological-cell and feature filtering

- `filter_hybrid_to_atlas_cells.py`
  - Streams a large isoform-by-cell MatrixMarket file without loading it whole.
  - Maps to the authoritative 31,583 atlas cells, including alias
    `BD45 -> BD45_FS_ctrl`.
  - Writes the all-feature atlas-cell matrix and a QC20 version: detected in at
    least 20 cells overall and in at least 20 cells of at least one sample.
  - Copies/augments cell and isoform metadata and writes JSON audit files.

## 4. Specialized scripts

### Completed FlightCollapse-first 3'-filtered experiment

- `run_3endfilt_fcfirst.sh`
  - Catalogue: all 276,349 models in `organoids_pooled.3endfilt.gtf`.
  - `KEEP_REDUNDANT=1`.
  - `SOURCE_PRIORITY=flightcollapse`.
  - Output root: `hybrid_matrix_3endfilt_fcfirst`.

- `start_3endfilt_fcfirst.sh`
  - Detached launcher for the same experiment.

- `filter_3endfilt_fcfirst_to_atlas.sh`
  - Prepared atlas/QC20 filtering wrapper for that result.
  - At the time of this handoff, the full FC-first matrix exists, but no
    `matrix_atlas_cells` output was found under its output root.

### Completed 3'-filtered + stage-filtered source-neutral experiment

- `run_3endfilt_stagefilt_hybrid.sh`
  - End-to-end resumable driver with stages:
    `stagefilt -> prep -> catalogue -> count -> atlas -> summary`.
  - Verifies the underlying FlightCollapse run had native 3' handling off.
  - Applies the production stage rule (`MIN_UMI=2`, stage fraction `2/3`,
    `RULE=any`).
  - Uses the normal redundancy-removing merge and no source priority.
  - Records exact commands in `<OUT_ROOT>/logs/commands.txt`.
  - Corrects one moved BD174a read-segmentation path in an output-local copy of
    `samples.tsv`; the shared manifest is not modified.

- `prep_3endfilt_stagefilt_inputs.py`
  - Restricts the 3'-filtered `models.tsv` to the stage-kept models.
  - Creates a two-column support file from post-filter molecule counts for the
    catalogue merger.

- `summarize_3endfilt_stagefilt_build.py`
  - Runs acceptance checks and writes
    `data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_3endfilt_stagefilt/SUMMARY.md`.
  - Currently reports 19 PASS, 1 FAIL and 4 INFO; the one failure is described
    in section 8.

External stage-filter implementation used by that driver:

`data/flightcollapse_dev/organoid_shared_063/pooled_stage_filter.py`

## 5. Primary inputs

### Reference and pooled run

- GENCODE v49 GTF:
  `data/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf`
- Sample manifest with per-sample BAM, barcode/UMI table and index paths:
  `data/flightcollapse_dev/organoid_shared_063/samples.tsv`
- Pooled BAM:
  `data/flightcollapse_dev/organoid_shared_063/pooled/organoids_pooled.dedup.bam`
- Pooled barcode/UMI header:
  `data/flightcollapse_dev/organoid_shared_063/pooled/organoids_pooled.dedup.umi_header.tsv`
- Pooled FlightCollapse UMI index:
  `data/flightcollapse_dev/organoid_shared_063/pooled/organoids_pooled.dedup.umi_index.npz`

The 13 samples are BD174a, BD180c, BD67, BD14, BD70, BD166b,
BD45_FS_ctrl, BD46, BD117c, BD154, BD176c, BD178b and BD132.

Cell IDs are namespaced as `<sample>:<barcode>`. Raw barcode strings do overlap
between samples, so the sample prefix must never be discarded. In the original
stage-filter cell universe, 2,273,696 namespaced cells correspond to 2,112,728
distinct raw barcodes; 156,028 raw sequences occur in more than one sample.

### Original production FlightCollapse catalogue

Directory:

`data/flightcollapse_dev/organoid_shared_063/pooled/flightcollapse_063_dedup`

Key files:

- `organoids_pooled.stagefilt.gtf`
- `organoids_pooled.stagefilt_cells.txt`
- `organoids_pooled.models.tsv`
- `organoids_pooled.flnc_count.txt`
- `organoids_pooled.gtf`
- `organoids_pooled_cells.txt`

### FlightCollapse run with native 3' handling disabled

Directory:

`data/flightcollapse_dev/organoid_shared_063/pooled/flightcollapse_063_dedup_no3p`

Key audit files:

- `organoids_pooled.config.json`
- `organoids_pooled_isoforms.txt`
- log:
  `data/flightcollapse_dev/organoid_shared_063/pooled/logs/fc_dedup_no3p.log`

### External 3'-end-filtered FlightCollapse catalogue

Directory:

`data/flightcollapse_dev/organoid_shared_063/pooled/flightcollapse_063_dedup_no3p_3endfilt`

Key files:

- `organoids_pooled.3endfilt.gtf` — 276,349 models.
- `organoids_pooled.3endfilt.models.tsv`
- `organoids_pooled.3endfilt_cells.txt` — 2,292,575 namespaced cells.
- `organoids_pooled.3endfilt_isoforms.txt`
- `organoids_pooled.3endfilt_isoform_metadata.txt`
- `organoids_pooled.3endfilt_umi_corrected_isoform_matrix.mtx`
- `end_decisions.tsv.gz`

### Stage-filtered derivative of the 3'-filtered catalogue

Directory:

`data/flightcollapse_dev/organoid_shared_063/pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt`

Key files/prefix:

`organoids_pooled.3endfilt.stagefilt`

This prefix has `.gtf`, `.keep.txt`, `.presence.tsv.gz`, `.models.tsv`,
`.flnc_count.txt`, `_isoforms.txt`, `_isoform_metadata.txt`, `_cells.txt` and
`_umi_corrected_isoform_matrix.mtx` outputs. It retains 177,685 of the 276,349
3'-filtered models and 99.4–99.7% of per-sample UMI mass.

## 6. Existing analysis/atlas resources used for comparison and filtering

### GENCODE-only analysis

Root:

`data/oranoids_matrices/gencode_as_pipeline`

Important scripts/data:

- `gencode_as_run.py`
- `gencode_as_core.py`
- `run_gencode_as_all.sh`
- `atlas_core.py`
- `atlas_analysis.py`
- `atlas_plots.py`
- `build_report.py`
- `gencode_multisample_atlas.ipynb`
- `gencode_isoform_analysis.ipynb`
- atlas isoform layer:
  `data/oranoids_matrices/gencode_as_pipeline/atlas/n12_b05eb43a/atlas_iso.h5ad`
- atlas gene layer:
  `data/oranoids_matrices/gencode_as_pipeline/atlas/n12_b05eb43a/atlas_gene.h5ad`

The existing GENCODE isoform atlas has 31,583 cells and 85,536 isoform
features. The gene layer printed as 31,583 cells by 40,608 genes/features.

### Native FlightCollapse atlas

Root:

`data/flightcollapse_dev/organoid_shared_063/fc_atlas_pipeline`

Important scripts/data:

- `fc_run.py`
- `fc_annotation.py`
- `fc_atlas_core.py`
- `fc_atlas_plots.py`
- `run_fc_atlas.sh`
- `fc_repro.py`
- `fc_events.py`
- `atlas_compare.py`
- `hybrid_atlas.py`
- `gencode_vs_hybrid_atlas_comparison.ipynb`
- `fc_vs_gencode_atlas_comparison.ipynb`
- authoritative atlas used for biological-cell filtering:
  `data/flightcollapse_dev/organoid_shared_063/fc_atlas_pipeline/fc_atlas/fc_n12_b05eb43a_stagefilt_dbcbce/atlas_iso.h5ad`

The native FlightCollapse isoform layer has 31,583 cells and 71,655 features.

## 7. Completed matrices and key results

### A. Original production-like hybrid (`stagefilt`, source neutral)

Output root:

`data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_stagefilt`

Catalogue:

- 533,740 GENCODE transcripts.
- 206,915 FlightCollapse models supplied.
- 36,453 redundant FlightCollapse models removed.
- 170,462 FlightCollapse models retained.
- 704,202 total merged transcripts.

Assignment:

- 318,621,713 admitted reads.
- 318,141,494 assigned (99.849%).
- 257,388,801 pass-1 structural/mono assignments (80.904% of assigned).
- 60,752,693 pass-2 bestmatch assignments (19.096%).
- Source split by assigned reads: 57.230% GENCODE / 42.770% FlightCollapse.
- Unfiltered molecule split: 57.299% GENCODE / 42.701% FlightCollapse.
- 202,473,528 reads had multiple candidates.
- 130,391,057 had same-chain candidates from both sources.

Matrices:

- pooled: 494,713 isoforms x 2,273,696 cells;
- atlas-cell: 494,713 x 31,583;
- QC20: 116,683 x 31,583.

Detailed report:

`00_preprocessing/04_pooled_catalogue_3end_stage_filter/hybrid_matrix_assignment_summary.md`

### B. All 3'-filtered FlightCollapse models, FlightCollapse priority

Output root:

`data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_3endfilt_fcfirst`

This run completed successfully on 2026-10-25. Main log:

`data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_3endfilt_fcfirst/logs/run_20261024_182949.log`

Catalogue:

- 533,740 GENCODE transcripts.
- 276,349 FlightCollapse models.
- All FlightCollapse models retained because `KEEP_REDUNDANT=1`.
- 810,089 total merged transcripts.

Matrix prefix:

`data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_3endfilt_fcfirst/matrix/organoids_pooled_3endfilt_fcfirst_joint`

Shape and assignment:

- 425,330 expressed isoforms x 2,292,575 cells.
- 156,958,864 non-zero entries.
- 318,096,359 reads assigned.
- 248,189,164 pass-1 structural/mono assignments (78.023% of assigned).
- 69,907,195 bestmatch assignments (21.977%).
- 268,710,708 cross-source candidate sets were resolved under source priority
  (84.475% of assigned reads).
- Assigned-read source split: 90.340% FlightCollapse / 9.660% GENCODE.
- Molecule split: 90.348% FlightCollapse / 9.652% GENCODE.

Main reports:

- `..._assignment_report.tsv`
- `..._source_assignment_report.tsv`
- `..._isoform_reason_counts.tsv`
- catalogue merge report:
  `data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_3endfilt_fcfirst/catalogue/organoids_pooled_3endfilt_fcfirst_gencode_v49_joint_merge_report.txt`

Interpretation warning: the very high FlightCollapse fraction is largely a
consequence of the explicit priority plus retaining 47,149 FlightCollapse
models classified as redundant with GENCODE. It should not be interpreted as
independent evidence that 90% of molecules intrinsically support novel models.

### C. 3'-filtered, stage-filtered, redundancy removed, source neutral

Output root:

`data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_3endfilt_stagefilt`

Current driver status:

- stagefilt: done
- prep: done
- catalogue: done
- count: done, all 13 samples
- atlas: done, all 31,583 cells matched
- summary: report written, but `.done` marker absent because one check failed

Catalogue/model progression:

- 537,604 native-3'-off models
- 276,349 after the external 3'-end filter
- 177,685 after stage filtering
- 145,029 FlightCollapse models retained after GENCODE redundancy removal

Matrix prefix:

`data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_3endfilt_stagefilt/matrix/organoids_pooled_3endfilt_stagefilt_joint`

Shapes and source split:

- pooled: 471,953 isoforms x 2,292,575 cells; 159,200,921 non-zero entries;
- atlas-cell: 471,953 x 31,583;
- QC20: 115,215 x 31,583;
- assigned reads: 318,046,699;
- pass-1 structural/mono: 247,353,006 (77.773% of assigned);
- pass-2 bestmatch: 70,693,693 (22.227%);
- assigned-read split: 59.396% GENCODE / 40.604% FlightCollapse;
- molecule split: 59.414% GENCODE / 40.586% FlightCollapse;
- `source_priority_decision = 0` as intended.

Full acceptance report:

`data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_3endfilt_stagefilt/SUMMARY.md`

Exact commands:

`data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_3endfilt_stagefilt/logs/commands.txt`

## 8. Unresolved issues and scientific caveats

### 8.1 One failed accounting check in the new stage-filtered build

The acceptance report reconstructed the 3'-filtered molecule total as:

- own molecules of retained models: 207,594,932;
- reassigned molecules from removed ends: 33,279,263;
- reconstructed total: 240,874,195;
- actual 3'-filtered matrix total: 251,191,879;
- difference: 10,317,684 molecules (actual is 1.0428 times reconstructed).

All 62,999 target models expected to receive reassigned molecules did gain
counts, and the matrix/model IDs and downstream catalogue membership checks
passed. Therefore the build products exist and are internally usable, but the
meaning of the extra 10.3 million molecules should be understood before calling
the pipeline fully validated. Likely places to inspect are the exact definition
of `n_molecules` in `end_decisions.tsv.gz`, whether additional reassignment or
aggregation classes are omitted from the reconstruction, and whether the matrix
contains molecules not represented by the decision-table calculation.

Check status with:

```bash
bash 00_preprocessing/05_hybrid_splice_chain_matrix/run_3endfilt_stagefilt_hybrid.sh status
```

After fixing the summary logic or upstream accounting, rerun only the summary:

```bash
bash 00_preprocessing/05_hybrid_splice_chain_matrix/run_3endfilt_stagefilt_hybrid.sh summary
```

### 8.2 Exact splice-chain match is not exact transcript match

`fsm_exact` means the read's snapped intron chain equals a catalogue chain.
Transcript ends can differ substantially. In the original source-neutral hybrid
run, 55.982% of exact spliced assignments had candidates from both sources.

### 8.3 Current transcript-end choice is deterministic, not probabilistic

For multiple spliced candidates with the same chain, the ordinary ranking is:

1. smallest absolute 3' distance;
2. smallest absolute 5' distance;
3. highest optional transcript support;
4. MANE Select, Ensembl canonical, basic, then other;
5. transcript support level;
6. annotation level;
7. transcript ID.

There is no maximum 3'/5' distance in these runs. Nearest 3' end can therefore
win even when every candidate end is far away. FlightCollapse ends were learned
from these reads, which can favor them under a source-neutral nearest-end rule.

### 8.4 Bestmatch is not splice-structure evidence

The legacy bestmatch tier ignores the read's junction chain and strand. It ranks
the number and total overlap of transcript/exon features across the read span;
the transcript feature itself spans introns. It can therefore place intronic or
pre-mRNA reads and favors transcripts with more overlapping features. Keep
`fb_bestmatch` separate in downstream interpretation, or test analyses using
only strict pass-1 counts.

### 8.5 Existing reports do not retain all alternative candidates

Reports retain the selected model, method, aggregate ambiguity counts and
per-model reason totals. They do not retain every compatible candidate and its
3'/5' distances. A proper end-assignment comparison requires a diagnostic
reassignment pass that writes candidate-level information.

Useful future comparisons:

- GENCODE-only versus source-neutral hybrid using only pass-1 assignments;
- source-neutral versus GENCODE-preferred or FlightCollapse-preferred slack of
  0, 25, 50 and 100 bp;
- hard 3'/5' compatibility caps;
- chain-plus-end-bin features rather than forcing a single transcript ID;
- source-neutral EM/probabilistic allocation within a splice-chain equivalence
  class;
- quantify how conclusions change after removing `fb_bestmatch` counts.

## 9. Software environments used

- Catalogue merge, matrix counter and helpers:
  `python`
- Atlas filtering/AnnData work:
  `python`
- FlightCollapse stage filter:
  `python`

## 10. Validation performed on the custom code

- Python modules compiled successfully with `py_compile`.
- Shell wrappers passed `bash -n`.
- Both custom and original stage-filter preflights passed.
- A synthetic unit check confirmed that `source_priority=flightcollapse`
  selects the FlightCollapse candidate for exact-chain and bestmatch
  cross-source candidate sets, while the ordinary mode keeps the normal ranking.
- A synthetic one-sample merge confirmed pooled assignment/source report
  aggregation.
- The FC-first experiment completed all 13 sample scans and pooled merge.
- The newer stage-filtered source-neutral experiment completed all 13 scans,
  pooled merge and atlas filtering; only the molecule-accounting acceptance
  check described above failed.

## 11. Recommended starting point for the next agent

1. Read this file, `README.md`, `hybrid_matrix_assignment_summary.md`, and the
   new build's `data/.../hybrid_matrix_3endfilt_stagefilt/SUMMARY.md`.
2. Do not rerun the expensive counts until choosing which scientific assignment
   rule is wanted; the relevant matrices already exist.
3. Resolve or explain the 10.3-million-molecule accounting difference in the
   3'-filtered input.
4. Compare biological conclusions using GENCODE-only, original source-neutral
   hybrid and 3'-filtered/stage-filtered source-neutral matrices, ideally first
   with `fb_bestmatch` excluded.
5. Treat the FC-first matrix as a sensitivity/extreme-priority experiment, not
   as a neutral estimate of source support.
