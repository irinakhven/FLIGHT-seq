# Pooled organoid GENCODE + FlightCollapse hybrid matrix

This adapts the 2026-09-25 joint matrix algorithm to the 13-sample pooled
FlightCollapse 0.6.3 run in
`data/flightcollapse_dev/organoid_shared_063/pooled`.

## Feasibility result

No barcode or sample-identity input is missing. The pooled run already solved
cross-sample barcode collisions by storing every cell as
`<sample>:<barcode>`. Its index manifest reports zero cross-sample read-name
hash collisions. Raw barcode sequences do overlap substantially: among the
2,273,696 cells in the pooled matrix there are 2,112,728 distinct raw barcode
strings, 156,028 of which occur more than once; one raw barcode occurs in as
many as seven samples. The sample prefix is therefore required and is preserved
throughout this workflow.

The only incompatibility with the earlier builder was technical. FlightCollapse
0.6.3 stores a native `MoleculeIndex` with `blake2b` read hashes, packed UMI
codes, and NPZ fields named `read_hash/cell_id/umi_code/barcodes`. The earlier
hybrid counter used pandas hashes and fields named
`name_hash/cell_code/umi_hash/cells`. The local counter now accepts both
formats; the original 2026-09-25 pipeline is unchanged.

## What the run does

1. Merge GENCODE v49 with the pooled FlightCollapse catalogue. A FlightCollapse
   model is removed only when its snapped intron chain matches a GENCODE
   transcript and both transcript ends are within 50 bp, exactly as in the
   earlier joint workflow.
2. Reassign every read in the pooled deduplicated BAM against that single joint
   catalogue: strict full splice-chain match first, historical best-match only
   for reads left unmatched.
3. Collapse molecules by `(cell, isoform, UMI)`.
4. Fix the output columns to the pooled FlightCollapse cell list, preserving its
   order and retaining a zero-count column if a native pooled cell receives no
   joint-catalogue assignment.
5. Write column metadata with raw and normalized sample IDs, raw barcode, week,
   timepoint group, organoid batch, and condition.

The main matrix is **isoforms × cells**, matching the older joint builder. Cell
IDs remain namespaced. `BD45_FS_ctrl:<barcode>` is retained as the exact pooled
ID; `sample_id=BD45` is added in the metadata for downstream harmonization.

## Catalogue choice

`stagefilt` is the default and recommended catalogue. It contains 206,915 of
the 343,876 pooled FlightCollapse models and retains models reproducible within
at least one developmental stage. It retains 99.1–99.6% of native matrix mass
per sample. Use `CATALOGUE=all` to include all pooled models.

GENCODE v49 is the default because it matches the earlier joint pipeline and
the existing all-sample GENCODE analysis. FlightCollapse used v44 while calling
its models; this is not a blocker because redundancy is re-evaluated
structurally against v49 during the merge. To make a v44 hybrid matrix instead,
override `GENCODE_GTF=data/references/gencode.v44.annotation.gtf` and use a
separate `OUT_ROOT`.

## Inputs used

- pooled BAM: `pooled/organoids_pooled.dedup.bam`
- pooled cell/UMI index: `pooled/organoids_pooled.dedup.umi_index.npz`
- pooled sample manifest: `samples.tsv`
- recommended FC catalogue: `organoids_pooled.stagefilt.gtf`
- FC model metadata and support: `organoids_pooled.models.tsv` and
  `organoids_pooled.flnc_count.txt`
- GENCODE: `gencode.v49.chr_patch_hapl_scaff.annotation.gtf`

## Run

Preflight only (the script's safe default):

```bash
cd 00_preprocessing/04_pooled_catalogue_3end_stage_filter
./run_pooled_hybrid.sh preflight
```

Build the stage-filtered joint catalogue, then run checkpointed per-sample
counting and merge:

```bash
./run_pooled_hybrid.sh merge
./run_pooled_hybrid_by_sample.sh all
```

Or launch both stages in the background:

```bash
./start_pooled_hybrid.sh
```

### 3'-end-filtered, FlightCollapse-first run

The dedicated wrappers use
`organoids_pooled.3endfilt.gtf`, retain all 276,349 FlightCollapse models
(including models structurally redundant with GENCODE), and give
`source=flightcollapse` absolute priority within each evidence tier. Exact
splice-chain matching remains pass 1; bestmatch remains pass 2 and sees only
reads with no exact model in either catalogue. Thus a GENCODE exact match is
never displaced by an approximate FlightCollapse bestmatch.

Preflight:

```bash
./run_3endfilt_fcfirst.sh preflight
```

Background launch (catalogue build, checkpointed 13-sample count, pooled merge):

```bash
./start_3endfilt_fcfirst.sh
```

The independent output root is
`data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_3endfilt_fcfirst`.
The source-priority rule and cross-source decisions are recorded in the logs and
`*_assignment_report.tsv`; the pooled `*_source_assignment_report.tsv` reports
the final GENCODE/FlightCollapse split. To reproduce the established biological
cell/QC20 subsets after completion:

```bash
./filter_3endfilt_fcfirst_to_atlas.sh
```

The default result directory is
`data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_stagefilt`.
Override it without editing scripts:

```bash
OUT_ROOT=data/oranoids_matrices/pooled_joint \
  ./start_pooled_hybrid.sh
```

Use all 343,876 pooled models in a separate output directory:

```bash
CATALOGUE=all \
OUT_ROOT=data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_all \
./start_pooled_hybrid.sh
```

The pooled BAM has about 296 million admitted reads, so this is a substantial
batch job. Directly loading its 320.5-million-read index together with the joint
catalogue exceeded available memory, even with one chromosome worker. The safe
workflow therefore scans the 13 source BAMs sequentially, always against the
same pooled joint catalogue, and streams their sparse outputs into one matrix in
the original pooled-cell order. Completed samples are checkpointed and skipped
on restart. Within each sample, every contig runs in a fresh one-process worker
so Python returns its large molecule hash set to the operating system before the
next contig starts. This changes only execution/memory layout; the assignment
and UMI collapse rules are identical to a single pooled scan. A non-blocking run
lock prevents overlapping restarts from writing the same sample checkpoint.

## Important outputs

Under `<OUT_ROOT>/matrix/`:

- `*_umi_corrected_isoform_matrix.mtx`: isoforms × fixed pooled cells;
- `*_cells.txt`: exact matrix-column IDs (`sample:barcode`);
- `*_cell_metadata.tsv`: one row per matrix column with sample/timepoint fields;
- `*_isoforms.txt` and `*_isoform_metadata.txt`;
- `*_assignment_report.tsv`, `*_isoform_reason_counts.tsv`, and
  `*_source_assignment_report.tsv` for assignment auditing.

Under `<OUT_ROOT>/catalogue/`:

- `*.gtf`: merged GENCODE + pooled FlightCollapse catalogue;
- `*_merge_verdicts.tsv` and `*_merge_report.txt`: per-model and aggregate
  redundancy decisions.

## Post-hoc biological-cell filtering

The pooled FlightCollapse cell universe contains barcode candidates, not just
the gene-atlas QC cells.  The completed joint matrix was therefore filtered
post-hoc to the exact cell universe used by both existing atlases:

`data/flightcollapse_dev/organoid_shared_063/hybrid_matrix_stagefilt/matrix_atlas_cells`

The authoritative universe comes from
`fc_n12_b05eb43a_stagefilt_dbcbce/atlas_iso.h5ad`.  All 31,583 atlas cells map
uniquely to the hybrid matrix; none are missing.  `BD45` is mapped to the pooled
prefix `BD45_FS_ctrl`, and BD14 is absent because the base atlas explicitly
excluded it.

Two synchronized matrix prefixes are available:

- `organoids_pooled_stagefilt_joint_atlas_cells`: 494,713 isoforms x 31,583
  cells, retaining every hybrid feature row;
- `organoids_pooled_stagefilt_joint_atlas_cells_qc20`: 116,683 isoforms x
  31,583 cells, applying the atlas rule of detection in at least 20 cells
  overall and at least 20 cells of at least one sample.

Both include exact matrix-column metadata plus the atlas cell type, subcluster,
sample, timepoint, batch, chemistry, and Leiden labels.  The filtering audit is
stored beside each prefix as `*_filter_audit.json`.  The original 2,273,696-cell
matrix is unchanged.

The `31,583 x 40,608` object printed while loading the earlier analysis is its
gene layer.  The earlier GENCODE and FlightCollapse isoform layers have 85,536
and 71,655 features respectively; the hybrid QC20 layer is larger because it
contains both catalogues.

The reproducible streaming implementation is
`filter_hybrid_to_atlas_cells.py`.  It avoids loading the 2.3 GB MatrixMarket
file into memory.

## Pooled cell counts

| pooled sample prefix | cells |
|---|---:|
| BD174a | 166,042 |
| BD180c | 264,200 |
| BD67 | 177,912 |
| BD14 | 101,974 |
| BD70 | 126,614 |
| BD166b | 134,929 |
| BD45_FS_ctrl | 123,211 |
| BD46 | 131,553 |
| BD117c | 217,275 |
| BD154 | 212,847 |
| BD176c | 177,580 |
| BD178b | 165,951 |
| BD132 | 273,608 |
| **total** | **2,273,696** |

## Implementation note

`isoform_matrix_builder_gencode.py` and `build_merged_catalogue.py` are local
copies of the earlier pipeline so this setup is self-contained. The pooled-aware
changes are limited to native FlightCollapse index loading/hashing and the
optional `--cell-universe` matrix-column control. The assignment and catalogue
merging rules are otherwise unchanged.
