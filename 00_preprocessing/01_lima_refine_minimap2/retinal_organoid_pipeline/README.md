# Latest merged retinal-organoid pipeline

This runner processes the four merged minimap2 BAMs in
`data/retinal_organoid_minimap2/aligned_merged`:

- `BD117c`
- `BD132`
- `BD154`
- `BD180c`

It runs two complete sample pipelines concurrently and is checkpointed at each
expensive stage. The default output root is
`data/retinal_organoid_minimap2/postprocess_merged_20261007`.

## Scientific workflow

1. Identify BD Rhapsody barcodes and UMIs with
   `00_preprocessing/03_barcodes_umis_dedup/barcode_umi_finder_ver2.py` and the established
   `data/extracted_cls_sets.pkl` whitelist.
2. Trim terminal soft clips and deduplicate exact UMI families with the scripts
   from the September 8 workflow. Deduplication is performed on the trimmed
   alignment. The selected founder names are then pulled from the original BAM
   to make a coordinate-sorted, indexed, soft-clip-preserving deduplicated twin.
3. Build the gene matrix against GENCODE v49.
4. Build the GENCODE v49 isoform matrix in two passes: exact snapped splice
   chain first, historical best-match fallback only for reads left unassigned.
5. Run FlightCollapse 0.6.3 on the untrimmed deduplicated twin. This preserves
   direct poly(A)-tail evidence and otherwise reproduces the established
   organoid setup: GENCODE v44 collapse reference, GRCh38 genome, PolyASite,
   CAGE, eight short-read junction tables, exact UMI matching, and explicit
   0.6.3 post-hoc settings (200 bp 3-prime tolerance, no 5-prime guard,
   sub-chain filter at 2x support).
6. Merge each FlightCollapse catalogue with GENCODE v49 and build the joint
   two-pass isoform matrix.

The standalone gene matrix, standalone GENCODE isoform matrix, and joint
matrix all use GENCODE v49 from the real `data/references` directory. The
requested `data/referenced` path does not exist.

## Commands

```bash
PIPE=00_preprocessing/01_lima_refine_minimap2/retinal_organoid_pipeline/run_latest_retinal_organoids.sh

bash "$PIPE" check
bash "$PIPE" run
bash "$PIPE" status
```

Run or resume selected samples:

```bash
bash "$PIPE" run BD117c BD132
```

Preview commands without executing them:

```bash
DRY_RUN=1 bash "$PIPE" run BD117c
```

Resource defaults are deliberately balanced for two simultaneous samples:

```text
SAMPLE_JOBS=2
BARCODE_THREADS=16
TRIM_THREADS=4
DEDUP_THREADS=16
DEDUP_IO_THREADS=4
DEDUP_SORT_MEMORY=8G
MATRIX_THREADS=4
FC_WORKERS=4
```

Every sample has `status.txt`, stage logs under `logs/`, and validated stage
markers under `state/`. A marker is trusted only when its expected outputs also
pass validation. Partial dedup or FlightCollapse products are not overwritten
automatically; the runner stops and points to them for inspection.
