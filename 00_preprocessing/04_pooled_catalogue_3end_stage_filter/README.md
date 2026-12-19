# Pooled organoid isoform catalogue with the 3'-end filter (flightcollapse 0.6.3, native 3' off)

The drivers use the code in this directory and the adjacent hybrid matrix directory. Each pool writes to its own output root.

## Pools (`pools/`)

| pool | manifest | samples | early | intermediate | adult |
|---|---|---|---|---|---|
| std13 | `samples_pooled_std13.tsv` | STD + STD/Takara RI | 3 (need 2) | 7 (need 5) | 3 (need 2) |
| all19 | `samples_pooled_all19.tsv` | every chemistry | 4 (need 3) | 11 (need 8) | 4 (need 3) |

The sample sheets are in [`../05_hybrid_splice_chain_matrix/pools/`](../05_hybrid_splice_chain_matrix/pools/). Paths starting with `data/` resolve under `FLIGHTSEQ_DATA`. Same-organoid libraries count separately for the 2/3 rule. Use a fresh `POOL_ROOT` if you change the sample sheet or the input directory.

## Run

```bash
source setup.sh
bash 00_preprocessing/04_pooled_catalogue_3end_stage_filter/run_pooled_3endfilt_pool.sh std13 check
bash 00_preprocessing/04_pooled_catalogue_3end_stage_filter/run_pooled_3endfilt_pool.sh std13 start
bash 00_preprocessing/04_pooled_catalogue_3end_stage_filter/run_pooled_3endfilt_pool.sh std13 status
```

For the full atlas use `all19`. Finished stages leave a checkpoint under `<root>/state/` and are skipped on restart.

## Stages (per pool, ~19 h)

1. `index` (`build_pooled_umi_index.py`): pooled barcode/UMI index from each sample's cached index, cells renamed
   `<sample>:<barcode>`, restricted to the dedup-selected reads.
2. `merge`: `samtools merge` of the per-sample `dedup.untrimmed.bam`.
3. `fc`: flightcollapse 0.6.3 with `config/organoids_pooled.no3p.template.config.json` (the November no-3' run's
   config); only `bam`, `molecules.barcode_umi_tsv`, `molecules.index_path` and `output.outdir` change, and any other
   difference stops the stage. Checked afterwards: native 3' off, the pool's own BAM and index used.
4. `eval` (`eval_no3p_only.py` -> `evaluate_fc_terminal_ends.py`, pooled preset): per-end 3' verdicts of the no-3'
   run.
5. `filter3` (`pooled_3end_filter.py`): remove internal-priming / unsupported ends, re-assign their molecules.
6. `hybrid` (`run_3endfilt_stagefilt_hybrid.sh` with `RUN_COUNT=0`): stage filter (`pooled_stage_filter.py`:
   >= 2 UMIs in a sample, >= ceil(2/3 n) samples of at least one stage), GENCODE v49 merge (fuzzy 5, end-tol 50,
   redundant models dropped), `SUMMARY.md` with the acceptance checks.

`MATRIX=1 bash run_pooled_3endfilt_pool.sh <pool> start` also builds the by-sample hybrid matrices (+ ~25 h).

## Outputs (pool root)

- `hybrid_matrix_3endfilt_stagefilt/catalogue/organoids_pooled_3endfilt_stagefilt_gencode_v49_joint.gtf`: GENCODE
  v49 + flightcollapse catalogue (and `_merge_verdicts.tsv`, `_merge_report.txt`)
- `pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt/organoids_pooled.3endfilt.stagefilt.gtf`: flightcollapse
  models only, 3'-filtered and stage-filtered (+ `.models.tsv`, `.presence.tsv.gz`, `.keep.txt`, `.summary.md`)
- `pooled/flightcollapse_063_dedup_no3p_3endfilt/`: 3'-end filter output (`end_decisions.tsv.gz`, `SUMMARY.md`)
- `hybrid_matrix_3endfilt_stagefilt/SUMMARY.md`: checks and model counts at each step; `logs/commands.txt` in both
  `<root>` and the hybrid folder holds every command run

## Interpreters

Use the [top-level environment](../../environment.yml) with the [FlightCollapse 0.6.3 wheel](flightcollapse_release/README.md). Set `FC_ENV` to a separate environment prefix if needed. The matrix wrappers accept `PY_SC` and `PY_ATLAS` to select their Python interpreters.
