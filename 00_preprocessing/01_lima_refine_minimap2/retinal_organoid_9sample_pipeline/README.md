# PB601 retinal-organoid full pipeline

This directory contains the restartable full post-processing workflow for:

- FLIGHT-seq: `BD201c`, `BD206a`, `BD207a`, `BD208a`, `BD209c`,
  `BD180c_ribodepleted`
- 10x: `Lib1450`, `Lib1471`, `Lib1472`

`BD180c_ribodepleted` maps to the aligned input stem `BD180c_ribo` while
retaining the requested full sample name in all outputs.

## Processing

Each sample runs barcode/UMI identification, soft-clip trimming, exact-UMI
deduplication, recovery of soft-clip-preserving founder reads, GENCODE v49 gene
and two-pass isoform matrices, FlightCollapse 0.6.3, and the joint catalogue
matrix. Two complete sample pipelines run concurrently by default.

The `Lib*` samples use 16 nt 10x barcodes and 12 nt UMIs. No matching
short-read called-cell files were present locally. Their barcode stage therefore
uses two passes over each refined FLNC BAM:

1. exact matches to the Cell Ranger 3M 3' chemistry whitelist are counted and
   cells are called from the barcode-rank knee;
2. reads are assigned to called cells, accepting an unambiguous one-base
   barcode correction.

The exact-count cache, called-cell list, knee data/plot, and JSON statistics are
saved under each sample's `barcode/` directory. This makes the cell calling
auditable and prevents VM-interrupted runs from repeating the first pass.

## Commands

```bash
PIPE=00_preprocessing/01_lima_refine_minimap2/retinal_organoid_9sample_pipeline/run_retinal_organoid_9samples.sh

bash "$PIPE" check
bash "$PIPE" run
bash "$PIPE" status
bash "$PIPE" health
bash "$PIPE" monitor
```

For a persistent background run without tmux, use:

```bash
bash 00_preprocessing/01_lima_refine_minimap2/retinal_organoid_9sample_pipeline/start_or_resume_nohup.sh
```

This immediately returns to the normal shell. Start or stop the independent
live display whenever desired with:

```bash
bash "$PIPE" monitor
```

Pressing `Ctrl-C` while viewing this monitor stops only the monitor; the
background pipeline continues. The launcher refuses to start a duplicate run.

`status` is lock- and heartbeat-aware. It reports `STALE` when a sample still
has a `RUNNING` marker but no pipeline owns the lock, and `STALLED` when the
pipeline lock is held but its heartbeat is more than five minutes old. Both
`status` and `health` return a nonzero exit code and print an explicit `ERROR`
for stopped, stale, stalled, or failed incomplete runs.

`monitor` refreshes the status, health result, and recent master log every 60
seconds. Override the interval with `MONITOR_SECONDS=30` if desired.

The runner also repairs interrupted trim checkpoints before resuming. A
complete BAM missing only its index/checkpoint is recovered; a demonstrably
truncated `*.partial.*` BAM is removed and trimming restarts from the aligned
input. Use `bash "$PIPE" recover` to perform only this repair step.

The output root is:

```text
data/retinal_organoid_minimap2/postprocess_PB601_9samples_20261121
```

Logs are available globally and per sample:

```bash
tail -F data/retinal_organoid_minimap2/postprocess_PB601_9samples_20261121/pipeline.master.log
tail -F data/retinal_organoid_minimap2/postprocess_PB601_9samples_20261121/samples/BD201c/logs/01_barcode_umi.log
```

There are eight checkpoint markers because preprocessing has three separately
validated sub-stages. Re-running `run` skips every completed, validated stage.
