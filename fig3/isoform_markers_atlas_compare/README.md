# fc_atlas_pipeline — GENCODE atlas notebooks on the pooled flightcollapse models

Applies the GENCODE single-cell isoform analysis (`data/oranoids_matrices/gencode_as_pipeline`:
`gencode_multisample_atlas.ipynb`, `gencode_isoform_heatmaps.ipynb`, `repro_analysis.py`) to the
pooled flightcollapse 0.6.3 run
`data/flightcollapse_dev/organoid_shared_063/pooled/flightcollapse_063_dedup`
(default: the stage-reproducible catalogue `organoids_pooled.stagefilt.*`).

## Run

```bash
cd data/flightcollapse_dev/organoid_shared_063/fc_atlas_pipeline
export PY=/path/to/env/bin/python      # the env that runs the GENCODE atlas notebook (scanpy, harmonypy, leidenalg)
bash run_fc_atlas.sh check             # lists every input / module / package, ok or MISSING
bash run_fc_atlas.sh all               # annotate -> atlas -> events -> repro (logs in logs/)
```

Then open, in this order, **`fc_multisample_atlas.ipynb`** and **`fc_isoform_heatmaps.ipynb`**
(same kernel). Stages already done are skipped; `FORCE=1 bash run_fc_atlas.sh <stage>` redoes one.
All paths are in `CONFIG` at the top of `fc_run.py`; the notebooks' config cell takes the same keys.
To use every pooled model instead of the stage-filtered set: `"CATALOGUE": "all"` in both
(each catalogue gets its own `fc_annotation_<CATALOGUE>/` and atlas folder, so they never mix).

| stage | module | output |
|---|---|---|
| annotate | `fc_annotation.py` | `fc_annotation_<CAT>/` fc_models.gtf(.gz), fc_models.pkl/.tsv.gz: gene assignment, readable names, novelty vs GENCODE v44 |
| atlas | `fc_atlas_core.py` | `fc_atlas/<tag>/atlas_iso.h5ad` (cells, refined labels and gene layer of GENCODE atlas `n12_b05eb43a`; isoform layer from the pooled matrix), `repro_data/<sample>/` pseudobulk |
| events | `fc_events.py` | `fc_atlas/<tag>/events/fc_pooled_*` (detector output format) + per-sample `<S>_events_pb.tsv.gz` |
| repro | `fc_repro.py` | `fc_atlas/<tag>/repro_results/` — same tables as the GENCODE run + `fc_isoform_reproducibility.html` |

## Your AS scripts (`data/scripts_longreads`) on flightcollapse output

* **`alternative_splicing_detector_gencode.py` — not usable as is** on the pooled output, so it is
  run through a subclass in `fc_events.py` (the script itself is untouched; with the wrapper's
  extra filter switched off it gives identical events). What it can't handle directly:
  1. the fc matrix is cells × models (detector expects models × cells → its length check fails);
  2. its "bare ID" aliasing (`ENST…` for `ENST…|NNC_3`) collides for most models → phantom matches;
  3. all novel-locus models share `gene_id "novelGene"` → one fake gene spanning chromosomes
     (fc_annotation gives each novel locus its own id, `NOVELGENE_<chr>_<strand>_<start>`);
  4. `INFERRED` and mono-exon models produce spurious IR/terminal events → excluded;
  5. many end variants explode into terminal-only A5SS/A3SS pairs → only internal splice sites
     are paired (the rule `repro_analysis.clean_event` applies afterwards anyway).
* **`sc_alternative_splicing_analysis.py` — works** with the fc atlas and fc events (model ids
  match). One bug unrelated to flightcollapse: it reads `adata.raw` and fails when `.raw` is None.
  `fc_events.sc_analyzer(iso, cfg)` sets `.raw` to the counts layer and returns the analyzer:
  ```python
  import fc_atlas_core as fca, fc_events as fe
  cfg = fca.resolve_cfg(); gene, iso, samples, P = fca.load_or_build(cfg)
  an = fe.sc_analyzer(iso, cfg, cluster_key="cell_type")
  diff = an.find_differential_events(min_delta_psi=0.2, min_cells_per_cluster=20)
  ```
* `alternative_splicing_detector_v2.py` (Pigeon classification + FLNC counts) and
  `umi_corrected_gene_matrix_builder_bestmatch.py` (BAM → matrix) don't apply: flightcollapse
  already provides the matrix and its own categories.

## Novelty in the IGV-like tracks

Each model is compared with GENCODE v44 (the reference flightcollapse used) at base level:

| mark | meaning |
|---|---|
| badge | flightcollapse category (FSM, ISM, NIC, NNC, end5/end3_novel, novel locus, …) |
| dashed intron | junction not in GENCODE (label: novel combination / novel donor / acceptor / both) |
| ▼ | novel splice site, with distance to the nearest annotated site |
| `////` | novel exonic sequence (novel exon, exon extension) |
| `....` | terminal extension beyond annotated ends (`TRACK_SHOW_TERMINAL_EXTENSIONS`) |
| `\\\\` | retained intron |
| dashed empty box | skipped reference exon |
| `]` | novel 5'/3' end |
| grey rows | matched reference transcripts (CDS thick) |

and a one-line summary (e.g. `novel acceptor +12 bp in intron 4; skips exon 6`). Model names are
`<reference transcript>|<fc suffix>` (e.g. `RHO-201|NNC_1`). Hit tables in both notebooks carry
`category`, `structural_category`, `novelty_class`, `novelty_summary`; `HIT_NOVELTY` /
`HIT_CATEGORIES` filter them, and the heatmap notebook writes novel-only panels to `heatmaps_novel/`.

Note: flightcollapse "NNC" is not SQANTI NNC; `novelty_class` is the base-level verdict.

## Notes

* Tested end to end on a synthetic fixture (9 samples, planted stage switch recovered as the top
  hit); not yet on the real pooled matrix.
* Cells are those of the GENCODE atlas `n12_b05eb43a` (12 samples, BD14 not included); pooled
  barcodes `<sample>:<barcode>` are matched to it, `BD45_FS_ctrl` aliased to `BD45`.
* In repro tables / the HTML report `transcript_type` is the flightcollapse category, not a biotype.
* `make_notebooks.py <gencode_as_pipeline> <out>` regenerates the two notebooks from the GENCODE ones.
