# Hold-out validation: BD69 and BD182c against the all19 catalogue and atlas

BD69 and BD182c (intermediate stage) were never used to build the pooled flightcollapse catalogue, the
3'-end filter, the 2/3 stage filter or the all19 atlas. This folder processes them with the same counting
rules and asks how well the frozen catalogue and atlas describe them. Nothing in the all19 build is
modified; everything is written to a new folder:

    data/flightcollapse_dev/organoid_pooled_all19_063/holdout_validation_BD69_BD182c

## Run

    source setup.sh
    cd fig3/extended_data_fig4/holdout_validation_BD69_BD182c
    bash run_holdout_validation.sh check     # inputs + both python envs; creates nothing
    bash run_holdout_validation.sh start     # everything under nohup, ~3-4 h
    bash run_holdout_validation.sh status

`PY_SC` runs counting, QC, 3′-end scoring and time-course analysis. `PY_ATLAS` runs the projection
and figure. Both default to `python` in the active environment. The atlas versions are recorded in
`release/all19_final_atlas.json`. Override either interpreter on the command line with
`PY_ATLAS=/path/to/python bash run_holdout_validation.sh start`. Single stages: `count`, `libraries`,
`ends`, `project`, `timecourse`, `figure`; `redo <stage>` moves that stage's output to `superseded_<stamp>/`.

All settings (paths, hold-out metadata, comparators, thresholds) are in `hv_config.py`. Fill in the
week / batch / condition of BD69 there (they only label tables and plots).

## Stages and what they test

| stage | question | comparator |
|---|---|---|
| count | hold-out reads against the all19 splice-chain catalogue, counter + flags identical to the atlas build | - |
| libraries | same cell QC (UMIs 500-50000, chains 200-10000) + pseudobulk + read-assignment table for all 21 libraries | in-sample libraries |
| ends | every all19 3'-end decision re-scored with hold-out molecules (evaluator's own read parsing, frac_long, verdict) | in-sample value of the same ends |
| project | hold-out cells projected on the rebuilt atlas PCA (checked against the frozen X_pca), Harmony with the atlas cells, k=31 label transfer as in the atlas build, UMAP placement | in-sample intermediates mapped the same way after leaving them out (LOSO), with accuracy |
| timecourse | catalogue-chain detection by expression bin (reference / NIC / NNC); gene maturation score and isoform maturation index | in-sample intermediates thinned to the hold-out depth, bins from the other libraries |
| figure | `figure/SuppFig_holdout_validation.pdf` (live text), PNG, `panel_data/*.tsv`, `legend.md` | - |

## Caveats to state in the text

* Both hold-outs are intermediate-stage libraries: this validates the catalogue and atlas for that stage,
  not stage-specific early or adult isoforms.
* Hold-outs are independent of catalogue and atlas construction, not necessarily of organoid batch.
* LOSO comparators were part of the atlas PCA/HVG fit, so their mapping scores are slightly optimistic;
  the hold-outs are not.

`test_holdout_validation.py` runs every stage except `count` on a synthetic miniature with planted truth.
