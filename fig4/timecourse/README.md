# Long-read time course

Fig. 4 uses the std13 standard-chemistry set. The time-course tools also support the archived std11 and std19 comparisons via `LR_GROUP`. The default study input root is `$FLIGHTSEQ_DATA/BD_SR_analysis/LR_isoform_timecourse_pooled/`. Set `LR_ROOT` on the trajectory and audit scripts to use a different input directory.

| Component | Entry point |
| --- | --- |
| Initial sample filtering and embedding | `code/prefilter_hybrid.py` and `code/lr_isoform_timecourse.py` |
| Unintegrated and Harmony-corrected trajectory exports | `code/lr_trajectories.py` and `code/lr_trajectories_harmony.py` |
| Slingshot and Monocle 3 on the exported coordinates | `code/run_lr_trajectories.sh` and `code/run_lr_trajectories_harmony.sh` |
| Photoreceptor root and graph analysis | `code/pr_trajectory_audit.py` and `code/pr_monocle3.R` |
| Figure layout from the frozen source tables | [`../figure4_panels/make_figure4.py`](../figure4_panels/make_figure4.py) |

Use the [top-level Python environment](../../environment.yml) for the embeddings and plotting. The [trajectory environment](environment.trajectories.yml) records the R 4.3.3, Monocle 3 1.3.1 and Slingshot 2.10.0 versions from the archived run. The R launchers accept `RSCRIPT` so the Python environment can stay active.

```bash
conda env create -f fig4/timecourse/environment.trajectories.yml
conda activate rtraj
Rscript fig4/timecourse/code/pr_monocle3.R /path/to/std13/pr_audit/all
```

The compressed std13 atlas, frozen lineage exports and panel tables are listed in [Data sources](../../DATA_SOURCES.md). For plotting the reviewer tables directly, use the [reproduction guide](../../REPRODUCIBILITY.md).
