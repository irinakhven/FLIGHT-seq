# Figure 5 and Extended Data Fig. 9

Run the following from this directory. The supplied tables support both figure redraws. Set `FIG_DIR` to a separate output directory. The scripts use NumPy, pandas and Matplotlib, with SciPy and the figure helpers in the sibling `scripts/` directory.

```bash
FIG_DIR=/path/to/results python ed9_fig5_layout.py
FIG_DIR=/path/to/results python ed9_figure.py
```

Fig. 5a uses separate fits for 12,519 annotated and 1,008 novel splice-site features. The two PC1/PC2 pairs are 42.14%/11.74% and 41.83%/11.57%, respectively. [Full precision](data/fig5_pca_variance.tsv)

Fig. 5b uses the spanning-molecule table for organoids and frozen fetal/adult PSI, with DCTN2 and CYTH1 for the annotated switches. The twelve chain geometries and event partners are stored under `data/`. `ed9_fig5_rebuild.py` and `ed9_bam_event_junctions.py` identify the pooled BAM, adult and fetal recount3 inputs and the adult Riepe Iso-Seq files. Fig. 5c uses the archived Mantel–Haenszel tables for the 606 novel-biased genes and 193 confirmed annotated-switch genes.

`ed9_data.py` assembles ED9a–f from the age scores, retina evidence, spanning switch validation and gene-set results. Use the [ED9 legend](ed9_legend.md) for the denominators and filters. Counting only the fully used class gives 2,267/4,338 (52.3%). Including the 133 partly used junctions gives 55.3%. The original Figure 5 cohort and result files remain useful inputs to the upstream workflow in the [Figure 5 guide](../README.md).
