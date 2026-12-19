# Figure 1d · GENCODE v44

The inputs are 10x_8x (archived as `10x_FL`, week 28) and FLIGHT-seq BD176c (week 38). Both libraries were classified against GENCODE v44 and the GRCh38 primary assembly. The [source table](fig1d_source_data.tsv) contains all nine displayed categories, including the combined “Other” category.

| Library | Filtered models | FLNC-weighted support | Deduplicated reads | FSM share of FLNC-weighted support | FSM share of deduplicated reads |
|---|---:|---:|---:|---:|---:|
| 10x_8x | 2,075,981 | 33,278,322 | 23,710,812 | 65.71% | 66.62% |
| BD176c | 1,294,885 | 23,327,049 | 23,327,049 | 81.41% | 81.41% |

The deduplicated calculation counts one record per member of a retained collapse group in both libraries. The FLNC-weighted calculation sums Pigeon `fl_assoc`, which retains PCR-family weights for 10x_8x. Each retained model contributes one model count in both calculations. All proportions are conditional on passing collapse and Pigeon filtering. The earlier semifinal panel used the `10x_SC` archive. The revised plot and count table use `10x_FL`.

## Draw the panel from the included table

Run from this directory. The renderer was verified with Python 3.12 and Matplotlib 3.10.3 and uses Liberation Sans.

```bash
mkdir -p results
python fig1d.py plot fig1d_source_data.tsv results/Figure1d_deduplicated_v44.pdf \
  --analysis archived_v44
python fig1d.py plot fig1d_source_data.tsv results/Figure1d_FLNC_weighted_v44.pdf \
  --analysis archived_v44 --measure flnc_support
```

## Recount the archived classification

The [input manifest](fig1d_inputs.tsv) identifies the two filtered Pigeon classification tables and their corresponding Iso-Seq collapse group files. Place each Pigeon `.filtered.summary.txt` beside its `.filtered_lite_classification.txt`. Use `--data-root` to select the data directory if you have not sourced `setup.sh`. Edit the manifest paths if the input files have been renamed. The summarizer checks the classified model and FLNC support counts against Pigeon's summaries, and counts the deduplicated reads in the collapse groups.

```bash
python fig1d.py summarize fig1d_inputs.tsv results/fig1d_source_data.tsv
cmp fig1d_source_data.tsv results/fig1d_source_data.tsv
```

## Regenerate the classification from BAMs

Use Iso-Seq 4.3.0, Pigeon 1.4.0, SAMtools and Python. The input BAMs are coordinate-sorted pbmm2 1.17.0 ISOSEQ alignments of deduplicated reads with terminal soft clips trimmed. The 10x library used Iso-Seq `groupdedup`. BD176c used cell-barcode, UMI and alignment-based deduplication. Use the same sorted GENCODE v44 annotation and its Pigeon index (`.pgi`), and the GRCh38 primary assembly FASTA with its SAMtools index (`.fai`). If needed, use `pigeon prepare` on the GTF and `samtools faidx` on the FASTA.

```bash
conda activate isoseq-analysis
source ../../setup.sh
gtf="$FLIGHTSEQ_DATA/references/gencode.v44.annotation.sorted.gtf"
genome="$FLIGHTSEQ_DATA/references/GRCh38.primary_assembly.genome.fa"
flight="$FLIGHTSEQ_DATA/PB556_1_r0938/analysis/Read_Segmentation/PB556_read_segmentation_-_BD176c"

mkdir -p results
bash run_fig1d.sh from-bam "$FLIGHTSEQ_DATA/10x_FL_gtf/10x_FL.dedup.aligned.trimmed.bam" \
  "$gtf" "$genome" results/10x_FL fix-bounds
bash run_fig1d.sh from-bam "$flight/BD176c.dedup.aligned.trimmed.bam" \
  "$gtf" "$genome" results/BD176c
```

The launcher creates each run directory. It preserves extra 5′ exons in collapse, with 5-bp fuzzy junction tolerance, 100-bp end tolerances, 99% minimum alignment coverage and 95% minimum identity. For 10x_8x, `fix-bounds` resets transcript bounds to the outermost exons before classification. Pigeon filtering uses default thresholds.

To summarize these new runs, copy `fig1d_inputs.tsv` and update its two rows to point to each run's `models_classification.filtered_lite_classification.txt` and `collapse.group.txt`. Use paths relative to the copied manifest or absolute paths. For reclassification alone, the launcher also accepts a sorted collapse GFF with its `.pgi` and the matching `.flnc_count.txt`; the original collapse group files are still needed to count deduplicated reads.

Both v44 plot variants were redrawn after recounting the original filtered `10x_FL` and BD176c Pigeon records against their collapse groups. The counts agree with the archived per-category v44 source table. Rebuilding the classifications starts from the separate BAMs, collapse outputs and reference files above.
