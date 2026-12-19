# BD144 HEK: pbmm2 versus short-read-junction-guided minimap2

## Executive summary

Three BD144 HEK long-read samples (`kin`, `HM`, and `ND`) were realigned with minimap2 using a junction BED pooled from all three matched short-read samples. The minimap2 BAMs were processed with the same exact-UMI deduplication rules and FlightCollapse 0.4.6.dev0 configuration used for the existing pbmm2 analysis.

The guided minimap2 analysis produced a small but consistent reduction in novel isoform calls in all three samples, a larger reduction in the **read mass** assigned to novel isoforms, and a small increase in cross-sample reproducibility. A read-level analysis at BSG demonstrated a clear systematic pbmm2 microexon-alignment artifact: the same 67,678 reads were reassigned from one unsupported junction to the two annotated microexon junctions, with substantially better alignment identity.

The preferred interpretation is therefore to use the junction-guided minimap2/FlightCollapse output as the conservative primary callset. The pbmm2-only set can be retained as a sensitive candidate set requiring additional validation.

Important limitation: this is not a guide-only causal comparison because pbmm2 and minimap2 also differ in presets/scoring. The definitive guide-only control would compare the same minimap2 command with and without `--junc-bed`.

## Samples and alignment files

| Sample | Unaligned FLNC input | Existing pbmm2 alignment | Junction-guided minimap2 alignment |
|---|---|---|---|
| BD144_kin | `data/analysis_bcM0001_BD144_kin/BD144_kin.fltnc.bam` | `data/analysis_bcM0001_BD144_kin/BD144_kin.fltnc.aligned.bam` | `data/analysis_bcM0001_BD144_kin/BD144_kin.fltnc.minimap2_junc.aligned.bam` |
| BD144_HM | `data/analysis_bcM0003_BD144_HM/BD144_HM.fltnc.bam` | `data/analysis_bcM0003_BD144_HM/BD144_HM.fltnc.aligned.bam` | `data/analysis_bcM0003_BD144_HM/BD144_HM.fltnc.minimap2_junc.aligned.bam` |
| BD144_ND | `data/analysis_bcM0004_BD144_ND/BD144_ND.fltnc.bam` | `data/analysis_bcM0004_BD144_ND/Read_Segmentation/PB538_3_r0912_sreads_bcM0004--bcM0004/BD144_ND.fltnc.aligned.bam` | `data/analysis_bcM0004_BD144_ND/BD144_ND.fltnc.minimap2_junc.aligned.bam` |

The HM and ND unaligned paths above are the exact inputs recorded by the completed alignment logs and scripts. As of 2026-09-19 those two source BAMs are no longer present at those paths (presumably removed or moved after alignment); their completed minimap2 BAMs, indexes, and logs remain present on `data`. The kin unaligned input remains present.

All minimap2 BAMs have `.bai` indexes beside them. Alignment logs are:

- `data/analysis_bcM0001_BD144_kin/BD144_kin.fltnc.minimap2_junc.aligned.log`
- `data/analysis_bcM0003_BD144_HM/BD144_HM.fltnc.minimap2_junc.aligned.log`
- `data/analysis_bcM0004_BD144_ND/BD144_ND.fltnc.minimap2_junc.aligned.log`

## Short-read junction evidence

The source was the pooled first-pass STAR junction table from all three BD144 short-read samples:

`data/BD144_alignment/pass1/merged_SJ.filtered.tab`

The minimap2 BED12 file was:

`data/BD144_shortread_junctions.GRCh38_ucsc.bed12`

It contains 107,562 nonredundant canonical junctions with at least three uniquely mapping short-read supports in aggregate. Of these, 102,694 were observed in at least two short-read samples, 90,735 in all three, and 99,502 were marked annotated by STAR. The companion per-sample evidence table is:

`data/BD144_shortread_junctions.support.tsv`

The reproducible conversion script and documentation are:

- `data/prepare_BD144_junctions.sh`
- `data/BD144_minimap2_workflow.md`

## Exact minimap2 alignment command

The common command used for each sample was:

```bash
samtools fastq -@ 4 -n INPUT_FLNC_BAM \
  | minimap2 \
      -t 40 \
      -2 \
      -ax splice:hq \
      -uf \
      --secondary=no \
      --MD \
      --junc-bed data/BD144_shortread_junctions.GRCh38_ucsc.bed12 \
      -R 'SAMPLE_READ_GROUP' \
      data/references/GRCh38.mmi - \
  | samtools sort \
      -@ 8 \
      -m 2G \
      -T SORT_TEMP_PREFIX \
      -o OUTPUT.partial.bam -

samtools quickcheck -v OUTPUT.partial.bam
mv OUTPUT.partial.bam OUTPUT.bam
samtools index -@ 8 OUTPUT.bam
```

Sample-specific substitutions were:

| Sample | Read group |
|---|---|
| kin | `@RG\tID:BD144_kin\tSM:BD144_kin\tPL:PACBIO` |
| HM | `@RG\tID:BD144_HM\tSM:HM_BD144b\tPL:PACBIO` |
| ND | `@RG\tID:BD144_ND\tSM:BD144b_nd\tPL:PACBIO` |

The exact runnable scripts are:

- kin: `data/run_minimap2_BD144.sh`
- HM followed sequentially by ND: `data/run_minimap2_BD144_HM_then_ND.sh`

The run log records minimap2 `2.30-r1287`; the kin log records samtools `1.22`. `splice:hq -uf` was used because the inputs are accurate, oriented PacBio Iso-Seq/Kinnex reads. `samtools fastq -n` preserved complete read names, which remained compatible with the existing barcode/UMI tables.

## Barcode/UMI compatibility and downstream processing

Existing strict barcode/UMI tables:

- kin: `data/analysis_bcM0001_BD144_kin/BD144_kin_barcode_umi_strict.tsv`
- HM: `data/analysis_bcM0003_BD144_HM/BD144_HM_barcode_umi_stric.tsv`
- ND: `data/analysis_bcM0004_BD144_ND/Read_Segmentation/PB538_3_r0912_sreads_bcM0004--bcM0004/BD144_ND_strict_barcode_umi.tsv`

Exact-name lookup was tested on 1,000,000 primary reads per BAM. Minimap2/pbmm2 TSV match rates were:

| Sample | minimap2 | pbmm2 |
|---|---:|---:|
| kin | 89.6083% | 89.6041% |
| HM | 88.3375% | 88.3323% |
| ND | 89.2213% | 89.2167% |

Thus the existing TSVs are compatible. The 10–12% unmatched fraction is intrinsic to the strict TSVs, not caused by minimap2 read-name conversion.

Downstream workflow:

`data/run_BD144_minimap2_junc_dedup_flightcollapse046.sh`

It used exact UMI matching, minimum alignment coverage 0.90, minimum identity 0.95, and maximum transcript-5′ soft clip 200 bp. It emitted matched softclip-preserved and softclip-trimmed deduplicated BAMs. FlightCollapse was run on the **softclip-preserved** BAMs so that alignment method was the principal changed variable.

FlightCollapse command pattern:

```bash
flightcollapse run \
  -c PBMM2_SAVED_CONFIG.json \
  -b MINIMAP2_JUNCTION_GUIDED_DEDUP_PRESERVED.bam \
  -u BARCODE_UMI.tsv \
  -o OUTPUT_DIRECTORY \
  -p SAMPLE_PREFIX \
  --no-strict \
  --set coverage.enabled=true \
  --set junctions.use_short_reads_as_anchor=true \
  --set molecules.umi_hamming=0
```

FlightCollapse version: `0.4.6.dev0`. The saved pbmm2 configuration for each sample was loaded and only the BAM/output paths were replaced; the explicit HEK overrides above were reapplied.

Primary result roots:

- pbmm2 comparator: `data/flightcollapse_dev/hek_046`
- junction-guided minimap2: `data/flightcollapse_dev/hek_minimap2_junc_046`

## BSG read-level result

This is the clearest locus-level demonstration of a systematic pbmm2 alignment artifact around a 25-bp annotated microexon.

| Event | Short-read support | pbmm2 reads | guided minimap2 reads |
|---|---:|---:|---:|
| Unsupported artifact junction `chr19:581611-582513` | 0 | 67,678 | 0 |
| Annotated upstream microexon junction `chr19:581592-582305` | 1,060 | 113 | 68,050 |
| Annotated downstream microexon junction `chr19:582331-582513` | 1,311 | 73 | 67,971 |

Both BAMs contained the same 69,483 primary read names at BSG. All 67,678 reads carrying the exact pbmm2 artifact switched to **both** correct microexon junctions under guided minimap2.

For these paired reads:

| Metric | pbmm2 artifact | guided minimap2 | Change |
|---|---:|---:|---:|
| Mean identity | 98.9919% | 99.5815% | +0.5896 percentage points |
| Mean query coverage | 92.0912% | 92.0827% | -0.0085 percentage points |
| Mean edit distance (`NM`) | 15.427 | 6.479 | -8.949 edits |

Interpretation: this is not selective read loss or merely forced conformity to the short-read guide. The same PacBio sequences fit the annotated microexon path substantially better. The recurrence of the pbmm2 call in retinal organoids and HEK is consistent with a sequence-dependent alignment trap that repeats across tissues.

Full report: `data/BD144_pbmm2_vs_minimap2_report.md`

ARR3 could not be tested in BD144 because this HEK material had insufficient informative ARR3 coverage. A junction-guided realignment of the original BD67 retinal-organoid reads would be required for a like-for-like ARR3 test.

## Genome-wide read/junction comparison for BD144_kin

All 85,680,788 mapped primary reads in the pbmm2 BAM were found in the minimap2 BAM.

- 2,940,415 reads, or 3.432%, changed splice-junction state.
- Restricted to reads with a junction in either alignment, 3.986% changed.
- 70,827,757 reads retained the same spliced chain.
- 11,909,281 reads were unspliced in both.

Per-read junction occurrences:

| Event | Occurrences | In guide | Not in guide |
|---|---:|---:|---:|
| Retained | 485,359,907 | 458,834,815 | 26,525,092 |
| Removed from pbmm2 assignment | 2,525,272 | 357,704 | 2,167,568 |
| Added by guided minimap2 | 6,762,889 | 5,479,090 | 1,283,799 |

- 81.017% of added junction occurrences were supported by the short-read guide.
- 85.835% of removed junction occurrences lacked guide support.
- Guide-supported observations increased by 5,121,400 (+1.115%).
- Unsupported observations decreased by 883,721 (-3.080%).

At a practical support threshold of 10 reads, 21,033 genomic junction coordinates were method-preferred: 11,901 pbmm2-preferred and 9,132 minimap2-preferred.

Full report: `data/BD144_kin_genomewide_junction_comparison.md`

## Three-sample FlightCollapse comparison

Novelty below uses the SQANTI-compatible definition `novel_in_catalog + novel_not_in_catalog`.

### At least 1 supporting read

| Sample | Models: pbmm2 → minimap2 | Novel models: pbmm2 → minimap2 | Change | Novel read mass: pbmm2 → minimap2 | Change |
|---|---:|---:|---:|---:|---:|
| kin | 167,647 → 165,814 | 16.084% → 15.772% | -0.311 pp | 4.354% → 3.555% | -0.799 pp |
| HM | 168,903 → 167,018 | 16.029% → 15.717% | -0.312 pp | 4.128% → 3.465% | -0.664 pp |
| ND | 161,086 → 159,513 | 15.883% → 15.548% | -0.335 pp | 4.216% → 3.443% | -0.773 pp |

The fraction of models carrying at least one novel splice site also decreased consistently:

- kin: 8.308% → 7.826% (-0.482 pp)
- HM: 8.239% → 7.767% (-0.472 pp)
- ND: 8.068% → 7.565% (-0.503 pp)

### At least 100 supporting reads

| Sample | Models: pbmm2 → minimap2 | Novel models: pbmm2 → minimap2 | Change | Novel read mass: pbmm2 → minimap2 | Change |
|---|---:|---:|---:|---:|---:|
| kin | 23,004 → 22,878 | 8.212% → 7.531% | -0.680 pp | 2.894% → 2.059% | -0.835 pp |
| HM | 23,242 → 23,116 | 8.085% → 7.415% | -0.670 pp | 2.671% → 1.984% | -0.687 pp |
| ND | 21,404 → 21,292 | 7.485% → 6.707% | -0.778 pp | 2.679% → 1.866% | -0.813 pp |

The effect grows at high FLNC support, which is consistent with removal of systematic high-mass artifacts such as BSG rather than only low-count stochastic noise.

### Cross-sample reproducibility

Structures were matched by contig, strand, intron chain within 5 bp, and 3′ end within 100 bp; the 5′ end was excluded.

| Minimum reads | In all 3: pbmm2 → minimap2 | Change | In at least 2: pbmm2 → minimap2 | Change |
|---:|---:|---:|---:|---:|
| 1 | 54.53% → 54.86% | +0.33 pp | 72.85% → 73.09% | +0.24 pp |
| 2 | 55.29% → 55.65% | +0.36 pp | 72.84% → 73.08% | +0.24 pp |
| 3 | 55.94% → 56.30% | +0.36 pp | 73.24% → 73.48% | +0.24 pp |
| 5 | 56.47% → 56.84% | +0.37 pp | 73.61% → 73.86% | +0.25 pp |
| 10 | 62.17% → 62.44% | +0.27 pp | 77.40% → 77.69% | +0.29 pp |
| 20 | 68.36% → 68.62% | +0.26 pp | 81.42% → 81.60% | +0.18 pp |
| 25 | 69.94% → 70.13% | +0.19 pp | 82.62% → 82.76% | +0.14 pp |
| 100 | 78.41% → 78.63% | +0.22 pp | 88.13% → 88.27% | +0.14 pp |

The reproducibility improvement is small but consistent at every threshold. The absolute number of structures falls slightly because guided minimap2 removes/simplifies some method-specific structures; the **fraction** reproduced across samples rises.

## Main interpretation

1. Junction guidance did not radically change the transcriptome: most reads and most called models were unchanged.
2. It consistently reduced SQANTI NIC/NNC calls in all three HEK samples.
3. The reduction was proportionally stronger for novel-isoform read mass and for high-support models, indicating correction of systematic, highly recurrent alignment artifacts.
4. It slightly improved three-sample structural reproducibility.
5. BSG provides direct read-level validation that high long-read support alone does not prove novelty: a deterministic microexon-alignment error can be repeated on tens of thousands of reads.
6. A short-read-zero junction should not automatically be rejected. Absence is persuasive only when local short-read coverage is adequate and a competing structure has positive evidence. Candidate novel junctions absent from the guide should be checked by local sequence realignment, annotation/microexon geometry, splice-site quality, and preferably orthogonal validation.

## Key comparison and visualization files

- Main comparison report: `data/flightcollapse_dev/hek_minimap2_junc_046/eval/comparison/comparison_report.md`
- Novelty table: `data/flightcollapse_dev/hek_minimap2_junc_046/eval/comparison/novelty_by_sample_and_support.tsv`
- Reproducibility table: `data/flightcollapse_dev/hek_minimap2_junc_046/eval/comparison/reproducibility_by_support.tsv`
- New three-sample concordance: `data/flightcollapse_dev/hek_minimap2_junc_046/eval/new_reproducibility/threeway_wg.json`
- Category/read-mass plot: `data/flightcollapse_visualizations/sqanti_category_models_and_read_mass.pdf`
- FLNC-threshold plot: `data/flightcollapse_visualizations/flnc_threshold_isoform_retention.pdf`
- Plot source data: `data/flightcollapse_visualizations/sqanti_category_distribution_data.tsv`
- Threshold source data: `data/flightcollapse_visualizations/flnc_threshold_retention_data.tsv`
- Workflow/compatibility documentation: `data/BD144_minimap2_junc_pipeline_README.md`
