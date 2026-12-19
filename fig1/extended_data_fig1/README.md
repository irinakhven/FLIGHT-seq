# Extended Data Fig. 1

## a · scNoiseMeter comparison at week 20

The week-20 comparison used scNoiseMeter v0.11.0 on PacBio long-read alignments before barcode and UMI filtering and deduplication for 10x Genomics GEM-X 3′ library 1450 and FLIGHT-seq library BD174a.

The BAM headers record minimap2 2.30 alignments to GRCh38 with retinal organoid splice-junction guidance. The raw-read BAM for 1450 uses the name `Lib1450`. This rerun command uses v0.11.0 with the reference files and options recovered from the October launcher, with the input stage set to `raw`. Use indexed BAMs and FASTA and substitute local paths for the annotation and end-site files. [scNoiseMeter v0.11.0 release](https://github.com/FullLengthFanatic/scnoisemeter/releases/tag/v0.11.0)

```bash
python -m pip install 'git+https://github.com/FullLengthFanatic/scnoisemeter.git@v0.11.0'

source setup.sh
aligned="$FLIGHTSEQ_DATA/retinal_organoid_minimap2/aligned"
genome="$FLIGHTSEQ_DATA/references/GRCh38.primary_assembly.genome.fa"
gtf="$FLIGHTSEQ_DATA/references/gencode.v44.annotation.gtf"
polya="$FLIGHTSEQ_DATA/references/polyasite/atlas.clusters.3.0.GRCh38.GENCODE_42.bed.gz"
tss="$FLIGHTSEQ_DATA/references/cage/hg38_fair+new_CAGE_peaks_phase1and2.bed.gz"

for sample in Lib1450 BD174a; do
  scnoisemeter run \
    --bam "$aligned/$sample.fltnc.minimap2_allweeks_junc.aligned.bam" \
    --sample-name "$sample" --platform pacbio --library-strand stranded \
    --pipeline-stage raw --gtf "$gtf" --reference "$genome" \
    --polya-sites "$polya" --polya-min-support 25 --tss-sites "$tss" \
    --tso AAGCAGTGGTATCAACGCAGAGTACATGGG --no-polyg-tso --priming-criterion perc_a \
    --threads 12 --seed 42 --no-umi-tracking --offline \
    --output-dir "results/scnoisemeter/$sample"
done
```

The command was tested on chromosome 22 slices of both BAMs. The October scNoiseMeter v0.9.0 group-mean table reproduces the printed 66% and 84% exonic labels using 10x_SC and 10x_FL plus BD117c, BD132, BD154 and BD180c. Archive the `.read_metrics.tsv` and `.run_info.json` files for the two complete week-20 runs to verify the plotted fractions for 1450 and BD174a. The [October launcher and renderer](scnoisemeter/) are retained with their archived inputs.

## b–c · Short-read comparisons

The short-read producers are in [short_read](short_read/). The exact source CSVs and all five component plots are documented in the [Figure 1 guide](../README.md).
