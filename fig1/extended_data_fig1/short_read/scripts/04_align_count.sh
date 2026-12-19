#!/bin/bash
# Alignment (STAR) and per-read gene assignment (featureCounts, exon run and gene-body run) for one library.
# usage: 04_align_count.sh LIBRARY 3p|flash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
ds=$WORK/$1; kind=$2; T=$THREADS
mkdir -p $ds/star $ds/fc_exon $ds/fc_gene
if [ "$kind" = "3p" ]; then
  # single-end cDNA read (90 nt), sense strand; TSO and poly(A) clipped the way Cell Ranger does
  reads=$(ls $ds/tag/chunk*.fq.gz | sort -V | paste -sd,)
  extra="--clipAdapterType CellRanger4"; fcopt="-s 1"
else
  # paired-end 100 + 50 nt, unstranded
  reads="$(ls $ds/prep/plate_*_R1.fq.gz | sort | paste -sd,) $(ls $ds/prep/plate_*_R2.fq.gz | sort | paste -sd,)"
  extra=""; fcopt="-s 0 -p --countReadPairs"
fi
if [ ! -s $ds/star/Log.final.out ]; then
STAR --runThreadN $T --genomeDir $STAR_INDEX --readFilesIn $reads --readFilesCommand "pigz -dc" \
  --outSAMtype BAM Unsorted --outSAMunmapped Within --outSAMattributes NH HI AS nM --outSAMmultNmax 1 \
  $extra --outFileNamePrefix $ds/star/ > $ds/star/stdout.log 2>&1
fi
$FEATURECOUNTS -T $T -a $GTF -t exon -g gene_id $fcopt --fracOverlap 0.5 -R CORE --Rpath $ds/fc_exon -o $ds/fc_exon/counts.txt $ds/star/Aligned.out.bam > $ds/fc_exon/log.txt 2>&1
$FEATURECOUNTS -T $T -a $GTF -t gene -g gene_id $fcopt --fracOverlap 0.5 -R CORE --Rpath $ds/fc_gene -o $ds/fc_gene/counts.txt $ds/star/Aligned.out.bam > $ds/fc_gene/log.txt 2>&1
echo "ALIGN_COUNT_DONE $1"
