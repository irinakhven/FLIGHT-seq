#!/bin/bash
# Runs the whole analysis in order. All paths come from config.sh.
# Steps 1 to 6 are heavy (alignment of about 1 billion read pairs, roughly 430 GB with the FASTQs); each one is
# skipped when its output already exists. Steps 8 to 11 only need the small files in data/ and run in a few minutes.
#
# usage: ./run_all.sh            everything
#        ./run_all.sh figures    only steps 8 to 11 (summary, figures, tables, report) from data/
set -euo pipefail
source "$(dirname "$0")/config.sh"
export PYTHONDONTWRITEBYTECODE=1
S=$PKG/scripts
ONLY=${1:-all}
LIBS_3P="flight_174a flight_174b flight_174c tenx_v4_w20 tenx_v3_w18"
mkdir -p "$PKG/inputs" "$PKG/tables" "$PKG/report" "$PKG/logs"

if [ "$ONLY" = all ]; then
cd $PROJECT

# 0. Tables derived from the annotation; BD bead barcode lists
[ -s $REF/genes.tsv ] || python3 $S/00_reference_tables.py
[ -s $BD_CALLS/cls1.txt ] || python3 $S/01_bd_barcode_lists.py

# 1. Barcode and UMI extraction for the 3' libraries: one process per FASTQ pair, chunk number = file order
tag() {  # tag LIBRARY CHEMISTRY WHITELIST... -- R1 files
  local lib=$1 chem=$2; shift 2; local wl=(); while [ "$1" != "--" ]; do wl+=("$1"); shift; done; shift
  mkdir -p $WORK/$lib/tag; local i=0
  for r1 in "$@"; do
    [ -s $WORK/$lib/tag/chunk$i.json ] || python3 $S/02_tag_3prime.py $chem $r1 ${r1/_R1/_R2} $WORK/$lib/tag/chunk$i $i "${wl[@]}" &
    i=$((i+1))
  done
}
for s in a b c; do tag flight_174$s bd $BD_CALLS/cls1.txt $BD_CALLS/cls2.txt $BD_CALLS/cls3.txt -- $FASTQ/flight_w20/BD_174${s}Library_*_R1.fastq.gz; done
tag tenx_v4_w20 10x $WHITELIST_10X_V4 -- $(ls $FASTQ/tenx_v4_w20/*_R1_001.fastq.gz | sort)
wait
tag tenx_v3_w18 10x $WHITELIST_10X_V3 -- $(ls $FASTQ/tenx_v3_w18/*_R1_001.fastq.gz | sort)
wait

# 2. FLASH-seq: one FASTQ pair per well -> at most 250,000 random pairs per well, 5' UMI reads trimmed, one file per plate
F=$WORK/flash_w18
if [ ! -s $F/prep/prep_summary.json ]; then
  mkdir -p $F/prep/cells
  ls $FASTQ/flash_w18_raw/*_R1_001.fastq.gz | sort | awk '{f=$0; sub(/.*\//,"",f); id=f; sub(/_S[0-9]+_R1_001.fastq.gz/,"",id); r2=$0; sub(/_R1_001/,"_R2_001",r2); print NR-1"\t"id"\t"$0"\t"r2}' > $F/cells.tsv
  python3 $S/03_prep_flash.py $F/cells.tsv $F/prep 14
  for plate in 315 316 317 318; do for r in R1 R2; do
    awk -v p=$plate -v r=$r -v d=$F '$2 ~ "^"p"_" {print d"/prep/cells/"$2"_"r".fq.gz"}' $F/cells.tsv | xargs cat > $F/prep/plate_${plate}_$r.fq.gz
  done; done
fi

# 3. Alignment, gene assignment, one table row per raw read
for lib in $LIBS_3P; do [ -s $WORK/$lib/table.npz ] || { $S/04_align_count.sh $lib 3p && python3 $S/05_build_table.py $WORK/$lib 3p; }; done
[ -s $F/table.npz ] || { $S/04_align_count.sh flash_w18 flash && python3 $S/05_build_table.py $F flash; }

# 4. Called cells: Cell Ranger 9.0.1 for sample 1450 (10x v4), Cell Ranger 6.1.1 of 2022 for 10x v3.1, BD pipeline for FLIGHT-seq
if [ ! -s $CELLRANGER_1450/filtered_feature_bc_matrix.h5 ]; then
  mkdir -p $WORK/cellranger && ( cd $WORK/cellranger && cellranger count --id=1450_HsOrg_W20 --transcriptome=$CELLRANGER_REF \
    --fastqs=$FASTQ/tenx_v4_w20 --sample=1450_HsOrg_W20 --create-bam=false --localcores=12 --localmem=48 )
fi
[ -s $PAPER2022/flash_all_ssce_coldata.csv ] || Rscript $S/06a_export_paper_metadata.R $PAPER2022
for lib in $LIBS_3P flash_w18; do python3 $S/06_cell_lists.py $lib; done

# 5. Per-cell statistics at fixed raw read depths, uniform QC, same-mean-depth statistics, count matrix, cell classes,
#    gene body profiles (8 M uniquely mapped reads from QC-passed cells)
mkdir -p $RESULTS/matrices $RESULTS/celltype
post() {  # post LIBRARY KIND
  local lib=$1 kind=$2 w="" subsets="all"
  [ -s $RESULTS/$lib.called.exact.parquet ] || python3 $S/07_depth_stats.py $WORK/$lib $WORK/$lib/called_cells.txt $kind $RESULTS/$lib.called.exact.parquet exact
  python3 $S/08_qc_cells.py $lib
  if [ $kind = flash ]; then w=$WORK/$lib/raw_pairs.tsv; subsets="all internal umi"; fi
  python3 $S/07_depth_stats.py $WORK/$lib $WORK/$lib/qc_cells.txt $kind $RESULTS/$lib.qc.mean.parquet mean $w
  python3 $S/09_make_matrix.py $WORK/$lib $WORK/$lib/qc_cells.txt $kind 0 exonintron $RESULTS/matrices/$lib.full.h5ad
  python3 $S/10_celltype.py $RESULTS/matrices/$lib.full.h5ad $RESULTS/celltype/$lib.csv
  mkdir -p $WORK/$lib/genebody
  for sub in $subsets; do
    [ -s $WORK/$lib/genebody/$sub.profile.npz ] && continue
    python3 $S/11_select_reads.py $WORK/$lib $WORK/$lib/qc_cells.txt 8000000 $WORK/$lib/genebody/$sub.names.txt $sub
    samtools view -@ 4 -b -N $WORK/$lib/genebody/$sub.names.txt $WORK/$lib/star/Aligned.out.bam | samtools sort -@ 6 -m 2G -o $WORK/$lib/genebody/$sub.bam -
    samtools index $WORK/$lib/genebody/$sub.bam
    python3 $S/12_genebody_profile.py $WORK/$lib $sub
  done
}
for lib in $LIBS_3P; do post $lib 3p; done
post flash_w18 flash

# 6. Check: cutting the FASTQ before alignment gives the same result as selecting reads from the full table
V=$WORK/validate_v4
if [ ! -s $V/result.json ]; then
  mkdir -p $V/star $V/fc
  python3 $S/13_validate_fastq_downsampling.py names $WORK/tenx_v4_w20 $WORK/tenx_v4_w20/qc_cells.txt 5000 $V/names.txt
  for c in $WORK/tenx_v4_w20/tag/chunk*.fq.gz; do seqtk subseq $c $V/names.txt; done | pigz -1 -p 4 > $V/down5000.fq.gz
  STAR --runThreadN $THREADS --genomeDir $STAR_INDEX --readFilesIn $V/down5000.fq.gz --readFilesCommand "pigz -dc" \
    --outSAMtype BAM Unsorted --outSAMunmapped Within --outSAMattributes NH HI AS nM --outSAMmultNmax 1 \
    --clipAdapterType CellRanger4 --outFileNamePrefix $V/star/ > $V/star/stdout.log 2>&1
  $FEATURECOUNTS -T $THREADS -a $GTF -t exon -g gene_id -s 1 --fracOverlap 0.5 -R CORE --Rpath $V/fc -o $V/fc/counts.txt $V/star/Aligned.out.bam > $V/fc/log.txt 2>&1
  python3 $S/13_validate_fastq_downsampling.py compare $WORK/tenx_v4_w20 $V/fc/Aligned.out.bam.featureCounts $RESULTS/tenx_v4_w20.called.exact.parquet 5000 $V/names.txt > $V/result.json
fi

# Side check: the reads of sample 1450 that do not map to human are SIRV Set 4 spike-ins
[ -s $WORK/tenx_v4_w20/spikein_check.json ] || python3 $S/14_spikein_check.py

# 7. Copy the small result files into the package (data/); table of all input files with md5 sums
python3 $S/20_collect_results.py
[ -s $PKG/inputs/md5.txt ] || ( cd $PROJECT && find fastq -name '*.fastq.gz' | sort | parallel -j 12 md5sum > $PKG/inputs/md5.txt )
python3 $S/21_input_table.py
fi

# 8 to 11. Summary, figures with their source data, tables, report: these read data/ only
cd $PKG
python3 $S/22_summarise.py
python3 $S/23_figures.py
python3 $S/24_tables.py
python3 $S/25_report.py
echo ALL_DONE
