#!/usr/bin/env bash
# Place the nuclei of one library on the tile with Takara's Trekker pipeline (version 1.4.6, Docker).
# Usage: 02_run_trekker.sh <run name> <BD113|BD114> <tag R1.fastq.gz> <tag R2.fastq.gz>
#
# Docker on this VM is a snap package and can only see the home folder. The run therefore happens in
# ~/trekker_run (inputs are copied there) and the results are copied back to trekker_out/<run name>.
set -euo pipefail
W=/data/element_runs/Trekker_MsBrain_BD113_BD114
H=$HOME/trekker_run
RUN=$1; LIB=$2; R1=$3; R2=$4
mkdir -p $H/pipeline $H/input/tile $H/input/bd_pipe/$LIB $H/fastq/$RUN $H/out/$RUN
rsync -a --exclude '*.sif' $W/pipeline/ $H/pipeline/
rsync -a $W/input/tile/ $H/input/tile/
rsync -a $W/input/bd_pipe/$LIB/ $H/input/bd_pipe/$LIB/
rsync -a "$R1" $H/fastq/$RUN/tag_R1.fastq.gz
rsync -a "$R2" $H/fastq/$RUN/tag_R2.fastq.gz
export TREKKER_SCRIPT_DIR=$H/pipeline/
export TREKKER_OUT_DIR=$H/out/$RUN/
SS=$TREKKER_OUT_DIR/samplesheet.csv
echo "sample,sc_sample,experiment_date,barcode_file,fastq_1,fastq_2,sc_outdir,sc_platform,profile,subsample,cores" > "$SS"
echo "$RUN,$RUN,20261205,$H/input/tile/U0185_011_BeadBarcodes.txt,$H/fastq/$RUN/tag_R1.fastq.gz,$H/fastq/$RUN/tag_R2.fastq.gz,$H/input/bd_pipe/$LIB,TrekkerU_R,docker,no,16" >> "$SS"
bash $H/pipeline/nuclei_locater_toplevel.local.sh "$SS"
# the containers write as root: hand the files back to the user, then copy them to the working folder
docker run --rm -v "$TREKKER_OUT_DIR":"$TREKKER_OUT_DIR" tbusaspatial/trekker:v1.4.6 chown -R "$(id -u):$(id -g)" "$TREKKER_OUT_DIR"
mkdir -p $W/trekker_out/$RUN
rsync -a "$TREKKER_OUT_DIR" $W/trekker_out/$RUN/
grep -E 'Total_nuclei_from|Nuclei_positioned|Nuclei_confidently|Readpairs_with_proper|Total_readpairs|Median_spatial_barcodes_UMI|Nuclei_[0-9>]' $W/trekker_out/$RUN/20261205_$RUN/trekker_$RUN/output/${RUN}_summary_metrics.csv
