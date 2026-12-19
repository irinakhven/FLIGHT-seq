#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# =============================================================================
# bench_050 -- the caller comparison, rerun on the minimap2_junc dedup BAMs.
#
# WHAT IS DIFFERENT FROM wg_models
#
#   alignments   runs_050/preprocess/hek/<S>/<S>.dedup.untrimmed.bam
#                the same files flightcollapse 0.5.1 collapsed, confirmed
#                against `bam` in each runs_050/hek/<S>/<S>.config.json. The
#                old wg_models run used a different set of pbmm2 dedup BAMs.
#   genome       chosen by 00_preflight.sh and recorded in work/.reference_ok,
#                because the BAM and the FASTA have disagreed before and cost
#                nine 90-minute runs to find out. REF_FASTA still overrides.
#   isoseq       collapse has to be RUN here (01_isoseq_collapse.sh); the old
#                tree reused a GFF built months ago from the old alignment.
#   flightcollapse  NOT re-run. 02_fc_link.sh normalises the existing 0.5.1
#                output into the same runs/<s>/<tool>/full/models.gtf shape.
#
# This is not a fork of the harness. It sources chr1_bench/config.sh for the
# helpers and environment resolution, and run_wg.sh drives chr1_bench/tools.d
# adapters in place, so a fix there reaches both trees.
#
# EVERY OVERRIDE BELOW IS UNCONDITIONAL, DELIBERATELY
#
# chr1_bench/config.sh has already run `BENCH=${BENCH:-...}` by the time this
# file executes, so `BENCH=${BENCH:-...}` here would silently keep the chr1
# value and write this run into the chr1 benchmark tree. That exact bug hit
# BENCH, then TOOLS, then THREADS in the wg_models config. The knobs are named
# B50_* so there is still a way to relocate a run without reintroducing it.
# =============================================================================
HERE_WG=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SRC=${SRC:-${FLIGHTSEQ_DATA}/flightcollapse_dev/chr1_bench}
[[ -s "$SRC/config.sh" ]] || { echo "ERROR: no chr1_bench at $SRC (set SRC=)" >&2; exit 1; }

# CONTIG must be empty BEFORE sourcing or the chr1 default wins, and empty
# AFTER because `${CONTIG:-chr1}` treats empty as unset in places.
CONTIG=""
. "$SRC/config.sh"
CONTIG=""

BENCH=${B50_BENCH:-${FLIGHTSEQ_DATA}/flightcollapse_dev/bench_050}
WORK=$BENCH/work
RUNS=$BENCH/runs
EVAL=$BENCH/eval
mkdir -p "$WORK" "$RUNS" "$EVAL"

# -- where flightcollapse 0.5.1 already put its answers ------------------------
FC050_ROOT=${FC050_ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev/runs_050}
FC050_ARM=${FC050_ARM:-hek}
PRE_ROOT=${PRE_ROOT:-$FC050_ROOT/preprocess/$FC050_ARM}

# -- references ---------------------------------------------------------------
# 00_preflight.sh picks the FASTA whose sequence names the BAMs actually use and
# records it here. Falling back to chr1_bench's default is fine for a dry read of
# this file, but every stage that matters refuses to run without the marker.
REF_OK=$WORK/.reference_ok
if [[ -z "${REF_FASTA_FORCED:-}" && -s "$REF_OK" ]]; then
  REF_FASTA=$(head -1 "$REF_OK")
fi
# UNCONDITIONAL, and this one already bit during testing: chr1_bench/config.sh
# sets C_GTF=$WORK/$CONTIG.gencode.gtf before this line, and because it reads
# CONTIG as ${CONTIG:-chr1} an empty CONTIG still yields chr1 -- so `${C_GTF:-}`
# here quietly pointed the whole-genome run at the chr1 annotation subset. That
# is the fourth appearance of this bug class in this harness. Never `:-` a
# variable the sourced config has already set.
C_GTF=$REF_GTF
C_FASTA=$REF_FASTA

# Comparisons are restricted to the primary chromosomes. GENCODE v44 annotates
# only these 25, so a model on a scaffold can never be classified or matched
# against annotation by any caller -- and the scaffolds are exactly where the
# two candidate genomes disagree on naming. Keeping them would put noise in the
# denominator of every percentage in the report.
PRIMARY_CONTIGS=${PRIMARY_CONTIGS:-"chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY chrM"}

# -- samples ------------------------------------------------------------------
# Redefines chr1_bench's table rather than editing it: the chr1 benchmark still
# has to point at its own inputs, and two trees sharing one mutable table is how
# a rerun quietly becomes a comparison of two different experiments.
_prefix() {
  case "$1" in
    kin) echo BD144_kin ;;
    hm)  echo BD144_HM ;;
    nd)  echo BD144_ND ;;
    *)   echo "" ;;
  esac
}

# ONE function answering every field, so c_bam() cannot call sample_field()
# which calls c_bam(). The wg_models version split these across two layers and
# the only reason it never recursed is that the fields happened not to overlap.
sample_field() {
  local s=$1 f=$2 p
  p=$(_prefix "$s")
  [[ -n "$p" ]] || { echo ""; return 0; }
  case "$f" in
    prefix) echo "$p" ;;
    bam)    echo "$PRE_ROOT/$p/$p.dedup.untrimmed.bam" ;;
    # isoseq collapse output, built by 01_isoseq_collapse.sh. chr1_bench's two
    # isoseq adapters read exactly `iso` and `isocnt`, so they work here
    # untouched once these point at the new files.
    iso)    echo "$WORK/$p.isoseq.gff" ;;
    isocnt) echo "$WORK/$p.isoseq.flnc_count.txt" ;;
    # The pbmm2 alignment of the same library, and the founder read names the
    # 0.5.1 dedup chose. 05_isoseq_pbmm2.sh intersects them: same molecules as
    # every other caller, isoseq's own aligner. See that script for why.
    pbmm2)
      case "$s" in
        kin) echo ${FLIGHTSEQ_DATA}/analysis_bcM0001_BD144_kin/BD144_kin.fltnc.aligned.bam ;;
        hm)  echo ${FLIGHTSEQ_DATA}/analysis_bcM0003_BD144_HM/BD144_HM.fltnc.aligned.bam ;;
        nd)  echo ${FLIGHTSEQ_DATA}/analysis_bcM0004_BD144_ND/Read_Segmentation/PB538_3_r0912_sreads_bcM0004--bcM0004/BD144_ND.fltnc.aligned.bam ;;
      esac ;;
    founders) echo "$PRE_ROOT/$p/$p.dedup.selected_read_names.txt" ;;
    # FLAMES is the only caller that takes reads rather than an alignment
    fq)     echo "$WORK/$p.fastq.gz" ;;
    # barcode/UMI tables, taken from each sample's own 0.5.1 config.json so the
    # cells metric is computed over the same molecules flightcollapse used
    umi)
      case "$s" in
        kin) echo ${FLIGHTSEQ_DATA}/analysis_bcM0001_BD144_kin/BD144_kin_barcode_umi_strict.tsv ;;
        hm)  echo ${FLIGHTSEQ_DATA}/analysis_bcM0003_BD144_HM/BD144_HM_barcode_umi_stric.tsv ;;
        nd)  echo ${FLIGHTSEQ_DATA}/analysis_bcM0004_BD144_ND/Read_Segmentation/PB538_3_r0912_sreads_bcM0004--bcM0004/BD144_ND_strict_barcode_umi.tsv ;;
      esac ;;
    *) echo "" ;;
  esac
}

fc050_dir() { echo "$FC050_ROOT/$FC050_ARM/$(_prefix "$1")"; }

# The alignment every caller reads. One definition, used by run_one.sh for all
# of them, so "did they all see the same reads" is not a question anyone has to
# ask later.
c_bam()  { sample_field "$1" bam; }
c_iso()  { sample_field "$1" iso; }
c_fq()   { sample_field "$1" fq; }
isocnt() { sample_field "$1" isocnt; }

# No short-read subsetting here: the SJ tables are whole-genome already.
sj_tables() {
  local out=() l f
  for l in $SJ_LIBS; do
    f=$SJ_ROOT/$l/${l}_SJ.out.tab
    [[ -s "$f" ]] && out+=("$f")
  done
  (( ${#out[@]} )) || return 0
  printf '%s\n' "${out[@]}"
}

# -- what runs here -----------------------------------------------------------
# flightcollapse is in this list as a NAME ONLY: 02_fc_link.sh writes its
# models.gtf, and run_wg.sh skips any (tool, sample) whose models.gtf exists.
# There is no tools.d/flightcollapse run path reachable from this tree, which is
# the point -- the 0.5.1 output must not be silently recomputed by an adapter
# pinned to an older version.
# isoseq and isoseq_pigeon are NOT in this list. They are linked in from the
# previous whole-genome run by 06_link_isoseq_wg.sh, because isoseq collapse
# returns zero models from the minimap2_junc alignment and needs a pbmm2 one.
# Leaving them here would have the scheduler queue them, find no collapse GFF,
# and report a failure for an arm that is actually present.
TOOLS=${B50_TOOLS:-"isoquant bambu flames isosceles"}
SAMPLES=${B50_SAMPLES:-"kin hm nd"}
# ARM too. A shell that had run something in chr1_bench exports ARM=unmasked,
# and `${ARM:-full}` then wrote this tree's results into runs/<s>/<t>/unmasked/
# while every later stage looked under full/ -- a split that produces no error,
# just empty tables. Caught in testing; the knob is B50_ARM.
ARM=${B50_ARM:-full}

# NOTE ON THE B50_ PREFIX. TOOLS, SAMPLES, ARM and BENCH are set here
# unconditionally on purpose, so `TOOLS=isoquant bash run_wg.sh start` does
# NOT work in this tree even though run_wg.sh's own header says it does. Use
# B50_TOOLS / B50_SAMPLES / B50_ARM / B50_BENCH. The alternative -- honouring
# the bare names -- is what let chr1_bench's eight-tool list leak into the
# whole-genome run and queue two callers that tree existed to exclude.

# Every caller that ends up in the report, including the one we did not run.
#
# flair was MISSING from this list until 2026-09-27 even though run_wg.sh had
# completed it on all three samples (227,911 / 227,184 / 211,273 models,
# FLAIR 3.0.1). Nothing failed: 30_tables.sh derives HAVE by intersecting this
# list with the callers that actually have models.gtf, so a caller absent here
# is silently absent from the site grid, the three-way tables, the UpSet and
# the composition figure. If a caller ran but never appears in the artifact,
# this line is the first place to look.
ALL_CALLERS=${ALL_CALLERS:-"flightcollapse isoseq isoseq_pigeon isoquant bambu flames isosceles flair"}

TOTAL_CORES=${TOTAL_CORES:-16}
cores_for() {
  case "$1" in
    isoseq)         echo "${ISOSEQ_CORES:-1}" ;;
    isoseq_pigeon)  echo "${PIGEON_CORES:-3}" ;;
    bambu)          echo "${BAMBU_CORES:-4}" ;;
    isoquant)       echo "${ISOQUANT_CORES:-8}" ;;
    flames)         echo "${FLAMES_CORES:-6}" ;;
    isosceles)      echo "${ISOSCELES_CORES:-4}" ;;
    *)              echo 2 ;;
  esac
}
# Instances of one tool at once. bambu holds the whole genome's read classes in
# memory and forks per core on top; two at 4 cores each fit the budget and then
# the kernel killed one 124 minutes in. Isosceles is capped at 1 because that is
# the setting the successful whole-genome run used.
max_par_for() {
  case "$1" in
    bambu)     echo "${BAMBU_MAX_PAR:-1}" ;;
    isoquant)  echo "${ISOQUANT_MAX_PAR:-2}" ;;
    flames)    echo "${FLAMES_MAX_PAR:-1}" ;;
    isosceles) echo "${ISOSCELES_MAX_PAR:-1}" ;;
    *)         echo 3 ;;
  esac
}
cost_of() {
  case "$1" in
    isoseq) echo 1 ;; isoseq_pigeon) echo 3 ;; bambu) echo 5 ;;
    isosceles) echo 8 ;; isoquant) echo 9 ;; flames) echo 10 ;; *) echo 5 ;;
  esac
}

# -- guards -------------------------------------------------------------------
# Nothing that costs hours starts until the preflight has blessed the reference.
require_reference() {
  [[ -s "$REF_OK" ]] || die "no $REF_OK -- run:  bash $HERE_WG/00_preflight.sh
  The BAM and the genome have disagreed on sequence names before and it cost
  nine 90-minute failures to find out. The preflight settles it in a minute."
  local fa; fa=$(head -1 "$REF_OK")
  [[ -s "$fa" ]] || die "the blessed genome no longer exists: $fa"
}
