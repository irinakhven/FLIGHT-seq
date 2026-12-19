#!/usr/bin/env bash
# =============================================================================
# SIRV collapse benchmark: the single CONFIG. Every stage sources this file.
#
# Site-specific values (input BAMs, environment names, thread count) go in
# config.local.sh next to this file (git-ignored; start from
# config.local.example.sh). Anything can also be overridden from the environment:
#   SAMPLES="BD144_HM" THREADS=24 bash run_all.sh
# =============================================================================

REPO=${REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}

# -- inputs that only you have: declared here, filled in config.local.sh ---------
# FLNC_SRC[sample]       whole-library FLNC BAM (isoseq refine output); stage 01
#                        extracts the SIRV molecules from it
# PRESELECTED_FLNC[sample]  an FLNC BAM that already holds only the selected SIRV
#                        reads (how BD144_kin was built, see legacy/kin_read_set);
#                        stage 01 then skips the screen and uses it as the read set
declare -A FLNC_SRC=()
declare -A PRESELECTED_FLNC=()
# shellcheck disable=SC1091
[[ -f "$REPO/config.local.sh" ]] && . "$REPO/config.local.sh"

. "$REPO/lib/env.sh"

# -- where outputs go (git-ignored) -------------------------------------------------
WORK_ROOT=${WORK_ROOT:-$REPO/work}
THREADS=${THREADS:-16}
SAMPLES=${SAMPLES:-"BD144_kin BD144_HM BD144_ND"}

# Which SIRV read set feeds the callers.
#   structural : best SIRV transcript hit with aligned query >= min(300, 0.8 x target
#                length) and identity >= 0.95 (the rule used for every reported number)
#   all        : every FLNC whose primary alignment against GRCh38+SIRV is on a SIRV
#                contig (raw-artifact view / sensitivity run)
READ_SET=${READ_SET:-structural}

# -- references: built by reference/prepare_reference.sh from the Lexogen files ----
REFDIR=${REFDIR:-$REPO/reference/build}
FASTA=${FASTA:-$REFDIR/set4_genome.fa}                                  # SIRV Set 4 + ERCC genome
REF_ANN=${REF_ANN:-$REFDIR/set4_annotation.gtf}                         # Lexogen GTF as shipped
TRUTH=${TRUTH:-$REFDIR/set4_structural_truth.gtf}                       # 84 SIRV models (69 conventional + 15 long)
REF_FC=${REF_FC:-$REFDIR/set4_annotation.pigeon.gtf}                    # + gene_name/transcript_name (Pigeon, FlightCollapse)
REF_GENERIC=${REF_GENERIC:-$REFDIR/set4_structural_annotation.gtf}      # SIRV-only, Pigeon-style attributes (other callers)
REF_IQ=${REF_IQ:-$REFDIR/set4_structural_annotation.isoquant.gtf}       # distinct gene ids for single-isoform loci
SIRV_TX_FA=${SIRV_TX_FA:-$REFDIR/set4_transcripts.fa}                   # built by stage 01
AUG_FASTA=${AUG_FASTA:-$REFDIR/GRCh38_SIRV_Set4.fa}                     # GRCh38 + SIRV Set 4 (stage 01 human-read check)
EMPTY=$REPO/reference/empty.gtf                                         # annotation-free FlightCollapse arm
NULL_GTF=$REPO/reference/null_annotation.ercc_decoy.gtf                 # one 10-bp decoy on an ERCC contig
HOLDOUT_FOLDS_TSV=${HOLDOUT_FOLDS_TSV:-$REPO/reference/holdout_folds.tsv}

# -- environments (names or prefix paths; see envs/) ------------------------------------
HARNESS_ENV=${HARNESS_ENV:-sirvbench}          # python3 + pysam/numpy/scipy/matplotlib, minimap2, samtools
FC051_ENV=${FC051_ENV:-fc051}                  # FlightCollapse 0.5.1
FC060_ENV=${FC060_ENV:-fc060}                  # FlightCollapse 0.6.0
ISOSEQ_ENV=${ISOSEQ_ENV:-isoseq-analysis}      # isoseq, pigeon, pbmm2, pbindex
BAMBU_ENV=${BAMBU_ENV:-bench-bambu}
ISOQUANT_ENV=${ISOQUANT_ENV:-bench-isoquant}
FLAIR_ENV=${FLAIR_ENV:-bench-flair}
FLAMES_ENV=${FLAMES_ENV:-bench-flames}
ISOSCELES_ENV=${ISOSCELES_ENV:-bench-isosceles}

# -- executables (resolved from the envs above; override with a full path) -------------
PYBIN=${PYBIN:-$(env_bin "$HARNESS_ENV" python3)}
ANALYSIS_PYBIN=${ANALYSIS_PYBIN:-$PYBIN}        # read-fidelity / length plots (scipy, matplotlib)
MINIMAP2=${MINIMAP2:-$(env_bin "$HARNESS_ENV" minimap2)}
SAMTOOLS=${SAMTOOLS:-$(env_bin "$HARNESS_ENV" samtools)}
# FlightCollapse never falls back to PATH: two versions are installed side by side.
FC=${FC:-$(env_exe "$FC051_ENV" flightcollapse)}
FC060=${FC060:-$(env_exe "$FC060_ENV" flightcollapse)}
ISOSEQ=${ISOSEQ:-$(env_bin "$ISOSEQ_ENV" isoseq)}
PIGEON=${PIGEON:-$(env_bin "$ISOSEQ_ENV" pigeon)}
PBMM2=${PBMM2:-$(env_bin "$ISOSEQ_ENV" pbmm2)}
PBINDEX=${PBINDEX:-$(env_bin "$ISOSEQ_ENV" pbindex)}
NORMALIZE=$REPO/lib/normalize_gtf.py
EVALUATE=$REPO/lib/evaluate_structures.py
TRIM=$REPO/lib/trim_softclips_fast.py
CALLERS=$REPO/callers
# FLAMES runs its python steps through basilisk; keep its cache out of the repo.
BASILISK_DIR=${BASILISK_DIR:-$WORK_ROOT/basilisk_cache}
BASILISK_CONDA=${BASILISK_CONDA:-}             # optional: an existing basilisk conda, to avoid a fresh download

# FlightCollapse worker processes. 1 = serial. With a pool, FC <= 0.6.0 can hang on
# a tiny contig (a forked worker never returns, its pid stays alive, so the
# lost-worker watchdog never fires). SIRV runs take seconds serially, and results
# do not depend on the worker count.
FC_WORKERS=${FC_WORKERS:-1}

# -- benchmark grid ------------------------------------------------------------------------
TOLS=${TOLS:-"0 30 50 100 200 300 500 750 1000 2000"}            # FlightCollapse 0.5.1 live 3' tolerance sweep
POSTHOC_TOLS=${POSTHOC_TOLS:-"0 50 100 200 300 500 750 1000 2000"} # post-hoc same-chain 3' collapse
POSTHOC_BASE_TOL=${POSTHOC_BASE_TOL:-30}                          # 0.5.1 native default, input to post-hoc
POSTHOC_END5=${POSTHOC_END5:-100}                                 # 5' window of the post-hoc collapse
FC060_TOLS=${FC060_TOLS:-"200 500"}                               # FlightCollapse 0.6.0 --end3-tolerance
SUPPORT_THRESHOLDS=${SUPPORT_THRESHOLDS:-"1 2 5 10 20 50"}

# IsoQuant: the 3' clip (incl. poly(A)) is trimmed before IsoQuant, so it is told so.
# auto = detect --polya_trimmed / --polya_requirement support from --help.
IQ_POLYA=${IQ_POLYA:-auto}
# FLAIR without annotation: FLAIR 3 `flair transcriptome` with a junction BED built
# from the long reads (support >= FLAIR_LR_JUNC_SUPPORT).
FLAIR_NOREF_MODE=${FLAIR_NOREF_MODE:-transcriptome}
FLAIR_LR_JUNC_SUPPORT=${FLAIR_LR_JUNC_SUPPORT:-3}

export PYBIN ANALYSIS_PYBIN THREADS

sample_dir() { echo "$WORK_ROOT/$1/$READ_SET"; }
