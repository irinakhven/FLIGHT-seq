#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# =============================================================================
# SIRV caller comparison on the retina / organoid libraries: the single CONFIG.
# Same callers, commands and scoring as the BD144 SIRV benchmark (02_benchmark.sh),
# minus Iso-Seq collapse + Pigeon; FlightCollapse 0.6.3 at N = 200 / 500.
# Override anything from the environment:  SAMPLES="BD206a" THREADS=24 bash run.sh
# =============================================================================
HERE=${HERE:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
. "$HERE/lib/env.sh"
THREADS=${THREADS:-16}

# -- samples for Fig. 2g (the two organoid cell pairs from ED3f) -----------------------------
SAMPLES=${SAMPLES:-"BD206a Lib1471 BD209c Lib1472"}

# Where each sample's reads come from.
#   primary : <RECOVERY>/<S>/<S>.Set4.primary_alignments.bam -- every FLNC read with any primary
#             Set 4 hit (map-hifi screen); fast, no pass over the whole library
#   fltnc   : the whole-library FLNC BAM listed in SIRV_Set4_recovery_summary.tsv; slow, but
#             also catches SIRV reads the map-hifi screen missed
READ_SOURCE=${READ_SOURCE:-primary}
RECOVERY=${RECOVERY:-${FLIGHTSEQ_DATA}/SIRV_Set4_recovery}
RECOVERY_SUMMARY=${RECOVERY_SUMMARY:-$RECOVERY/SIRV_Set4_recovery_summary.tsv}
# Drop reads whose primary alignment against GRCh38 + SIRV is human (as in the benchmark).
# Needs ~30 GB RAM; the index is built once into $WORK/ref/.
CONFIRM_GRCH38=${CONFIRM_GRCH38:-1}

# -- references (the BD144 benchmark's files) -------------------------------------------------
SIRV=${SIRV:-${FLIGHTSEQ_DATA}/sirv_benchmark}
FASTA=${FASTA:-$SIRV/reference/set4_genome.fa}
TRUTH=${TRUTH:-$SIRV/reference/set4_structural_truth.gtf}
REF_ANN=${REF_ANN:-$SIRV/reference/set4_annotation.gtf}
REF_FC=${REF_FC:-$SIRV/reference/set4_annotation.pigeon.gtf}
REF_GENERIC=${REF_GENERIC:-$SIRV/reference/set4_structural_annotation.gtf}
AUG_FASTA=${AUG_FASTA:-$SIRV/reference/GRCh38_SIRV_Set4.fa}
EMPTY=$HERE/reference/empty.gtf
NULL_GTF=$HERE/reference/null_annotation.ercc_decoy.gtf

# -- environments / tools -------------------------------------------------------------------
BAMBU_ENV=${BAMBU_ENV:-bench-bambu}
ISOQUANT_ENV=${ISOQUANT_ENV:-bench-isoquant}
FLAIR_ENV=${FLAIR_ENV:-bench-flair}
FLAMES_ENV=${FLAMES_ENV:-bench-flames}
ISOSCELES_ENV=${ISOSCELES_ENV:-bench-isosceles}
FC=${FC:-flightcollapse}
PYBIN=${PYBIN:-python}     # pysam + numpy
MINIMAP2=${MINIMAP2:-minimap2} # 2.30, as in the benchmark
SAMTOOLS=${SAMTOOLS:-$(command -v samtools || echo samtools)}
# FLAMES runs its python steps in a basilisk conda env; reuse the one built for BD144
BASILISK_DIR=${BASILISK_DIR:-$SIRV/multicaller/basilisk_cache}
BASILISK_CONDA=${BASILISK_CONDA:-$HOME/.cache/R/basilisk/1.14.1/0}   # FLAMES's existing basilisk conda

# -- settings (as in the benchmark) -----------------------------------------------------------
FC_TOLS=${FC_TOLS:-"200 500"}
FC_WORKERS=${FC_WORKERS:-1}
FC_EXTRA=${FC_EXTRA:-"--sample-type minimal --no-strict --set gates.min_aln_coverage=0 --set gates.min_aln_identity=0"}
SUPPORT_THRESHOLDS=${SUPPORT_THRESHOLDS:-"1 2 5 10 20 50"}
MIN_SIRV_READS=${MIN_SIRV_READS:-1000}  # a sample with fewer selected reads stops before the callers
IQ_POLYA=${IQ_POLYA:-auto}            # IsoQuant: reads are 3'-trimmed; auto-detect the flag
FLAIR_LR_JUNC_SUPPORT=${FLAIR_LR_JUNC_SUPPORT:-3}

# -- depth-matched reruns (bash run.sh downsample) ------------------------------------------------
# Each sample in DS_SAMPLES gets a copy <S>_ds holding a seeded random subset of its selected
# SIRV reads, sized to DS_TARGET = median | mean of DS_REFERENCE's selected reads, or a number.
DS_SAMPLES=${DS_SAMPLES:-"Lib1471 Lib1472"}
DS_REFERENCE=${DS_REFERENCE:-"BD206a BD209c"}
DS_TARGET=${DS_TARGET:-median}
DS_SEED=${DS_SEED:-1}

# -- SIRV read browser (bash run.sh browser) -------------------------------------------------
# One bundle per library: the selected SIRV reads (untrimmed minimap2 BAM), read classes and
# every caller's models. Add depth-matched copies if wanted, e.g. BROWSER_SAMPLES="... Lib1471_ds".
BROWSER_SAMPLES=${BROWSER_SAMPLES:-$SAMPLES}
# id | label shown in the browser
BROWSER_TABLE=(
  "BD186a|FLIGHT-seq · D29 human retina · nuclei · standard chemistry"
  "1419|10x · D29 human retina · nuclei · standard chemistry"
  "BD206a|FLIGHT-seq · w28 organoids · cells · standard chemistry"
  "BD207a|FLIGHT-seq · w28 organoids · cells · SuperScript V"
  "BD208a|FLIGHT-seq · w28 organoids · cells · SuperScript V + 2.5% PEG"
  "Lib1471|10x · w28 organoids · cells"
  "BD209c|FLIGHT-seq · w38 organoids · cells · standard chemistry"
  "Lib1472|10x · w38 organoids · cells"
  "Lib1450|10x · w20 organoids · cells"
  "1419_ds|10x depth-matched · D29 human retina · nuclei · subsample of 1419"
  "Lib1471_ds|10x depth-matched · w28 organoids · subsample of Lib1471"
  "Lib1472_ds|10x depth-matched · w38 organoids · subsample of Lib1472"
  "Lib1450_ds|10x depth-matched · w20 organoids · subsample of Lib1450"
)

# -- outputs ---------------------------------------------------------------------------------
WORK=${WORK:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/sirv_callers_matched_cells}  # reads, BAMs, caller runs
EXPORT=${EXPORT:-$HERE/export}        # small: evaluation JSONs, models, comparison tables
export PYBIN THREADS
