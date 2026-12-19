#!/usr/bin/env bash
# Record exactly what the benchmark ran with: a full `conda env export` per
# environment (envs/lock/<env>.yml) and a one-line version per tool
# (envs/lock/versions.tsv). Run it on the machine that produced results/ and commit
# envs/lock/ together with the results.
#
#   bash envs/capture_envs.sh
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/../config.sh"
OUT=$HERE/lock; mkdir -p "$OUT"
CONDA_BIN=$(command -v conda || command -v mamba || command -v micromamba)

rver() { echo "Rscript -e 'cat(as.character(packageVersion(\"$1\")))'"; }
# tool | env | version command (run inside the env)
TOOLS=(
  "python|$HARNESS_ENV|python --version"
  "pysam|$HARNESS_ENV|python -c 'import pysam; print(pysam.__version__)'"
  "minimap2|$HARNESS_ENV|minimap2 --version"
  "samtools|$HARNESS_ENV|samtools --version | head -1"
  "flightcollapse_0.5.1|$FC051_ENV|flightcollapse --version"
  "flightcollapse_0.6.0|$FC060_ENV|flightcollapse --version"
  "isoseq|$ISOSEQ_ENV|isoseq --version | head -1"
  "pigeon|$ISOSEQ_ENV|pigeon --version | head -1"
  "pbmm2|$ISOSEQ_ENV|pbmm2 --version | head -1"
  "bambu|$BAMBU_ENV|$(rver bambu)"
  "isoquant|$ISOQUANT_ENV|isoquant.py --version 2>&1 | tail -1"
  "flair|$FLAIR_ENV|flair --version 2>&1 | tail -1"
  "flames|$FLAMES_ENV|$(rver FLAMES)"
  "isosceles|$ISOSCELES_ENV|$(rver Isosceles)"
  "bioconductor|$BAMBU_ENV|$(rver BiocVersion)"
)
printf 'tool\tenv\tversion\tprefix\n' > "$OUT/versions.tsv"
declare -A done_env=()
for row in "${TOOLS[@]}"; do
  IFS='|' read -r tool env cmd <<<"$row"
  prefix=$(env_prefix "$env" 2>/dev/null || true)
  if [[ -z "$prefix" ]]; then printf '%s\t%s\tENV NOT FOUND\t-\n' "$tool" "$env" >> "$OUT/versions.tsv"; continue; fi
  v=$( ( try_env "$env" >/dev/null 2>&1; eval "$cmd" ) 2>/dev/null | head -1 || true)
  printf '%s\t%s\t%s\t%s\n' "$tool" "$env" "${v:-NOT INSTALLED}" "${prefix/#$HOME/~}" >> "$OUT/versions.tsv"
  if [[ -z "${done_env[$env]:-}" ]]; then
    done_env[$env]=1
    "$CONDA_BIN" env export -p "$prefix" --no-builds 2>/dev/null | grep -v '^prefix:' > "$OUT/$(basename "$prefix").yml" \
      || warn "could not export $env"
  fi
done
column -t -s$'\t' "$OUT/versions.tsv" 2>/dev/null || cat "$OUT/versions.tsv"
say "wrote $OUT/versions.tsv and one <env>.yml per environment"
