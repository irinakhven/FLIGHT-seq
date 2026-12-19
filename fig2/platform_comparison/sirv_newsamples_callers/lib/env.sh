#!/usr/bin/env bash
# Conda / mamba / micromamba environment helpers, sourced by config.sh.
#
# Environments are never activated by name: mamba >= 2 keeps envs in its own root
# (~/.local/share/mamba/envs), where `conda activate <name>` cannot find them.
# env_prefix() resolves a name to a prefix path first; every manager accepts a path.
#
#   env_prefix NAME   -> absolute prefix of the env (or a path passed through), or fail
#   env_bin NAME TOOL -> NAME's bin/TOOL if it exists, else TOOL (resolved on PATH)
#   env_exe NAME TOOL -> NAME's bin/TOOL, or empty (no PATH fallback)
#   try_env NAME      -> activate in the current shell; non-zero if impossible
#   use_env NAME      -> same, fatal on failure (callers run it inside a subshell)

say()  { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
warn() { printf 'WARNING: %s\n' "$*" >&2; }
die()  { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

_hooks_loaded=0
_load_hooks() {
  (( _hooks_loaded )) && return 0
  _hooks_loaded=1
  local base target_prefix=${1:-}
  base=$(conda info --base 2>/dev/null) || base=""
  if ! declare -f conda >/dev/null 2>&1 && [[ -f "$base/etc/profile.d/conda.sh" ]]; then
    # shellcheck disable=SC1091
    . "$base/etc/profile.d/conda.sh"
  fi
  if ! declare -f mamba >/dev/null 2>&1 && [[ -f "$base/etc/profile.d/mamba.sh" ]]; then
    # shellcheck disable=SC1091
    . "$base/etc/profile.d/mamba.sh"
  fi
  if ! declare -f micromamba >/dev/null 2>&1 && command -v micromamba >/dev/null 2>&1; then
    if [[ -z "${MAMBA_ROOT_PREFIX:-}" && "$target_prefix" == */envs/* ]]; then
      export MAMBA_ROOT_PREFIX="${target_prefix%/envs/*}"
    fi
    eval "$(micromamba shell hook -s bash 2>/dev/null)" || true
  fi
  return 0
}

env_prefix() {
  local n=${1:-} p line
  [[ -z "$n" ]] && return 1
  if [[ "$n" == */* ]]; then
    [[ -d "$n/conda-meta" || -x "$n/bin/python" ]] && { echo "$n"; return 0; }
    return 1
  fi
  for p in "${CONDA_ENVS_PATH:-}/$n" \
           "${MAMBA_ROOT_PREFIX:-}/envs/$n" \
           "$HOME/.local/share/mamba/envs/$n" \
           "$HOME/micromamba/envs/$n" \
           "$HOME/miniconda3/envs/$n" \
           "$HOME/miniforge3/envs/$n" \
           "$HOME/mambaforge/envs/$n" \
           "$HOME/anaconda3/envs/$n" \
           "$(conda info --base 2>/dev/null)/envs/$n"; do
    [[ "$p" == /* && -d "$p/conda-meta" ]] && { echo "$p"; return 0; }
  done
  while read -r line; do
    [[ "$line" == \#* || -z "$line" ]] && continue
    p=${line##* }
    [[ "$p" == /* && -d "$p/conda-meta" && "$(basename "$p")" == "$n" ]] && { echo "$p"; return 0; }
  done < <( { conda info --envs; mamba env list; micromamba env list; } 2>/dev/null )
  return 1
}

env_bin() {
  local prefix
  prefix=$(env_prefix "$1" 2>/dev/null) || prefix=""
  if [[ -n "$prefix" && -x "$prefix/bin/$2" ]]; then echo "$prefix/bin/$2"
  else command -v "$2" 2>/dev/null || echo "$2"; fi
}

# env_exe NAME TOOL -> NAME's bin/TOOL, or empty (no PATH fallback)
env_exe() {
  local prefix
  prefix=$(env_prefix "$1" 2>/dev/null) || return 0
  [[ -x "$prefix/bin/$2" ]] && echo "$prefix/bin/$2"
  return 0
}

try_env() {
  local name=${1:-} prefix
  [[ -z "$name" ]] && return 0
  [[ "${CONDA_DEFAULT_ENV:-}" == "$name" ]] && return 0
  [[ -n "${CONDA_PREFIX:-}" && "$(basename "${CONDA_PREFIX}")" == "$name" ]] && return 0
  prefix=$(env_prefix "$name") || prefix=""
  [[ -z "$prefix" ]] && return 1
  _load_hooks "$prefix"
  conda      activate "$prefix" 2>/dev/null && return 0
  mamba      activate "$prefix" 2>/dev/null && return 0
  micromamba activate "$prefix" 2>/dev/null && return 0
  # last resort: PATH only (activate.d hooks, which some R packages need, do not run)
  if [[ -d "$prefix/bin" ]]; then
    warn "could not activate '$name'; falling back to PATH=$prefix/bin"
    PATH=$prefix/bin:$PATH; CONDA_PREFIX=$prefix
    export PATH CONDA_PREFIX
    return 0
  fi
  return 1
}

use_env() {
  [[ -z "${1:-}" ]] && return 0
  try_env "$1" || die "cannot activate environment '$1'. Create it (envs/setup_envs.sh) or point the
  matching *_ENV variable in config.local.sh at an environment you already have."
}
