#!/usr/bin/env bash
# Create the benchmark's conda environments (one per tool: their pysam / numpy / R
# pins conflict) and install the two pinned FlightCollapse releases.
#
#   bash envs/setup_envs.sh                 # everything
#   bash envs/setup_envs.sh harness flair   # a subset
#
# The BD144 benchmark installs FlightCollapse separately. FC_SRC is its git URL (or a
# local clone); FC051_REF / FC060_REF the tags or commits of the two releases.
#   FC_SRC=https://github.com/irinakhven/flightcollapse.git bash envs/setup_envs.sh fc
# Environment names come from config.sh (*_ENV), so a site that already has the
# tools can skip this and point those variables at its own envs in config.local.sh.
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/../config.sh"
MAMBA=${MAMBA:-$(command -v mamba >/dev/null 2>&1 && echo mamba || echo conda)}
FC_SRC=${FC_SRC:-https://github.com/irinakhven/flightcollapse.git}
FC051_REF=${FC051_REF:-v0.5.1}
FC060_REF=${FC060_REF:-v0.6.0}

mk() {   # mk NAME YAML
  if env_prefix "$1" >/dev/null 2>&1; then say "[have] $1 ($(env_prefix "$1"))"; return 0; fi
  say "creating $1 from $(basename "$2")"
  "$MAMBA" env create -y -n "$1" -f "$2"
}

fc_install() {   # fc_install ENV REF
  mk "$1" "$HERE/flightcollapse.yml"
  [[ -n "$FC_SRC" ]] || die "set FC_SRC to the FlightCollapse repository (git URL or local clone)"
  local py; py=$(env_prefix "$1")/bin/python
  if [[ -d "$FC_SRC/.git" || "$FC_SRC" == *://* || "$FC_SRC" == git@* ]]; then
    "$py" -m pip install --no-deps "git+${FC_SRC#git+}@$2"
  else
    "$py" -m pip install --no-deps "$FC_SRC"   # a source tree already checked out at the right version
  fi
  say "$1: $("$(env_prefix "$1")/bin/flightcollapse" --version)"
}

setup_harness()   { mk "$HARNESS_ENV"   "$HERE/harness.yml"; }
setup_isoseq()    { mk "$ISOSEQ_ENV"    "$HERE/isoseq.yml"; }
setup_bambu()     { mk "$BAMBU_ENV"     "$HERE/bambu.yml"; }
setup_isoquant()  { mk "$ISOQUANT_ENV"  "$HERE/isoquant.yml"; }
setup_flair()     { mk "$FLAIR_ENV"     "$HERE/flair.yml"; }
setup_flames()    { mk "$FLAMES_ENV"    "$HERE/flames.yml"; }
setup_isosceles() {
  mk "$ISOSCELES_ENV" "$HERE/isosceles.yml"
  ( use_env "$ISOSCELES_ENV"
    if Rscript -e 'quit(status = !requireNamespace("Isosceles", quietly=TRUE))' 2>/dev/null; then
      say "Isosceles $(Rscript -e 'cat(as.character(packageVersion("Isosceles")))') already installed"
    else bash "$HERE/install_isosceles.sh"; fi )
}
setup_fc() { fc_install "$FC051_ENV" "$FC051_REF"; fc_install "$FC060_ENV" "$FC060_REF"; }

ALL="harness isoseq bambu isoquant flair flames isosceles fc"
[[ $# -gt 0 ]] || set -- $ALL
for t in "$@"; do "setup_$t"; done
say "done. Record the exact versions with: bash envs/capture_envs.sh"
