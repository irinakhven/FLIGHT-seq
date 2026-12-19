#!/usr/bin/env bash
# =============================================================================
# Install Isosceles from a patched source tree.
#
#   bash envs/install_isosceles.sh [ref]
#
# WHY THIS CANNOT BE A PLAIN install_github
#
# Isosceles 0.2.1 declares `CXX_STD = CXX11` in src/Makevars. The RcppArmadillo
# that current conda resolves requires C++14 or newer, and refuses to compile
# under C++11:
#
#   error: "*** C++14 compiler required; enable C++14 mode in your compiler,
#           or use an earlier version of Armadillo"
#
# Neither side is wrong; they were written years apart. The package pin is the
# thing to move, because raising the standard is backwards-compatible for this
# code while downgrading Armadillo would fight every other Bioconductor package
# in the environment.
#
# So: fetch the exact commit, raise CXX_STD, install from the local tree.
# R CMD INSTALL resolves no dependencies, which is what we want -- conda has
# already provided all of them (see envs/isosceles_deps.R).
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REF=${1:-${ISOSCELES_REF:-f8f8c0b}}
STD=${ISOSCELES_CXX_STD:-CXX17}

command -v Rscript >/dev/null || { echo "no Rscript on PATH -- activate the Isosceles env first" >&2; exit 1; }
command -v git >/dev/null || { echo "git is required" >&2; exit 1; }

Rscript "$HERE/isosceles_deps.R" || exit 1

SRC=${ISOSCELES_SRC:-$(mktemp -d)}
echo "== fetching Genentech/Isosceles @ $REF into $SRC"
if [[ ! -d "$SRC/Isosceles/.git" ]]; then
  git clone --quiet https://github.com/Genentech/Isosceles "$SRC/Isosceles" || exit 1
fi
( cd "$SRC/Isosceles" && git checkout --quiet "$REF" ) || exit 1

MK=$SRC/Isosceles/src/Makevars
if [[ -f "$MK" ]]; then
  echo "== before: $(grep -E '^\s*CXX_STD' "$MK" || echo '(no CXX_STD)')"
  if grep -qE '^\s*CXX_STD' "$MK"; then
    sed -i -E "s/^\s*CXX_STD\s*=.*/CXX_STD = $STD/" "$MK"
  else
    printf '\nCXX_STD = %s\n' "$STD" >> "$MK"
  fi
  echo "== after:  $(grep -E '^\s*CXX_STD' "$MK")"
else
  echo "== no src/Makevars; writing one with CXX_STD = $STD"
  mkdir -p "$SRC/Isosceles/src"
  printf 'CXX_STD = %s\n' "$STD" > "$MK"
fi

# -- makeTxDbFromGFF moved out of GenomicFeatures ----------------------------
# Isosceles 0.2.1 calls GenomicFeatures::makeTxDbFromGFF. That function moved to
# the txdbmaker package and is FORMALLY DEFUNCT in GenomicFeatures >= 1.61.1 --
# the stub left behind does not forward, it stops:
#
#   makeTxDbFromGFF() has moved from GenomicFeatures to the txdbmaker package,
#   and is formally defunct in GenomicFeatures >= 1.61.1.
#
# conda installs GenomicFeatures 1.62, so this fires on the first call, inside
# prepare_transcripts(). Repoint the calls at txdbmaker. Doing it in the source
# tree, next to the CXX_STD patch, keeps every modification to this package in
# one visible place rather than scattering shims into the R library.
echo "== repointing makeTxDbFrom* at txdbmaker (defunct in GenomicFeatures >= 1.61.1)"
BEFORE=$(grep -rlE 'makeTxDbFrom' "$SRC/Isosceles/R" 2>/dev/null | wc -l)
# strip any existing namespace prefix on those lines, then apply one
sed -i '/makeTxDbFrom/ s/\(GenomicFeatures\|txdbmaker\):://g' "$SRC/Isosceles/R"/*.R 2>/dev/null
sed -i 's/\bmakeTxDbFrom/txdbmaker::makeTxDbFrom/g' "$SRC/Isosceles/R"/*.R 2>/dev/null
# an importFrom for a defunct function fails at load time
sed -i '/importFrom(GenomicFeatures,makeTxDbFrom/d' "$SRC/Isosceles/NAMESPACE" 2>/dev/null
echo "   patched $BEFORE R file(s); calls now: $(grep -rhoE 'txdbmaker::makeTxDbFrom[A-Za-z]*' "$SRC/Isosceles/R" 2>/dev/null | sort -u | tr '\n' ' ')"

Rscript -e 'quit(status = !requireNamespace("txdbmaker", quietly=TRUE))' || {
  echo "txdbmaker is not installed. Add it first:" >&2
  echo "  mamba install -n bench-isosceles -c conda-forge -c bioconda bioconductor-txdbmaker" >&2
  exit 1
}

echo "== R CMD INSTALL (no dependency resolution; conda already supplied them)"
R CMD INSTALL --no-multiarch --with-keep.source "$SRC/Isosceles" || {
  echo
  echo "Still failing. Two things worth trying, in order:" >&2
  echo "  ISOSCELES_CXX_STD=CXX14 bash envs/install_isosceles.sh $REF" >&2
  echo "  mamba install -n bench-isosceles -c conda-forge r-rcpparmadillo=0.12" >&2
  echo "The source tree is kept at $SRC for inspection." >&2
  exit 1
}

Rscript -e 'cat("Isosceles", as.character(packageVersion("Isosceles")), "installed OK\n")' || exit 1
echo "== source tree: $SRC (safe to delete)"
