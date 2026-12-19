#!/usr/bin/env bash
set -euo pipefail

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../../setup.sh"
dest=${1:-"$FLIGHTSEQ_DATA/fig5/resources"}
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
mkdir -p "$dest/hpo"

download() {
  curl --fail --location --silent --show-error --retry 3 --output "$2" "$1"
}

check_hash() {
  printf '%s  %s\n' "$1" "$2" | sha256sum --check --status
}

if [[ -n "${ARCHIVED_GMT:-}" ]]; then
  gzip -dc -- "$ARCHIVED_GMT" > "$work/study.gmt"
  check_hash 7a9623c1a053fe3bad894f5adf82d139735b36262b0e85cdfb8b8c020bd7779f "$work/study.gmt" || {
    printf 'The supplied GMT differs from the study input. Check DATA_SOURCES.md.\n' >&2
    exit 1
  }
  name=msigdb_7.5.1_go_reactome_kegg_ensembl.gmt.gz
  gzip -n -c "$work/study.gmt" > "$work/$name"
else
  download https://cran.r-project.org/src/contrib/Archive/msigdbr/msigdbr_7.5.1.tar.gz "$work/msigdbr.tar.gz"
  check_hash dc30487bdf3594425ae9faec1ca0d7d0cd7278f4f177689133f92880e74acaca "$work/msigdbr.tar.gz"
  tar -xOf "$work/msigdbr.tar.gz" msigdbr/R/sysdata.rda > "$work/msigdbr.rda"
  name=msigdb_7.5.1_cran_ensembl.gmt.gz
  LC_ALL=C Rscript --vanilla "$here/build_msigdb_ensembl.R" "$work/msigdbr.rda" "$work/$name"
  printf 'The CRAN Ensembl mapping differs from the study GMT. See DATA_SOURCES.md for the two inputs.\n'
fi

hpo=https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2026-09-01
download "$hpo/hp.obo" "$work/hp.obo"
download "$hpo/genes_to_phenotype.txt" "$work/genes_to_phenotype.txt"
download "$hpo/phenotype.hpoa" "$work/phenotype.hpoa"
check_hash 93dace952fcb3ec4728818857f6ba76bc2d5312f4d83266519b8694b8e798f22 "$work/hp.obo"
check_hash 507a17bff9c49e6329fbd88b1f91734fa7e9fdea5c06304044c0892eb6ab248c "$work/genes_to_phenotype.txt"
check_hash e89aa39c8f97bf5a52c5d160f9250a603681d630ade8ec2679d84ac5aece1f72 "$work/phenotype.hpoa"

mv -- "$work/$name" "$dest/$name"
for asset in hp.obo genes_to_phenotype.txt phenotype.hpoa; do
  gzip -n "$work/$asset"
  mv -- "$work/$asset.gz" "$dest/hpo/$asset.gz"
done
printf 'Prepared MSigDB 7.5.1 and HPO v2026-09-01 in %s\n' "$dest"
