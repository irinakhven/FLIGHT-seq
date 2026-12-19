#!/usr/bin/env bash
# Build every reference file the benchmark uses from Lexogen's SIRV-Set 4 files.
# Lexogen's sequences and annotation are not redistributed here: download the
# SIRV-Set 4 (Iso Mix E0 / ERCC / long SIRVs) sequence + annotation files from
# https://www.lexogen.com/sirvs/download/ and point this script at them.
#
#   bash reference/prepare_reference.sh --gtf SIRV_SET4.gtf --fasta SIRV_SET4.fasta [--grch38 GRCh38.primary_assembly.genome.fa]
#
# Writes $REFDIR (default reference/build/):
#   set4_genome.fa                       SIRV + ERCC sequences, as shipped
#   set4_annotation.gtf                  SIRV + ERCC annotation, as shipped (176 transcripts)
#   set4_structural_truth.gtf            SIRV rows only: the truth set (84 models: 69 SIRV1-7 + 15 long SIRVs)
#   set4_annotation.pigeon.gtf           + gene_name / transcript_name (Pigeon; FlightCollapse reference arm)
#   set4_structural_annotation.gtf       truth with the same attributes (Bambu, IsoQuant, FLAIR, FLAMES, Isosceles)
#   set4_structural_annotation.isoquant.gtf  single-isoform loci get distinct gene ids (IsoQuant)
#   GRCh38_SIRV_Set4.fa                  GRCh38 + set4 genome; only with --grch38 (stage 01 human-read check)
# and checks each against reference/checksums.md5 (the files behind the published results).
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/../config.sh"

GTF="" FA="" GRCH38=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --gtf) GTF=$2; shift 2 ;;
    --fasta) FA=$2; shift 2 ;;
    --grch38) GRCH38=$2; shift 2 ;;
    *) die "usage: $0 --gtf LEXOGEN.gtf --fasta LEXOGEN.fasta [--grch38 GRCh38.fa]" ;;
  esac
done
[[ -s "$GTF" && -s "$FA" ]] || die "need --gtf and --fasta (Lexogen SIRV-Set 4 files)"
GTF=$(realpath -e -- "$GTF")
FA=$(realpath -e -- "$FA")
if [[ -n "$GRCH38" ]]; then GRCH38=$(realpath -e -- "$GRCH38"); fi
mkdir -p "$REFDIR"
cd "$REFDIR"

cp -f "$GTF" set4_annotation.gtf
cp -f "$FA" set4_genome.fa
grep '^SIRV' set4_annotation.gtf > set4_structural_truth.gtf
"$PYBIN" "$HERE/make_pigeon_compatible_gtf.py" set4_annotation.gtf set4_annotation.pigeon.gtf
"$PYBIN" "$HERE/make_pigeon_compatible_gtf.py" set4_structural_truth.gtf set4_structural_annotation.gtf
"$PYBIN" "$HERE/make_isoquant_compatible_gtf.py" --input set4_structural_annotation.gtf --output set4_structural_annotation.isoquant.gtf
"$SAMTOOLS" faidx set4_genome.fa 2>/dev/null || warn "samtools faidx failed (callers index the FASTA themselves)"
if [[ -n "$GRCH38" ]]; then
  [[ -s GRCh38_SIRV_Set4.fa ]] || cat "$GRCH38" set4_genome.fa > GRCh38_SIRV_Set4.fa
fi

say "transcripts: annotation $(grep -c $'\ttranscript\t' set4_annotation.gtf), truth $(grep -c $'\ttranscript\t' set4_structural_truth.gtf)"
if md5sum --quiet -c <(grep -v '^#' "$HERE/checksums.md5"); then
  say "all reference files match the published run ($REFDIR)"
else
  warn "some files differ from the published run (see above). A different Lexogen release
  changes the truth set; results will not be comparable to results/."
fi
