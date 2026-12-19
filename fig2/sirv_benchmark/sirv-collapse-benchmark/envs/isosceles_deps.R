#!/usr/bin/env Rscript
# The complete Isosceles dependency set, in ONE place.
#
# This file is both the checklist and the gate: setup_envs.sh uses it as the
# environment probe, and the installer re-runs it before calling install_github.
# Keeping one list means the probe cannot pass while the thing it is supposed to
# guarantee is absent -- which is exactly what happened when the probe only
# checked for `remotes`: remotes was present from an earlier attempt, the
# environment was declared [ok], and the ten packages Isosceles actually needs
# were never installed.
#
# Every name here must be satisfied by CONDA, not by R. install_github is then
# called with dependencies = FALSE so nothing is compiled -- igraph in
# particular cannot build from source without glpk and libxml2.
#
#   Rscript envs/isosceles_deps.R          # exit 0 if all present
#   Rscript envs/isosceles_deps.R --conda  # print the conda package names

DEPS <- c(
  # what install_github reported missing, verbatim
  "SingleCellExperiment", "BiocNeighbors", "GenomeInfoDb", "GenomicFeatures",
  "DEXSeq", "igraph", "scuttle", "scran", "ggbio", "biovizBase",
  # what the adapter itself calls
  "GenomicRanges", "GenomicAlignments", "Rsamtools", "rtracklayer",
  "SummarizedExperiment", "BSgenome", "Matrix", "dplyr",
  # makeTxDbFromGFF moved here; defunct in GenomicFeatures >= 1.61.1
  "txdbmaker",
  # the installer
  "remotes"
)

CONDA <- c(
  SingleCellExperiment = "bioconductor-singlecellexperiment",
  BiocNeighbors        = "bioconductor-biocneighbors",
  GenomeInfoDb         = "bioconductor-genomeinfodb",
  GenomicFeatures      = "bioconductor-genomicfeatures",
  DEXSeq               = "bioconductor-dexseq",
  igraph               = "r-igraph",
  scuttle              = "bioconductor-scuttle",
  scran                = "bioconductor-scran",
  ggbio                = "bioconductor-ggbio",
  biovizBase           = "bioconductor-biovizbase",
  GenomicRanges        = "bioconductor-genomicranges",
  GenomicAlignments    = "bioconductor-genomicalignments",
  Rsamtools            = "bioconductor-rsamtools",
  rtracklayer          = "bioconductor-rtracklayer",
  SummarizedExperiment = "bioconductor-summarizedexperiment",
  BSgenome             = "bioconductor-bsgenome",
  Matrix               = "r-matrix",
  dplyr                = "r-dplyr",
  txdbmaker            = "bioconductor-txdbmaker",
  remotes              = "r-remotes"
)

if ("--conda" %in% commandArgs(trailingOnly = TRUE)) {
  cat(paste(unname(CONDA), collapse = " "), "\n")
  quit(status = 0)
}

present <- vapply(DEPS, requireNamespace, logical(1), quietly = TRUE)
missing <- DEPS[!present]

if (length(missing)) {
  message("missing R packages: ", paste(missing, collapse = ", "))
  message("install them from conda (NOT from R -- igraph will not compile):")
  message("  mamba install -n bench-isosceles -c conda-forge -c bioconda ",
          paste(unname(CONDA[missing]), collapse = " "))
  quit(status = 1)
}
quit(status = 0)
