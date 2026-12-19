#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(BiocParallel)
  library(bambu)
  register(SerialParam(), default = TRUE)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: run_bambu_denovo.R BAM FASTA OUTDIR")
bam <- normalizePath(args[[1]], mustWork = TRUE)
fa <- normalizePath(args[[2]], mustWork = TRUE)
out <- args[[3]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
genome <- Biostrings::readDNAStringSet(fa)

# Annotation-free sensitivity arm. Bambu disables single-exon discovery by
# default; setting its documented threshold to zero keeps single-exon SIRVs in
# scope without supplying the truth annotation.
se <- bambu(
  reads = bam,
  annotations = NULL,
  genome = genome,
  ncore = 1,
  discovery = TRUE,
  quant = TRUE,
  opt.discovery = list(min.txScore.singleExon = 0)
)
writeBambuOutput(se, path = out)
saveRDS(se, file.path(out, "bambu_se.rds"))
cat(sprintf("[bambu de novo] %d transcripts written\n", nrow(se)))
