#!/usr/bin/env Rscript

# The live bambu adapter, with a serial BiocParallel backend for environments
# where worker sockets are unavailable. With one input BAM the adapter already
# requests one worker, so this changes execution mechanics, not the algorithm.

suppressPackageStartupMessages({
  library(BiocParallel)
  library(bambu)
  register(SerialParam(), default = TRUE)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("usage: run_bambu_serial.R BAM GTF FASTA OUTDIR")
bam <- normalizePath(args[[1]], mustWork = TRUE)
gtf <- normalizePath(args[[2]], mustWork = TRUE)
fa <- normalizePath(args[[3]], mustWork = TRUE)
out <- args[[4]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

ann <- prepareAnnotations(gtf)
genome <- Biostrings::readDNAStringSet(fa)
cat(sprintf("[bambu] annotation: %d transcripts\n", length(ann)))
se <- bambu(reads = bam, annotations = ann, genome = genome,
            ncore = 1, discovery = TRUE, quant = TRUE)
writeBambuOutput(se, path = out)
saveRDS(se, file.path(out, "bambu_se.rds"))
cat(sprintf("[bambu] %d transcripts written\n", nrow(se)))
