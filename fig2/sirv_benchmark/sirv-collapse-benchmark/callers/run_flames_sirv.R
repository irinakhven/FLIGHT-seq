#!/usr/bin/env Rscript

# SIRV-specific derivative of chr1_bench/tools.d/flames.sh. Structural scoring
# needs only find_isoform(), so this uses the shared fair-gate BAM directly and
# avoids confounding the comparison with FLAMES's own remapping.

suppressPackageStartupMessages({
  library(FLAMES)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) {
  stop("usage: run_flames_sirv.R BAM GTF FASTA OUTDIR THREADS")
}
bam <- normalizePath(args[[1]], mustWork = TRUE)
gtf <- normalizePath(args[[2]], mustWork = TRUE)
fa <- normalizePath(args[[3]], mustWork = TRUE)
out <- args[[4]]
ncore <- as.integer(args[[5]])
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# FLAMES 1.8.0 ships a dedicated spike-in configuration. It differs materially
# from the generic sc_3end defaults (notably min support 10 and SIRV settings).
cfg.file <- create_config(out, type = "SIRV")
cfg <- if (exists("parse_json_config", where = asNamespace("FLAMES"))) {
  FLAMES:::parse_json_config(cfg.file)
} else {
  jsonlite::fromJSON(cfg.file)
}
cfg$pipeline_parameters$threads <- ncore
cfg$pipeline_parameters$do_barcode_demultiplex <- FALSE
cfg$pipeline_parameters$do_gene_quantification <- FALSE
cfg$pipeline_parameters$do_transcript_quantification <- FALSE

cat("FLAMES ", as.character(packageVersion("FLAMES")),
    "; config=SIRV; threads=", ncore, "; shared_bam=TRUE\n", sep = "")
find_isoform(annotation = gtf, genome_fa = fa, genome_bam = bam,
             outdir = out, config = cfg)
