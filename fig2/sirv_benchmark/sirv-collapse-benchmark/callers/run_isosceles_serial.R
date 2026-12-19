#!/usr/bin/env Rscript

# SIRV form of the live Isosceles adapter. The min_read_count argument is
# explicit because Isosceles recommends 50 for spike-ins; passing 1 reproduces
# the restored adapter's current default for a sensitivity arm.

suppressPackageStartupMessages({
  library(BiocParallel)
  register(SerialParam(), default = TRUE)
  library(Isosceles)
  register(SerialParam(), default = TRUE)
  library(rtracklayer)
  register(SerialParam(), default = TRUE)
  library(SummarizedExperiment)
  register(SerialParam(), default = TRUE)
})

# Isosceles constructs MulticoreParam(ncpu) internally even when ncpu=1.
# Sandboxed benchmark workers cannot open BiocParallel's manager socket, so
# map that one-worker backend to SerialParam for this process. Computation and
# thresholds are unchanged; only the execution backend differs.
bp.ns <- asNamespace("BiocParallel")
unlockBinding("MulticoreParam", bp.ns)
assign("MulticoreParam", function(workers = 1, ...) SerialParam(), envir = bp.ns)
lockBinding("MulticoreParam", bp.ns)

args <- commandArgs(trailingOnly = TRUE)
options(error = function() {
  traceback(30)
  q(status = 1, save = "no")
})
if (length(args) != 5) {
  stop("usage: run_isosceles_serial.R BAM GTF FASTA OUTDIR MIN_READ_COUNT")
}
bam <- normalizePath(args[[1]], mustWork = TRUE)
gtf <- normalizePath(args[[2]], mustWork = TRUE)
fa <- normalizePath(args[[3]], mustWork = TRUE)
out <- args[[4]]
min.reads <- as.integer(args[[5]])
dir.create(out, recursive = TRUE, showWarnings = FALSE)

bam.files <- c(sample = bam)
register(SerialParam(), default = TRUE)
cat("[isosceles] parsing BAM\n"); flush.console()
parsed <- bam_to_read_structures(bam_files = bam.files, ncpu = 1)
register(SerialParam(), default = TRUE)
cat("[isosceles] preparing transcripts\n"); flush.console()
tx <- prepare_transcripts(
  gtf_file = gtf,
  genome_fasta_file = fa,
  bam_parsed = parsed,
  min_bam_splice_read_count = 2
)
register(SerialParam(), default = TRUE)
cat("[isosceles] building TCC\n"); flush.console()
tcc <- bam_to_tcc(
  bam_files = bam.files,
  transcript_data = tx,
  min_read_count = min.reads,
  ncpu = 1
)
register(SerialParam(), default = TRUE)
cat("[isosceles] estimating transcript counts\n"); flush.console()
se <- tcc_to_transcript(se_tcc = tcc, use_length_normalization = FALSE, ncpu = 1)

grl <- rowRanges(se)
gr <- unlist(grl, use.names = FALSE)
gr$transcript_id <- rep(names(grl), lengths(grl))
gid <- if ("gene_id" %in% colnames(rowData(se))) {
  rep(as.character(rowData(se)$gene_id), lengths(grl))
} else {
  gr$transcript_id
}
gr$gene_id <- gid
gr$type <- "exon"
mcols(gr) <- mcols(gr)[, c("type", "gene_id", "transcript_id")]
export(gr, file.path(out, "isosceles.gtf"), format = "gtf")
m <- assay(se, "counts")
cnt <- data.frame(id = rownames(se), count = as.numeric(m[, 1]))
write.table(cnt, file.path(out, "counts.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
saveRDS(se, file.path(out, "isosceles_se.rds"))
cat(sprintf("[isosceles] min_read_count=%d; %d transcripts\n", min.reads, nrow(se)))
