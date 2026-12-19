#!/usr/bin/env Rscript
# One FLAMES shard: discovery only, on a BAM that is already restricted to this
# shard's contigs.
#
#   Rscript lib/flames_shard.R <gtf> <genome.fa> <shard.bam> <outdir> [ncore] [min_sup_cnt]
#
# The call and every workaround in it come from chr1_bench/tools.d/flames.sh,
# which earned them:
#
#   * create_config() returns the PATH to a JSON file, not a parsed config.
#     find_isoform() wants the PARSED list. Passing the path gives
#         Error in config$pipeline_parameters : $ operator is invalid for
#         atomic vectors
#     because `$` on a length-one character vector is exactly that.
#   * create_config writes "threads": [1] and nothing downstream overrides it.
#     A FLAMES run that ignored its core count took 43.9 h on one core. The
#     JSON is edited directly rather than passed through create_config(...),
#     whose `...` override semantics differ between releases -- a silently
#     ignored argument being the bug we are fixing.
#   * barcode demultiplexing is switched off: FLAMES would demultiplex with a
#     16 bp BC / 12 bp UMI layout that is not BD Rhapsody's, so the work is
#     both wasted and wrong for these libraries.
#
# QUANTIFICATION IS OFF, DELIBERATELY. FLAMES's bulk pipeline is
# align -> find_isoform -> REALIGN to the assembled transcripts -> quantify.
# find_isoform alone produces no realignment, so quantify_transcript finds
# "Inputs: [] ... Counter()" and returns nothing. Models therefore carry
# n_reads -1, exactly as the previous sharded run's did. That is a real
# limitation of this arm and is recorded in the manifest, not papered over.
suppressPackageStartupMessages({library(FLAMES); library(jsonlite)})

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 4) stop("usage: flames_shard.R <gtf> <fa> <bam> <outdir> [ncore] [min_sup_cnt]")
gtf <- a[1]; fa <- a[2]; bam <- a[3]; out <- a[4]
ncore  <- if (length(a) >= 5) as.integer(a[5]) else 4L
minsup <- if (length(a) >= 6) as.integer(a[6]) else 3L

for (f in c(gtf, fa, bam)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(out, showWarnings = FALSE, recursive = TRUE)

if (!exists("find_isoform", where = asNamespace("FLAMES")))
  stop("this FLAMES does not export find_isoform. Installed: ",
       as.character(packageVersion("FLAMES")))

cfg_file <- create_config(out, type = "sc_3end", min_sup_cnt = minsup)
# Keep jsonlite's vector simplification: disabling it turns FLAMES' [value]
# settings into [[value]] when the configuration is written back out.
j <- jsonlite::fromJSON(cfg_file)
j$pipeline_parameters$threads <- ncore
j$pipeline_parameters$do_barcode_demultiplex <- FALSE
j$pipeline_parameters$do_gene_quantification <- FALSE
j$pipeline_parameters$do_transcript_quantification <- FALSE
jsonlite::write_json(j, cfg_file, auto_unbox = FALSE, pretty = TRUE)

# Braces are load-bearing: at top level R closes `x <- if (c) a` at the newline
# and then sees a stray `else`.
cfg <- if (exists("parse_json_config", where = asNamespace("FLAMES"))) {
  FLAMES:::parse_json_config(cfg_file)
} else {
  jsonlite::fromJSON(cfg_file)
}
if (!is.list(cfg) || is.null(cfg$pipeline_parameters))
  stop("parsed config has no pipeline_parameters; got a ", class(cfg)[1])

message(sprintf("[shard] gtf=%s fa=%s bam=%s threads=%d min_sup_cnt=%d",
                basename(gtf), basename(fa), basename(bam), ncore, minsup))
find_isoform(annotation = gtf, genome_fa = fa, genome_bam = bam,
             outdir = out, config = cfg)

# Say what landed, so a shard that "succeeded" with no annotation is visible
# here rather than as a short merged file three hours later.
got <- list.files(out, pattern = "\\.gff3$|\\.gtf$", full.names = TRUE)
if (!length(got)) stop("find_isoform wrote no annotation into ", out)
for (g in got) message(sprintf("[shard] %-40s %d bytes", basename(g), file.size(g)))
