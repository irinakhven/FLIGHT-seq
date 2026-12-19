#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Partitioned Monocle 3 on the photoreceptor audit exports (pr_trajectory_audit.py).
#
#   Rscript pr_monocle3.R <pr_audit/<variant>>          every export in monocle_export/
#   Rscript pr_monocle3.R <pr_audit/<variant>> harmony_nn15
#
# The graph is learned on the supplied UMAP (uncorrected or sample-Harmony, from the export);
# there is no fallback to Monocle's own embedding, and the run records that the UMAP it used is
# the supplied one. One root per partition, from the eligible week-20 precursor cells; partitions
# without credible early cells stay unrooted and are counted. Paths go from each partition's own
# root to every leaf of that partition.
#
# Writes <variant>/monocle3/<run>/{path_cells.csv, path_nodes.csv, root_candidates.csv, run.json}
# and <variant>/monocle3/monocle_runs.csv (read back by pr_trajectory_audit.py audit).
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({library(Matrix); library(monocle3); library(igraph)})

# ================================ CONFIG ==================================
CFG <- list(
  use_partition      = c(TRUE, FALSE),     # TRUE = baseline
  minimal_branch_len = c(10, 15),          # 10 = baseline
  close_loop         = FALSE,
  prune_graph        = TRUE,
  root_sets          = c("both", "BD174a", "BD180c"),
  root_min_cells     = 20,     # a partition is rooted only with this many eligible cells ...
  root_min_share     = 0.05,   # ... and this share of all eligible cells
  n_candidates       = 5,      # candidate root nodes considered per partition (most eligible cells)
  root_tie_share     = 0.5,    # among candidates with >= this share of the top eligible count, take the
                               # node whose projected cells are youngest (median week), then most precursor
  seed               = 1
)
# ==========================================================================

say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = "")
args <- commandArgs(trailingOnly = TRUE)
base <- args[1]
only <- if (length(args) > 1) args[-1] else NULL
exp_root <- file.path(base, "monocle_export")
out_root <- file.path(base, "monocle3")
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

read_export <- function(d) {
  cells <- readLines(file.path(d, "cells.txt")); genes <- readLines(file.path(d, "genes.txt"))
  M <- as(Matrix::readMM(gzfile(file.path(d, "matrix.mtx.gz"))), "CsparseMatrix")
  dimnames(M) <- list(genes, cells)
  obs <- read.csv(file.path(d, "obs.csv"), stringsAsFactors = FALSE); rownames(obs) <- obs$cell
  pca <- as.matrix(read.csv(file.path(d, "pca.csv"), row.names = 1))[cells, ]
  um <- as.matrix(read.csv(file.path(d, "umap.csv"), row.names = 1))[cells, ]
  colnames(um) <- c("UMAP_1", "UMAP_2")
  info <- jsonlite::fromJSON(file.path(d, "export.json"))
  roots <- lapply(setNames(CFG$root_sets, CFG$root_sets),
                  function(r) readLines(file.path(d, paste0("root_cells_", r, ".txt"))))
  list(M = M, obs = obs[cells, ], pca = pca, umap = um, info = info, roots = roots)
}

fit_graph <- function(E, use_partition, minlen) {
  cds <- new_cell_data_set(E$M, cell_metadata = E$obs,
                           gene_metadata = data.frame(gene_short_name = rownames(E$M), row.names = rownames(E$M)))
  SingleCellExperiment::reducedDims(cds)[["PCA"]] <- E$pca
  SingleCellExperiment::reducedDims(cds)[["UMAP"]] <- E$umap
  set.seed(CFG$seed)
  cds <- cluster_cells(cds, reduction_method = "UMAP", random_seed = CFG$seed)
  cds <- learn_graph(cds, use_partition = use_partition, close_loop = CFG$close_loop,
                     learn_graph_control = list(prune_graph = CFG$prune_graph,
                                                minimal_branch_len = minlen))
  used <- SingleCellExperiment::reducedDims(cds)[["UMAP"]]
  same <- isTRUE(all.equal(unname(used), unname(E$umap), tolerance = 1e-8))
  if (!same) stop("Monocle 3 did not keep the supplied UMAP")
  say("    graph learned on the supplied ", E$info$embedding, " UMAP (nn", E$info$neighbors,
      "), use_partition=", use_partition, ", minimal_branch_len=", minlen)
  list(cds = cds, umap_check = same)
}

closest_vertex <- function(cds) {
  g <- principal_graph(cds)[["UMAP"]]
  cv <- as.matrix(cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex)[colnames(cds), 1]
  setNames(igraph::V(g)$name[as.numeric(cv)], colnames(cds))
}

order_one <- function(cds, E, rs) {
  g <- principal_graph(cds)[["UMAP"]]
  cv <- closest_vertex(cds)
  part <- as.character(partitions(cds, reduction_method = "UMAP"))
  names(part) <- colnames(cds)
  comp <- igraph::components(g)$membership                        # graph component of each node
  el <- intersect(E$roots[[rs]], colnames(cds))
  need <- max(CFG$root_min_cells, ceiling(CFG$root_min_share * length(el)))
  cand <- list(); roots <- c()
  for (cp in sort(unique(comp))) {
    nodes <- names(comp)[comp == cp]
    on <- cv %in% nodes
    ne <- table(factor(cv[el][cv[el] %in% nodes], levels = nodes))
    top <- head(sort(ne[ne > 0], decreasing = TRUE), CFG$n_candidates)
    for (nd in names(top)) {
      pc <- names(cv)[cv == nd]
      cand[[length(cand) + 1]] <- data.frame(
        root_set = rs, component = cp, node = nd, n_eligible = as.integer(top[[nd]]),
        n_projected = length(pc), median_week = median(E$obs[pc, "week"]),
        precursor_share = mean(E$obs[pc, "cell_type"] == "Photoreceptor_precursors"),
        top_sample = names(which.max(table(E$obs[pc, "sample"]))),
        chosen = FALSE, stringsAsFactors = FALSE)
    }
    if (length(top) && sum(ne) >= need) {
      cc <- do.call(rbind, cand[vapply(cand, function(x) x$component == cp, TRUE)])
      cc <- cc[cc$n_eligible >= CFG$root_tie_share * max(cc$n_eligible), ]
      cc <- cc[order(cc$median_week, -cc$precursor_share, -cc$n_eligible), ]
      roots <- c(roots, cc$node[1])
    }
  }
  cand <- do.call(rbind, cand)
  if (!length(roots)) return(NULL)
  cand$chosen <- cand$node %in% roots
  cds <- order_cells(cds, root_pr_nodes = roots)
  pt <- pseudotime(cds); pt[!is.finite(pt)] <- NA
  # paths: from the root of each rooted component to every leaf of that component
  rows <- list(); nrows <- list(); k <- 0
  for (r in roots) {
    cp <- comp[[r]]
    nodes <- names(comp)[comp == cp]
    sub <- igraph::induced_subgraph(g, nodes)
    leaves <- setdiff(igraph::V(sub)$name[igraph::degree(sub) == 1], r)
    for (lf in leaves) {
      path <- igraph::shortest_paths(sub, from = r, to = lf)$vpath[[1]]$name
      if (length(path) < 2) next
      k <- k + 1; pid <- sprintf("C%d_L%d", cp, k)
      on <- names(cv)[cv %in% path & is.finite(pt[names(cv)])]
      rows[[pid]] <- data.frame(path = pid, cell = on, pseudotime = pt[on], component = cp,
                                root_node = r, leaf_node = lf, stringsAsFactors = FALSE)
      nrows[[pid]] <- do.call(rbind, lapply(seq_along(path), function(i) {
        pc <- names(cv)[cv == path[i]]
        ct <- table(factor(E$obs[pc, "cell_type"],
                           levels = c("Photoreceptor_precursors", "Cone_photoreceptors", "Rod_photoreceptors")))
        data.frame(path = pid, order = i, node = path[i], n_cells = length(pc),
                   median_pt = if (length(pc)) median(pt[pc], na.rm = TRUE) else NA,
                   median_week = if (length(pc)) median(E$obs[pc, "week"]) else NA,
                   precursor = ct[[1]], cone = ct[[2]], rod = ct[[3]],
                   top_sample = if (length(pc)) names(which.max(table(E$obs[pc, "sample"]))) else NA,
                   stringsAsFactors = FALSE)
      }))
    }
  }
  zc <- names(pt)[which(pt == 0)]
  list(cells = do.call(rbind, rows), nodes = do.call(rbind, nrows), cand = cand, roots = roots,
       n_unrooted = sum(is.na(pt)), n_partitions = length(unique(part)),
       n_components = length(unique(comp)), rooted_components = unique(comp[roots]),
       zero = E$obs[zc, c("cell", "sample", "week", "cell_type")])
}

runs <- list()
prev <- file.path(out_root, "monocle_runs.csv")
for (ex in sort(list.dirs(exp_root, recursive = FALSE, full.names = FALSE))) {
  if (!is.null(only) && !(ex %in% only)) next
  say("== ", ex)
  E <- read_export(file.path(exp_root, ex))
  for (up in CFG$use_partition) for (ml in CFG$minimal_branch_len) {
    G <- tryCatch(fit_graph(E, up, ml), error = function(e) { say("    FAILED: ", conditionMessage(e)); NULL })
    if (is.null(G)) next
    for (rs in CFG$root_sets) {
      run <- sprintf("%s_part%s_len%d_root%s", ex, if (up) "T" else "F", ml, rs)
      R <- order_one(G$cds, E, rs)
      d <- file.path(out_root, run); dir.create(d, showWarnings = FALSE)
      if (is.null(R)) { say("    ", run, ": no credible root"); next }
      write.csv(R$cells, file.path(d, "path_cells.csv"), row.names = FALSE)
      write.csv(R$nodes, file.path(d, "path_nodes.csv"), row.names = FALSE)
      write.csv(R$cand, file.path(d, "root_candidates.csv"), row.names = FALSE)
      write.csv(R$zero, file.path(d, "zero_cells.csv"), row.names = FALSE)
      info <- list(run = run, embedding = E$info$embedding, neighbors = E$info$neighbors,
                   use_partition = up, minimal_branch_len = ml, root_set = rs,
                   umap_supplied_used = G$umap_check, n_partitions = R$n_partitions,
                   n_components = R$n_components, rooted_components = paste(R$rooted_components, collapse = ","),
                   root_nodes = paste(R$roots, collapse = ","), n_unrooted = R$n_unrooted,
                   n_cells = ncol(G$cds), n_paths = length(unique(R$cells$path)),
                   zero_cells = nrow(R$zero),
                   zero_weeks = paste(sort(unique(R$zero$week)), collapse = ","),
                   zero_samples = paste(sort(unique(R$zero$sample)), collapse = ","),
                   subset = "all", n_branchings = NA, n_dcs = NA)
      jsonlite::write_json(info, file.path(d, "run.json"), auto_unbox = TRUE, pretty = TRUE)
      runs[[run]] <- as.data.frame(info, stringsAsFactors = FALSE)
      say("    ", run, ": ", info$n_paths, " paths, roots ", info$root_nodes, ", unrooted ",
          info$n_unrooted, " of ", info$n_cells, ", zero-pseudotime weeks ", info$zero_weeks)
    }
  }
}
R <- do.call(rbind, runs)
if (file.exists(prev) && !is.null(only)) {
  old <- read.csv(prev, stringsAsFactors = FALSE); R <- rbind(old[!(old$run %in% R$run), names(R)], R)
}
write.csv(R, prev, row.names = FALSE)
say("-> ", prev)
