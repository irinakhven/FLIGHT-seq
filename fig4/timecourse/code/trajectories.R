#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Slingshot and Monocle3 on the retinal-organoid units exported from scanpy.
#
#   Rscript trajectories.R /path/to/r_export
#   Rscript R/trajectories.R <export_dir> --units Photoreceptor_lineage
#   Rscript R/trajectories.R <export_dir> --methods slingshot
#   Rscript R/trajectories.R <export_dir> --self-test
#
# Both tools are handed the embedding scanpy already built — the same HVGs, the
# same PCA, the same UMAP, the same leiden clusters — so what differs in the
# result is the trajectory method and not the preprocessing.
#
# Per unit it writes, into <export_dir>/<unit>/results/:
#
#   <tool>_pseudotime.csv          per cell, per lineage, plus weights
#   <tool>_lineages.csv            which clusters each lineage passes through
#   <tool>_agreement.csv           pseudotime vs recorded week, per lineage
#   <tool>_degs_<lineage>.csv      every gene ranked along that lineage
#   <tool>_umap.png                the embedding, coloured by pseudotime and week
#   <tool>_pseudotime_vs_week.png  the ordering question, as in the python side
#   <tool>_heatmap_<lineage>.png   top genes, cells ordered by pseudotime
#   summary.csv                    one row per (tool, lineage)
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({library(Matrix); library(stats); library(grDevices)})

# ================================ CONFIG ==================================

CFG <- list(
  ## which methods
  methods        = c("slingshot", "monocle3"),

  ## slingshot
  reduced_dim    = "PCA",   # space the pseudotime is fitted in
  curve_dim      = "UMAP",  # second fit, used only to draw curves on the UMAP
  n_pcs          = 20,
  approx_points  = 150,     # slingshot curve resolution; FALSE for exact

  ## monocle3
  monocle_use_our_embedding = TRUE,   # inject our PCA/UMAP instead of its own
  monocle_use_partition     = FALSE,  # one graph over the whole unit
  monocle_graph_test        = TRUE,   # Moran's I, reported alongside our stat
  cores                     = 2,

  ## lineage membership and differential expression
  weight_cutoff     = 0.5,  # slingshot curve weight for "this cell is on it"
  min_lineage_cells = 200,
  top_genes         = 50,   # genes per trajectory in the heatmap
  n_bins            = 100,  # pseudotime bins for the change statistic
  min_expressed     = 0.02, # a gene must be non-zero in this share of cells

  ## Slingshot builds one lineage per leaf of the MST over the clusters, so
  ## the cluster count sets the branch count: 14-18 leiden clusters give 6-7
  ## heavily overlapping lineages. Set this to re-cluster the PCs with k-means
  ## into a smaller number before fitting; NULL keeps the exported clusters.
  recluster_k     = NULL,

  ## from scratch: R redoes the dimensionality reduction and the clusters
  ## instead of using the coordinates scanpy produced
  from_scratch    = FALSE,
  fs_hvg          = 2000,
  fs_pcs          = 30,
  fs_clusters     = 15,    # k-means on the PCs; Slingshot needs cluster labels
  fs_umap_neighbors = 15,
  fs_umap_min_dist  = 0.30,
  fs_harmony        = FALSE,   # --harmony: correct the R-computed PCs
  harmony_key       = "batch",

  ## heatmap
  smooth_cells      = 51,   # moving average across cells, in pseudotime order
  max_heatmap_cells = 1600, # columns actually drawn
  z_cap             = 2.5,

  seed = 1
)

## the week palette from the python side, so figures match across languages
## matplotlib CSS4 hex values, not R colour names — R's palette has no "teal"
WEEK_COLS <- c(navy = "#000080", steelblue = "#4682B4", teal = "#008080",
               mediumseagreen = "#3CB371", olivedrab = "#6B8E23",
               darkkhaki = "#BDB76B", gold = "#FFD700", darkorange = "#FF8C00",
               crimson = "#DC143C")
SERIES_COLS <- c("#008080", "#DC143C", "#FFD700", "#000080", "#FF8C00", "#BA55D3",
                 "#6B8E23", "#4682B4", "#2E8B57", "#B22222", "#6A5ACD",
                 "#D2691E", "#C71585", "#008B8B")
## batch gets its own hues so it never reads as a cell type
BATCH_COLS <- c("#4A3AA7", "#1BAF7A", "#EB6834", "#9AA3AF", "#E87BA4", "#008300",
                "#EDA100", "#2A78D6", "#B22222", "#00CED1", "#8B4513", "#7B68EE")
PT_COLS <- colorRampPalette(c("#cde2fb", "#86b6ef", "#3987e5", "#0d366b"))(64)
EXPR_COLS <- colorRampPalette(c("#2a78d6", "#8fb8e8", "#f0efec",
                                "#eb9a97", "#e34948"))(101)

# ==========================================================================

say <- function(...) cat(..., "\n", sep = "")

## requireNamespace(quietly = TRUE) returns FALSE both when a package is absent
## and when it is present but fails to load, which turns a broken install into a
## misleading "not installed". Separate the two and show the real error.
need_pkg <- function(p) {
  installed <- tryCatch({ find.package(p); TRUE }, error = function(e) FALSE)
  if (!installed)
    stop(p, " is not installed. conda install -n rtraj -c conda-forge -c bioconda ",
         if (p == "monocle3") "r-monocle3" else paste0("bioconductor-", tolower(p)),
         call. = FALSE)
  err <- tryCatch({ loadNamespace(p); NULL }, error = function(e) conditionMessage(e))
  if (!is.null(err))
    stop(p, " is installed at ", find.package(p), " but will not load:\n      ",
         gsub("\n", "\n      ", err),
         "\n      run  Rscript -e 'library(", p, ")'  to see it in full",
         call. = FALSE)
  invisible(TRUE)
}
hdr <- function(x) say("\n", strrep("=", 74), "\n", x, "\n", strrep("=", 74))

## ------------------------------------------------------------------ input

read_unit <- function(dir) {
  info <- tryCatch(jsonlite_read(file.path(dir, "unit.json")), error = function(e) NULL)
  obs  <- read.csv(file.path(dir, "obs.csv"), stringsAsFactors = FALSE)
  genes <- readLines(file.path(dir, "genes.txt"))
  cells <- readLines(file.path(dir, "cells.txt"))
  mat <- Matrix::readMM(gzfile(file.path(dir, "matrix.mtx.gz")))
  mat <- as(mat, "CsparseMatrix")
  dimnames(mat) <- list(genes, cells)
  counts <- NULL
  cpath <- file.path(dir, "counts.mtx.gz")
  if (CFG$from_scratch && file.exists(cpath)) {
    cg <- readLines(file.path(dir, "counts_genes.txt"))
    counts <- as(Matrix::readMM(gzfile(cpath)), "CsparseMatrix")
    dimnames(counts) <- list(cg, cells)
  }
  pca <- as.matrix(read.csv(file.path(dir, "pca.csv"), row.names = 1))
  umap <- as.matrix(read.csv(file.path(dir, "umap.csv"), row.names = 1))
  stopifnot(identical(rownames(pca), cells), identical(rownames(umap), cells),
            identical(obs$cell, cells))
  obs$leiden <- as.character(obs$leiden)
  list(dir = dir, unit = basename(dir), mat = mat, counts = counts, obs = obs,
       pca = pca[, seq_len(min(CFG$n_pcs, ncol(pca))), drop = FALSE],
       umap = umap, info = info,
       root_cluster = if (!is.null(info$root_cluster)) as.character(info$root_cluster)
                      else names(sort(table(obs$leiden[obs$week == min(obs$week, na.rm = TRUE)]),
                                      decreasing = TRUE))[1])
}

## a two-line JSON reader, so the script needs no extra package
jsonlite_read <- function(path) {
  if (requireNamespace("jsonlite", quietly = TRUE)) return(jsonlite::fromJSON(path))
  txt <- paste(readLines(path, warn = FALSE), collapse = " ")
  grab <- function(key) {
    m <- regmatches(txt, regexpr(paste0('"', key, '"\\s*:\\s*"?[^",}]+'), txt))
    if (!length(m)) return(NULL)
    sub(paste0('"', key, '"\\s*:\\s*"?'), "", m)
  }
  list(root_cluster = grab("root_cluster"), root_week = as.numeric(grab("root_week")),
       n_cells = as.numeric(grab("n_cells")))
}

## ------------------------------------------------------- from scratch

## Redo the reduction in R. With counts.mtx.gz present this starts from raw
## counts and does its own normalisation too, so nothing about the embedding
## comes from scanpy; without it, it starts from the exported log-normalised
## values, which is independent of scanpy's PCA/UMAP/clusters but still inside
## the gene set and normalisation scanpy chose. The result says which.
recompute_embedding <- function(U) {
  from_counts <- !is.null(U$counts)
  X <- if (from_counts) U$counts else U$mat
  if (from_counts) {
    cs <- Matrix::colSums(X); cs[cs == 0] <- 1
    X <- Matrix::t(Matrix::t(X) / cs * 1e4)
    X@x <- log1p(X@x)
  }
  mu <- Matrix::rowMeans(X)
  v  <- Matrix::rowMeans(X^2) - mu^2
  hv <- head(order(-v), min(CFG$fs_hvg, nrow(X)))
  Y <- t(as.matrix(X[hv, , drop = FALSE]))          # cells x genes
  Y <- scale(Y); Y[!is.finite(Y)] <- 0

  npc <- min(CFG$fs_pcs, ncol(Y) - 1, nrow(Y) - 1)
  pcs <- if (requireNamespace("irlba", quietly = TRUE))
    irlba::prcomp_irlba(Y, n = npc, center = FALSE, scale. = FALSE)$x
  else stats::prcomp(Y, center = FALSE, scale. = FALSE)$x[, seq_len(npc), drop = FALSE]
  rownames(pcs) <- rownames(Y)
  colnames(pcs) <- paste0("PC", seq_len(ncol(pcs)))

  if (CFG$fs_harmony) {
    k <- CFG$harmony_key
    if (!k %in% names(U$obs) || length(unique(U$obs[[k]])) < 2) {
      say("    Harmony skipped: '", k, "' missing or has one level")
    } else if (!requireNamespace("harmony", quietly = TRUE)) {
      say("    Harmony skipped: the R package is not installed ",
          "(conda install -n rtraj -c conda-forge r-harmony)")
    } else {
      pcs <- tryCatch({
        m <- if ("RunHarmony" %in% getNamespaceExports("harmony"))
          harmony::RunHarmony(pcs, meta_data = U$obs, vars_use = k, verbose = FALSE)
        else harmony::HarmonyMatrix(pcs, meta_data = U$obs, vars_use = k,
                                    do_pca = FALSE, verbose = FALSE)
        rownames(m) <- rownames(pcs); m
      }, error = function(e) { say("    Harmony failed: ", conditionMessage(e)); pcs })
      say("    Harmony on '", k, "' (", length(unique(U$obs[[k]])), " levels)")
    }
  }

  um <- if (requireNamespace("uwot", quietly = TRUE)) {
    m <- uwot::umap(pcs, n_neighbors = CFG$fs_umap_neighbors,
                    min_dist = CFG$fs_umap_min_dist, verbose = FALSE)
    rownames(m) <- rownames(pcs); colnames(m) <- c("UMAP1", "UMAP2"); m
  } else {
    say("    uwot not installed - keeping the exported UMAP for the figures only")
    U$umap
  }
  ## Slingshot needs cluster labels; k-means on the PCs is the choice the
  ## Slingshot vignette itself makes, and it needs no extra package
  set.seed(CFG$seed)
  km <- stats::kmeans(pcs, centers = min(CFG$fs_clusters, nrow(pcs) - 1),
                      nstart = 10, iter.max = 50)
  cl <- as.character(km$cluster)
  w0 <- min(U$obs$week, na.rm = TRUE)
  share <- tapply(U$obs$week == w0, cl, mean)
  root <- names(which.max(share))

  say("    from scratch on ", if (from_counts) "raw counts" else
      "the exported log-normalised values", ": ", length(hv), " HVGs -> ",
      ncol(pcs), " PCs, ", length(unique(cl)), " k-means clusters, root = ", root)
  U$pca <- pcs; U$umap <- um; U$obs$leiden <- cl; U$root_cluster <- root
  U$embedding <- paste0(if (from_counts) "R, from raw counts" else
    "R, from the exported log-normalised values",
    if (CFG$fs_harmony) paste0(", Harmony on ", CFG$harmony_key) else "")
  U
}

## ------------------------------------------------------------- slingshot

run_slingshot <- function(U) {
  need_pkg("slingshot")
  rd <- if (CFG$reduced_dim == "UMAP") U$umap else U$pca
  say("    fitting on ", CFG$reduced_dim, " (", ncol(rd), " dims), start cluster ",
      U$root_cluster)
  sds <- slingshot::slingshot(rd, clusterLabels = U$obs$leiden,
                              start.clus = U$root_cluster,
                              approx_points = CFG$approx_points)
  pt <- slingshot::slingPseudotime(sds)
  wt <- slingshot::slingCurveWeights(sds)
  lin <- slingshot::slingLineages(sds)
  if (is.null(dim(pt))) { pt <- matrix(pt, ncol = 1); wt <- matrix(1, nrow(pt), 1) }
  colnames(pt) <- colnames(wt) <- names(lin) <- paste0("L", seq_len(ncol(pt)))

  ## a second fit purely so the curves can be drawn on the UMAP
  curves <- NULL
  if (!is.null(CFG$curve_dim) && CFG$curve_dim == "UMAP") {
    curves <- tryCatch({
      s2 <- slingshot::slingshot(U$umap, clusterLabels = U$obs$leiden,
                                 start.clus = U$root_cluster,
                                 approx_points = CFG$approx_points)
      lapply(slingshot::slingCurves(s2), function(cv) cv$s[cv$ord, , drop = FALSE])
    }, error = function(e) { say("    curve fit on UMAP failed: ", conditionMessage(e)); NULL })
  }
  list(tool = "slingshot", pt = pt, wt = wt, lineages = lin, curves = curves)
}

## --------------------------------------------------------------- monocle3

monocle_root_node <- function(cds, cells) {
  cv <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  cv <- as.matrix(cv[colnames(cds), ])
  g <- monocle3::principal_graph(cds)[["UMAP"]]
  igraph::V(g)$name[as.numeric(names(which.max(table(cv[cells, ]))))]
}

run_monocle3 <- function(U) {
  need_pkg("monocle3")
  M <- if (!is.null(U$counts)) U$counts else U$mat
  gm <- data.frame(gene_short_name = rownames(M), row.names = rownames(M))
  cm <- U$obs; rownames(cm) <- cm$cell
  cds <- monocle3::new_cell_data_set(M, cell_metadata = cm, gene_metadata = gm)
  ## the matrix is already log1p-normalised, so monocle must not normalise again
  ## from raw counts monocle3 should do its own normalisation; from the
  ## exported values it must not normalise again
  norm <- if (!is.null(U$counts)) "log" else "none"
  cds <- monocle3::preprocess_cds(cds, num_dim = CFG$n_pcs, norm_method = norm)
  ## Handing monocle3 our own UMAP makes the two tools comparable, but some
  ## monocle3 versions want the UMAP model it built itself (cluster_cells reads
  ## reduce_dim_aux). So try the injected embedding as one block, and fall back
  ## to monocle3's own pipeline if any step of it objects.
  own_embedding <- function(cds) {
    cds <- monocle3::reduce_dimension(cds, reduction_method = "UMAP")
    cds <- monocle3::cluster_cells(cds, reduction_method = "UMAP")
    monocle3::learn_graph(cds, use_partition = CFG$monocle_use_partition)
  }
  embedding <- "monocle3's own UMAP"
  if (CFG$monocle_use_our_embedding && !CFG$from_scratch) {
    cds2 <- tryCatch({
      c2 <- cds
      SingleCellExperiment::reducedDims(c2)[["PCA"]] <- U$pca
      SingleCellExperiment::reducedDims(c2)[["UMAP"]] <- U$umap
      c2 <- monocle3::cluster_cells(c2, reduction_method = "UMAP")
      monocle3::learn_graph(c2, use_partition = CFG$monocle_use_partition)
    }, error = function(e) {
      say("    our embedding was refused (", conditionMessage(e),
          "); falling back to monocle3's own UMAP")
      NULL
    })
    if (!is.null(cds2)) { cds <- cds2; embedding <- "our PCA and UMAP" }
    else cds <- own_embedding(cds)
  } else {
    cds <- own_embedding(cds)
  }
  say("    graph built on ", embedding)

  root_cells <- U$obs$cell[U$obs$leiden == U$root_cluster]
  root <- monocle_root_node(cds, root_cells)
  say("    principal graph rooted at node ", paste(root, collapse = ","))
  cds <- monocle3::order_cells(cds, root_pr_nodes = root)
  ptv <- monocle3::pseudotime(cds)
  ptv[!is.finite(ptv)] <- NA

  ## branches: the path from the root node to every leaf of the principal graph,
  ## with each cell assigned to the branch its nearest vertex sits on
  g <- monocle3::principal_graph(cds)[["UMAP"]]
  cv <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  cv <- as.matrix(cv[colnames(cds), ])
  vnames <- igraph::V(g)$name
  cell_vertex <- vnames[as.numeric(cv[, 1])]
  leaves <- vnames[igraph::degree(g) == 1]
  leaves <- setdiff(leaves, root)
  paths <- lapply(leaves, function(lf)
    tryCatch(igraph::shortest_paths(g, from = root[1], to = lf)$vpath[[1]]$name,
             error = function(e) character(0)))
  keep <- vapply(paths, length, 1L) > 1
  paths <- paths[keep]; leaves <- leaves[keep]
  if (!length(paths)) paths <- list(vnames)
  pt <- matrix(NA_real_, nrow(U$obs), length(paths),
               dimnames = list(U$obs$cell, paste0("L", seq_along(paths))))
  wt <- matrix(0, nrow(U$obs), length(paths), dimnames = dimnames(pt))
  for (i in seq_along(paths)) {
    on <- cell_vertex %in% paths[[i]]
    pt[on, i] <- ptv[on]; wt[on, i] <- 1
  }
  lin <- lapply(seq_along(paths), function(i) {
    on <- cell_vertex %in% paths[[i]]
    names(sort(table(U$obs$leiden[on]), decreasing = TRUE))
  })
  names(lin) <- colnames(pt)

  moran <- NULL
  if (CFG$monocle_graph_test) {
    moran <- tryCatch({
      r <- monocle3::graph_test(cds, neighbor_graph = "principal_graph",
                                cores = CFG$cores)
      data.frame(gene = rownames(r), morans_I = r$morans_I, q_value = r$q_value,
                 stringsAsFactors = FALSE)
    }, error = function(e) { say("    graph_test failed: ", conditionMessage(e)); NULL })
  }
  list(tool = "monocle3", pt = pt, wt = wt, lineages = lin, curves = NULL,
       moran = moran, cds_pt = ptv, embedding = embedding)
}

## ------------------------------------------------- change along a lineage

lineage_cells <- function(res, i, obs) {
  on <- is.finite(res$pt[, i]) & res$wt[, i] >= CFG$weight_cutoff
  which(on)
}

## An F-like statistic: split the lineage into equal-sized pseudotime bins and
## compare the variance between bin means with the variance inside bins. It
## needs no distributional assumption, works on the log-normalised values we
## have, and costs two sparse products.
lineage_degs <- function(mat, idx, pt) {
  o <- idx[order(pt[idx])]
  n <- length(o)
  B <- max(5, min(CFG$n_bins, floor(n / 20)))
  bin <- cut(seq_len(n), breaks = B, labels = FALSE)
  X <- mat[, o, drop = FALSE]                     # genes x cells
  keep <- Matrix::rowSums(X > 0) >= CFG$min_expressed * n
  X <- X[keep, , drop = FALSE]
  Ind <- Matrix::sparse.model.matrix(~ 0 + factor(bin))
  nb <- Matrix::colSums(Ind)
  S <- as.matrix(X %*% Ind)                       # genes x bins, sums
  M <- sweep(S, 2, nb, "/")                       # bin means
  gm <- Matrix::rowSums(X) / n
  ss_between <- rowSums(sweep(M, 1, gm, "-")^2 * rep(nb, each = nrow(M)))
  ss_total <- Matrix::rowSums(X^2) - n * gm^2
  ss_within <- pmax(ss_total - ss_between, 1e-12)
  Fstat <- (ss_between / (B - 1)) / (ss_within / (n - B))
  rho <- suppressWarnings(apply(M, 1, function(v)
    cor(v, seq_len(B), method = "spearman")))
  peak <- apply(M, 1, which.max) / B
  data.frame(gene = rownames(X), F = as.numeric(Fstat),
             var_explained = as.numeric(ss_between / (ss_between + ss_within)),
             rho_pseudotime = as.numeric(rho), peak = as.numeric(peak),
             mean_expr = as.numeric(gm), stringsAsFactors = FALSE)[
               order(-Fstat), ]
}

## ------------------------------------------------------------- plotting

week_palette <- function(weeks) {
  u <- sort(unique(weeks[is.finite(weeks)]))
  setNames(unname(WEEK_COLS)[seq_along(u)], as.character(u))
}
cat_palette <- function(x, cols = SERIES_COLS) {
  u <- sort(unique(x))
  setNames(cols[(seq_along(u) - 1) %% length(cols) + 1], u)
}
open_png <- function(path, w, h) png(path, width = w, height = h, res = 150,
                                     type = "cairo")

plot_umap <- function(U, res, path) {
  L <- ncol(res$pt)
  has_batch <- !is.null(U$obs$batch) && length(unique(U$obs$batch)) > 1
  npanel <- L + 2 + as.integer(has_batch)
  open_png(path, 480 * npanel, 470)
  on.exit(dev.off())
  par(mfrow = c(1, npanel), mar = c(3.4, 3.4, 3, 1), mgp = c(2.1, .6, 0),
      bty = "n", cex.main = 1.05)
  wp <- week_palette(U$obs$week)
  ord <- sample(nrow(U$umap))
  plot(U$umap[ord, ], col = wp[as.character(U$obs$week[ord])], pch = 16, cex = .35,
       xlab = "UMAP1", ylab = "UMAP2", main = paste0(U$unit, " - recorded week"))
  legend("topright", legend = paste0("w", names(wp)), col = wp, pch = 16,
         bty = "n", cex = .7, ncol = 2)
  cp <- cat_palette(U$obs$cell_type)
  plot(U$umap[ord, ], col = cp[U$obs$cell_type[ord]], pch = 16, cex = .35,
       xlab = "UMAP1", ylab = "UMAP2", main = "annotated cell type")
  legend("topright", legend = names(cp), col = cp, pch = 16, bty = "n", cex = .62)
  if (has_batch) {
    bp <- cat_palette(U$obs$batch, BATCH_COLS)
    plot(U$umap[ord, ], col = bp[U$obs$batch[ord]], pch = 16, cex = .35,
         xlab = "UMAP1", ylab = "UMAP2", main = "organoid batch")
    legend("topright", legend = names(bp), col = bp, pch = 16, bty = "n", cex = .62)
  }
  for (i in seq_len(L)) {
    v <- res$pt[, i]
    q <- if (all(!is.finite(v))) rep(NA, length(v)) else
      as.integer(cut(rank(v, na.last = "keep") / sum(is.finite(v)),
                     breaks = length(PT_COLS)))
    plot(U$umap, col = ifelse(is.na(q), "#e0e4e9", PT_COLS[q]), pch = 16, cex = .35,
         xlab = "UMAP1", ylab = "UMAP2",
         main = paste0(res$tool, " pseudotime - ", colnames(res$pt)[i], "  (light = early)"))
    if (!is.null(res$curves) && length(res$curves) >= i)
      lines(res$curves[[i]], lwd = 2.4, col = "black")
  }
}

plot_pt_vs_week <- function(U, res, path) {
  L <- ncol(res$pt)
  open_png(path, 380 * L + 60, 400)
  on.exit(dev.off())
  par(mfrow = c(1, L), mar = c(3.6, 3.6, 3, 1), mgp = c(2.2, .6, 0), bty = "n")
  wp <- week_palette(U$obs$week)
  for (i in seq_len(L)) {
    idx <- lineage_cells(res, i, U$obs)
    if (!length(idx)) { plot.new(); next }
    w <- U$obs$week[idx]; v <- rank(res$pt[idx, i]) / length(idx)
    bx <- split(v, factor(w, levels = names(wp)))
    keep <- vapply(bx, length, 1L) > 0
    bx <- bx[keep]
    if (!length(bx)) { plot.new(); next }
    boxplot(bx, col = unname(wp)[keep], border = "grey30", outline = FALSE,
            names = paste0("w", names(wp)[keep]),
            xlab = "recorded week", ylab = "pseudotime (rank)", las = 2,
            main = sprintf("%s %s   rho=%.2f", res$tool, colnames(res$pt)[i],
                           suppressWarnings(cor(v, w, method = "spearman",
                                                use = "complete.obs"))))
  }
}

## rolling mean across columns, cells already in pseudotime order
smooth_cols <- function(M, k) {
  if (k < 3 || ncol(M) < k) return(M)
  cs <- t(apply(cbind(0, M), 1, cumsum))
  n <- ncol(M); half <- floor(k / 2)
  lo <- pmax(1, seq_len(n) - half); hi <- pmin(n, seq_len(n) + half)
  (cs[, hi + 1, drop = FALSE] - cs[, lo, drop = FALSE]) /
    rep(hi - lo + 1, each = nrow(M))
}

plot_heatmap <- function(U, res, i, degs, path) {
  idx <- lineage_cells(res, i, U$obs)
  o <- idx[order(res$pt[idx, i])]
  genes <- head(degs$gene, CFG$top_genes)
  M <- as.matrix(U$mat[genes, o, drop = FALSE])
  M <- smooth_cols(M, CFG$smooth_cells)
  Z <- t(scale(t(M)))
  Z[!is.finite(Z)] <- 0
  Z <- pmax(pmin(Z, CFG$z_cap), -CFG$z_cap)
  ## order genes by where along the trajectory they peak — the cascade
  Z <- Z[order(apply(Z, 1, which.max)), , drop = FALSE]
  if (ncol(Z) > CFG$max_heatmap_cells) {
    sel <- round(seq(1, ncol(Z), length.out = CFG$max_heatmap_cells))
    Z <- Z[, sel, drop = FALSE]; o <- o[sel]
  }
  wp <- week_palette(U$obs$week); cp <- cat_palette(U$obs$cell_type)
  has_batch <- !is.null(U$obs$batch) && length(unique(U$obs$batch)) > 1
  bp <- if (has_batch) cat_palette(U$obs$batch, BATCH_COLS) else NULL

  open_png(path, 1500, 275 + 17 * nrow(Z))
  on.exit(dev.off())
  layout(matrix(seq_len(if (has_batch) 4 else 3), ncol = 1),
         heights = if (has_batch) c(1.15, .6, .6, 8) else c(1.15, .6, 8))
  par(mar = c(0.2, 11, 2.6, 8), xaxs = "i")
  image(seq_len(ncol(Z)), 1, matrix(match(U$obs$week[o], names(wp)), ncol = 1),
        col = wp, axes = FALSE, xlab = "", ylab = "")
  mtext("week", side = 2, las = 1, line = .6, cex = .62, adj = 1)
  title(sprintf("%s - %s, lineage %s: top %d genes changing along pseudotime",
                U$unit, res$tool, colnames(res$pt)[i], nrow(Z)),
        cex.main = 1.05, adj = 0)
  par(mar = c(0.2, 11, 0.2, 8))
  image(seq_len(ncol(Z)), 1, matrix(match(U$obs$cell_type[o], names(cp)), ncol = 1),
        col = cp, axes = FALSE, xlab = "", ylab = "")
  mtext("cell type", side = 2, las = 1, line = .6, cex = .62, adj = 1)
  if (has_batch) {
    par(mar = c(0.2, 11, 0.2, 8))
    image(seq_len(ncol(Z)), 1, matrix(match(U$obs$batch[o], names(bp)), ncol = 1),
          col = bp, axes = FALSE, xlab = "", ylab = "")
    mtext("organoid batch", side = 2, las = 1, line = .6, cex = .62, adj = 1)
  }
  par(mar = c(3.2, 11, 0.2, 8))
  image(seq_len(ncol(Z)), seq_len(nrow(Z)), t(Z), col = EXPR_COLS,
        zlim = c(-CFG$z_cap, CFG$z_cap), axes = FALSE, xlab = "", ylab = "")
  axis(2, at = seq_len(nrow(Z)), labels = rownames(Z), las = 2, cex.axis = .52,
       tick = FALSE, line = -.6, col.axis = "black")
  mtext("cells ordered by pseudotime  ->", side = 1, line = 1.4, cex = .78)
  ## legends in the right margin
  par(xpd = NA)
  legend(par("usr")[2] + diff(par("usr")[1:2]) * .012, nrow(Z),
         legend = paste0("w", names(wp)), fill = wp, border = NA, bty = "n",
         cex = .62, title = "week")
  legend(par("usr")[2] + diff(par("usr")[1:2]) * .012, nrow(Z) * .62,
         legend = names(cp), fill = cp, border = NA, bty = "n", cex = .58,
         title = "cell type")
  if (has_batch)
    legend(par("usr")[2] + diff(par("usr")[1:2]) * .012, nrow(Z) * .32,
           legend = names(bp), fill = bp, border = NA, bty = "n", cex = .58,
           title = "organoid batch")
  par(xpd = FALSE)
}

## ------------------------------------------------------------ per unit

recluster <- function(U, k) {
  set.seed(CFG$seed)
  km <- stats::kmeans(U$pca, centers = min(k, nrow(U$pca) - 1),
                      nstart = 10, iter.max = 50)
  U$obs$leiden <- as.character(km$cluster)
  w0 <- min(U$obs$week, na.rm = TRUE)
  U$root_cluster <- names(which.max(tapply(U$obs$week == w0, U$obs$leiden, mean)))
  say("    re-clustered into ", length(unique(U$obs$leiden)),
      " k-means clusters, root = ", U$root_cluster)
  U
}


analyse_unit <- function(dir, methods) {
  U <- read_unit(dir)
  U$embedding <- "scanpy's PCA, UMAP and leiden clusters"
  if (CFG$from_scratch) U <- recompute_embedding(U)
  if (!is.null(CFG$recluster_k)) {
    U <- recluster(U, CFG$recluster_k)
    U$embedding <- paste0(U$embedding, ", re-clustered into ",
                          CFG$recluster_k, " k-means clusters")
  }
  suffix <- paste0(if (CFG$from_scratch) "_fromscratch" else "",
                   if (!is.null(CFG$recluster_k)) paste0("_k", CFG$recluster_k) else "",
                   if (isTRUE(CFG$fs_harmony)) "_harmony" else "")
  out <- file.path(dir, paste0("results", suffix))
  dir.create(out, showWarnings = FALSE)
  say("  embedding: ", U$embedding)
  say("  ", U$unit, ": ", nrow(U$obs), " cells x ", nrow(U$mat), " genes, ",
      length(unique(U$obs$leiden)), " clusters")
  rows <- list()

  for (meth in methods) {
    res <- tryCatch(switch(meth,
             slingshot = run_slingshot(U),
             monocle3  = run_monocle3(U),
             selftest  = { v <- if (!is.null(U$obs$dpt)) U$obs$dpt else
                             rank(U$pca[, 1]) / nrow(U$pca)
                           list(tool = "selftest", pt = matrix(v, ncol = 1,
                                dimnames = list(U$obs$cell, "L1")),
                                wt = matrix(1, length(v), 1,
                                dimnames = list(U$obs$cell, "L1")),
                                lineages = list(L1 = sort(unique(U$obs$leiden))),
                                curves = NULL) },
             stop("unknown method ", meth)),
           error = function(e) { say("    ! ", meth, " failed: ",
                                     conditionMessage(e)); NULL })
    if (is.null(res)) next
    L <- ncol(res$pt)
    say("    ", res$tool, ": ", L, " lineage", if (L == 1) "" else "s")

    ptdf <- data.frame(cell = U$obs$cell, week = U$obs$week,
                       cell_type = U$obs$cell_type, sample = U$obs$sample,
                       leiden = U$obs$leiden)
    for (i in seq_len(L)) {
      ptdf[[paste0("pt_", colnames(res$pt)[i])]] <- res$pt[, i]
      ptdf[[paste0("w_", colnames(res$pt)[i])]] <- res$wt[, i]
    }
    write.csv(ptdf, file.path(out, paste0(res$tool, "_pseudotime.csv")),
              row.names = FALSE)
    write.csv(data.frame(lineage = names(res$lineages),
                         clusters = vapply(res$lineages, paste, "", collapse = " -> ")),
              file.path(out, paste0(res$tool, "_lineages.csv")), row.names = FALSE)

    agree <- list()
    for (i in seq_len(L)) {
      idx <- lineage_cells(res, i, U$obs)
      nm <- colnames(res$pt)[i]
      if (length(idx) < CFG$min_lineage_cells) {
        say("      ", nm, ": only ", length(idx), " cells, skipped")
        next
      }
      v <- res$pt[idx, i]; w <- U$obs$week[idx]
      rho <- suppressWarnings(cor(v, w, method = "spearman", use = "complete.obs"))
      ## sample level, as on the python side
      sm <- tapply(v, U$obs$sample[idx], median)
      sw <- tapply(w, U$obs$sample[idx], function(x) x[1])
      rs <- if (length(sm) >= 5)
        suppressWarnings(cor(sm, sw, method = "spearman", use = "complete.obs")) else NA
      dpt_rho <- if (!is.null(U$obs$dpt))
        suppressWarnings(cor(v, U$obs$dpt[idx], method = "spearman",
                             use = "complete.obs")) else NA
      say(sprintf("      %s: %d cells, rho(week)=%.3f  rho(sample)=%.3f  vs DPT=%.3f",
                  nm, length(idx), rho, ifelse(is.na(rs), NA_real_, rs),
                  ifelse(is.na(dpt_rho), NA_real_, dpt_rho)))

      degs <- lineage_degs(U$mat, idx, res$pt[, i])
      if (!is.null(res$moran)) {
        degs <- merge(degs, res$moran, by = "gene", all.x = TRUE)
        degs <- degs[order(-degs$F), ]
      }
      write.csv(degs, file.path(out, sprintf("%s_degs_%s.csv", res$tool, nm)),
                row.names = FALSE)
      plot_heatmap(U, res, i, degs, file.path(out,
                   sprintf("%s_heatmap_%s.png", res$tool, nm)))

      agree[[nm]] <- data.frame(
        unit = U$unit, tool = res$tool, lineage = nm, n_cells = length(idx),
        n_clusters = length(res$lineages[[i]]),
        clusters = paste(res$lineages[[i]], collapse = " -> "),
        rho_week_cell = rho, rho_week_sample = as.numeric(rs),
        rho_vs_dpt = as.numeric(dpt_rho),
        top_genes = paste(head(degs$gene, 10), collapse = ", "),
        stringsAsFactors = FALSE)
    }
    if (length(agree)) {
      a <- do.call(rbind, agree)
      write.csv(a, file.path(out, paste0(res$tool, "_agreement.csv")), row.names = FALSE)
      rows[[meth]] <- a
    }
    plot_umap(U, res, file.path(out, paste0(res$tool, "_umap.png")))
    plot_pt_vs_week(U, res, file.path(out, paste0(res$tool, "_pseudotime_vs_week.png")))
  }
  if (length(rows)) {
    s <- do.call(rbind, rows)
    write.csv(s, file.path(out, "summary.csv"), row.names = FALSE)
    return(s)
  }
  NULL
}

## ------------------------------------------------------------------ main

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args)) stop("usage: Rscript R/trajectories.R <export_dir> [--units ...] [--methods ...] [--self-test]")
  root <- args[1]; args <- args[-1]
  getopt <- function(flag) {
    i <- which(args == flag)
    if (!length(i)) return(NULL)
    j <- i + 1; v <- character(0)
    while (j <= length(args) && !startsWith(args[j], "--")) { v <- c(v, args[j]); j <- j + 1 }
    v
  }
  methods <- getopt("--methods")
  if (is.null(methods)) methods <- CFG$methods
  if ("--self-test" %in% args) methods <- "selftest"
  if ("--from-scratch" %in% args) CFG$from_scratch <<- TRUE
  if ("--harmony" %in% args) CFG$fs_harmony <<- TRUE
  hk <- getopt("--harmony-key"); if (!is.null(hk)) CFG$harmony_key <<- hk[1]
  k <- getopt("--clusters")
  if (!is.null(k)) CFG$recluster_k <<- as.integer(k[1])
  units <- getopt("--units")
  cells <- getopt("--top-genes"); if (!is.null(cells)) CFG$top_genes <<- as.integer(cells[1])

  suffix <- paste0(if (CFG$from_scratch) "_fromscratch" else "",
                   if (!is.null(CFG$recluster_k)) paste0("_k", CFG$recluster_k) else "",
                   if (isTRUE(CFG$fs_harmony)) "_harmony" else "")
  set.seed(CFG$seed)
  dirs <- list.dirs(root, recursive = FALSE)
  dirs <- dirs[file.exists(file.path(dirs, "matrix.mtx.gz"))]
  if (!is.null(units)) dirs <- dirs[basename(dirs) %in% units]
  if (!length(dirs)) stop("no exported units found under ", root)

  hdr(paste0("TRAJECTORIES - ", paste(methods, collapse = " + "),
             if (CFG$from_scratch) "  (embedding recomputed in R)" else ""))
  say("  ", length(dirs), " unit(s) under ", root)
  t0 <- Sys.time()
  all <- lapply(dirs, function(d) tryCatch(analyse_unit(d, methods),
    error = function(e) { say("  ! ", basename(d), " failed: ", conditionMessage(e)); NULL }))
  all <- Filter(Negate(is.null), all)
  if (length(all)) {
    s <- do.call(rbind, all)
    write.csv(s, file.path(root, paste0("trajectory_summary", suffix, ".csv")),
              row.names = FALSE)
    hdr("SUMMARY")
    print(s[, c("unit", "tool", "lineage", "n_cells", "rho_week_cell",
                "rho_week_sample", "rho_vs_dpt")], row.names = FALSE)
    say("\n  -> ", root)
  }
  say("  done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
      " min")
}

if (identical(environment(), globalenv()) && !interactive()) main()
