#!/usr/bin/env Rscript
# P2a CoVarNet Worker (frozen QiangShiPKU/CoVarNet commit e59b314941e73c8a6eb008ee537cfd461c7e10bd).
# Modes:
#   rank_k   <freq_tsv> <out_dir> <K> <seed>
#   export   <rank_dir> <freq_tsv> <frozen_R> <out_dir> [forced_K]
#   fixed_k  <freq_tsv> <out_W_tsv> <out_meta_tsv> <K> <seed>
# Strictly enforces G-14(a): freq_tsv MUST have col 1 = majorCluster, and numeric matrix passed to nsNMF drops col 1 with assertion checks.

args <- commandArgs(TRUE)
stopifnot(length(args) >= 4L)
mode <- args[[1]]

suppressPackageStartupMessages({
  library(NMF)
  library(dplyr)
  library(reshape2)
  library(igraph)
  library(psych)
})

fast_connectivity <- function(object, i, y, x, stopconv = 40, check.interval = 10, ...) {
  if (i == 0L) { last_partition <<- NULL; stable_checks <<- 0L; return(FALSE) }
  if (i %% check.interval != 0L) return(FALSE)
  membership <- max.col(t(coef(x, all = FALSE)), ties.method = "first")
  partition <- match(membership, unique(membership))
  if (identical(partition, last_partition)) stable_checks <<- stable_checks + 1L else { last_partition <<- partition; stable_checks <<- 0L }
  stable_checks > stopconv
}

read_and_scale <- function(freq_path) {
  df <- read.delim(freq_path, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(colnames(df)[1] == "majorCluster")
  samps <- colnames(df)[-1]
  z <- as.matrix(df[, -1, drop = FALSE])
  storage.mode(z) <- "double"
  stopifnot(identical(colnames(z), samps), all(is.finite(z)))
  rmin <- apply(z, 1L, min)
  rmax <- apply(z, 1L, max)
  span <- rmax - rmin
  stopifnot(all(span > 0))
  x <- sweep(sweep(z, 1L, rmin, "-"), 1L, span, "/")
  stopifnot(all(is.finite(x)), all(x >= -1e-12), all(x <= 1 + 1e-12))
  x[x < 0] <- 0; x[x > 1] <- 1
  empty <- colSums(x) == 0
  if (any(empty)) {
    x <- x[, !empty, drop = FALSE]
  }
  list(df = df, x = x, rmin = rmin, rmax = rmax)
}

if (mode == "rank_k") {
  freq_path <- args[[2]]; out_dir <- args[[3]]; k <- as.integer(args[[4]]); seed <- as.integer(args[[5]])
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  obj <- read_and_scale(freq_path)
  x <- obj$x
  if (k >= min(nrow(x), ncol(x))) {
    write.table(data.frame(rank = k, cophenetic = NA_real_, RSS = NA_real_, starts = 0L, units = ncol(x), nodes = nrow(x)),
                file.path(out_dir, sprintf("K%02d.tsv", k)), sep = "\t", quote = FALSE, row.names = FALSE)
    quit(save = "no", status = 0)
  }
  method <- getNMFMethod("nsNMF"); method@Stop <- fast_connectivity
  model <- nmf(x, k, method = method, nrun = 30L, seed = seed, .options = "-p", maxIter = 2000L)
  cc <- as.numeric(cophcor(model))
  stopifnot(length(cc) == 1L, is.finite(cc), nrun(model) == 30L)
  write.table(data.frame(rank = k, cophenetic = cc, RSS = sum((x - fitted(model))^2),
                         starts = 30L, units = ncol(x), nodes = nrow(x)),
              file.path(out_dir, sprintf("K%02d.tsv", k)), sep = "\t", quote = FALSE, row.names = FALSE)
  saveRDS(model, file.path(out_dir, sprintf("K%02d.rds", k)))
  cat("RANK_OK K=", k, "CCC=", round(cc, 5), "nodes=", nrow(x), "units=", ncol(x), "\n")

} else if (mode == "fixed_k") {
  freq_path <- args[[2]]; out_w <- args[[3]]; out_meta <- args[[4]]; k <- as.integer(args[[5]]); seed <- as.integer(args[[6]])
  dir.create(dirname(out_w), showWarnings = FALSE, recursive = TRUE)
  obj <- read_and_scale(freq_path)
  x <- obj$x
  method <- getNMFMethod("nsNMF"); method@Stop <- fast_connectivity
  model <- nmf(x, k, method = method, nrun = 30L, seed = seed, .options = "-p", maxIter = 2000L)
  cc <- as.numeric(cophcor(model))
  W <- basis(model); colnames(W) <- sprintf("CM%02d", seq_len(k))
  write.table(W, out_w, sep = "\t", quote = FALSE, col.names = NA)
  scale_df <- data.frame(node = rownames(x), majorCluster = obj$df[rownames(x), 1],
                         train_min = obj$rmin, train_max = obj$rmax,
                         rank = k, CCC = cc, units = ncol(x), seed = seed)
  write.table(scale_df, out_meta, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("FIXED_OK K=", k, "CCC=", round(cc, 5), "units=", ncol(x), "\n")

} else if (mode == "export") {
  rank_dir <- args[[2]]; freq_path <- args[[3]]; frozen_r <- args[[4]]; out_dir <- args[[5]]
  forced_k <- if (length(args) >= 6L && nzchar(args[[6]])) as.integer(args[[6]]) else NA_integer_
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  obj <- read_and_scale(freq_path)
  frequency <- obj$df
  k_files <- sort(list.files(rank_dir, pattern = "^K[0-9]{2}\\.tsv$", full.names = TRUE))
  survey <- do.call(rbind, lapply(k_files, read.delim))
  survey <- survey[order(survey$rank), ]
  # Author CCC local peak rule: strictly interior points i in 3..(n-1) where v[i-2] < v[i-1] < v[i] > v[i+1]
  v <- survey$cophenetic
  ok_v <- is.finite(v)
  eligible <- integer(0)
  if (nrow(survey) >= 4L) {
    for (i in seq.int(3L, nrow(survey) - 1L)) {
      if (all(ok_v[(i - 2L):(i + 1L)]) && v[i - 2L] < v[i - 1L] && v[i - 1L] < v[i] && v[i] > v[i + 1L]) {
        eligible <- c(eligible, i)
      }
    }
  }
  survey$paper_candidate <- seq_len(nrow(survey)) %in% eligible
  if (!is.na(forced_k)) {
    best <- which(survey$rank == forced_k)
    sel_mode <- "forced"
  } else if (length(eligible) > 0L) {
    best <- eligible[which.max(v[eligible])]
    sel_mode <- "paper_rule"
  } else {
    # Plan §5.3: record no_unique_rank explicitly! Pick highest interior CCC (K>=4) ONLY as exploratory display
    cand_int <- which(ok_v & survey$rank >= 4L & survey$rank <= 19L)
    best <- cand_int[which.max(v[cand_int])]
    sel_mode <- "no_unique_rank_exploratory_max_interior"
  }
  survey$selected <- seq_len(nrow(survey)) == best
  survey$selection <- sel_mode
  write.table(survey, file.path(out_dir, "rank_survey.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  k <- survey$rank[best]
  model <- readRDS(file.path(rank_dir, sprintf("K%02d.rds", k)))
  cm <- sprintf("CM%02d", seq_len(k))
  colnames(basis(model)) <- cm; rownames(coef(model)) <- cm
  frequency <- frequency[, c("majorCluster", colnames(coef(model))), drop = FALSE]
  stopifnot(identical(rownames(basis(model)), rownames(frequency)))

  # Load frozen author pair_correlation and cm_network (G-14(a) verified)
  author <- new.env(parent = .GlobalEnv)
  author$subgraph <- igraph::induced_subgraph
  author$delete.vertices <- igraph::delete_vertices
  defs <- parse(frozen_r)
  for (name in c("pair_correlation", "cm_network")) {
    pos <- which(vapply(defs, function(e) is.call(e) && length(e) >= 3L && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(name)), logical(1)))
    stopifnot(length(pos) == 1L)
    form <- defs[[pos]]
    if (name == "cm_network") {
      txt <- paste(deparse(form, width.cutoff = 500L), collapse = "\n")
      before <- "rownames(weight) = as.list(1:nrow(weight))"
      stopifnot(grepl(before, txt, fixed = TRUE))
      form <- parse(text = sub(before, "rownames(weight) = as.character(seq_len(nrow(weight)))", txt, fixed = TRUE))[[1]]
    }
    eval(form, envir = author)
  }

  edges <- author$pair_correlation(frequency, method = "pearson")
  safe_net <- function(cr) {
    tryCatch(
      author$cm_network(model, edges, top_n = 15L, corr = cr, pval_fdr = 0.05),
      error = function(e) list(each = list(edge = data.frame(), node = data.frame()))
    )
  }
  net_02 <- safe_net(0.2)
  net_05 <- safe_net(0.5)

  write.table(basis(model), file.path(out_dir, "W.tsv"), sep = "\t", quote = FALSE, col.names = NA)
  write.table(coef(model), file.path(out_dir, "H.tsv"), sep = "\t", quote = FALSE, col.names = NA)
  write.table(data.frame(node = rownames(obj$x), majorCluster = frequency[rownames(obj$x), 1],
                         train_min = obj$rmin, train_max = obj$rmax),
              file.path(out_dir, "train_scale.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(edges, file.path(out_dir, "all_pairs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(net_02$each$edge, file.path(out_dir, "module_edges_r0p2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(net_02$each$node, file.path(out_dir, "module_nodes_r0p2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(net_05$each$edge, file.path(out_dir, "module_edges_r0p5.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(net_05$each$node, file.path(out_dir, "module_nodes_r0p5.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  cat("EXPORT_OK K=", k, "CCC=", round(v[best], 5), "selection=", sel_mode,
      "edges_r0p2=", nrow(net_02$each$edge), "edges_r0p5=", nrow(net_05$each$edge), "\n")
} else {
  stop("Unknown mode: ", mode)
}
