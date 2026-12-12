# One nsNMF fit (same update rule, early stop and 30 starts as rank.R of the 2026-12-07 run) on a
# manipulated copy of a frequency table, followed by the frozen author pair_correlation + cm_network.
# args: frequency.tsv unit_metadata.tsv frozen_author_CoVarNet_v1.R out_root K mode tag data_seed nmf_seed
# mode: plain | permblock | permall | unitmask | dropmal | dropnode:<node>
#   permblock  malignant rows permuted jointly across units within source (TME rows untouched)
#   permall    every node permuted independently across units within source
#   unitmask   a random 80% of units kept
#   dropmal    all malignant nodes removed;  dropnode:<node> one node removed
args <- commandArgs(TRUE); stopifnot(length(args) == 9L)
suppressPackageStartupMessages({library(NMF); library(dplyr); library(reshape2); library(igraph)})
k <- as.integer(args[[5]]); mode <- args[[6]]; tag <- args[[7]]
data_seed <- as.integer(args[[8]]); nmf_seed <- as.integer(args[[9]])
out <- file.path(args[[4]], tag); dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(out, "stats.tsv"))) { cat("exists, skip\n"); quit(status = 0) }
frequency <- read.delim(args[[1]], row.names = 1, check.names = FALSE)
meta <- read.delim(args[[2]], colClasses = "character", check.names = FALSE)
src <- meta$source[match(sub("^unit:", "", colnames(frequency)[-1]), meta[[1]])]
stopifnot(!anyNA(src))
major <- frequency[[1]]; z <- as.matrix(frequency[, -1, drop = FALSE]); storage.mode(z) <- "double"
mal <- major == "Malignant"
set.seed(data_seed)
shuffle_within <- function(groups) { p <- seq_along(groups); for (g in unique(groups)) { i <- which(groups == g); p[i] <- i[sample.int(length(i))] }; p }
dropped <- character(0)
if (mode == "permblock") { p <- shuffle_within(src); z[mal, ] <- z[mal, p, drop = FALSE]
} else if (mode == "permall") { for (r in seq_len(nrow(z))) z[r, ] <- z[r, shuffle_within(src)]
} else if (mode == "unitmask") { keep <- sort(sample.int(ncol(z), round(0.8 * ncol(z)))); z <- z[, keep, drop = FALSE]
} else if (mode == "dropmal") { dropped <- rownames(z)[mal]; z <- z[!mal, , drop = FALSE]; major <- major[!mal]
} else if (grepl("^dropnode:", mode)) { n <- sub("^dropnode:", "", mode); stopifnot(n %in% rownames(z)); dropped <- n; major <- major[rownames(z) != n]; z <- z[rownames(z) != n, , drop = FALSE]
} else stopifnot(mode == "plain")
const <- apply(z, 1L, max) - apply(z, 1L, min) <= 0
if (any(const)) { dropped <- c(dropped, rownames(z)[const]); z <- z[!const, , drop = FALSE]; major <- major[!const] }
x <- z - apply(z, 1L, min); x <- x / apply(x, 1L, max)
stopifnot(all(is.finite(x)), all(x >= 0), all(x <= 1))
empty <- colSums(x) == 0; if (any(empty)) { x <- x[, !empty, drop = FALSE]; z <- z[, !empty, drop = FALSE] }
fast_connectivity <- function(object, i, y, x, stopconv = 40, check.interval = 10, ...) {
    if (i == 0L) { last_partition <<- NULL; stable_checks <<- 0L; return(FALSE) }
    if (i %% check.interval != 0L) return(FALSE)
    membership <- max.col(t(coef(x, all = FALSE)), ties.method = "first")
    partition <- match(membership, unique(membership))
    if (identical(partition, last_partition)) stable_checks <<- stable_checks + 1L else { last_partition <<- partition; stable_checks <<- 0L }
    stable_checks > stopconv
}
method <- getNMFMethod("nsNMF"); method@Stop <- fast_connectivity
t0 <- Sys.time()
model <- nmf(x, k, method = method, nrun = 30L, seed = nmf_seed, .options = "p6", maxIter = 2000L)
cc <- as.numeric(cophcor(model)); stopifnot(nrun(model) == 30L)
cm <- sprintf("CM%02d", seq_len(k)); colnames(basis(model)) <- cm; rownames(coef(model)) <- cm
wm <- function(x, l) write.table(x, file.path(out, paste0(l, ".tsv")), sep = "\t", quote = FALSE, col.names = NA)
wr <- function(x, l) write.table(x, file.path(out, paste0(l, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
wm(basis(model), "W"); if (mode == "plain") wm(coef(model), "H")
fq <- data.frame(majorCluster = major, z, check.names = FALSE); rownames(fq) <- rownames(z)
author <- new.env(parent = .GlobalEnv)
author$subgraph <- igraph::induced_subgraph; author$delete.vertices <- igraph::delete_vertices
defs <- parse(args[[3]])
for (name in c("pair_correlation", "cm_network")) {
    pos <- which(vapply(defs, function(e) is.call(e) && length(e) >= 3L && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(name)), logical(1)))
    stopifnot(length(pos) == 1L); form <- defs[[pos]]
    if (name == "cm_network") {
        txt <- paste(deparse(form, width.cutoff = 500L), collapse = "\n")
        before <- "rownames(weight) = as.list(1:nrow(weight))"; stopifnot(grepl(before, txt, fixed = TRUE))
        form <- parse(text = sub(before, "rownames(weight) = as.character(seq_len(nrow(weight)))", txt, fixed = TRUE))[[1]]
    }
    eval(form, envir = author)
}
edges <- author$pair_correlation(fq, method = "pearson")
net <- tryCatch(author$cm_network(model, edges, top_n = 15L, corr = 0.2, pval_fdr = 0.05), error = function(e) stop(e))
if (!is.null(net)) { wr(net$global$edge, "global_edges"); wr(net$each$edge, "module_edges"); wr(net$each$node, "module_network_nodes") }
if (mode == "plain") wr(edges, "all_pairs")
wr(data.frame(tag = tag, mode = mode, rank = k, cophenetic = cc, RSS = sum((x - fitted(model))^2), starts = 30L, units = ncol(x), nodes = nrow(x),
              data_seed = data_seed, nmf_seed = nmf_seed, dropped = paste(dropped, collapse = ";"), network_ok = !is.null(net),
              seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")))), "stats")
cat("DONE", tag, "CCC", cc, "\n")
