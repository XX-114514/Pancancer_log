# Source-balanced refit, step 2 (pre-registered 2026-12-14): nsNMF on one balanced draw at a fixed K.
# Same update rule, early-stop and 30 starts as the rank fit; the matrix is already scaled and frozen by 26_balanced_draws.py.
# args: scaled_all_units.tsv units_draw.txt K out_W.tsv seed
args <- commandArgs(TRUE); stopifnot(length(args) == 5L)
suppressPackageStartupMessages(library(NMF))
fast_connectivity <- function(object, i, y, x, stopconv = 40, check.interval = 10, ...) {
    if (i == 0L) { last_partition <<- NULL; stable_checks <<- 0L; return(FALSE) }
    if (i %% check.interval != 0L) return(FALSE)
    membership <- max.col(t(coef(x, all = FALSE)), ties.method = "first")
    partition <- match(membership, unique(membership))
    if (identical(partition, last_partition)) stable_checks <<- stable_checks + 1L else { last_partition <<- partition; stable_checks <<- 0L }
    stable_checks > stopconv
}
X <- as.matrix(read.delim(args[[1]], row.names = 1, check.names = FALSE)); storage.mode(X) <- "double"
units <- readLines(args[[2]]); units <- units[nzchar(units)]
stopifnot(all(units %in% colnames(X)))
x <- X[, units, drop = FALSE]
x <- x[, colSums(x) > 0, drop = FALSE]
stopifnot(all(is.finite(x)), all(x >= 0), all(x <= 1))
k <- as.integer(args[[3]]); stopifnot(k %in% 2:20)
method <- getNMFMethod("nsNMF"); method@Stop <- fast_connectivity
model <- nmf(x, k, method = method, nrun = 30L, seed = as.integer(args[[5]]), .options = "-p", maxIter = 2000L)
stopifnot(nrun(model) == 30L, ncol(basis(model)) == k)
W <- basis(model); colnames(W) <- sprintf("CM%02d", seq_len(k))
write.table(W, args[[4]], sep = "\t", quote = FALSE, col.names = NA)
cat("K", k, "units", ncol(x), "CCC", as.numeric(cophcor(model)), "\n")
