# nsNMF rank fit, adapted from the R4 r4_paper_rank.R (same update rule, same early-stop, 30 starts); dimensions generalised.
args <- commandArgs(TRUE); stopifnot(length(args) == 3L)
suppressPackageStartupMessages(library(NMF))
fast_connectivity <- function(object, i, y, x, stopconv = 40, check.interval = 10, ...) {
    if (i == 0L) { last_partition <<- NULL; stable_checks <<- 0L; return(FALSE) }
    if (i %% check.interval != 0L) return(FALSE)
    membership <- max.col(t(coef(x, all = FALSE)), ties.method = "first")
    partition <- match(membership, unique(membership))
    if (identical(partition, last_partition)) stable_checks <<- stable_checks + 1L else { last_partition <<- partition; stable_checks <<- 0L }
    stable_checks > stopconv
}
frequency <- read.delim(args[[1]], row.names = 1, check.names = FALSE)
z <- as.matrix(frequency[, -1, drop = FALSE]); storage.mode(z) <- "double"
x <- z - apply(z, 1L, min); x <- x / apply(x, 1L, max)
stopifnot(all(is.finite(x)), all(x >= 0), all(x <= 1))
empty <- colSums(x) == 0
if (any(empty)) { cat("dropping", sum(empty), "all-zero units\n"); x <- x[, !empty, drop = FALSE] }
k <- as.integer(args[[3]]); stopifnot(k %in% 2:20); out <- args[[2]]
method <- getNMFMethod("nsNMF"); method@Stop <- fast_connectivity
cat("rank", k, "dim", dim(x), "start", format(Sys.time(), tz = "UTC"), "\n"); flush.console()
model <- nmf(x, k, method = method, nrun = 30L, seed = 20261207L + k, .options = "-p", maxIter = 2000L)
cc <- as.numeric(cophcor(model)); stopifnot(length(cc) == 1L, is.finite(cc), nrun(model) == 30)
write.table(data.frame(rank = k, cophenetic = cc, RSS = sum((x - fitted(model))^2), starts = 30L, units = ncol(x), nodes = nrow(x)),
            file.path(out, sprintf("K%02d.tsv", k)), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(model, file.path(out, sprintf("K%02d.rds", k)))
cat("rank", k, "complete CCC", cc, "\n")
