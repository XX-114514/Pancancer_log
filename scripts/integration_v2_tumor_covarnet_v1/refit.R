# Seed robustness of the selected rank: independent 30-start refit, modules matched by cosine of W.
# args: frequency.tsv selected_W.tsv out_dir
args <- commandArgs(TRUE); suppressPackageStartupMessages(library(NMF))
frequency <- read.delim(args[[1]], row.names = 1, check.names = FALSE)
W0 <- as.matrix(read.delim(args[[2]], row.names = 1, check.names = FALSE)); k <- ncol(W0)
z <- as.matrix(frequency[, -1, drop = FALSE]); storage.mode(z) <- "double"
x <- z - apply(z, 1L, min); x <- x / apply(x, 1L, max); x <- x[, colSums(x) > 0, drop = FALSE]
cosm <- function(a, b) { a <- sweep(a, 2, sqrt(colSums(a^2)), "/"); b <- sweep(b, 2, sqrt(colSums(b^2)), "/"); crossprod(a, b) }
res <- NULL
for (s in c(101L, 202L, 303L)) {
    m <- nmf(x, k, method = "nsNMF", nrun = 30L, seed = s, .options = "-p", maxIter = 2000L)
    cc <- cosm(W0, basis(m)[rownames(W0), ])
    top <- function(w) names(sort(w, decreasing = TRUE))[1:15]
    j <- apply(cc, 1, which.max)
    ov <- sapply(seq_len(k), function(i) length(intersect(top(W0[, i]), top(basis(m)[rownames(W0), j[i]]))))
    res <- rbind(res, data.frame(seed = s, cm = colnames(W0), best_cosine = apply(cc, 1, max), top15_overlap = ov, cophenetic = cophcor(m)))
    cat("seed", s, "done\n")
}
write.table(res, file.path(args[[3]], "seed_refit_matches.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
agg <- aggregate(cbind(best_cosine, top15_overlap) ~ cm, res, function(v) c(median = median(v), min = min(v)))
print(agg)
