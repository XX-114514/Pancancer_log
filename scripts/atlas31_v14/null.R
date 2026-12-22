# Cross-lineage covariation with a refitted within-source null (prereg section 3, item 4).
# args: design_dir K first last   (index 0 = observed main fit; >0 = permutation)
args <- commandArgs(TRUE); stopifnot(length(args) == 4L)
suppressPackageStartupMessages(library(NMF))
d <- args[[1]]; K <- as.integer(args[[2]]); ix <- as.integer(args[[3]]):as.integer(args[[4]])
rd <- function(f) read.delim(file.path(d, f), row.names = 1, check.names = FALSE)
F0 <- as.matrix(rd("frequency_na.tsv"))
fq <- rd("frequency.tsv"); owner <- setNames(fq$majorCluster, rownames(fq))[rownames(F0)]
src <- setNames(rd("unit_meta.tsv")$source, rownames(rd("unit_meta.tsv")))[colnames(F0)]
stopifnot(!anyNA(owner), !anyNA(src))
groups <- unique(owner)

shuffle <- function(X) {
  for (g in groups) {
    r <- which(owner == g); ok <- which(!is.na(X[r[1], ]))
    for (s in unique(src[ok])) { w <- ok[src[ok] == s]; if (length(w) > 1L) X[r, w] <- X[r, sample(w)] }
  }
  X
}
# same early stop as the main fits (rank.R)
fast <- function(object, i, y, x, stopconv = 40, check.interval = 10, ...) {
  if (i == 0L) { last_partition <<- NULL; stable_checks <<- 0L; return(FALSE) }
  if (i %% check.interval != 0L) return(FALSE)
  m <- max.col(t(coef(x, all = FALSE)), ties.method = "first"); p <- match(m, unique(m))
  if (identical(p, last_partition)) stable_checks <<- stable_checks + 1L else { last_partition <<- p; stable_checks <<- 0L }
  stable_checks > stopconv
}
method <- getNMFMethod("nsNMF"); method@Stop <- fast
fit <- function(X, seed) {
  x <- X; x[is.na(x)] <- 0
  x <- x - apply(x, 1L, min); x <- x / apply(x, 1L, max); x <- x[, colSums(x) > 0]
  basis(nmf(x, K, method = method, nrun = 10L, seed = seed, .options = "-p", maxIter = 2000L))
}
score <- function(X, W) {
  C <- X
  for (s in unique(src)) { w <- which(src == s); C[, w] <- X[, w, drop = FALSE] - rowMeans(X[, w, drop = FALSE], na.rm = TRUE) }
  R <- suppressWarnings(cor(t(C), use = "pairwise.complete.obs"))
  apply(W, 2L, function(v) {
    top <- order(-v, rownames(W))[1:15]; o <- owner[top]
    keep <- outer(o, o, "!=") & upper.tri(diag(15L))
    if (any(keep)) mean(R[top, top][keep], na.rm = TRUE) else NA_real_
  })
}
out <- file.path(d, "null"); dir.create(out, showWarnings = FALSE)
for (i in ix) {
  if (i == 0L) {
    W <- as.matrix(rd("assemble/W.tsv"))[rownames(F0), ]
    s <- score(F0, W)
    write.table(data.frame(cm = names(s), stat = s), file.path(out, "observed.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  } else {
    set.seed(20261222L + i); X <- shuffle(F0)
    stopifnot(identical(is.na(X), is.na(F0)))
    s <- score(X, fit(X, 20261222L + i))
    write.table(data.frame(perm = i, max_stat = max(s, na.rm = TRUE)), file.path(out, sprintf("perm_%03d.tsv", i)), sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
