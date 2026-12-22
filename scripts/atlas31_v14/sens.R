# Fit one sensitivity design at the identity K and match its modules to the main ones. args: BASE DESIGN K
a <- commandArgs(TRUE); suppressPackageStartupMessages(library(NMF)); K <- as.integer(a[[3]])
D <- file.path(a[[1]], a[[2]]); M <- file.path(a[[1]], "identity/assemble")
m <- readRDS(file.path(D, "rank", sprintf("K%02d.rds", K)))
rd <- function(f) as.matrix(read.delim(f, row.names = 1, check.names = FALSE))
W0 <- rd(file.path(M, "W.tsv")); A0 <- rd(file.path(M, "sample_CM_activity.tsv"))
W <- basis(m)[rownames(W0), ]; H <- coef(m); A <- t(sweep(H, 2L, colSums(H), "/"))
n <- function(x) sweep(x, 2L, sqrt(colSums(x^2)), "/"); cs <- crossprod(n(W0), n(W)); full <- cs
u <- intersect(rownames(A0), rownames(A)); s <- sub("\\|.*", "", u)
ctr <- function(x) x - ave(x, s); top <- function(x) names(sort(x, decreasing = TRUE))[1:15]
res <- NULL
for (r in seq_len(K)) {
  ij <- which(cs == max(cs, na.rm = TRUE), arr.ind = TRUE)[1, ]; i <- ij[1]; j <- ij[2]; cs[i, ] <- NA; cs[, j] <- NA
  res <- rbind(res, data.frame(design = a[[2]], cm = colnames(W0)[i], cosine = full[i, j], top15_overlap = length(intersect(top(W0[, i]), top(W[, j]))),
    activity_r_within_source = cor(ctr(A0[u, i]), ctr(A[u, j])), units = length(u)))
}
write.table(res[order(res$cm), ], file.path(D, "sens.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
