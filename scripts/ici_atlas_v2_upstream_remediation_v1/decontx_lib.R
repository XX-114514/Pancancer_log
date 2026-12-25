suppressPackageStartupMessages({
  library(Matrix)
  library(decontX)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: decontx_lib.R input.mtx mt13_mask.txt umi_before.txt out.tsv")
}

mtx_path <- args[1]
mt_path  <- args[2]
umi_path <- args[3]
out_path <- args[4]

set.seed(17)
x <- as(readMM(mtx_path), "CsparseMatrix")
mt_mask <- as.logical(as.integer(readLines(mt_path)))
umi_before <- as.numeric(readLines(umi_path))

stopifnot(
  nrow(x) == length(mt_mask),
  ncol(x) == length(umi_before),
  all(is.finite(x@x)),
  min(x@x) >= 0,
  all(abs(colSums(x) - umi_before) < 1e-6)
)

# Set deterministic row/col names so decontX internal clustering is clean
rownames(x) <- paste0("g", seq_len(nrow(x)))
colnames(x) <- paste0("c", seq_len(ncol(x)))

z <- decontX(x = x, seed = 17, verbose = FALSE)
y <- z$decontXcounts

stopifnot(
  all(dim(y) == dim(x)),
  all(is.finite(y@x)),
  min(y@x) >= 0
)

corrected <- as.numeric(colSums(y))
genes_after <- as.integer(colSums(y > 0))
if (any(mt_mask)) {
  mt_after <- as.numeric(colSums(y[mt_mask, , drop = FALSE])) / pmax(corrected, 1) * 100.0
} else {
  mt_after <- rep(0.0, ncol(y))
}
retention <- corrected / pmax(umi_before, 1)

df <- data.frame(
  decontx_contam = round(as.numeric(z$contamination), 6),
  decontx_retention = round(retention, 6),
  decontx_umi_after = round(corrected, 2),
  decontx_genes_after = genes_after,
  decontx_mt13_after = round(mt_after, 3)
)

write.table(df, file = out_path, sep = "\t", quote = FALSE, row.names = FALSE)
