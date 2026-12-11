# DIALOGUE pilot fit (plan 2026-12-11). Official DIALOGUE 1.0, fit cells only.
# args: input_dir variant(centered|raw) out_dir [k=5] [exclude_source]  (exclude_source: leave-one-source-out refit, 2026-12-11)
args <- commandArgs(TRUE); stopifnot(length(args) >= 3L)
inp <- args[[1]]; variant <- args[[2]]; out <- args[[3]]; k <- if (length(args) >= 4L) as.integer(args[[4]]) else 5L
excl <- if (length(args) >= 5L) args[[5]] else ""
suppressPackageStartupMessages({library(DIALOGUE); library(rhdf5)})
dir.create(out, showWarnings = FALSE, recursive = TRUE)
views <- c("CD8T", "CD4T", "Myeloid", "Fibroblast")
rA <- lapply(views, function(v) {
  f <- file.path(inp, paste0(v, ".h5")); rd <- function(x) { y <- rhdf5::h5read(f, x); if (length(dim(y)) == 1L) as.vector(y) else y }   # 1-D arrays break DIALOGUE set.field
  fit <- as.logical(rd("fit")); if (nzchar(excl)) fit <- fit & rd("source") != excl; cells <- rd("cells")[fit]; genes <- rd("genes")
  tpm <- rd(paste0("tpm_", variant)); X <- rd(paste0("X_", variant))       # rhdf5 returns transposed: genes x cells, PCs x cells
  tpm <- tpm[, fit, drop = FALSE]; X <- t(X[, fit, drop = FALSE])
  dimnames(tpm) <- list(genes, cells); dimnames(X) <- list(cells, paste0("PC", seq_len(ncol(X))))
  stopifnot(all(is.finite(tpm)), all(is.finite(X)), !anyDuplicated(cells))
  md <- data.frame(geneQ = rd("geneQ")[fit], row.names = cells)
  cat(v, "cells", length(cells), "genes", length(genes), "samples", length(unique(rd("unit")[fit])), "\n")
  make.cell.type(name = v, tpm = tpm, samples = rd("unit")[fit], X = X, metadata = md, cellQ = rd("cellQ")[fit])
})
names(rA) <- views
param <- DLG.get.param(k = k, results.dir = paste0(out, "/"), seed1 = 20261211L, abn.c = 20, n.genes = 200,
                       conf = c("cellQ", "geneQ"), covar = c("cellQ", "geneQ"), pheno = NULL, plot.flag = FALSE)
t0 <- Sys.time()
R <- DIALOGUE.run(rA, main = paste0("ICIv2_pilot_", variant, if (nzchar(excl)) paste0("_minus_", excl) else ""), param = param, plot.flag = FALSE)
saveRDS(R, file.path(out, "result.rds"))
cat("FIT_DONE", variant, "excluded", if (nzchar(excl)) excl else "none", "k", k, "minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "names", paste(names(R), collapse = ","), "\n")
