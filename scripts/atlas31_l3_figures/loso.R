# SPEC_FULL.md 3.4: leave-one-source-out. One held-out source per task.
# Starts are reduced from 30 to 10 for feasibility; this downgrade is recorded in the run record.
# args: design_dir K out_dir source_index
args <- commandArgs(TRUE); stopifnot(length(args) == 4L)
suppressPackageStartupMessages(library(NMF))
d <- normalizePath(args[[1]]); K <- as.integer(args[[2]]); out <- args[[3]]; si <- as.integer(args[[4]])
dir.create(out, showWarnings = FALSE, recursive = TRUE)
NSTART <- 10L; TOP_N <- 15L

fq <- read.delim(file.path(d, "frequency.tsv"), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
meta <- read.delim(file.path(d, "unit_meta.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
Wref <- as.matrix(read.delim(file.path(d, "assemble", "W.tsv"), row.names = 1, check.names = FALSE))
sources <- sort(unique(meta$source)); stopifnot(si >= 1L, si <= length(sources))
held <- sources[si]
keep <- meta$unit[meta$source != held]
units <- intersect(colnames(fq)[-1], keep)
stopifnot(length(units) > 10L)

z <- as.matrix(fq[, units, drop = FALSE]); storage.mode(z) <- "double"
x <- z - apply(z, 1L, min); rng <- apply(x, 1L, max)
drop_node <- rng == 0                      # a node constant once this source is out
x <- x[!drop_node, , drop = FALSE] / rng[!drop_node]
x <- x[, colSums(x) > 0, drop = FALSE]
stopifnot(all(is.finite(x)), all(x >= 0), all(x <= 1))

set.seed(20261221L + si)
model <- nmf(x, K, method = "nsNMF", nrun = NSTART, seed = 20261221L + si, .options = "-p", maxIter = 2000L)
W <- basis(model)

# match each refitted factor to the reference factor it is closest to, greedily and without reuse
common <- intersect(rownames(Wref), rownames(W))
A <- Wref[common, , drop = FALSE]; B <- W[common, , drop = FALSE]
cosine <- crossprod(A, B) / outer(sqrt(colSums(A^2)), sqrt(colSums(B^2)))
pairing <- matrix(NA_integer_, 0L, 2L); cs <- cosine
for (i in seq_len(min(dim(cs)))) {
    ij <- which(cs == max(cs, na.rm = TRUE), arr.ind = TRUE)[1, ]
    pairing <- rbind(pairing, c(ij[1], ij[2])); cs[ij[1], ] <- NA; cs[, ij[2]] <- NA
}

res <- do.call(rbind, lapply(seq_len(nrow(pairing)), function(r) {
    a <- pairing[r, 1]; b <- pairing[r, 2]
    ord <- order(-W[, b], rownames(W)); members <- rownames(W)[ord[seq_len(min(TOP_N, nrow(W)))]]
    data.frame(held_source = held, cm = colnames(Wref)[a], matched_factor = b,
               cosine = cosine[a, b], subCluster = members, rank_in_factor = seq_along(members))
}))
write.table(res, file.path(out, sprintf("loso_%03d.tsv", si)), sep = "\t", quote = FALSE, row.names = FALSE)
cat("LOSO", held, "units", ncol(x), "nodes", nrow(x), "dropped_nodes", sum(drop_node), "\n")
