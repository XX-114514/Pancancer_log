# Export counts from 352 per-FOV Seurat objects (GSE303070, CRC CosMx) to MatrixMarket on the union feature set.
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
S <- "${PANCANCER_ROOT}/Project_v5/data_expansion_20260909"
U <- file.path(S, "raw/spatial/GSE303070/unpacked/Processed")
O <- file.path(S, "processed/GSE303070/export_intermediate")
if (file.exists(file.path(O, "counts.mtx"))) stop("export already exists; not overwriting")
dir.create(O, recursive = TRUE, showWarnings = FALSE)
files <- sort(list.files(U, pattern = "\\.rds$"))
stopifnot(length(files) == 352)
mats <- vector("list", length(files)); metas <- vector("list", length(files)); feats <- vector("list", length(files))
keep <- c("Barcode", "Barcode_old", "fov", "Sample", "Slide", "Donor", "Sample_type", "CenterX_global_px", "CenterY_global_px",
          "CenterX_local_px", "CenterY_local_px", "nCount_Nanostring", "nFeature_Nanostring", "Area.um2")
for (k in seq_along(files)) {
  o <- readRDS(file.path(U, files[k]))
  stopifnot(identical(Assays(o), "Nanostring"))
  m <- as(GetAssayData(o, assay = "Nanostring", layer = "counts"), "CsparseMatrix")
  stopifnot(all(m@x == round(m@x)), !anyDuplicated(rownames(m)), identical(colnames(m), rownames(o@meta.data)))
  md <- o@meta.data[, intersect(keep, colnames(o@meta.data)), drop = FALSE]
  for (cc in setdiff(keep, colnames(md))) md[[cc]] <- NA
  md <- md[, keep]; md$source_file <- files[k]; md$seurat_cell <- colnames(m)
  md$counts_sum <- Matrix::colSums(m)
  mats[[k]] <- m; metas[[k]] <- md; feats[[k]] <- rownames(m)
  if (k %% 50 == 0) cat(k, "files read\n")
}
allf <- unique(unlist(feats))
meta <- do.call(rbind, metas)
n <- vapply(mats, ncol, 1L); off <- c(0L, cumsum(n))
ii <- vector("list", length(mats)); jj <- ii; xx <- ii
for (k in seq_along(mats)) {
  t <- summary(mats[[k]])
  ii[[k]] <- match(rownames(mats[[k]]), allf)[t$i]; jj[[k]] <- t$j + off[k]; xx[[k]] <- t$x
}
M <- sparseMatrix(i = unlist(ii), j = unlist(jj), x = as.integer(unlist(xx)), dims = c(length(allf), sum(n)))
stopifnot(sum(M) == sum(meta$counts_sum))
slide <- vapply(metas, function(d) as.character(d$Slide[1]), "")
pres <- sapply(split(seq_along(feats), slide), function(ix) allf %in% Reduce(intersect, feats[ix]))
anyp <- sapply(split(seq_along(feats), slide), function(ix) allf %in% unique(unlist(feats[ix])))
stopifnot(all(pres == anyp))  # features are constant within a slide
fd <- data.frame(feature = allf, pres, check.names = FALSE)
writeMM(M, file.path(O, "counts.mtx"))
write.csv(fd, file.path(O, "features_by_slide.csv"), row.names = FALSE)
write.csv(meta, file.path(O, "cells.csv"), row.names = FALSE)
cat("files", length(files), "cells", ncol(M), "features", nrow(M), "nnz", length(M@x), "total", sum(M), "\n")
cat("unique Barcode", length(unique(meta$Barcode)), "NA Barcode", sum(is.na(meta$Barcode)), "\n")
print(table(table(colSums(pres))))
print(colSums(pres))
print(table(meta$Sample_type, useNA = "a")); print(table(meta$Donor, useNA = "a"))
