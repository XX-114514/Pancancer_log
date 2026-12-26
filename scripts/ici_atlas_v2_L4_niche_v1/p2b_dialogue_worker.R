#!/usr/bin/env Rscript
# Official DIALOGUE 1.0 worker (livnatje/DIALOGUE commit 9c146ccf28d7706aaa60d00947a9126b4e75fd69).
# Exports ALL 1..k MCPs directly from DLG.full.output_*.rds (bypassing DIALOGUE::sig2MCP default k=5 truncation!):
#   - pmd_cca_ws.tsv             (PMD/CCA loadings per view x PC x MCP)
#   - mcp_gene_weights_full.tsv  (official iterative NNLS coef, N, Nf, p_up, p_down, sig1/sig2 flags)
#   - mcp_signatures_reduced.tsv (R$sig2 across all 1..k MCPs)
#   - mcp_signatures_full.tsv    (R$sig1 across all 1..k MCPs)
#   - fit_receipt.json           (k, n_samples, cells/view, emp.p [non-evidential G-15], pref [train-only])
#
# Usage: p2b_dialogue_worker.R INPUT_H5_DIR VIEWS_CSV OUT_DIR K SEED ABN_C N_GENES USE_DECONTX

args <- commandArgs(TRUE)
stopifnot(length(args) >= 7L)
inp_dir <- args[[1]]
views <- strsplit(args[[2]], ",", fixed = TRUE)[[1]]
out_dir <- args[[3]]
k <- as.integer(args[[4]])
seed1 <- as.integer(args[[5]])
abn_c <- as.integer(args[[6]])
n_genes <- as.integer(args[[7]])
use_decontx <- if (length(args) >= 8L) as.logical(as.integer(args[[8]])) else TRUE

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
pdf(NULL)  # Prevent Rplots.pdf from DLG.iterative.nnls cor.plot()

suppressPackageStartupMessages({
  library(DIALOGUE)
  library(rhdf5)
  library(jsonlite)
})

t0 <- Sys.time()
rA <- list()
has_dcx_all <- use_decontx

for (v in views) {
  f <- file.path(inp_dir, paste0(v, ".h5"))
  rd <- function(nm) {
    y <- rhdf5::h5read(f, nm)
    if (length(dim(y)) == 1L) as.vector(y) else y
  }
  cells <- as.character(rd("cells"))
  genes <- as.character(rd("genes"))
  samples <- as.character(rd("unit"))
  # rhdf5 transposes Python (cells x genes) -> R (genes x cells) and (cells x PCs) -> R (PCs x cells)
  tpm <- rd("tpm")
  X <- t(rd("X"))
  dimnames(tpm) <- list(genes, cells)
  dimnames(X) <- list(cells, paste0("PC", seq_len(ncol(X))))
  stopifnot(all(is.finite(tpm)), all(is.finite(X)), !anyDuplicated(cells))

  cellQ <- as.numeric(rd("cellQ"))
  geneQ <- as.numeric(rd("geneQ"))
  dcx <- as.numeric(rd("decontx"))
  if (!all(is.finite(dcx)) || sd(dcx) < 1e-8) {
    has_dcx_all <- FALSE
  }
  md <- data.frame(geneQ = geneQ, decontx = dcx, row.names = cells)
  rA[[v]] <- make.cell.type(name = v, tpm = tpm, samples = samples, X = X, metadata = md, cellQ = cellQ)
}
names(rA) <- views

covs <- if (has_dcx_all) c("cellQ", "geneQ", "decontx") else c("cellQ", "geneQ")
cat(sprintf("[DLG] views=%s k=%d seed=%d abn=%d ngenes=%d covs=%s\n",
            paste(views, collapse = ","), k, seed1, abn_c, n_genes, paste(covs, collapse = ",")))

param <- DLG.get.param(
  k = k, results.dir = paste0(out_dir, "/"), seed1 = seed1,
  abn.c = abn_c, n.genes = n_genes,
  conf = covs, covar = covs, pheno = NULL,
  plot.flag = FALSE, full.version = TRUE
)

main_tag <- "dlg_fit"
R <- DIALOGUE.run(rA, main = main_tag, param = param, plot.flag = FALSE)

# Load full output (contains R$cca$ws, R$sig1, R$sig2, R$gene.pval across ALL 1..k MCPs!)
full_rds <- file.path(out_dir, paste0("DLG.full.output_", main_tag, ".rds"))
if (!file.exists(full_rds)) {
  writeLines("mcp\tview\tdirection\tgene\tnnls_coef\tsigned_coef\tN\tNf\tp_up\tp_down\tin_sig1_full\tin_sig2_reduced",
             file.path(out_dir, "mcp_gene_weights_full.tsv"))
  writeLines("mcp\tview\tdirection\tgene", file.path(out_dir, "mcp_signatures_full.tsv"))
  writeLines("mcp\tview\tdirection\tgene", file.path(out_dir, "mcp_signatures_reduced.tsv"))
  write_json(list(views = views, k = k, seed1 = seed1, status = "no_programs", msg = as.character(R$message)),
             file.path(out_dir, "fit_receipt.json"), auto_unbox = TRUE, pretty = TRUE)
  cat("DLG_NO_PROGRAMS", as.character(R$message), "\n")
  quit(save = "no", status = 0)
}
Rf <- readRDS(full_rds)

# 1. Export PMD/CCA weights (R$cca$ws)
ws_rows <- list()
for (v in names(Rf$cca$ws)) {
  W <- Rf$cca$ws[[v]]
  if (is.null(W) || !length(W)) next
  dfw <- as.data.frame(W)
  dfw$pc <- rownames(W)
  dfw$view <- v
  ws_rows[[length(ws_rows) + 1L]] <- dfw[, c("view", "pc", colnames(W)), drop = FALSE]
}
if (length(ws_rows)) {
  write.table(do.call(rbind, ws_rows), file.path(out_dir, "pmd_cca_ws.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# 2. Export ALL gene-level weights & sig1/sig2 flags directly from R$gene.pval, R$sig1, R$sig2 (works for ANY k, including k=7!)
gp_rows <- list()
sig1_rows <- list()
sig2_rows <- list()

for (v in views) {
  # DIALOGUE::make.cell.type strips underscores from cell.type names (e.g. CD8_ab -> CD8ab)
  vc <- gsub("_", "", v, fixed = TRUE)
  s1 <- if (!is.null(Rf$sig1[[vc]])) Rf$sig1[[vc]] else Rf$sig1[[v]]
  s2 <- if (!is.null(Rf$sig2[[vc]])) Rf$sig2[[vc]] else Rf$sig2[[v]]
  s1_set <- list(); s2_set <- list()
  if (!is.null(s1)) {
    for (nm in names(s1)) {
      gs <- s1[[nm]]
      if (!length(gs)) next
      s1_set[[nm]] <- gs
      m <- regexec("^(MCP[0-9]+)\\.(up|down)$", nm)
      reg <- regmatches(nm, m)[[1]]
      if (length(reg) == 3L) {
        sig1_rows[[length(sig1_rows) + 1L]] <- data.frame(mcp = reg[2], view = v, direction = reg[3], gene = gs, stringsAsFactors = FALSE)
      }
    }
  }
  if (!is.null(s2)) {
    for (nm in names(s2)) {
      gs <- s2[[nm]]
      if (!length(gs)) next
      s2_set[[nm]] <- gs
      m <- regexec("^(MCP[0-9]+)\\.(up|down)$", nm)
      reg <- regmatches(nm, m)[[1]]
      if (length(reg) == 3L) {
        sig2_rows[[length(sig2_rows) + 1L]] <- data.frame(mcp = reg[2], view = v, direction = reg[3], gene = gs, stringsAsFactors = FALSE)
      }
    }
  }

  gp <- if (!is.null(Rf$gene.pval[[vc]])) Rf$gene.pval[[vc]] else Rf$gene.pval[[v]]
  if (!is.null(gp) && nrow(gp) > 0L) {
    dir_str <- ifelse(as.logical(gp$up), "up", "down")
    pf_key <- paste0(gp$program, ".", dir_str)
    in_s1 <- mapply(function(k_nm, g_nm) g_nm %in% s1_set[[k_nm]], pf_key, gp$genes)
    in_s2 <- mapply(function(k_nm, g_nm) g_nm %in% s2_set[[k_nm]], pf_key, gp$genes)
    coef_v <- if ("coef" %in% colnames(gp)) as.numeric(gp$coef) else rep(NA_real_, nrow(gp))
    gp_rows[[length(gp_rows) + 1L]] <- data.frame(
      mcp = as.character(gp$program),
      view = v,
      direction = dir_str,
      gene = as.character(gp$genes),
      nnls_coef = coef_v,
      signed_coef = ifelse(as.logical(gp$up), coef_v, -coef_v),
      N = as.numeric(gp$N),
      Nf = as.numeric(gp$Nf),
      p_up = as.numeric(gp$p.up),
      p_down = as.numeric(gp$p.down),
      in_sig1_full = as.integer(in_s1),
      in_sig2_reduced = as.integer(in_s2),
      stringsAsFactors = FALSE
    )
  }
}

if (length(gp_rows)) {
  write.table(do.call(rbind, gp_rows), file.path(out_dir, "mcp_gene_weights_full.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  writeLines("mcp\tview\tdirection\tgene\tnnls_coef\tsigned_coef\tN\tNf\tp_up\tp_down\tin_sig1_full\tin_sig2_reduced",
             file.path(out_dir, "mcp_gene_weights_full.tsv"))
}
if (length(sig1_rows)) {
  write.table(do.call(rbind, sig1_rows), file.path(out_dir, "mcp_signatures_full.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  writeLines("mcp\tview\tdirection\tgene", file.path(out_dir, "mcp_signatures_full.tsv"))
}
if (length(sig2_rows)) {
  write.table(do.call(rbind, sig2_rows), file.path(out_dir, "mcp_signatures_reduced.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  writeLines("mcp\tview\tdirection\tgene", file.path(out_dir, "mcp_signatures_reduced.tsv"))
}

# Clean up bulky intermediate RDS files to save disk quota while keeping exported weights & signatures!
# Keep lightweight DLG.output_dlg_fit.rds, remove bulky DIALOGUE1/2/full intermediate RDS after verifying exports!
# Auto-cleanup disabled in archived script per 2026-12-25 execution review (keep full RDS if disk permits):
# unlink(file.path(out_dir, paste0("DIALOGUE2_", main_tag)), recursive = TRUE)

receipt <- list(
  views = views,
  k = k,
  seed1 = seed1,
  abn_c = abn_c,
  n_genes = n_genes,
  covariates = covs,
  n_shared_samples = length(Rf$samples),
  n_gp_rows = if (length(gp_rows)) sum(sapply(gp_rows, nrow)) else 0L,
  n_sig1_rows = if (length(sig1_rows)) sum(sapply(sig1_rows, nrow)) else 0L,
  n_sig2_rows = if (length(sig2_rows)) sum(sapply(sig2_rows, nrow)) else 0L,
  seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
  note_G15 = "emp.p and training HLM p are non-evidential per G-15; all inference runs on frozen held-out evaluation."
)
write_json(receipt, file.path(out_dir, "fit_receipt.json"), auto_unbox = TRUE, pretty = TRUE)
cat("DLG_FIT_DONE", "k=", k, "samples=", length(Rf$samples), "sig2_rows=", receipt$n_sig2_rows,
    "sig1_rows=", receipt$n_sig1_rows, "sec=", receipt$seconds, "\n")
