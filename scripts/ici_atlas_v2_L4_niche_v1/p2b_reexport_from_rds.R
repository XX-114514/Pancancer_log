#!/usr/bin/env Rscript
# Re-export complete multi-view gene weights and sig1/sig2 signatures from all 75 saved DLG.output_dlg_fit.rds files.
# Fixes the DIALOGUE::make.cell.type underscore-stripping mismatch (e.g. "CD8_ab" -> "CD8ab" in R$gene.pval).
# Reconstructs sig1 (full) and sig2 (reduced) for ALL 1..k MCPs (including k=7!) directly from R$gene.pval
# using the exact formula in DIALOGUE.main.R lines 671-677, and verifies 100% identity against R$MCPs/R$MCPs.full for k<=5.

suppressPackageStartupMessages({
  library(jsonlite)
})

run_dir <- commandArgs(TRUE)[[1]]
dlg_root <- file.path(run_dir, "p2b_dialogue")

rds_files <- sort(list.files(dlg_root, pattern = "^DLG\\.output_dlg_fit\\.rds$", recursive = TRUE, full.names = TRUE))
cat(sprintf("[REEXPORT] Found %d DLG.output_dlg_fit.rds files\n", length(rds_files)))

n_checked <- 0L
n_verified <- 0L
n_empty <- 0L

for (rds_f in rds_files) {
  d <- dirname(rds_f)
  rec_f <- file.path(d, "fit_receipt.json")
  stopifnot(file.exists(rec_f))
  rec <- fromJSON(rec_f, simplifyVector = TRUE)
  views_orig <- as.character(rec$views)
  views_clean <- gsub("_", "", views_orig, fixed = TRUE)
  clean2orig <- setNames(views_orig, views_clean)

  R <- readRDS(rds_f)
  k <- as.integer(rec$k)
  n_cells_mcp <- sapply(R$MCP.cell.types, length)

  gp_rows <- list()
  sig1_rows <- list()
  sig2_rows <- list()

  for (vc in names(R$gene.pval)) {
    v_orig <- if (vc %in% names(clean2orig)) clean2orig[[vc]] else vc
    gp <- R$gene.pval[[vc]]
    if (is.null(gp) || nrow(gp) == 0L) next

    # Exact DIALOGUE.main.R lines 671-677 reconstruction for ALL 1..k MCPs!
    n_c <- as.numeric(n_cells_mcp[as.character(gp$program)])
    lb <- ceiling(n_c / 2)
    coef_v <- if ("coef" %in% colnames(gp)) as.numeric(gp$coef) else rep(0, nrow(gp))
    coef_ok <- !is.na(coef_v) & (coef_v > 0)
    n_up_v <- as.numeric(gp$n.up)
    n_dn_v <- as.numeric(gp$n.down)
    p_up_v <- as.numeric(gp$p.up)
    p_dn_v <- as.numeric(gp$p.down)
    nf_v <- as.numeric(gp$Nf)

    in_s1 <- coef_ok | ((!is.na(n_up_v) & n_up_v >= lb & !is.na(p_up_v) & p_up_v < 1e-3)) |
             ((!is.na(n_dn_v) & n_dn_v >= lb & !is.na(p_dn_v) & p_dn_v < 1e-3))
    in_s2 <- (!is.na(nf_v) & nf_v == 1) & ((!is.na(p_up_v) & p_up_v < 0.05) | (!is.na(p_dn_v) & p_dn_v < 0.05))
    in_s1[is.na(in_s1)] <- FALSE
    in_s2[is.na(in_s2)] <- FALSE

    dir_str <- ifelse(as.logical(gp$up), "up", "down")
    gp_df <- data.frame(
      mcp = as.character(gp$program),
      view = v_orig,
      direction = dir_str,
      gene = as.character(gp$genes),
      nnls_coef = coef_v,
      signed_coef = ifelse(as.logical(gp$up), coef_v, -coef_v),
      N = as.numeric(gp$N),
      Nf = nf_v,
      p_up = p_up_v,
      p_down = p_dn_v,
      in_sig1_full = as.integer(in_s1),
      in_sig2_reduced = as.integer(in_s2),
      stringsAsFactors = FALSE
    )
    gp_rows[[length(gp_rows) + 1L]] <- gp_df

    s1_sub <- gp_df[in_s1, c("mcp", "view", "direction", "gene"), drop = FALSE]
    s2_sub <- gp_df[in_s2, c("mcp", "view", "direction", "gene"), drop = FALSE]
    if (nrow(s1_sub)) sig1_rows[[length(sig1_rows) + 1L]] <- s1_sub
    if (nrow(s2_sub)) sig2_rows[[length(sig2_rows) + 1L]] <- s2_sub

    # Cross-check against R$MCPs (reduced sig2) and R$MCPs.full (full sig1) for MCP1..min(k,5)!
    # Note: DIALOGUE::sig2MCP drops an entire MCP (returning NULL) when <2 cell types have genes in that tier!
    for (mi in seq_len(min(k, 5L))) {
      m_nm <- paste0("MCP", mi)
      for (dr in c("up", "down")) {
        k_mcps <- paste0(vc, ".", dr)
        # Check sig2 (exact match whenever R$MCPs[[m_nm]] is non-NULL!)
        if (!is.null(R$MCPs[[m_nm]])) {
          exp_s2 <- sort(unique(as.character(R$MCPs[[m_nm]][[k_mcps]])))
          got_s2 <- sort(unique(s2_sub$gene[s2_sub$mcp == m_nm & s2_sub$direction == dr]))
          if (!identical(exp_s2, got_s2)) {
            stop(sprintf("sig2 mismatch in %s %s %s.%s: exp=%d got=%d", d, m_nm, vc, dr, length(exp_s2), length(got_s2)))
          }
          n_checked <- n_checked + 1L
        }
        # Check sig1 (exact match whenever R$MCPs.full[[m_nm]] is non-NULL!)
        if (!is.null(R$MCPs.full[[m_nm]])) {
          exp_s1 <- sort(unique(as.character(R$MCPs.full[[m_nm]][[k_mcps]])))
          got_s1 <- sort(unique(s1_sub$gene[s1_sub$mcp == m_nm & s1_sub$direction == dr]))
          if (!identical(exp_s1, got_s1)) {
            stop(sprintf("sig1 mismatch in %s %s %s.%s: exp=%d got=%d", d, m_nm, vc, dr, length(exp_s1), length(got_s1)))
          }
          n_checked <- n_checked + 1L
        }
      }
    }
  }

  gp_all <- if (length(gp_rows)) do.call(rbind, gp_rows) else data.frame(
    mcp=character(), view=character(), direction=character(), gene=character(),
    nnls_coef=numeric(), signed_coef=numeric(), N=numeric(), Nf=numeric(),
    p_up=numeric(), p_down=numeric(), in_sig1_full=integer(), in_sig2_reduced=integer()
  )
  s1_all <- if (length(sig1_rows)) do.call(rbind, sig1_rows) else data.frame(mcp=character(), view=character(), direction=character(), gene=character())
  s2_all <- if (length(sig2_rows)) do.call(rbind, sig2_rows) else data.frame(mcp=character(), view=character(), direction=character(), gene=character())

  write.table(gp_all, file.path(d, "mcp_gene_weights_full.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(s1_all, file.path(d, "mcp_signatures_full.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(s2_all, file.path(d, "mcp_signatures_reduced.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  rec$n_gp_rows <- nrow(gp_all)
  rec$n_sig1_rows <- nrow(s1_all)
  rec$n_sig2_rows <- nrow(s2_all)
  rec$reexported_underscore_fix <- TRUE
  write_json(rec, rec_f, auto_unbox = TRUE, pretty = TRUE)

  if (nrow(gp_all) == 0L) n_empty <- n_empty + 1L
  n_verified <- n_verified + 1L
}

cat(sprintf("[REEXPORT] SUCCESS: %d/%d fits re-exported (empty=%d), %d sig1/sig2 view-side exact matches verified against R$MCPs & R$MCPs.full!\n",
            n_verified, length(rds_files), n_empty, n_checked))
