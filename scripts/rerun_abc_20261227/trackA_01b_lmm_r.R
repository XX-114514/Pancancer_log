#!/usr/bin/env Rscript
# Independent R lme4/lmerTest REML cross-check for Track A1 LMM (Fixed Axes + DIALOGUE 35 MCPs)
suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
})

out_dir <- "${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/runs/20261227_rerun_trackA_ici_clinical_tcr_v1/a1_clinical"

run_file <- function(fname, fam_label) {
  fp <- file.path(out_dir, fname)
  if (!file.exists(fp)) return(data.frame())
  df <- read.delim(gzfile(fp), check.names = FALSE, stringsAsFactors = FALSE)
  meta_cols <- c("endpoint_family", "source", "pat_uid", "time_bin", "resp_bin",
                 "log10_cd8", "cd8_frac", "epi_frac", "non_immune_frac")
  feat_cols <- setdiff(colnames(df), meta_cols)
  res <- list()
  for (ep in c("imaging_clinical", "pathological")) {
    sub <- df[df$endpoint_family == ep, , drop = FALSE]
    if (nrow(sub) < 12) next
    for (fc in feat_cols) {
      d <- sub[!is.na(sub[[fc]]), c("source", "pat_uid", "time_bin", "resp_bin", fc), drop = FALSE]
      if (nrow(d) < 12 || length(unique(d$time_bin)) < 2 || length(unique(d$resp_bin)) < 2) next
      colnames(d)[5] <- "y"
      d$source <- factor(d$source)
      d$pat_uid <- factor(d$pat_uid)
      fml <- if (nlevels(d$source) > 1) y ~ time_bin * resp_bin + source + (1 | pat_uid) else y ~ time_bin * resp_bin + (1 | pat_uid)
      fit <- tryCatch(suppressMessages(suppressWarnings(lmer(fml, data = d, REML = TRUE))), error = function(e) NULL)
      if (is.null(fit)) next
      co <- summary(fit)$coefficients
      if (!("time_bin:resp_bin" %in% rownames(co))) next
      r_row <- co["time_bin:resp_bin", ]
      res[[length(res) + 1]] <- data.frame(
        family = fam_label,
        endpoint_family = ep,
        col = fc,
        b3_lmer = as.numeric(r_row["Estimate"]),
        se3_lmer = as.numeric(r_row["Std. Error"]),
        df_satt = as.numeric(r_row["df"]),
        t_lmer = as.numeric(r_row["t value"]),
        p_satt_desc = as.numeric(r_row["Pr(>|t|)"]),
        is_singular = isSingular(fit),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(res) == 0) return(data.frame())
  do.call(rbind, res)
}

r1 <- run_file("_private_pat_phase_fixed.tsv.gz", "Fixed_Axes")
r2 <- run_file("_private_pat_phase_dialogue.tsv.gz", "DIALOGUE_MCP_compstd")
out <- rbind(r1, r2)
write.table(out, file.path(out_dir, "a1_lmm_r_lmertest_crosscheck.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("[A1-R] lme4/lmerTest crosscheck rows=%d saved.\n", nrow(out)))
