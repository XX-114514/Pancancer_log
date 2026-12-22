## P3: export the CellChatDB human ligand-receptor catalogue as subunit lists. usage: Rscript comm_lr.R OUT.tsv
suppressMessages(library(CellChat))
args <- commandArgs(trailingOnly = TRUE)
db <- CellChatDB.human
it <- db$interaction
cx <- db$complex
expand <- function(name) {
  if (name %in% rownames(cx)) {
    s <- unlist(cx[name, ], use.names = FALSE)
    s <- s[!is.na(s) & nzchar(trimws(s))]
  } else s <- name
  paste(trimws(s), collapse = ",")
}
out <- data.frame(
  interaction_name = it$interaction_name,
  pathway_name = it$pathway_name,
  annotation = it$annotation,
  ligand_subunits = vapply(as.character(it$ligand), expand, ""),
  receptor_subunits = vapply(as.character(it$receptor), expand, ""),
  row.names = NULL, stringsAsFactors = FALSE)
stopifnot(!any(out$ligand_subunits == ""), !any(out$receptor_subunits == ""))
write.table(out, args[1], sep = "\t", quote = FALSE, row.names = FALSE)
cat("interactions", nrow(out), "complexes", nrow(cx), "\n")
cat("PASS comm_lr\n")
