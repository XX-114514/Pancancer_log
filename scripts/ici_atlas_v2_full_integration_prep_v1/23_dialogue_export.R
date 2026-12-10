# Export DIALOGUE MCP gene sets to long TSV. args: result.rds out.tsv
args <- commandArgs(TRUE); R <- readRDS(args[[1]])
cat("names:", paste(names(R), collapse = ","), "\n")
rows <- list()
for (m in names(R$MCPs)) {
  x <- R$MCPs[[m]]
  for (nm in names(x)) {
    g <- x[[nm]]; if (!length(g)) next
    i <- regexpr("\\.(up|down)$", nm); if (i < 0) next
    rows[[length(rows) + 1]] <- data.frame(mcp = m, view = substr(nm, 1, i - 1), direction = substring(nm, i + 1), gene = g)
  }
}
out <- do.call(rbind, rows); write.table(out, args[[2]], sep = "\t", quote = FALSE, row.names = FALSE)
print(table(out$mcp, paste(out$view, out$direction)))
