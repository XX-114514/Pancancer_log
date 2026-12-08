# Paper-rule rank selection + author cm_network export; adapted from R4 r4_paper_export.R with dimensions generalised.
# args: rank_dir frequency.tsv frozen_author_CoVarNet_v1.R out_dir [forced_K]
args <- commandArgs(TRUE); stopifnot(length(args) >= 4L)
suppressPackageStartupMessages({library(NMF); library(dplyr); library(reshape2); library(igraph)})
root <- args[[1]]; frequency <- read.delim(args[[2]], row.names = 1, check.names = FALSE); out <- args[[4]]
dir.create(out, showWarnings = FALSE)
survey <- do.call(rbind, lapply(file.path(root, sprintf("K%02d.tsv", 2:20)), read.delim))
stopifnot(identical(survey$rank, 2:20), all(survey$starts == 30L))
v <- survey$cophenetic; i <- seq.int(3L, nrow(survey) - 1L)
eligible <- i[v[i-2L] < v[i-1L] & v[i-1L] < v[i] & v[i] > v[i+1L]]
survey$paper_candidate <- seq_len(nrow(survey)) %in% eligible
best <- if (length(eligible)) eligible[which.max(v[eligible])] else NA_integer_
forced <- if (length(args) >= 5L) as.integer(args[[5]]) else NA_integer_
if (!is.na(forced)) best <- which(survey$rank == forced)
survey$selected <- seq_len(nrow(survey)) == best
survey$selection <- if (!is.na(forced)) "forced" else "paper_rule"
write.table(survey, file.path(out, "rank_survey.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (is.na(best)) stop("No local peak meets the paper rule")
k <- survey$rank[best]
model <- readRDS(file.path(root, sprintf("K%02d.rds", k)))
stopifnot(nrun(model) == 30L, ncol(basis(model)) == k)
cm <- sprintf("CM%02d", seq_len(k)); colnames(basis(model)) <- cm; rownames(coef(model)) <- cm
frequency <- frequency[, c(names(frequency)[1], colnames(coef(model))), drop = FALSE]
stopifnot(identical(rownames(basis(model)), rownames(frequency)))
author <- new.env(parent = .GlobalEnv)
author$subgraph <- igraph::induced_subgraph; author$delete.vertices <- igraph::delete_vertices
defs <- parse(args[[3]])
for (name in c("pair_correlation", "cm_network")) {
    pos <- which(vapply(defs, function(e) is.call(e) && length(e) >= 3L && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(name)), logical(1)))
    stopifnot(length(pos) == 1L); form <- defs[[pos]]
    if (name == "cm_network") {
        txt <- paste(deparse(form, width.cutoff = 500L), collapse = "\n")
        before <- "rownames(weight) = as.list(1:nrow(weight))"; stopifnot(grepl(before, txt, fixed = TRUE))
        form <- parse(text = sub(before, "rownames(weight) = as.character(seq_len(nrow(weight)))", txt, fixed = TRUE))[[1]]
    }
    eval(form, envir = author)
}
edges <- author$pair_correlation(frequency, method = "pearson")
net <- author$cm_network(model, edges, top_n = 15L, corr = 0.2, pval_fdr = 0.05)
stopifnot(nrow(edges) == choose(nrow(frequency), 2L))
wm <- function(x, l) write.table(x, file.path(out, paste0(l, ".tsv")), sep = "\t", quote = FALSE, col.names = NA)
wr <- function(x, l) write.table(x, file.path(out, paste0(l, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
wm(basis(model), "W"); wm(coef(model), "H"); wr(edges, "all_pairs")
wr(net$global$edge, "global_edges"); wr(net$each$edge, "module_edges"); wr(net$each$node, "module_network_nodes")
cat("SELECTED_RANK", k, "CCC", v[best], "selection", survey$selection[1], "\n")
