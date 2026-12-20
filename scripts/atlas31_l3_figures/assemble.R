# CoVarNet assembly for one L3 design: paper rank rule, author cm_network, topology and the
# connectivity permutation. Science is identical to scripts/covarnet_v7_selective_20261106/
# assemble_author_modules.R; only the paths and the design loop differ.
# args: design_dir author_CoVarNet.R out_dir permutation_seed [forced_K]
args <- commandArgs(TRUE); stopifnot(length(args) >= 4L)
suppressPackageStartupMessages({library(NMF); library(dplyr); library(reshape2); library(igraph); library(jsonlite)})
d <- normalizePath(args[[1]]); out <- args[[3]]; pseed <- as.integer(args[[4]])
dir.create(out, showWarnings = FALSE, recursive = TRUE)
RANKS <- 2:20; TOP_N <- 15L; FDR <- 0.05; NPERM <- 10000L
# SPEC_FULL.md 3.5 runs the same assembly at the 0.5 the paper's pan-cancer section states,
# instead of the author code default of 0.2, as a threshold sensitivity. Main result is 0.2.
CORR <- as.numeric(Sys.getenv("COVARNET_CORR", "0.2")); stopifnot(is.finite(CORR))

# --- author functions, extracted by name from the pinned file (no package load) ---------------
defs <- parse(args[[2]]); author <- new.env(parent = globalenv())
for (name in c("pair_correlation", "cm_network")) {
    i <- which(vapply(defs, function(x) is.call(x) && length(x) >= 3L &&
                      identical(x[[1]], as.name("<-")) && identical(x[[2]], as.name(name)), logical(1)))
    stopifnot(length(i) == 1L); x <- defs[[i]]
    if (name == "cm_network") {
        # only compatibility change: modern R will not take a list as data.frame row names.
        s <- paste(deparse(x, width.cutoff = 500L), collapse = "\n")
        old <- "rownames(weight) = as.list(1:nrow(weight))"; stopifnot(grepl(old, s, fixed = TRUE))
        x <- parse(text = sub(old, "rownames(weight) = as.character(seq_len(nrow(weight)))", s, fixed = TRUE))[[1]]
    }
    eval(x, author)
}
author$subgraph <- igraph::induced_subgraph; author$delete.vertices <- igraph::delete_vertices

# --- paper rank rule --------------------------------------------------------------------------
survey <- do.call(rbind, lapply(file.path(d, "rank", sprintf("K%02d.tsv", RANKS)), read.delim))
stopifnot(identical(as.integer(survey$rank), as.integer(RANKS)), all(survey$starts == 30L))
rho <- setNames(survey$cophenetic, survey$rank)
survey$paper_admissible <- vapply(survey$rank, function(k)
    all(as.character(c(k - 2, k - 1, k, k + 1)) %in% names(rho)) &&
    rho[as.character(k - 2)] < rho[as.character(k - 1)] &&
    rho[as.character(k - 1)] < rho[as.character(k)] &&
    rho[as.character(k)] > rho[as.character(k + 1)], logical(1))
write.table(survey, file.path(out, "rank_survey_and_paper_selection.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
eligible <- survey[survey$paper_admissible, , drop = FALSE]
forced <- if (length(args) >= 5L) as.integer(args[[5]]) else NA_integer_
if (!nrow(eligible) && is.na(forced)) {
    write_json(list(status = "NO_ADMISSIBLE_RANK_UNDER_PAPER_CCC_RULE", provisional = TRUE,
                    UTC = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                    no_rank_forced = TRUE, no_primary_CM_claim = TRUE),
               file.path(out, "complete.json"), auto_unbox = TRUE, pretty = TRUE)
    cat("NO_ADMISSIBLE_RANK\n"); quit(status = 0)
}
k <- if (!is.na(forced)) forced else {
    b <- eligible[order(-eligible$cophenetic, eligible$rank), ]; as.integer(b$rank[1]) }

# --- selected model ---------------------------------------------------------------------------
fit <- readRDS(file.path(d, "rank", sprintf("K%02d.rds", k)))
stopifnot(nrun(fit) == 30L, ncol(basis(fit)) == k)
labels <- sprintf("CM%02d", seq_len(k)); colnames(basis(fit)) <- labels; rownames(coef(fit)) <- labels
fq <- read.delim(file.path(d, "frequency.tsv"), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
fq <- fq[, c(names(fq)[1], colnames(coef(fit))), drop = FALSE]   # rank.R drops all-zero unit columns
stopifnot(identical(rownames(basis(fit)), rownames(fq)))

# --- author edges, with the raw-Pearson diagnostic alongside ----------------------------------
pairs <- author$pair_correlation(fq, method = "pearson")
pairs$author_pval <- pairs$pval; pairs$author_pval_fdr <- pairs$pval_fdr
rr <- pmin(1, pmax(-1, pairs$correlation)); df <- ncol(fq) - 3
stat <- abs(rr) * sqrt(df / pmax(0, 1 - rr^2))
pairs$raw_Pearson_p <- 2 * pt(-stat, df = df); pairs$raw_Pearson_BH <- p.adjust(pairs$raw_Pearson_p, "BH")
stopifnot(nrow(pairs) == choose(nrow(fq), 2L))
write.table(pairs, file.path(out, "all_pairs_author_and_raw_BH.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

network <- author$cm_network(fit, pairs, top_n = TOP_N, corr = CORR, pval_fdr = FDR)
if (!is.data.frame(network$global$node)) network$global$node <- data.frame(subCluster = character(), majorCluster = character())
for (layer in c("global", "each")) for (kind in c("node", "edge"))
    write.table(network[[layer]][[kind]], file.path(out, paste0(layer, "_", kind, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(network$filter, file.path(out, "CM_members_after_author_network_filter.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(network, file.path(out, "author_network_PRIVATE.rds"))

# --- W / S / H / A, with the reconstruction assertion -----------------------------------------
W <- basis(fit); H <- coef(fit); S <- smoothing(NMF::fit(fit)); A <- W %*% S
stopifnot(max(abs(A %*% H - as.matrix(fitted(fit)))) < 1e-7)
for (nm in c("W", "H", "S", "A"))
    write.table(get(nm), file.path(out, paste0(nm, ".tsv")), sep = "\t", quote = FALSE, col.names = NA)
# per-sample CM activity: H columns normalised to 1, then the dominant CM (the paper's CMT)
act <- sweep(H, 2L, colSums(H), "/")
write.table(t(act), file.path(out, "sample_CM_activity.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(data.frame(unit = colnames(act), CMT = labels[max.col(t(act), ties.method = "first")],
                       top_activity = apply(act, 2L, max)),
            file.path(out, "sample_CMT.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

top <- do.call(rbind, lapply(seq_len(k), function(i) {
    ord <- order(-W[, i], rownames(W)); ix <- ord[seq_len(min(TOP_N, length(ord)))]
    data.frame(cm = labels[i], subCluster = rownames(W)[ix], majorCluster = fq[rownames(W)[ix], 1],
               weight = W[ix, i], rank_in_factor = seq_along(ix)) }))
write.table(top, file.path(out, "factor_top15_candidates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- connectivity permutation (paper's network test) ------------------------------------------
allnodes <- rownames(W)
adj <- matrix(0, length(allnodes), length(allnodes), dimnames = list(allnodes, allnodes))
ed <- network$global$edge
if (nrow(ed)) { ii <- match(ed$subCluster1, allnodes); jj <- match(ed$subCluster2, allnodes)
                adj[cbind(ii, jj)] <- 1; adj[cbind(jj, ii)] <- 1 }
set.seed(pseed)
summary <- do.call(rbind, lapply(labels, function(cm) {
    nodes <- as.character(network$each$node$subCluster[network$each$node$cm == cm]); n <- length(nodes)
    edges <- network$each$edge[network$each$edge$cm == cm, , drop = FALSE]; m <- nrow(edges)
    density <- if (n >= 2) m / choose(n, 2) else 0
    null <- if (n >= 2) replicate(NPERM, { ids <- sample.int(length(allnodes), n)
                                           sum(adj[ids, ids, drop = FALSE]) / 2 / choose(n, 2) }) else rep(0, NPERM)
    graph <- if (n) igraph::graph_from_adjacency_matrix(adj[nodes, nodes, drop = FALSE], mode = "undirected") else igraph::make_empty_graph()
    data.frame(cm = cm, n_top_candidates = sum(top$cm == cm), n_network_nodes = n, n_network_edges = m,
               n_parent_types = length(unique(fq[nodes, 1])),
               n_cross_parent_edges = if (m) sum(edges$majorCluster1 != edges$majorCluster2) else 0,
               n_components = if (n) components(graph)$no else 0, connectivity = density,
               permutation_P = (1 + sum(null >= density)) / (NPERM + 1), null_mean = mean(null)) }))
summary$permutation_BH_diagnostic <- p.adjust(summary$permutation_P, "BH")
summary$multicellular_network <- summary$n_parent_types >= 2 & summary$n_cross_parent_edges > 0
write.table(summary, file.path(out, "CM_network_topology_and_permutation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

write_json(list(status = "AUTHOR_CONFIG_CM_IDENTIFICATION_COMPLETE_PENDING_USER_REVIEW",
                provisional = TRUE, provisional_note = "Full run executed unsupervised; not a cited result until the user reviews it.",
                UTC = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                design = basename(d), selected_rank = k, selection = if (is.na(forced)) "paper_rule" else "forced",
                paper_admissible_ranks = as.integer(eligible$rank), n_factors = k,
                n_nonempty_networks = sum(summary$n_network_edges > 0),
                n_multicellular_networks = sum(summary$multicellular_network),
                n_nodes = nrow(W), n_samples = ncol(H), top_n = TOP_N, corr_cutoff = CORR, fdr = FDR,
                specificity_cutoff = 1 - (2 * (TOP_N - 1) - 1) / (2 * (nrow(W) - 1) - 1),
                permutations = NPERM, permutation_seed = pseed,
                permutation_definition = "Sample the same number of nodes from all measured input nodes; preserve the global author-selected graph. All factors reported, empty and single-parent networks included. Does not control source, cancer type or patient.",
                author_P_values = "psych default adjusted upper triangle followed by author BH; raw Pearson/BH separate diagnostics",
                corr_cutoff_provenance = "author cm_network default, not a threshold stated in the paper's Methods",
                rank_rule = "rho[k-2]<rho[k-1]<rho[k]>rho[k+1]; maximize admissible rho; smaller k only for exact ties",
                runtime = lapply(c("NMF", "dplyr", "igraph", "psych"), function(x) paste0(x, "=", packageVersion(x))),
                biological_validation_claim = FALSE),
           file.path(out, "complete.json"), auto_unbox = TRUE, pretty = TRUE, digits = 16)
cat("ASSEMBLED", basename(d), "K", k, "nonempty", sum(summary$n_network_edges > 0), "/", k, "\n")
