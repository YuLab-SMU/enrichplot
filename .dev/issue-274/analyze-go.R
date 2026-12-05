library(clusterProfiler)
library(enrichplot)
library(ggplot2)

out <- commandArgs(trailingOnly = TRUE)[1]
data(DE_GSE8057, package = "clusterProfiler")
conditions <- paste(DE_GSE8057$treatment, DE_GSE8057$time)
gene_lists <- lapply(split(DE_GSE8057$Gene, conditions), unique)
results_path <- file.path(out, "go-bp-enrichment.csv")
args <- commandArgs(trailingOnly = TRUE)
reuse_results <- "--reuse" %in% args
baseline_plot <- "--baseline" %in% args
if (reuse_results) {
    results <- read.csv(results_path, colClasses = c(Cluster = "character"))
    go <- methods::new(
        "compareClusterResult", compareClusterResult = results,
        geneClusters = gene_lists, fun = "enrichGO"
    )
} else {
    go <- compareCluster(
        gene_lists, fun = "enrichGO", OrgDb = org.Hs.eg.db::org.Hs.eg.db,
        keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
        pvalueCutoff = 0.05, qvalueCutoff = 0.2
    )
    results <- as.data.frame(go)
    results <- results[order(results$p.adjust, results$ID), ]
    write.csv(results, results_path, row.names = FALSE)
}

by_group <- split(results, results$Cluster, drop = TRUE)
group_summary <- do.call(rbind, lapply(names(gene_lists), function(group) {
    rows <- by_group[[group]]
    data.frame(
        group = group, input_genes = length(unique(gene_lists[[group]])),
        enriched_terms = if (is.null(rows)) 0L else nrow(rows),
        top_term = if (is.null(rows)) NA_character_ else rows$Description[1],
        top_BH = if (is.null(rows)) NA_real_ else rows$p.adjust[1]
    )
}))
write.csv(group_summary, file.path(out, "group-summary.csv"), row.names = FALSE)
print(group_summary, row.names = FALSE)

# Plot each group's leading term, then add terms with the strongest adjusted p-values.
leading_ids <- unique(vapply(by_group, function(rows) rows$ID[1], character(1)))
shown <- head(unique(c(leading_ids, results$ID)), 12)
stopifnot(length(shown) >= 2L)
term_names <- unique(results$Description[results$ID %in% shown])
plot_data <- pairwise_termsim(go, method = "JC", showCategory = term_names)
p <- treeplot(
    plot_data, showCategory = term_names, nCluster = 4, cluster_panel = "heatMap",
    fontsize_tiplab = 3, fontsize_cladelab = 3, cladelab_offset = 5, hexpand = 0.24
)
font_family <- "Times New Roman"
p <- p + labs(
    title = "GSE8057 | GO biological process enrichment",
    caption = if (!baseline_plot) "Grey cells indicate no reported enrichment at the specified cutoffs."
) +
    theme(text = element_text(family = font_family))
for (layer in p$layers) {
    if ("family" %in% names(layer$geom$default_aes)) {
        layer$aes_params$family <- font_family
    }
}
ggsave(
    file.path(out, if (baseline_plot) "go-bp-before.png" else "go-bp-treeplot.png"), p,
    device = function(...) grDevices::png(..., units = "in", res = 150, type = "cairo"),
    width = 16, height = 7, units = "in", dpi = 150
)
write.csv(results[results$ID %in% shown, ], file.path(out, "plotted-terms.csv"), row.names = FALSE)
print(sessionInfo())
