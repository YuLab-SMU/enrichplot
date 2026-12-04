library(enrichplot)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
# Load only the fixture definition; other test fixtures need clusterProfiler.
helpers <- parse(file.path(args[1], "tests/testthat/helper-mock-results.R"))
fixture_definition <- Filter(function(expr) {
    is.call(expr) && identical(expr[[1]], quote(`<-`)) &&
        identical(expr[[2]], quote(mock_comparecluster_result))
}, as.list(helpers))
stopifnot(length(fixture_definition) == 1L)
eval(fixture_definition[[1]])
out <- args[2]
font_family <- if (length(args) >= 3L) args[3] else NULL
fixture <- mock_comparecluster_result()

# Reuse the upstream two-term fixture and vary only the cluster labels and count.
make_input <- function(n, label_format) {
    idx <- rep(seq_along(fixture@geneClusters), length.out = n)
    labels <- sprintf(label_format, seq_len(n))
    x <- fixture
    x@geneClusters <- setNames(fixture@geneClusters[idx], labels)
    x@compareClusterResult <- do.call(rbind, lapply(seq_len(n), function(i) {
        rows <- fixture@compareClusterResult
        rows <- rows[rows$Cluster == names(fixture@geneClusters)[idx[i]], ]
        rows$Cluster <- labels[i]
        rows
    }))
    pairwise_termsim(x, method = "JC")
}

render <- function(n, filename, ..., label_format = "Group%02d") {
    p <- treeplot(make_input(n, label_format), showCategory = 2, nCluster = 2,
                  cluster_panel = "heatMap", ...)
    if (!is.null(font_family)) {
        p <- p + theme(text = element_text(family = font_family))
        for (layer in p$layers) {
            if ("family" %in% names(layer$geom$default_aes)) {
                layer$aes_params$family <- font_family
            }
        }
        if (filename == "columns-12" && nzchar(Sys.getenv("HEATMAP_FONT_CHECK_PDF"))) {
            ggsave(Sys.getenv("HEATMAP_FONT_CHECK_PDF"), plot = p, device = grDevices::cairo_pdf,
                   width = 8, height = 4)
        }
    }
    png_device <- if (is.null(font_family)) "png" else
        function(...) grDevices::png(..., units = "in", res = 150, type = "cairo")
    ggsave(file.path(out, paste0(filename, ".png")), plot = p, device = png_device,
           width = 8, height = 4, units = "in", dpi = 150)
}
render(2, "columns-02")
render(12, "columns-12")
render(12, "columns-12-long", label_format = "Treatment group %02d, week 12")
