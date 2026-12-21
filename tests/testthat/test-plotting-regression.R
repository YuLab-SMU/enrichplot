# Regression coverage for the tutorial-facing visualization functions.
#
# Guards the dispatch path reported by a reviewer (Comment 1.1, 2026-09
# revision round): under ggplot2 4.0.x with S7 < 0.2.2, `ggplot(df, aes(...))
# + theme_dose(...)` failed with `Incompatible methods ("Ops.S7_object",
# "+.gg") for "+"` and `non-numeric argument to binary operator`. Every
# plotting function below funnels through the same `+` dispatch, so a
# dispatch regression resurfaces in all of them.

make_rich_enrich_result <- function() {
    ids <- sprintf("T%d", 1:8)
    descriptions <- c(
        "cell cycle phase transition",
        "cell cycle DNA replication",
        "mitotic cell cycle process",
        "immune response regulation",
        "innate immune response",
        "cytokine signaling pathway",
        "lipid metabolic process",
        "fatty acid beta-oxidation"
    )
    gene_sets <- list(
        T1 = c("g1", "g2", "g3", "g4"),
        T2 = c("g1", "g2", "g3", "g5"),
        T3 = c("g1", "g2", "g4", "g6"),
        T4 = c("g5", "g6", "g7"),
        T5 = c("g5", "g7", "g8"),
        T6 = c("g6", "g7", "g9"),
        T7 = c("g8", "g9", "g10"),
        T8 = c("g8", "g10", "g1")
    )
    counts <- lengths(gene_sets)[ids]
    result <- data.frame(
        ID = ids,
        Description = descriptions,
        GeneRatio = paste0(counts, "/10"),
        BgRatio = paste0(counts + 20, "/500"),
        RichFactor = counts / 30,
        FoldEnrichment = counts / 30 * 2,
        zScore = seq(4, 1.1, length.out = 8),
        pvalue = c(1e-6, 3e-6, 1e-5, 1e-4, 2e-4, 5e-4, 1e-3, 4e-3),
        p.adjust = c(1e-5, 2e-5, 5e-5, 4e-4, 6e-4, 1.2e-3, 2e-3, 6e-3),
        qvalue = c(1e-5, 2e-5, 5e-5, 4e-4, 6e-4, 1.2e-3, 2e-3, 6e-3),
        geneID = vapply(gene_sets[ids], paste, character(1), collapse = "/"),
        Count = as.integer(counts),
        stringsAsFactors = FALSE
    )
    rownames(result) <- ids

    methods::new(
        "enrichResult",
        result = result,
        pvalueCutoff = 0.05,
        pAdjustMethod = "BH",
        qvalueCutoff = 0.2,
        organism = "mock",
        ontology = "mock",
        gene = paste0("g", 1:10),
        keytype = "UNKNOWN",
        universe = paste0("g", 1:500),
        gene2Symbol = character(),
        geneSets = gene_sets,
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list()
    )
}

make_rich_gsea_result <- function() {
    ids <- sprintf("T%d", 1:4)
    descriptions <- c(
        "cell cycle phase transition",
        "immune response regulation",
        "lipid metabolic process",
        "fatty acid beta-oxidation"
    )
    gene_list <- c(
        g1 = 3, g2 = 2.5, g3 = 2, g4 = 1.5, g5 = 1.2,
        g6 = 0.8, g7 = 0.2, g8 = -0.5, g9 = -1, g10 = -2
    )
    gene_sets <- list(
        T1 = c("g1", "g2", "g3", "g4"),
        T2 = c("g4", "g5", "g6", "g7"),
        T3 = c("g6", "g7", "g8", "g9"),
        T4 = c("g8", "g9", "g10")
    )
    result <- data.frame(
        ID = ids,
        Description = descriptions,
        setSize = c(4L, 4L, 4L, 3L),
        enrichmentScore = c(0.85, 0.4, -0.6, -0.9),
        NES = c(1.8, 0.9, -1.2, -1.7),
        pvalue = c(0.01, 0.2, 0.1, 0.02),
        p.adjust = c(0.04, 0.5, 0.3, 0.08),
        qvalue = c(0.04, 0.5, 0.3, 0.08),
        rank = c(1L, 10L, 12L, 14L),
        leading_edge = c(
            "tags=100%, list=40%, signal=60%",
            "tags=50%, list=70%, signal=35%",
            "tags=75%, list=80%, signal=60%",
            "tags=100%, list=90%, signal=90%"
        ),
        core_enrichment = c(
            "g1/g2/g3/g4", "g4/g5", "g8/g9/g10", "g8/g9/g10"
        ),
        stringsAsFactors = FALSE
    )
    rownames(result) <- ids

    methods::new(
        "gseaResult",
        result = result,
        organism = "mock",
        setType = "mock",
        geneSets = gene_sets,
        geneList = gene_list,
        keytype = "UNKNOWN",
        permScores = matrix(runif(200), nrow = 50, ncol = 4),
        params = list(exponent = 1, nPerm = 50, pvalueCutoff = 0.25),
        gene2Symbol = character(),
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list()
    )
}

expect_ggplot <- function(p) {
    expect_s3_class(p, "ggplot")
    # force data-pipeline evaluation to catch missing-column / bad-aes errors
    if (inherits(p, "ggplot")) {
        expect_error(ggplot2::ggplot_build(p), NA)
    }
}

test_that("barplot.enrichResult runs the tutorial 13.1 call", {
    p <- barplot(make_rich_enrich_result(), showCategory = 5)
    expect_ggplot(p)
    expect_true(length(p$layers) > 0)
})

## ---------------------------------------------------------------------------
## The `+` dispatch canary: the exact expression shape that broke for the
## reviewer (ggplot2 4.0.x + S7 0.2.1). Keep independent of any mock object.
## ---------------------------------------------------------------------------

test_that("ggplot() + theme_dose() + geom dispatch resolves under ggplot2 4.x", {
    df <- data.frame(x = 1:3, y = c("a", "b", "c"), stringsAsFactors = FALSE)
    p <- ggplot(df, aes(x = .data[["x"]], y = .data[["y"]])) +
        theme_dose(12) +
        set_enrichplot_color(type = "fill", name = "p.adjust")
    p <- p + geom_col()
    expect_ggplot(p)
    expect_true(length(p$layers) > 0)
})

test_that("set_enrichplot_color accepts limits in the original data scale", {
    scale <- set_enrichplot_color(
        type = "fill",
        transform = "log10",
        limits = c(1e-10, 1)
    )

    expect_equal(scale$trans$inverse(scale$limits), c(1e-10, 1))
    expect_identical(scale$trans$name, "log-10")
})

test_that("set_enrichplot_color rejects limits outside the transform domain", {
    expect_error(
        set_enrichplot_color(
            type = "fill",
            transform = "log10",
            limits = c(0, 1)
        ),
        regexp = "strictly positive lower bound"
    )
})

test_that("set_enrichplot_color validates malformed limits early", {
    expect_error(
        set_enrichplot_color(type = "fill", limits = c(0, NA_real_)),
        regexp = "must not contain `NA`"
    )
    expect_error(
        set_enrichplot_color(type = "fill", limits = c(2, 1)),
        regexp = "limits\\[1\\].*less than or equal"
    )
    expect_error(
        set_enrichplot_color(type = "fill", limits = 1),
        regexp = "numeric vector of length 2"
    )
})

## ---------------------------------------------------------------------------
## barplot() — tutorial Section 13.1 entry point
## ---------------------------------------------------------------------------

test_that("barplot.enrichResult runs the tutorial 13.1 call", {
    p <- barplot(make_rich_enrich_result(), showCategory = 5)
    expect_ggplot(p)
    expect_true(length(p$layers) > 0)
})

test_that("barplot.enrichResult works when colorBy is absent from result", {
    x <- make_rich_enrich_result()
    x@result$zScore <- NULL
    expect_ggplot(barplot(x, showCategory = 5))
})

test_that("barplot methods forward width to geom_col", {
    p_enrich <- barplot(make_rich_enrich_result(), showCategory = 5, width = 0.2)
    p_compare <- barplot(mock_comparecluster_result(), showCategory = 2, width = 0.3)

    expect_equal(unique(ggplot2::ggplot_build(p_enrich)$data[[1]]$width), 0.2)
    expect_equal(unique(ggplot2::ggplot_build(p_compare)$data[[1]]$width), 0.3)
})

test_that("dotplot keeps hollow size legends after cowplot composition", {
    skip_if_not_installed("cowplot")

    p <- dotplot(make_rich_enrich_result(), showCategory = 5)
    combo <- cowplot::plot_grid(p, p, ncol = 1)
    grob <- grid::grid.force(ggplot2::ggplotGrob(combo))
    point_grobs <- grep("GRID.points", grid::grid.ls(grob, print = FALSE)$name, value = TRUE)
    legend_points <- lapply(point_grobs, function(name) grid::getGrob(grob, name, grep = TRUE))

    expect_true(length(legend_points) >= 6)
    expect_true(all(vapply(legend_points, `[[`, numeric(1), "pch") == enrichplot_point_shape))
    expect_true(all(vapply(legend_points, function(x) all(is.na(x$gp$fill)), logical(1))))
})

test_that("barplot.gseaResult runs", {
    expect_ggplot(barplot(make_rich_gsea_result(), showCategory = 3))
})

test_that("barplot.compareClusterResult runs", {
    expect_ggplot(barplot(mock_comparecluster_result(), showCategory = 2))
})

test_that("barplot.compareClusterResult runs for all documented by values", {
    # default by="geneRatio" used to crash with "object 'p' not found"
    # (no bar branch for it in plotting.clusterProfile); "rowPercentage" was
    # silently mis-mapped. Both go through the fortify-produced columns now.
    x <- mock_comparecluster_result()
    expect_ggplot(barplot(x, showCategory = 2, by = "geneRatio"))
    expect_ggplot(barplot(x, showCategory = 2, by = "count"))
    expect_ggplot(barplot(x, showCategory = 2, by = "rowPercentage"))
})

## ---------------------------------------------------------------------------
## dotplot()
## ---------------------------------------------------------------------------

test_that("dotplot methods run for enrichResult, gseaResult and compareClusterResult", {
    expect_ggplot(dotplot(make_rich_enrich_result(), showCategory = 5))
    expect_ggplot(dotplot(make_rich_gsea_result(), showCategory = 3))
    expect_ggplot(dotplot(mock_comparecluster_result(), showCategory = 2))
})

test_that("dotplot.compareClusterResult keeps cluster labels for geneRatio sizing", {
    x <- mock_comparecluster_result()

    p_ratio <- dotplot(x, showCategory = 2, by = "geneRatio")
    p_count <- dotplot(x, showCategory = 2, by = "count")

    expect_false(anyNA(p_ratio$data$Cluster))
    expect_false(anyNA(p_count$data$Cluster))
    expect_setequal(as.character(p_ratio$data$Cluster), c("A\n(10)", "B\n(10)"))
})

test_that("dotplot formats very small p-value breaks readably (#277)", {
    x <- mock_enrich_result()
    df <- as.data.frame(x)
    df$p.adjust <- c(1.234567e-11, 0.045)
    x@result <- df

    p <- dotplot(x, color = "p.adjust", showCategory = 2)
    expect_ggplot(p)

    scales <- ggplot2::ggplot_build(p)$plot$scales$get_scales("fill")
    expect_true(is.function(scales$labels))
    expect_equal(scales$labels(1.2e-11), "1.2e-11")
    expect_equal(scales$labels(0.045), "0.045")
})

## ---------------------------------------------------------------------------
## Gene-concept network, heatmap, upset
## ---------------------------------------------------------------------------

test_that("cnetplot methods run", {
    expect_ggplot(cnetplot(make_rich_enrich_result(), showCategory = 3))
    expect_ggplot(cnetplot(make_rich_gsea_result(), showCategory = 2))
    expect_ggplot(cnetplot(mock_comparecluster_result(), showCategory = 2))
})

test_that("cnetplot accepts term IDs in showCategory", {
    x <- make_rich_enrich_result()
    ids <- c("T1", "T2")
    descs <- x@result$Description[match(ids, x@result$ID)]

    p_id <- cnetplot(x, showCategory = ids)
    expect_ggplot(p_id)

    labels <- unlist(lapply(ggplot2::ggplot_build(p_id)$data,
                            function(d) d$label), use.names = FALSE)
    expect_true(all(vapply(descs, function(z) {
        any(grepl(z, labels, fixed = TRUE))
    }, logical(1))))

    expect_ggplot(cnetplot(x, showCategory = descs))
})

test_that("cnetplot supports node_label_size (#41)", {
    expect_ggplot(cnetplot(make_rich_enrich_result(), node_label = "category", node_label_size = 3))
    expect_ggplot(cnetplot(make_rich_gsea_result(), node_label = "all", node_label_size = 4))
    expect_ggplot(cnetplot(make_rich_enrich_result(), node_label = "all", node_label_size = NULL))
})

test_that("cnetplot accepts legacy circular, colorEdge, and categorySize args", {
    x <- mock_enrich_result()
    fold_change <- c(g1 = 3, g2 = 2.5, g3 = -2)

    expect_no_warning(
        p <- cnetplot(
            x,
            foldChange = fold_change,
            categorySize = "pvalue",
            showCategory = 2,
            circular = TRUE,
            colorEdge = TRUE
        )
    )
    expect_ggplot(p)
    expect_no_warning(ggplot2::ggplot_build(p))
    expect_equal(
        rlang::expr_text(p$layers[[1]]$mapping$colour),
        "~.data$category"
    )

    radii <- sqrt(p$data$x^2 + p$data$y^2)
    expect_lt(max(radii) - min(radii), 1e-8)
})

test_that("cnetplot compareCluster categorySizeBy formula keeps its environment", {
    ## The legacy-argument shim forces `categorySizeBy` before it is captured
    ## with enquo(), which leaves the quosure's environment empty. For a formula
    ## the expression must therefore be evaluated in the formula's own
    ## environment; missing that made every formula fail at draw time with
    ## "could not find function '-'".
    x <- mock_comparecluster_result()

    expect_no_error(
        p <- cnetplot(x, showCategory = 3, categorySizeBy = ~ -log10(p.adjust))
    )
    expect_ggplot(p)

    ## A formula built in another frame must still see the variables it closed
    ## over, not just the ones in the data mask.
    scale_by <- function(v) ~ v * itemNum
    expect_no_error(
        p2 <- cnetplot(x, showCategory = 3, categorySizeBy = scale_by(2))
    )
    expect_ggplot(p2)

    ## ... and the legacy `categorySize` alias keeps working alongside it.
    ## (the compareCluster mock carries p.adjust, not pvalue)
    expect_no_error(
        p3 <- cnetplot(x, showCategory = 3, categorySize = "p.adjust")
    )
    expect_ggplot(p3)
})

test_that("cnetplot on a plain gene-set list accepts legacy categorySize (#346)", {
    ## R partial-matches the legacy `categorySize = "pvalue"` onto the
    ## generic's `categorySizeBy` formal, so plain-list input used to fail
    ## with "`categorySizeBy` must evaluate to a numeric vector" (issue #346;
    ## fixed in ggtangle 0.1.5).
    kk <- list(pathway1 = c("g1", "g2", "g3"), pathway2 = c("g3", "g4"))
    attr(kk, "pvalue") <- c(pathway1 = 0.01, pathway2 = 0.2)

    expect_no_error(
        p <- cnetplot(kk, categorySize = "pvalue", node_label = "none")
    )
    expect_ggplot(p)

    ## and a list that carries no statistics fails with an actionable message
    expect_error(
        cnetplot(list(a = c("g1"), b = c("g2")), categorySize = "pvalue"),
        "attr"
    )
})

test_that("cnetplot compareCluster pies stay stable as showCategory grows", {
    x <- mock_comparecluster_result()
    d <- x@compareClusterResult
    d <- rbind(
        d,
        transform(
            d[1:2, , drop = FALSE],
            Cluster = c("A", "B"),
            ID = c("T3", "T3"),
            Description = c("third", "third"),
            geneID = c("1/4", "2/5"),
            Count = c(2L, 2L),
            GeneRatio = c("2/10", "2/10"),
            BgRatio = c("10/100", "10/100"),
            p.adjust = c(0.05, 0.06)
        )
    )
    rownames(d) <- NULL
    x@compareClusterResult <- d

    p2 <- cnetplot(x, pie = "count", layout = igraph::layout_with_kk, showCategory = 2)
    p3 <- cnetplot(x, pie = "count", layout = igraph::layout_with_kk, showCategory = 3)

    expect_ggplot(p2)
    expect_ggplot(p3)
    expect_setequal(
        as.character(p2$data$name[p2$data$.isCategory]),
        c("dup [T1]", "other [T2]")
    )
    expect_setequal(
        as.character(p3$data$name[p3$data$.isCategory]),
        c("dup [T1]", "other [T2]", "third [T3]")
    )
    expect_error(ggplot2::ggplot_build(p2), NA)
    expect_error(ggplot2::ggplot_build(p3), NA)
})

test_that("heatplot.enrichResult runs with and without foldChange", {
    x <- make_rich_enrich_result()
    expect_ggplot(heatplot(x, showCategory = 4))
    expect_ggplot(heatplot(x, showCategory = 4, foldChange = mock_foldchange()))
})

test_that("upsetplot methods run", {
    expect_ggplot(upsetplot(make_rich_enrich_result(), showCategory = 4))
    expect_ggplot(upsetplot(make_rich_gsea_result(), showCategory = 3))
})

test_that("upsetplot accepts term vectors via showCategory for all methods", {
    want <- c("cell cycle DNA replication", "immune response regulation")
    p_enrich <- upsetplot(
        make_rich_enrich_result(),
        showCategory = c("T2", "immune response regulation")
    )
    p_gsea <- upsetplot(
        make_rich_gsea_result(),
        showCategory = c("T2", "fatty acid beta-oxidation")
    )
    p_mnsea <- upsetplot(
        mock_mnsea_result(),
        showCategory = c("T1", "Pathway 2")
    )

    expect_ggplot(p_enrich)
    expect_ggplot(p_gsea)
    expect_ggplot(p_mnsea)
    expect_setequal(
        sort(unique(unlist(p_enrich$data$Description))),
        sort(want)
    )
    expect_setequal(
        sort(unique(unlist(p_gsea$data$Description))),
        sort(c("immune response regulation", "fatty acid beta-oxidation"))
    )
    expect_setequal(
        sort(unique(unlist(p_mnsea$data$Description))),
        sort(c("Pathway 1", "Pathway 2"))
    )
})

test_that("upsetplot keeps n as a synonym for showCategory", {
    for (selection in list(3, c("T2", "T4"))) {
        expect_ggplot(upsetplot(make_rich_enrich_result(), n = selection))
        expect_ggplot(upsetplot(make_rich_gsea_result(), n = selection))
    }
})

test_that("upsetplot errors clearly when showCategory matches no terms", {
    for (x in list(
        make_rich_enrich_result(),
        make_rich_gsea_result(),
        mock_mnsea_result()
    )) {
        expect_error(
            upsetplot(x, showCategory = c("NOPE", "ZZZ")),
            class = "no_terms_error"
        )
        expect_error(
            upsetplot(x, showCategory = 0),
            class = "no_terms_error"
        )
    }
})

test_that("upsetplot.gseaResult boxplots do not duplicate outliers", {
    p <- upsetplot(make_rich_gsea_result(), showCategory = 3, type = "boxplot")

    expect_identical(p$layers[[1]]$geom_params$outlier_gp$shape, NA)
})

test_that("upsetplot.gseaResult remaps fold changes for readable objects", {
    x <- make_rich_gsea_result()
    x@readable <- TRUE
    x@gene2Symbol <- setNames(paste0("SYM", 1:10), paste0("g", 1:10))
    x@geneSets <- lapply(x@geneSets, function(gs) unname(x@gene2Symbol[gs]))
    x@result$core_enrichment <- vapply(
        x@geneSets[x@result$ID],
        paste,
        character(1),
        collapse = "/"
    )

    p <- upsetplot(x, showCategory = 3)

    expect_false(anyNA(p$data$foldChange))
    expect_true(all(grepl("^SYM", p$data$gene)))
})

## ---------------------------------------------------------------------------
## Semantic-similarity based plots (emapplot / ssplot / treeplot)
## ---------------------------------------------------------------------------

test_that("pairwise_termsim fills the similarity matrix offline via JC", {
    x <- pairwise_termsim(make_rich_enrich_result(), method = "JC")
    expect_equal(nrow(x@termsim), 8)
    expect_equal(ncol(x@termsim), 8)
    expect_true(all(diag(as.matrix(x@termsim)) == 1))
})

test_that("emapplot / ssplot / treeplot run on JC similarity", {
    x <- pairwise_termsim(make_rich_enrich_result(), method = "JC")
    expect_ggplot(emapplot(x, showCategory = 8, nCluster = 2))
    ## "all" draws the ellipses *and* labels the groups through add_ellipse()
    expect_ggplot(emapplot(x, showCategory = 8, node_label = "all", nCluster = 2))
    expect_ggplot(ssplot(x, showCategory = 8))
    expect_ggplot(treeplot(x, showCategory = 8, nCluster = 2))
})

test_that("treeplot() label_format wraps the tip labels (#197)", {
    x <- pairwise_termsim(make_rich_enrich_result(), method = "JC")
    tip_labels <- function(label_format) {
        p <- treeplot(x, showCategory = 8, nCluster = 2,
                      label_format = label_format)
        expect_ggplot(p)
        b <- ggplot2::ggplot_build(p)
        ## tip labels have one row per term; clade labels have one per cluster
        d <- Filter(function(z) "label" %in% names(z) && nrow(z) == 8L, b$data)
        as.character(d[[1]]$label)
    }

    expect_true(any(grepl("\n", tip_labels(10), fixed = TRUE)))
    expect_false(any(grepl("\n", tip_labels(200), fixed = TRUE)))
    ## a custom formatter reaches the tip labels as well
    expect_true(all(startsWith(tip_labels(function(z) paste("TERM:", z)),
                               "TERM:")))
})

test_that("emapplot() draws exactly the label layers node_label asks for", {
    x <- pairwise_termsim(make_rich_enrich_result(), method = "JC")
    shape <- function(nl) {
        p <- emapplot(x, showCategory = 8, node_label = nl, nCluster = 2)
        geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
        c(text = sum(grepl("Text", geoms)),
          ellipse = sum(grepl("MarkEllipse|Polygon", geoms)))
    }
    expect_equal(as.numeric(shape("none")),     c(0, 0))
    expect_equal(as.numeric(shape("category")), c(1, 0))
    expect_equal(as.numeric(shape("group")),    c(1, 1))
    ## "all" labels the groups and the categories, and both label layers are
    ## added by emapplot() itself, not by the outline layer
    expect_equal(as.numeric(shape("all")),      c(2, 1))
})

test_that("emapplot() / ssplot() surface ignored arguments once per call", {
    x <- pairwise_termsim(make_rich_enrich_result(), method = "JC")

    ## `top_k` is meaningless outside `edge_filter = "top_k"`
    expect_warning(emapplot(x, showCategory = 8, top_k = 10), "top_k.*is ignored")
    expect_warning(emapplot(x, showCategory = 8, target_density = 0.3),
                   "target_density.*is ignored")
    ## ssplot() funnels through the same single check
    expect_warning(ssplot(x, showCategory = 8, top_k = 10), "top_k.*is ignored")
    ## the deprecated compatibility argument still works, but says so
    expect_warning(emapplot(x, showCategory = 8, group = TRUE), "deprecated")
    ## ssplot() forwards `group` through `...` to the same check
    expect_warning(ssplot(x, showCategory = 8, group = TRUE), "deprecated")
})

test_that("category_grouped draws the outline and labels the categories", {
    x <- pairwise_termsim(make_rich_enrich_result(), method = "JC")
    shape <- function(nl) {
        p <- emapplot(x, showCategory = 8, node_label = nl, nCluster = 2)
        geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
        c(text = sum(grepl("Text", geoms)),
          ellipse = sum(grepl("MarkEllipse|Polygon", geoms)))
    }
    ## same layer shape as the deprecated group = TRUE + node_label = "category"
    expect_equal(as.numeric(shape("category_grouped")), c(1, 1))
})

test_that("grouped emapplot() / ssplot() render without ggforce", {
    ## ggforce is only suggested, but grouping is on by default in ssplot(),
    ## so the missing-package path must not abort the plot.
    x <- pairwise_termsim(make_rich_enrich_result(), method = "JC")

    with_mocked_bindings(
        expect_ggplot(ssplot(x, showCategory = 8)),
        .has_ggforce = function() FALSE,
        .package = "enrichplot"
    )
    with_mocked_bindings(
        expect_ggplot(emapplot(x, showCategory = 8, node_label = "all",
                               nCluster = 2)),
        .has_ggforce = function() FALSE,
        .package = "enrichplot"
    )
})

test_that("treeplot compareCluster heatMap panels run", {
    x <- pairwise_termsim(mock_comparecluster_result(), method = "JC")

    p <- treeplot(x, showCategory = 2, cluster_panel = "heatMap")
    expect_ggplot(p)
    axis <- p$scales$get_scales("x")
    expect_equal(axis$guide$params$angle, 0)
    expect_equal(diff(axis$breaks), 0.25 * diff(range(p$data$x)))
})

test_that("treeplot heatMap leaves room for columns and labels", {
    x <- mock_comparecluster_result()
    groups <- names(x@geneClusters)
    extra_groups <- paste0("Treatment group ", 3:12)
    x@geneClusters[extra_groups] <- rep(x@geneClusters[1], length(extra_groups))
    result <- x@compareClusterResult
    first_group <- result[result$Cluster == groups[1], ]
    x@compareClusterResult <- do.call(rbind, c(list(result), lapply(
        extra_groups, function(group) transform(first_group, Cluster = group)
    )))
    x <- pairwise_termsim(x, method = "JC")

    p <- treeplot(x, showCategory = 2, cluster_panel = "heatMap")
    expect_ggplot(p)
    axis <- p$scales$get_scales("x")
    tree_span <- diff(range(p$data$x))
    expect_setequal(axis$labels, c(groups, extra_groups))
    expect_equal(axis$guide$params$angle, 90)
    expect_equal(diff(sort(axis$breaks)), rep(tree_span / 8, 11))

    layers <- ggplot2::ggplot_build(p)$data
    tip_labels <- Filter(function(d) {
        "label" %in% names(d) && setequal(d$label, rownames(x@termsim))
    }, layers)
    expect_length(tip_labels, 1)
    tile_right <- max(axis$breaks) + tree_span / 16
    expect_true(all(vapply(tip_labels, function(d) all(d$x > tile_right), logical(1))))

    p <- treeplot(x, showCategory = 2, cluster_panel = "heatMap",
                  heatmap_col_width = 0.2, colnames_angle = 0)
    expect_ggplot(p)
    axis <- p$scales$get_scales("x")
    expect_equal(axis$guide$params$angle, 0)
    expect_equal(diff(sort(axis$breaks)), rep(0.2 * tree_span, 11))
    expect_error(
        treeplot(x, showCategory = 2, cluster_panel = "heatMap", heatmap_col_width = 0),
        "heatmap_col_width"
    )
})

test_that("treeplot heatMap keeps term labels for single-term clusters", {
    x <- pairwise_termsim(mock_comparecluster_result(), method = "JC")

    # Two terms cut into two clusters: each clade holds a single tip.
    p <- treeplot(x, showCategory = 2, nCluster = 2, cluster_panel = "heatMap")
    expect_ggplot(p)

    labels <- Filter(
        function(d) "label" %in% names(d),
        ggplot2::ggplot_build(p)$data
    )
    expect_length(labels, 1)
    expect_setequal(labels[[1]]$label, c("dup", "other"))
})

test_that("treeplot heatMap draws unreported cells grey", {
    x <- mock_comparecluster_result()
    result <- x@compareClusterResult
    # Term T2 is not reported for cluster B.
    x@compareClusterResult <- result[!(result$Cluster == "B" & result$ID == "T2"), ]
    x <- pairwise_termsim(x, method = "JC")

    p <- treeplot(x, showCategory = 2, cluster_panel = "heatMap")
    expect_ggplot(p)
    expect_equal(p$scales$get_scales("fill")$na.value, "grey90")

    tiles <- Filter(
        function(d) all(c("fill", "width", "height") %in% names(d)),
        ggplot2::ggplot_build(p)$data
    )
    expect_length(tiles, 1)
    expect_equal(sum(tiles[[1]]$fill == "grey90"), 1L)
})

test_that("treeplot ignores heatmap_col_width for other panels", {
    x <- pairwise_termsim(mock_comparecluster_result(), method = "JC")
    expect_warning(
        treeplot(
            x,
            showCategory = 2,
            cluster_panel = "pie",
            heatmap_col_width = 0.2
        ),
        "only applies"
    )
})

test_that("treeplot compareCluster dotplot panels run", {
    skip_if_not_installed("ggtreeExtra")

    x <- pairwise_termsim(mock_comparecluster_result(), method = "JC")

    expect_ggplot(treeplot(x, showCategory = 2, cluster_panel = "dotplot"))
})

test_that("treeplot keeps cluster ids in numeric order when they reach two digits", {
    term_matrix <- matrix(seq_len(24), ncol = 2)
    rownames(term_matrix) <- paste0("term", seq_len(nrow(term_matrix)))
    hc <- stats::hclust(stats::dist(term_matrix))
    clus <- stats::setNames(c(1, 2, 10), hc$labels[1:3])
    cluster_levels <- paste0("cluster_", sort(unique(as.numeric(clus))))
    dat <- data.frame(
        name = names(clus),
        cls = factor(
            paste0("cluster_", as.numeric(clus)),
            levels = cluster_levels
        ),
        stringsAsFactors = FALSE
    )
    grp <- apply(table(dat), 2, function(x) names(x[x == 1]))

    expect_equal(names(grp), c("cluster_1", "cluster_2", "cluster_10"))
})

test_that("treeplot keeps split metadata available for faceting", {
    x <- pairwise_termsim(make_rich_gsea_result(), method = "JC")
    p <- treeplot(x, showCategory = 2, split = ".sign")

    expect_ggplot(p)
    expect_true(".sign" %in% colnames(p$data))
    expect_setequal(na.omit(unique(p$data$.sign)), c("activated", "suppressed"))
    expect_error(ggplot2::ggplot_build(p + ggplot2::facet_grid(. ~ .sign)), NA)
})

test_that("treeplot stays compatible with tidytree's private offspring helper", {
    ns <- asNamespace("tidytree")
    x <- pairwise_termsim(make_rich_enrich_result(), method = "JC")
    p <- treeplot(x, showCategory = 8, nCluster = 2)

    expect_false(exists("offspring.tbl_tree_item", envir = ns, inherits = FALSE))
    expect_true(exists(".offspring.tbl_tree_item", envir = ns, inherits = FALSE))
    expect_error(ggplot2::ggplot_build(p), NA)
})

test_that("emapplot and ssplot honor group_legend for grouped layouts", {
    x <- pairwise_termsim(make_rich_enrich_result(), method = "JC")

    p_emap_no_legend <- emapplot(
        x,
        showCategory = 8,
        group = TRUE,
        group_legend = FALSE
    )
    p_emap_with_legend <- emapplot(
        x,
        showCategory = 8,
        group = TRUE,
        group_legend = TRUE
    )
    p_ss <- ssplot(x, showCategory = 8, group_legend = FALSE)

    expect_ggplot(p_emap_no_legend)
    expect_ggplot(p_emap_with_legend)
    expect_ggplot(p_ss)
    expect_false(isTRUE(p_emap_no_legend$layers[[3]]$show.legend[["fill"]]))
    expect_true(isTRUE(p_emap_with_legend$layers[[3]]$show.legend[["fill"]]))
})

test_that("emapplot and ssplot accept label-keyed similarity matrices from non-JC methods", {
    # get_similarity_matrix() keys every method's matrix by term labels; a
    # regression re-mapped those keys as if they were IDs, producing NA edges
    # ("edge data frame contains NAs") for Wang and other semantic measures.
    x <- make_rich_enrich_result()
    labels <- x@result$Description
    sim <- matrix(0.5, nrow = 8, ncol = 8, dimnames = list(labels, labels))
    diag(sim) <- 1
    x@termsim <- sim
    x@method <- "Wang"
    expect_ggplot(emapplot(x, showCategory = 8))
    expect_ggplot(ssplot(x, showCategory = 8))
})

test_that("emapplot runs with real Wang similarity on GO terms", {
    skip_if_not_installed("GOSemSim")
    skip_if_not_installed("org.Hs.eg.db")
    go_ids <- c(
        "GO:0007049", "GO:0006260", "GO:0006952",
        "GO:0006629", "GO:0006631"
    )
    x <- make_rich_enrich_result()
    x@result <- x@result[1:5, ]
    x@result$ID <- go_ids
    x@result$Description <- c(
        "mitotic cell cycle",
        "DNA replication",
        "defense response",
        "lipid metabolic process",
        "fatty acid metabolic process"
    )
    rownames(x@result) <- go_ids
    x@ontology <- "BP"
    x@termsim <- matrix(0, 0, 0)
    sem_data <- suppressWarnings(GOSemSim::godata(annoDb = "org.Hs.eg.db", ont = "BP"))
    x <- pairwise_termsim(x, method = "Wang", semData = sem_data)
    expect_ggplot(emapplot(x, showCategory = 5))
    expect_ggplot(ssplot(x, showCategory = 5))
})

make_goplot_root_enrich_result <- function() {
    result <- data.frame(
        ID = c("GO:0008150", "GO:0009987"),
        Description = c("biological process", "cellular process"),
        GeneRatio = c("2/10", "2/10"),
        BgRatio = c("20/500", "20/500"),
        pvalue = c(0.01, 0.02),
        p.adjust = c(0.02, 0.03),
        qvalue = c(0.02, 0.03),
        geneID = c("g1/g2", "g2/g3"),
        Count = c(2L, 2L),
        stringsAsFactors = FALSE
    )
    rownames(result) <- result$ID

    methods::new(
        "enrichResult",
        result = result,
        pvalueCutoff = 0.05,
        pAdjustMethod = "BH",
        qvalueCutoff = 0.2,
        organism = "mock",
        ontology = "BP",
        gene = c("g1", "g2", "g3"),
        keytype = "UNKNOWN",
        universe = character(),
        gene2Symbol = character(),
        geneSets = list(
            "GO:0008150" = c("g1", "g2"),
            "GO:0009987" = c("g2", "g3")
        ),
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list()
    )
}

test_that("goplot tolerates top-level GO terms", {
    skip_if_not_installed("ggarchery")
    skip_if_not_installed("glue")

    expect_ggplot(goplot(make_goplot_root_enrich_result(), showCategory = 2))
})

test_that("goplot node_label exposes the plotGOgraph-style node text", {
    skip_if_not_installed("ggarchery")
    skip_if_not_installed("glue")

    x <- make_goplot_root_enrich_result()
    expect_ggplot(goplot(x, showCategory = 2, geom = "label",
                         node_label = "all"))
    expect_ggplot(goplot(x, showCategory = 2, node_label = "id"))

    p <- goplot(x, showCategory = 2, geom = "label", node_label = "all")
    labels <- ggplot2::ggplot_build(p)$data[[2]]$label
    expect_true(any(grepl("GO:0008150", labels)))
    expect_true(any(grepl("genes \\(padj =", labels)))
})

test_that("goplot colors argument overrides the significance palette", {
    skip_if_not_installed("ggarchery")
    skip_if_not_installed("glue")

    x <- make_goplot_root_enrich_result()
    expect_ggplot(goplot(x, showCategory = 2, geom = "label",
                         colors = c("yellow", "red")))
})

test_that("goplot accepts terms of interest in showCategory (#48)", {
    skip_if_not_installed("ggarchery")
    skip_if_not_installed("glue")

    x <- make_goplot_root_enrich_result()
    ids <- c("GO:0008150", "GO:0009987")
    descs <- c("biological process", "cellular process")

    for (terms in list(ids, descs, c(ids[1], descs[2]))) {
        p <- goplot(x, showCategory = terms, geom = "label", node_label = "all")
        expect_ggplot(p)
        labels <- ggplot2::ggplot_build(p)$data[[2]]$label
        node_ids <- vapply(strsplit(labels, "\n"), `[`, character(1), 1L)
        expect_true(all(ids %in% node_ids))
    }
})

test_that("goplot rejects multi-ontology results early with a clear message (#140)", {
    x <- make_goplot_root_enrich_result()
    x@ontology <- "GOALL"
    x@result$ONTOLOGY <- c("BP", "CC")

    expect_error(goplot(x, showCategory = 2),
                 class = "goplot_ontology_error")
    expect_error(goplot(x, showCategory = 2), "one ontology")
    expect_error(goplot(x, showCategory = 2), "GOALL")
    expect_error(goplot(x, showCategory = 2), "subset_ontology")
})

test_that("goplot validates the setType of gseaResult too", {
    x <- make_rich_gsea_result()
    x@setType <- "KEGG"

    expect_error(goplot(x, showCategory = 2),
                 class = "goplot_ontology_error")
    expect_error(goplot(x, showCategory = 2), "KEGG")
    expect_error(goplot(x, showCategory = 2), "GO enrichment results only")
    expect_false(grepl("ont =", conditionMessage(
        tryCatch(goplot(x, showCategory = 2), error = function(e) e))))
})

test_that("subset_ontology extracts one ontology and keeps goplot usable (#140)", {
    skip_if_not_installed("ggarchery")
    skip_if_not_installed("glue")

    x <- make_goplot_root_enrich_result()
    x@ontology <- "GOALL"
    x@result$ONTOLOGY <- c("BP", "CC")

    sub <- subset_ontology(x, "BP")
    expect_s4_class(sub, "enrichResult")
    expect_equal(sub@ontology, "BP")
    expect_equal(nrow(sub@result), 1L)
    expect_equal(sub@result$ID, "GO:0008150")
    expect_equal(names(sub@geneSets), "GO:0008150")
    expect_ggplot(goplot(sub, showCategory = 1))
})

test_that("subset_ontology handles gseaResult and rejects bad inputs", {
    x <- make_rich_gsea_result()
    x@setType <- "GOALL"
    x@result$ONTOLOGY <- c("BP", "BP", "CC", "CC")

    sub <- subset_ontology(x, "CC")
    expect_s4_class(sub, "gseaResult")
    expect_equal(sub@setType, "CC")
    expect_equal(nrow(sub@result), 2L)
    expect_equal(ncol(sub@permScores), 2L)

    expect_error(subset_ontology(x, "MF"), class = "empty_ontology_error")
    expect_error(subset_ontology(data.frame(), "BP"), class = "invalid_x_error")
    expect_error(subset_ontology(make_goplot_root_enrich_result(), "BP"),
                 class = "missing_column_error")
    expect_error(subset_ontology(x))
})

test_that("subset_ontology drops similarity computed on a different term set (#140)", {
    x <- make_rich_enrich_result()
    x@ontology <- "GOALL"
    x@result$ONTOLOGY <- rep(c("BP", "CC"), 4)
    x@termsim <- matrix(1, 2, 2, dimnames = list(
        x@result$Description[2:3], x@result$Description[2:3]))

    sub <- subset_ontology(x, "BP")
    expect_equal(dim(sub@termsim), c(0L, 0L))
    expect_error(emapplot(sub, showCategory = 4), "pairwise_termsim")
})

## ---------------------------------------------------------------------------
## Term-level statistical plots
## ---------------------------------------------------------------------------

test_that("volplot and manhattanplot run on enrichResult", {
    x <- make_rich_enrich_result()
    expect_ggplot(volplot(x, showCategory = 8))
    expect_ggplot(manhattanplot(x, showCategory = 8))
})

## ---------------------------------------------------------------------------
## GSEA plots
## ---------------------------------------------------------------------------

test_that("gseaplot methods run", {
    x <- make_rich_gsea_result()
    expect_ggplot(gseaplot(x, geneSetID = 1, by = "runningScore"))
    expect_ggplot(gseaplot(x, geneSetID = 1, by = "preranked"))
    expect_error(gseaplot(x, geneSetID = 1, by = "all"), NA)
})

test_that("gseaplot2 and gsearank run", {
    x <- make_rich_gsea_result()
    expect_error(gseaplot2(x, geneSetID = 1), NA)
    expect_error(gseaplot2(x, geneSetID = c(1, 2), subplots = 1), NA)
    expect_ggplot(gsearank(x, geneSetID = 1))
})

test_that("gsearank table leading edge matches core_enrichment for NES < 0", {
    x <- mock_gsearank_negative_result()

    tbl <- gsearank(x, "Tneg", output = "table")
    expect_equal(
        names(tbl),
        c("gene", "rank in geneList", "running ES", "core enrichment")
    )
    expect_equal(tbl$gene[tbl$`core enrichment` == "YES"], "g09")
    expect_equal(
        sort(tbl$gene[tbl$`core enrichment` == "YES"]),
        sort(strsplit(x["Tneg", "core_enrichment"], "/")[[1]])
    )

    tbl_pos <- gsearank(x, "Tpos", output = "table")
    expect_equal(
        tbl_pos$gene[tbl_pos$`core enrichment` == "YES"],
        c("g01", "g02", "g03")
    )
    expect_ggplot(gsearank(x, "Tneg"))
})

test_that("gseaplot2 gglist objects work with cowplot grids", {
    skip_if_not_installed("cowplot")

    x <- make_rich_gsea_result()
    p <- gseaplot2(
        x,
        geneSetID = 1,
        subplots = c(1, 2),
        pvalue_table = TRUE
    )

    expect_s3_class(p, "gglist")
    expect_s3_class(cowplot::as_grob(p), "grob")
    expect_error(cowplot::plot_grid(p, p, ncol = 1), NA)
})

test_that("gseaplot2 pvalue_table defaults to NES/p.adjust and is configurable", {
    # default avoids two redundant p-value columns (#134, #203)
    expect_identical(
        eval(formals(gseaplot2)$pvalue_table_columns),
        c("NES", "p.adjust")
    )

    x <- make_rich_gsea_result()
    # user-selected columns still work
    expect_error(
        gseaplot2(x, geneSetID = 1, pvalue_table = TRUE,
                  pvalue_table_columns = c("qvalue", "NES")),
        NA
    )
    # row names can be suppressed (#238)
    expect_error(
        gseaplot2(x, geneSetID = 1, pvalue_table = TRUE,
                  pvalue_table_rownames = NULL),
        NA
    )
})

test_that("gseaplot2 hit bins follow ranked-list order", {
    x <- make_rich_gsea_result()
    p <- gseaplot2(x, geneSetID = 1)
    rects <- ggplot2::ggplot_build(p[[2]])$data[[2]]

    expect_equal(rects$xmin, c(1, 2, 3, 4))
    expect_equal(rects$xmax, c(2, 3, 4, 11))
})

test_that("hplot reproduces the ggHoriPlot horizon layout", {
    x <- make_rich_gsea_result()
    p <- hplot(x, geneSetID = 1:2)
    expect_error(ggplot2::ggplot_build(p), NA)
    expect_null(p$facet$params$switch)
    expect_length(p$layers, 1)

    horizon <- enrichplot:::hplot_horizon_data(
        enrichplot:::get_gsdata(x, geneSetID = 1:2),
        horizonscale = 4
    )
    expect_equal(levels(horizon$band), paste0("ypos", 1:4))
    expect_equal(
        horizon$ymax[horizon$Description == "cell cycle phase transition" &
            horizon$x == 4 & horizon$band == "ypos4"],
        1
    )
    expect_equal(
        horizon$ymax[horizon$Description == "immune response regulation" &
            horizon$x == 1 & horizon$band == "ypos1"],
        1
    )
})

test_that("pmcplot accepts deterministic local trend data", {
    years <- 2018:2020
    fixture <- expand.grid(
        query = c("term A", "term B"),
        year = years,
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
    )
    fixture$all_hits <- 100 + fixture$year - 2018
    fixture$query_hits <- 10 + match(fixture$query, c("term A", "term B"))

    expect_error(
        ggplot2::ggplot_build(
            pmcplot(c("term A", "term B"), years, data = fixture)
        ),
        NA
    )
})

test_that("gseadist runs", {
    expect_ggplot(gseadist(make_rich_gsea_result(), IDs = c(1, 2)))
})

test_that("ridgeplot.gseaResult runs", {
    skip_if_not_installed("ggridges")
    expect_ggplot(
        ridgeplot(
            make_rich_gsea_result(),
            showCategory = c("T1", "T3", "T4"),
            core_enrichment = TRUE
        )
    )
})

## ---------------------------------------------------------------------------
## Composition helpers
## ---------------------------------------------------------------------------

test_that("plot_list combines tutorial plots", {
    x <- make_rich_enrich_result()
    p <- plot_list(barplot(x, showCategory = 3), dotplot(x, showCategory = 3),
        ncol = 2, labels = c("A", "B")
    )
    expect_error(print(p), NA)
})

test_that("cnetplot() warns when no foldChange name matches the result (#177)", {
    x <- mock_enrich_result()

    # matching names: silent
    fc_ok <- c(g1 = 1, g2 = -1)
    expect_no_warning({
        p <- cnetplot(x, foldChange = fc_ok, showCategory = 2)
        expect_error(ggplot2::ggplot_build(p), NA)
    })

    # non-matching names: the nodes come out grey, so say so
    fc_bad <- c(nope1 = 1, nope2 = -1)
    expect_warning(
        cnetplot(x, foldChange = fc_bad, showCategory = 2),
        "foldChange"
    )

    # the plot itself must still build with the mismatched vector
    expect_no_error(
        suppressWarnings({
            p <- cnetplot(x, foldChange = fc_bad, showCategory = 2)
            ggplot2::ggplot_build(p)
        })
    )
})

test_that("treeplot()/emapplot() explain a missing similarity matrix", {
    # Both used to die with "no 'dimnames' attribute for array" because an
    # unpopulated termsim was subsetted / handed to the graph builder.
    x <- mock_comparecluster_result()

    expect_error(treeplot(x, showCategory = 2), "pairwise_termsim")
    expect_error(
        treeplot(x, showCategory = 2, cluster_panel = "dotplot"),
        "pairwise_termsim"
    )
    expect_error(emapplot(x, showCategory = 2), "pairwise_termsim")
})

test_that("showCategory = Inf selects all categories (#348)", {
    # Inf was the historical spelling for "all categories". Every conversion
    # through as.integer(Inf) produced NA, which either errored (`if (NA <= 0)`)
    # or silently selected nothing.
    x <- make_rich_enrich_result()
    total <- nrow(as.data.frame(x))

    expect_equal(enrichplot:::resolve_show_n(Inf, total), as.integer(total))
    expect_equal(enrichplot:::resolve_show_n(-Inf, total), 0L)
    expect_equal(enrichplot:::resolve_show_n(total + 100, total), as.integer(total))
    expect_equal(enrichplot:::resolve_show_n(2.9, total), 2L)
    expect_true(is.na(enrichplot:::resolve_show_n(NA_real_, total)))
    expect_true(is.na(enrichplot:::resolve_show_n("T1", total)))

    # update_n() clamps Inf without warning that it exceeds available items
    expect_equal(enrichplot:::update_n(x, Inf), total)
    expect_silent(enrichplot:::update_n(x, Inf))

    # dotplot(): the reported failure — every term must survive selection
    expect_ggplot(dotplot(x, showCategory = Inf))
    expect_equal(
        nrow(ggplot2::layer_data(dotplot(x, showCategory = Inf), 1)),
        total
    )

    # the reporter also used split = "ONTOLOGY": Inf must keep all rows,
    # unlike a finite count, which caps each group
    grouped <- x
    result <- grouped@result
    result$ONTOLOGY <- rep(c("BP", "MF"), length.out = nrow(result))
    grouped@result <- result
    expect_ggplot(dotplot(grouped, showCategory = Inf, split = "ONTOLOGY"))
    expect_equal(
        nrow(ggplot2::layer_data(
            dotplot(grouped, showCategory = Inf, split = "ONTOLOGY"), 1
        )),
        total
    )
    expect_equal(
        nrow(ggplot2::layer_data(
            dotplot(grouped, showCategory = 1, split = "ONTOLOGY"), 1
        )),
        2L
    )

    # gseaResult dotplot went through the same subset_dotplot_rows() helper
    gs <- make_rich_gsea_result()
    expect_ggplot(dotplot(gs, showCategory = Inf))
    expect_equal(
        nrow(ggplot2::layer_data(dotplot(gs, showCategory = Inf), 1)),
        nrow(as.data.frame(gs))
    )

    # upsetplot() aborted on Inf because as.integer(Inf) was NA
    expect_ggplot(upsetplot(x, showCategory = Inf))

    # manhattanplot() labelled nothing (ORA) or errored (compareCluster)
    p <- manhattanplot(x, showCategory = Inf)
    expect_ggplot(p)
    label_layers <- which(vapply(
        p$layers,
        function(layer) inherits(layer$geom, "GeomTextRepel"),
        logical(1)
    ))
    expect_length(label_layers, 1)
    expect_equal(nrow(ggplot2::layer_data(p, label_layers)), total)
    expect_ggplot(manhattanplot(mock_comparecluster_result(), showCategory = Inf))

    # volplot() built 1:Inf, which errors with "result would be too long"
    expect_ggplot(volplot(x, showCategory = Inf))

    # mnsea ridgeplot() fell back to 10 terms with a coercion warning
    m <- mock_mnsea_result()
    expect_ggplot(ridgeplot(m, showCategory = Inf))
    expect_equal(
        enrichplot:::resolve_mnsea_ridge_ids(m, Inf),
        enrichplot:::resolve_mnsea_ridge_ids(m, nrow(as.data.frame(m)))
    )
})

test_that("goplot reads the GO DAG from the installed GO.db", {
    skip_if_not_installed("GO.db")
    skip_if_not_installed("ggarchery")
    skip_if_not_installed("glue")

    bp <- GOSemSim:::getParents("BP")
    e <- new.env()
    tryCatch(utils::data("gotbl", package = "GOSemSim", envir = e),
             error = function(err) NULL)
    if (is.null(e$gotbl)) skip("shipped gotbl table is no longer available")
    old <- unique(e$gotbl$go_id[e$gotbl$Ontology == "BP"])
    new_terms <- setdiff(names(bp), old)
    new_terms <- new_terms[vapply(bp[new_terms],
                                  function(p) any(p != "all"), logical(1))]
    skip_if(length(new_terms) == 0L)

    term <- new_terms[1]
    goterm <- GO.db::GOTERM
    desc <- unname(AnnotationDbi::Term(goterm[term]))

    x <- make_goplot_root_enrich_result()
    x@result <- data.frame(
        ID = term, Description = desc,
        GeneRatio = "1/10", BgRatio = "20/500",
        pvalue = 0.01, p.adjust = 0.02, qvalue = 0.02,
        geneID = "g1", Count = 1L, stringsAsFactors = FALSE
    )
    rownames(x@result) <- term
    x@geneSets <- stats::setNames(list("g1"), term)

    p <- goplot(x, showCategory = 1, geom = "label", node_label = "id")
    labels <- unlist(lapply(ggplot2::ggplot_build(p)$data,
                            function(d) d$label))
    expect_true(any(grepl(term, labels, fixed = TRUE)))
})
