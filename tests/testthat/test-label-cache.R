expect_built_ggplot <- function(p) {
    testthat::expect_s3_class(p, "ggplot")
    testthat::expect_error(ggplot2::ggplot_build(p), NA)
}

make_label_result <- function() {
    ids <- sprintf("T%d", 1:8)
    descriptions <- c(
        "cell cycle phase transition", "cell cycle DNA replication",
        "mitotic cell cycle process", "immune response regulation",
        "innate immune response", "cytokine signaling pathway",
        "lipid metabolic process", "fatty acid beta-oxidation"
    )
    gene_sets <- setNames(lapply(1:8, function(i) paste0("g", 1:4)), ids)
    counts <- lengths(gene_sets)
    result <- data.frame(
        ID = ids, Description = descriptions,
        GeneRatio = paste0(counts, "/10"), BgRatio = paste0(counts + 20, "/500"),
        pvalue = seq(1e-6, 4e-3, length.out = 8),
        p.adjust = seq(1e-5, 6e-3, length.out = 8),
        qvalue = seq(1e-5, 6e-3, length.out = 8),
        geneID = vapply(gene_sets, paste, character(1), collapse = "/"),
        Count = as.integer(counts), stringsAsFactors = FALSE
    )
    rownames(result) <- ids
    methods::new(
        "enrichResult", result = result, pvalueCutoff = 0.05,
        pAdjustMethod = "BH", qvalueCutoff = 0.2, organism = "mock",
        ontology = "mock", gene = paste0("g", 1:10), keytype = "UNKNOWN",
        universe = paste0("g", 1:500), gene2Symbol = character(),
        geneSets = gene_sets, readable = FALSE, termsim = matrix(0, 0, 0),
        method = "", dr = list()
    )
}

test_that("pairwise_termsim attaches an empty label cache to the object", {
    x <- pairwise_termsim(make_label_result(), method = "JC")
    cache <- attr(x, "enrichplot_label_cache", exact = TRUE)
    expect_true(is.environment(cache))
    expect_identical(cache$version, 1L)
    expect_equal(length(ls(cache$entries)), 0L)
})

test_that("treeplot writes labels back to the object and reuses them", {
    x <- pairwise_termsim(make_label_result(), method = "JC")
    counter <- new.env()
    counter$n <- 0L
    stub <- function(node_data, nWords = 4, ...) {
        counter$n <- counter$n + 1L
        ids <- unique(as.character(node_data$color2))
        stats::setNames(paste("tag", ids), ids)
    }

    expect_built_ggplot(treeplot(x, showCategory = 8, nCluster = 2,
                           cluster_label = stub))
    cache <- attr(x, "enrichplot_label_cache", exact = TRUE)
    expect_equal(counter$n, 1L)
    expect_equal(length(cache$order), 1L)
    entry <- cache$entries[[cache$order]]
    expect_true(all(grepl("^tag ", entry$labels)))

    ## Same object, same call: no second labeler call.
    expect_built_ggplot(treeplot(x, showCategory = 8, nCluster = 2,
                           cluster_label = stub))
    expect_equal(counter$n, 1L)

    ## Cache survives an RDS round trip and is used by a fresh labeler.
    tmp <- tempfile(fileext = ".rds")
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(x, tmp)
    y <- readRDS(tmp)
    expect_built_ggplot(treeplot(y, showCategory = 8, nCluster = 2,
                           cluster_label = stub))
    expect_equal(counter$n, 1L)
})

test_that("emapplot uses the same object cache", {
    x <- pairwise_termsim(make_label_result(), method = "JC")
    counter <- new.env()
    counter$n <- 0L
    stub <- function(node_data, nWords = 4, ...) {
        counter$n <- counter$n + 1L
        ids <- unique(as.character(node_data$color2))
        stats::setNames(paste("tag", ids), ids)
    }
    set.seed(1)
    expect_built_ggplot(emapplot(x, showCategory = 8, nCluster = 2,
                           node_label = "group", cluster_label = stub))
    expect_equal(counter$n, 1L)
    set.seed(1)
    expect_built_ggplot(emapplot(x, showCategory = 8, nCluster = 2,
                           node_label = "group", cluster_label = stub))
    expect_equal(counter$n, 1L)
})

test_that("label cache keeps at most 100 entries, least recent first", {
    x <- init_label_cache(make_label_result())
    cache <- attr(x, "enrichplot_label_cache", exact = TRUE)
    for (i in seq_len(101L)) {
        enrichplot:::.cache_set(cache, sprintf("k%03d", i),
                                list(labels = c(a = as.character(i))))
    }
    expect_equal(length(cache$order), 100L)
    expect_equal(length(ls(cache$entries)), 100L)
    expect_false("k001" %in% cache$order)
    expect_true("k101" %in% cache$order)
})

test_that("clear_label_cache empties the cache in the caller's object", {
    x <- pairwise_termsim(make_label_result(), method = "JC")
    counter <- new.env()
    counter$n <- 0L
    stub <- function(node_data, nWords = 4, ...) {
        counter$n <- counter$n + 1L
        ids <- unique(as.character(node_data$color2))
        stats::setNames(paste("tag", ids), ids)
    }
    expect_built_ggplot(treeplot(x, showCategory = 8, nCluster = 2,
                           cluster_label = stub))
    clear_label_cache(x)
    cache <- attr(x, "enrichplot_label_cache", exact = TRUE)
    expect_equal(length(ls(cache$entries)), 0L)
    expect_built_ggplot(treeplot(x, showCategory = 8, nCluster = 2,
                           cluster_label = stub))
    expect_equal(counter$n, 2L)
})

test_that("a failing labeler falls back and is retried on the next call", {
    x <- pairwise_termsim(make_label_result(), method = "JC")
    counter <- new.env()
    counter$n <- 0L
    bad <- function(node_data, nWords = 4, ...) {
        counter$n <- counter$n + 1L
        stop("no service")
    }
    expect_warning(
        expect_built_ggplot(treeplot(x, showCategory = 8, nCluster = 2,
                               cluster_label = bad)),
        "falling back"
    )
    expect_equal(counter$n, 1L)
    cache <- attr(x, "enrichplot_label_cache", exact = TRUE)
    expect_equal(length(cache$order), 0L)

    expect_warning(
        expect_built_ggplot(treeplot(x, showCategory = 8, nCluster = 2,
                               cluster_label = bad)),
        "falling back"
    )
    expect_equal(counter$n, 2L)
})

test_that("cluster_label rejects non-functions with a clear error", {
    x <- pairwise_termsim(make_label_result(), method = "JC")
    expect_error(
        treeplot(x, showCategory = 8, nCluster = 2, cluster_label = "llm"),
        "must be a function or NULL",
        fixed = TRUE
    )
})

test_that("the default word-cloud path leaves the cache empty", {
    x <- pairwise_termsim(make_label_result(), method = "JC")
    expect_built_ggplot(treeplot(x, showCategory = 8, nCluster = 2))
    cache <- attr(x, "enrichplot_label_cache", exact = TRUE)
    expect_equal(length(cache$order), 0L)
})

test_that("llm_cluster_labels exposes cacheable metadata without calling out", {
    skip_if_not_installed("aisdk")
    lab <- llm_cluster_labels(model = "deepseek:deepseek-chat")
    expect_true(is.function(lab))
    meta <- attr(lab, "labeler_meta", exact = TRUE)
    expect_equal(meta$type, "llm")
    expect_equal(meta$model, "deepseek:deepseek-chat")
    expect_equal(meta$prompt_version, "cluster-namer-v1")
})
