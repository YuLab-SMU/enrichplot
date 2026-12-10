test_that("get_wordcloud() returns a named label vector keyed by cluster id", {
    nd <- data.frame(
        name = c(
            "cell cycle process", "cell cycle regulation",
            "mitotic cell cycle", "immune response regulation"
        ),
        color2 = c("c1", "c1", "c1", "c2"),
        stringsAsFactors = FALSE
    )
    labels <- enrichplot:::get_wordcloud(nd, nWords = 2)
    expect_type(labels, "character")
    expect_setequal(names(labels), c("c1", "c2"))
    expect_false(anyNA(labels))
    expect_equal(unname(labels), c("cell cycle", "immune regulation"))
})

test_that("get_wordcloud() falls back to the cluster id, not to stop words", {
    nd <- data.frame(
        name = c("in of and", "the a an"),
        color2 = "x", stringsAsFactors = FALSE
    )
    expect_equal(unname(enrichplot:::get_wordcloud(nd, nWords = 4)), "x")
})

test_that("get_wordcloud() disambiguates identical tags", {
    nd <- data.frame(
        name = c("cell cycle process", "cell cycle regulation"),
        color2 = c(1, 2), stringsAsFactors = FALSE
    )
    labels <- enrichplot:::get_wordcloud(nd, nWords = 2)
    expect_equal(unname(labels), c("cell cycle [1]", "cell cycle [2]"))
})

test_that("word order uses cleaned tokens, not raw term text", {
    ## The comma is removed before positions are computed, so "beta" keeps
    ## its first position instead of being pushed to the end.
    nd <- data.frame(
        name = c("beta, alpha gamma", "beta, delta epsilon"),
        color2 = "x", stringsAsFactors = FALSE
    )
    expect_equal(unname(enrichplot:::get_wordcloud(nd, nWords = 3)),
                 "beta alpha delta")
})

test_that("get_wordcloud() tolerates invalid nWords values", {
    nd <- data.frame(
        name = c("cell cycle process", "cell cycle regulation"),
        color2 = "c1", stringsAsFactors = FALSE
    )
    for (n in list(0, -1, NA_real_, 2.5, Inf, -Inf)) {
        expect_error(enrichplot:::get_wordcloud(nd, nWords = n), NA)
    }
})

test_that("get_label_location() shows cluster tags, not cluster ids", {
    nd <- data.frame(
        x = c(1, 2, 3, 4), y = c(1, 2, 3, 4),
        color2 = c(1, 1, 2, 2),
        cluster_label = rep(c("first tag", "second tag"), each = 2),
        stringsAsFactors = FALSE
    )
    loc <- enrichplot:::get_label_location(nd, label_format = 30)
    expect_setequal(loc$label, c("first tag", "second tag"))
})

test_that("groupNode() keeps the cluster id and adds a display label", {
    nd <- data.frame(
        x = c(1, 2, 3, 4), y = c(1, 2, 3, 4),
        color2 = c(1, 1, 2, 2),
        name = rep(c("cell cycle process", "cell cycle regulation"), 2),
        stringsAsFactors = FALSE
    )
    out <- enrichplot:::groupNode(nd, nWords = 2, nCluster = 2)
    expect_equal(out$color2, nd$color2)
    expect_equal(out$cluster_label,
                 c("cell cycle [1]", "cell cycle [1]",
                   "cell cycle [2]", "cell cycle [2]"))
    expect_length(unique(out$color2), 2L)
    expect_length(unique(out$cluster_label), 2L)
})
