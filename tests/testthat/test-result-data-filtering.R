# Regression coverage for issue #349.
#
# Plots select terms through `.result_data()`. For enrichResult/gseaResult that
# helper used to return the raw `@result` table (every tested term), while
# `as.data.frame()` reports only the terms passing the object's cutoffs. The
# mismatch let `showCategory` draw non-significant terms and made the
# similarity-space plots ask for more terms than the termsim matrix held.

expect_built <- function(p) {
    expect_s3_class(p, "ggplot")
    expect_error(ggplot2::ggplot_build(p), NA)
}

test_that(".result_data() uses the cutoff-filtered table for enrichResult", {
    x <- mock_cutoff_enrich_result()
    expect_equal(nrow(x@result), 13L)
    expect_equal(nrow(as.data.frame(x)), 8L)

    df <- enrichplot:::.result_data(x)
    expect_equal(nrow(df), 8L)
    expect_true(all(df$ID %in% as.data.frame(x)$ID))
    expect_false("T13" %in% df$ID)

    ## Other classes keep their previous data path.
    cc <- mock_comparecluster_result()
    expect_equal(
        nrow(enrichplot:::.result_data(cc)),
        nrow(cc@compareClusterResult)
    )
    mn <- mock_mnsea_result()
    expect_equal(nrow(enrichplot:::.result_data(mn)), nrow(mn@result))
})

test_that(".result_data() falls back to raw rows when all terms fail cutoffs (#269)", {
    x <- mock_cutoff_enrich_result()
    x@pvalueCutoff <- 0.001
    x@qvalueCutoff <- 0.001
    expect_equal(nrow(as.data.frame(x)), 0L)

    df <- enrichplot:::.result_data(x)
    expect_equal(nrow(df), 13L)

    y <- pairwise_termsim(x, method = "JC", showCategory = 2)
    expect_equal(dim(y@termsim), c(2L, 2L))
})

test_that("barplot/heatplot/cnetplot skip terms that failed the cutoffs (#349)", {
    x <- mock_cutoff_enrich_result()
    sig <- as.data.frame(x)
    sig_ids <- sig$ID
    sig_labels <- sig$Description

    b <- barplot(x, showCategory = 10)
    expect_built(b)
    b_ids <- as.character(unique(b$data$ID))
    expect_true(all(b_ids %in% sig_ids))
    expect_false("T13" %in% b_ids)

    h <- heatplot(x, showCategory = 10)
    expect_built(h)
    h_terms <- unique(as.character(h$data$categoryID))
    expect_true(all(h_terms %in% c(sig_ids, sig_labels)))

    cn <- cnetplot(x, showCategory = 10)
    expect_built(cn)
    is_cat <- !is.na(cn$data$.isCategory) & cn$data$.isCategory
    cat_nodes <- unique(as.character(cn$data$name[is_cat]))
    expect_true(all(cat_nodes %in% sig_labels))
})

test_that("emapplot/treeplot/ssplot no longer error on tested > significant (#349)", {
    x <- pairwise_termsim(mock_cutoff_enrich_result())
    expect_equal(nrow(x@termsim), 8L)

    expect_error(emapplot(x), NA)
    expect_error(treeplot(x), NA)
    expect_error(ssplot(x), NA)
    expect_built(emapplot(x))
    expect_built(treeplot(x))
    expect_built(ssplot(x))
})

test_that("dotplot after dplyr::arrange() selects only reported terms (#349)", {
    skip_if_not_installed("dplyr")
    x <- mock_cutoff_enrich_result()
    arranged <- dplyr::arrange(x, dplyr::desc(Count))

    p <- dotplot(arranged, showCategory = 5)
    expect_built(p)
    ids <- as.character(unique(p$data$ID))
    ## T13 has the largest Count but fails p.adjust/qvalue cutoffs.
    expect_false("T13" %in% ids)
    expect_true(all(ids %in% as.data.frame(x)$ID))
})
