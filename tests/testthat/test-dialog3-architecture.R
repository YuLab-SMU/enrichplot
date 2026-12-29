test_that("subset_category and fortify support term IDs, Inf, 0, split, and duplicate Descriptions", {
    df <- data.frame(
        ID = c("GO:0001", "GO:0002", "GO:0003", "GO:0004"),
        Description = c("DNA repair", "Shared pathway", "Shared pathway", "Cell cycle"),
        GeneRatio = c("5/20", "4/20", "3/20", "2/20"),
        BgRatio = c("20/200", "20/200", "20/200", "20/200"),
        pvalue = c(1e-5, 2e-4, 3e-4, 1e-3),
        p.adjust = c(4e-5, 4e-4, 4e-4, 1e-3),
        qvalue = c(4e-5, 4e-4, 4e-4, 1e-3),
        geneID = c("g1/g2/g3/g4/g5", "g2/g3/g6/g7", "g3/g8/g9", "g10/g11"),
        Count = c(5L, 4L, 3L, 2L),
        ONTOLOGY = c("BP", "BP", "MF", "MF"),
        stringsAsFactors = FALSE
    )
    rownames(df) <- df$ID
    er <- methods::new(
        "enrichResult",
        result = df,
        pvalueCutoff = 0.05,
        pAdjustMethod = "BH",
        qvalueCutoff = 0.05,
        organism = "Homo sapiens",
        ontology = "ALL",
        gene = paste0("g", 1:11),
        keytype = "SYMBOL",
        universe = paste0("g", 1:200),
        gene2Symbol = character(),
        geneSets = list(
            `GO:0001` = paste0("g", 1:5),
            `GO:0002` = c("g2", "g3", "g6", "g7"),
            `GO:0003` = c("g3", "g8", "g9"),
            `GO:0004` = c("g10", "g11")
        ),
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list()
    )

    ## Term ID selection works across subset_category, fortify, dotplot, barplot
    sub_id <- subset_category(er, showCategory = c("GO:0004", "GO:0001"))
    expect_equal(sub_id$ID, c("GO:0004", "GO:0001"))

    f_id <- ggplot2::fortify(er, showCategory = c("GO:0002", "GO:0003"))
    expect_equal(nrow(f_id), 2L)
    expect_setequal(as.character(f_id$Description),
                    c("Shared pathway [GO:0002]", "Shared pathway [GO:0003]"))

    expect_equal(nrow(ggplot2::fortify(er, showCategory = 0)), 0L)
    expect_equal(nrow(ggplot2::fortify(er, showCategory = Inf)), 4L)
    expect_equal(nrow(subset_category(er, showCategory = 1, split = "ONTOLOGY")), 2L)

    p_dot <- dotplot(er, showCategory = c("GO:0001", "GO:0004"))
    p_bar <- barplot(er, showCategory = c("GO:0001", "GO:0004"))
    expect_no_warning(ggplot2::ggplot_build(p_dot))
    expect_no_warning(ggplot2::ggplot_build(p_bar))
})

test_that("fortify.compareClusterResult handles ONTOLOGY rowPercentage, Inf, IDs, and pie disambiguation", {
    cc_df <- data.frame(
        Cluster = c("C1", "C2", "C1", "C2"),
        ONTOLOGY = c("BP", "BP", "MF", "MF"),
        ID = c("GO:0001", "GO:0001", "GO:0002", "GO:0003"),
        Description = c("DNA repair", "DNA repair", "Kinase activity", "Kinase activity"),
        GeneRatio = c("6/20", "4/20", "5/20", "3/20"),
        BgRatio = c("20/200", "20/200", "20/200", "20/200"),
        pvalue = c(1e-5, 2e-5, 1e-4, 2e-4),
        p.adjust = c(2e-5, 3e-5, 2e-4, 3e-4),
        qvalue = c(2e-5, 3e-5, 2e-4, 3e-4),
        geneID = c("g1/g2/g3/g4/g5/g6", "g1/g2/g7/g8", "g2/g3/g4/g5/g9", "g10/g11/g12"),
        Count = c(6L, 4L, 5L, 3L),
        stringsAsFactors = FALSE
    )
    ck <- methods::new("compareClusterResult", compareClusterResult = cc_df)

    ## Same ID across C1 & C2 is NOT falsely suffixed, while distinct IDs GO:0002 vs GO:0003 ARE disambiguated
    f_inf <- ggplot2::fortify(ck, showCategory = Inf)
    expect_equal(nrow(f_inf), 4L)
    expect_true("DNA repair" %in% as.character(f_inf$Description))
    expect_true(all(c("Kinase activity [GO:0002]", "Kinase activity [GO:0003]") %in%
                    as.character(f_inf$Description)))

    ## rowPercentage with ONTOLOGY in column 2 no longer crashes with duplicate row.names
    f_rp <- ggplot2::fortify(ck, showCategory = Inf, by = "rowPercentage")
    expect_equal(nrow(f_rp), 4L)
    expect_true("Percentage" %in% colnames(f_rp))

    ## ID subsetting on compareClusterResult
    f_id <- ggplot2::fortify(ck, showCategory = "GO:0001")
    expect_equal(unique(f_id$ID), "GO:0001")

    ## Pie category disambiguation keeps distinct rows for GO:0002 and GO:0003
    pie_mat <- enrichplot:::prepare_pie_category(cc_df, pie = "Count")
    expect_equal(nrow(pie_mat), 3L)
    expect_setequal(rownames(pie_mat),
                    c("DNA repair", "Kinase activity [GO:0002]", "Kinase activity [GO:0003]"))
})

test_that("sparse .cal_jc_similarity and vectorized filter_emap_edges are bit-exact", {
    set.seed(42)
    gsets <- setNames(
        lapply(1:60, function(i) sample(paste0("G", 1:80), size = sample(0:25, 1))),
        paste0("T", 1:60)
    )
    gsets[[1]] <- character(0)
    gsets[[2]] <- character(0)

    jc_fast <- enrichplot:::.cal_jc_similarity(gsets)
    n <- length(gsets)
    jc_ref <- matrix(0, n, n, dimnames = list(names(gsets), names(gsets)))
    for (i in seq_len(n)) {
        for (j in seq_len(n)) {
            jc_ref[i, j] <- if (i == j) 1 else enrichplot:::overlap_ratio(gsets[[i]], gsets[[j]])
        }
    }
    expect_false(anyNA(jc_fast))
    expect_equal(jc_fast, jc_ref, tolerance = 1e-14)

    wd <- as.data.frame(as.table(jc_fast), stringsAsFactors = FALSE)
    names(wd) <- c("from", "to", "similarity")
    keep_fast <- enrichplot:::filter_emap_edges(wd, edge_filter = "top_k", min_edge = 0.05, top_k = 4)

    ## Reference top_k verification
    v_idx <- which(wd$from != wd$to & wd$similarity >= 0.05)
    pk <- paste(pmin(wd$from[v_idx], wd$to[v_idx]), pmax(wd$from[v_idx], wd$to[v_idx]), sep = "\\r")
    pr <- split(v_idx, pk)
    p_names <- names(pr)
    p_left <- vapply(pr, function(ii) min(wd$from[ii[1]], wd$to[ii[1]]), character(1))
    p_right <- vapply(pr, function(ii) max(wd$from[ii[1]], wd$to[ii[1]]), character(1))
    p_sim <- vapply(pr, function(ii) max(wd$similarity[ii]), numeric(1))
    sel_ref <- character()
    for (tm in sort(unique(c(p_left, p_right)))) {
        inc <- which(p_left == tm | p_right == tm)
        ord <- order(-p_sim[inc], p_names[inc], method = "radix")
        sel_ref <- c(sel_ref, p_names[inc[ord[seq_len(min(length(ord), 4L))]]])
    }
    keep_ref <- rep(FALSE, nrow(wd))
    all_v <- which(wd$from != wd$to)
    all_pk <- paste(pmin(wd$from[all_v], wd$to[all_v]), pmax(wd$from[all_v], wd$to[all_v]), sep = "\\r")
    keep_ref[all_v] <- all_pk %in% unique(sel_ref)
    expect_identical(keep_fast, keep_ref)
})

test_that("get_similarity_matrix supports 1-term DOID/HPO/MPO, groupNode recovers from broken clusterFunction, and emapplot exports cluster_label on p$data", {
    ## 1-term DOID semantic similarity matrix (previously crashed setting rownames on scalar)
    y1 <- data.frame(ID = "DOID:1612", Description = "breast cancer", stringsAsFactors = FALSE)
    gs1 <- list(`DOID:1612` = c("835", "5261"))
    w1 <- enrichplot:::get_similarity_matrix(y1, gs1, method = "Wang")
    expect_true(is.matrix(w1))
    expect_equal(dim(w1), c(1L, 1L))
    expect_equal(rownames(w1), "breast cancer")

    ## groupNode fallback when custom clusterFunction throws OR returns NULL, plus 2-node kmeans
    nd2 <- data.frame(x = c(0, 1), y = c(0, 1), name = c("dna repair", "cell cycle"), stringsAsFactors = FALSE)
    out2 <- enrichplot:::groupNode(nd2, nWords = 2, nCluster = 2)
    expect_equal(length(unique(out2$color2)), 2L)

    nd4 <- data.frame(
        x = c(0, 0.1, 5, 5.1),
        y = c(0, 0.1, 5, 5.1),
        name = c("cell cycle phase", "mitotic cell cycle", "immune T cell", "adaptive immune"),
        stringsAsFactors = FALSE
    )
    expect_message(
        out_err <- enrichplot:::groupNode(
            nd4, nWords = 2, nCluster = 2,
            clusterFunction = function(d, k) stop("boom")
        ),
        "set to default"
    )
    expect_equal(length(out_err$color2), 4L)
    expect_false(anyNA(out_err$cluster_label))

    ## emapplot persists cluster_id and cluster_label directly onto p$data (ProjectYulab#7)
    res_df <- data.frame(
        ID = paste0("T", 1:6),
        Description = c(
            "mitotic cell cycle", "cell cycle checkpoint", "cell cycle phase",
            "immune response activation", "adaptive immune response", "innate immune response"
        ),
        GeneRatio = rep("5/30", 6),
        BgRatio = rep("30/300", 6),
        pvalue = seq(1e-5, 6e-5, length.out = 6),
        p.adjust = seq(2e-5, 1.2e-4, length.out = 6),
        qvalue = seq(2e-5, 1.2e-4, length.out = 6),
        geneID = c(
            "g1/g2/g3/g4/g5", "g1/g2/g3/g6/g7", "g2/g3/g4/g7/g8",
            "g10/g11/g12/g13/g14", "g10/g11/g12/g15/g16", "g11/g12/g13/g16/g17"
        ),
        Count = rep(5L, 6),
        stringsAsFactors = FALSE
    )
    rownames(res_df) <- res_df$ID
    er6 <- methods::new(
        "enrichResult",
        result = res_df,
        pvalueCutoff = 0.05,
        pAdjustMethod = "BH",
        qvalueCutoff = 0.05,
        organism = "Homo sapiens",
        ontology = "BP",
        gene = paste0("g", 1:17),
        keytype = "SYMBOL",
        universe = paste0("g", 1:300),
        gene2Symbol = character(),
        geneSets = setNames(strsplit(res_df$geneID, "/"), res_df$ID),
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list()
    )
    er6 <- pairwise_termsim(er6)
    p_em <- emapplot(er6, showCategory = 6, node_label = "category_grouped", nCluster = 2)
    expect_true(all(c("cluster_id", "cluster_label") %in% colnames(p_em$data)))
    expect_false(anyNA(p_em$data$cluster_label))
    expect_true(is.data.frame(attr(p_em, "cluster_data")))
    expect_no_warning(ggplot2::ggplot_build(p_em))

    ## compareClusterResult emapplot also exports cluster_id & cluster_label, and dotplot2 works standalone
    cc6_df <- cbind(Cluster = rep(c("G1", "G2"), each = 3), res_df)
    cc6_df$FoldEnrichment <- c(2.4, 2.1, 1.9, 2.8, 2.5, 2.2)
    ck6 <- methods::new("compareClusterResult", compareClusterResult = cc6_df)
    ck6 <- pairwise_termsim(ck6)
    p_cc_em <- emapplot(ck6, showCategory = 6, node_label = "category_grouped", nCluster = 2)
    expect_true(all(c("cluster_id", "cluster_label") %in% colnames(p_cc_em$data)))
    expect_false(anyNA(p_cc_em$data$cluster_label))
    expect_no_warning(ggplot2::ggplot_build(p_cc_em))

    p_dp2 <- dotplot2(ck6, vars = c("G1", "G2"), showCategory = 3)
    expect_no_warning(ggplot2::ggplot_build(p_dp2))
})

test_that("ridgeplot.gseaResult works when core_enrichment = FALSE with numeric showCategory", {
    skip_if_not_installed("ggridges")
    gl <- setNames(seq(4, -4, length.out = 20), paste0("g", 1:20))
    gdf <- data.frame(
        ID = c("P1", "P2"),
        Description = c("Pathway alpha", "Pathway beta"),
        setSize = c(6L, 6L),
        enrichmentScore = c(0.75, -0.70),
        NES = c(1.6, -1.5),
        pvalue = c(0.001, 0.002),
        p.adjust = c(0.002, 0.004),
        qvalue = c(0.002, 0.004),
        rank = c(4L, 5L),
        leading_edge = c("tags=80%, list=20%, signal=65%", "tags=75%, list=25%, signal=60%"),
        core_enrichment = c("g1/g2/g3/g4", "g17/g18/g19/g20"),
        stringsAsFactors = FALSE
    )
    rownames(gdf) <- gdf$ID
    gr <- methods::new(
        "gseaResult",
        result = gdf,
        organism = "Homo sapiens",
        setType = "BP",
        geneSets = list(P1 = paste0("g", 1:6), P2 = paste0("g", 15:20)),
        geneList = gl,
        keytype = "SYMBOL",
        permScores = matrix(0, nrow = 2, ncol = 2),
        params = list(exponent = 1, nPerm = 100, pvalueCutoff = 0.05),
        gene2Symbol = character(),
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list()
    )
    p_ridge <- ridgeplot(gr, showCategory = 2, core_enrichment = FALSE)
    expect_s3_class(p_ridge, "ggplot")
    expect_no_warning(ggplot2::ggplot_build(p_ridge))
})
