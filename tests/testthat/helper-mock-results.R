loadNamespace("DOSE")
if (requireNamespace("clusterProfiler", quietly = TRUE)) {
    loadNamespace("clusterProfiler")
}
loadNamespace("enrichit")

mock_enrich_result <- function() {
    result <- data.frame(
        ID = c("T1", "T2"),
        Description = c("dup", "dup"),
        GeneRatio = c("1/2", "1/2"),
        BgRatio = c("1/10", "1/10"),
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
        pvalueCutoff = 1,
        pAdjustMethod = "BH",
        qvalueCutoff = 1,
        organism = "mock",
        ontology = "mock",
        gene = c("g1", "g2", "g3"),
        keytype = "UNKNOWN",
        universe = character(),
        gene2Symbol = character(),
        geneSets = list(
            T1 = c("g1", "g2"),
            T2 = c("g2", "g3")
        ),
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list()
    )
}

mock_foldchange <- function() {
    c(g1 = 1, g2 = 2, g3 = 3)
}

## An enrichResult whose @result holds every tested term (13), but whose
## pvalue/qvalue cutoffs report only the first 8. One non-significant term is
## deliberately given the largest Count so `arrange(desc(Count))` would pick
## it if a plot read the unfiltered @result (issue #349).
mock_cutoff_enrich_result <- function() {
    ids <- sprintf("T%02d", 1:13)
    pvalue <- c(seq(0.001, 0.02, length.out = 8), c(0.2, 0.3, 0.5, 0.7, 0.97))
    p.adjust <- stats::p.adjust(pvalue, "BH")
    gene_sets <- setNames(lapply(seq_along(ids), function(i) {
        sprintf("g%03d", seq_len(4L + (i %% 3L)))
    }), ids)
    counts <- lengths(gene_sets)
    counts[13] <- 100L
    result <- data.frame(
        ID = ids,
        Description = sprintf("term %02d", seq_along(ids)),
        GeneRatio = paste0(counts, "/100"),
        BgRatio = paste0(counts + 20, "/1000"),
        pvalue = pvalue,
        p.adjust = p.adjust,
        qvalue = p.adjust,
        geneID = vapply(gene_sets, paste, character(1), collapse = "/"),
        Count = as.integer(counts),
        stringsAsFactors = FALSE
    )
    rownames(result) <- ids

    methods::new(
        "enrichResult",
        result = result,
        pvalueCutoff = 0.05,
        pAdjustMethod = "BH",
        qvalueCutoff = 0.05,
        organism = "mock",
        ontology = "mock",
        gene = unique(unlist(gene_sets)),
        keytype = "UNKNOWN",
        universe = sprintf("g%03d", 1:100),
        gene2Symbol = character(),
        geneSets = gene_sets,
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list()
    )
}

mock_comparecluster_result <- function() {
    gc <- list(
        A = c("1", "2", "3"),
        B = c("2", "3", "4")
    )
    df <- data.frame(
        Cluster = c("A", "A", "B", "B"),
        ID = c("T1", "T2", "T1", "T2"),
        Description = c("dup", "other", "dup", "other"),
        geneID = c("1/2", "2/3", "2/3", "3/4"),
        Count = c(2L, 2L, 2L, 2L),
        GeneRatio = c("2/10", "2/10", "2/10", "2/10"),
        BgRatio = c("10/100", "10/100", "10/100", "10/100"),
        p.adjust = c(0.01, 0.02, 0.03, 0.04),
        stringsAsFactors = FALSE
    )

    methods::new(
        "compareClusterResult",
        compareClusterResult = df,
        geneClusters = gc,
        fun = "mock",
        gene2Symbol = character(),
        keytype = "UNKNOWN",
        readable = FALSE,
        .call = quote(mock()),
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list(),
        organism = "mock"
    )
}

mock_mnsea_result <- function() {
    result <- data.frame(
        ID = c("T1", "T2"),
        Description = c("Pathway 1", "Pathway 2"),
        setSize = c(2L, 2L),
        enrichmentScore = c(0.8, -0.5),
        NES = c(1.4, -1.1),
        pvalue = c(0.01, 0.03),
        p.adjust = c(0.02, 0.04),
        qvalue = c(0.02, 0.04),
        rank = c(1L, 2L),
        leading_edge = c("tags=50%, list=40%, signal=30%", "tags=50%, list=20%, signal=10%"),
        core_enrichment = c("g1/g2", "g2/g3"),
        stringsAsFactors = FALSE
    )
    rownames(result) <- result$ID

    pathway_contribution <- data.frame(
        ID = c("T1", "T1", "T2", "T2"),
        Description = c("Pathway 1", "Pathway 1", "Pathway 2", "Pathway 2"),
        layer = c("rna", "protein", "rna", "protein"),
        contribution = c(0.7, 0.3, 0.4, 0.6),
        share = c(0.6, 0.4, 0.45, 0.55),
        n_feature = c(2L, 2L, 2L, 2L),
        stringsAsFactors = FALSE
    )

    feature_contribution <- data.frame(
        ID = c("T1", "T1", "T1", "T1", "T2", "T2", "T2", "T2"),
        Description = c(
            "Pathway 1", "Pathway 1", "Pathway 1", "Pathway 1",
            "Pathway 2", "Pathway 2", "Pathway 2", "Pathway 2"
        ),
        Feature = c("g1", "g2", "g1", "g2", "g2", "g3", "g2", "g3"),
        layer = c("rna", "rna", "protein", "protein", "rna", "rna", "protein", "protein"),
        score = c(1.2, 0.8, -0.4, 1.0, -0.7, -0.5, -0.3, -0.9),
        abs_score = c(1.2, 0.8, 0.4, 1.0, 0.7, 0.5, 0.3, 0.9),
        is_core = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE),
        stringsAsFactors = FALSE
    )

    coupling_table <- data.frame(
        from_layer = c("rna", "rna"),
        from_id = c("g1", "g2"),
        to_layer = c("protein", "protein"),
        to_id = c("g1", "g2"),
        weight = c(0.8, 0.6),
        stringsAsFactors = FALSE
    )

    rna_adj <- Matrix::Matrix(
        matrix(
            c(
                0, 1, 0,
                1, 0, 1,
                0, 1, 0
            ),
            nrow = 3,
            byrow = TRUE,
            dimnames = list(c("g1", "g2", "g3"), c("g1", "g2", "g3"))
        ),
        sparse = TRUE
    )
    protein_adj <- Matrix::Matrix(
        matrix(
            c(
                0, 1, 0,
                1, 0, 1,
                0, 1, 0
            ),
            nrow = 3,
            byrow = TRUE,
            dimnames = list(c("g1", "g2", "g3"), c("g1", "g2", "g3"))
        ),
        sparse = TRUE
    )

    methods::new(
        "mnseaResult",
        result = result,
        organism = "mock",
        setType = "mock",
        geneSets = list(
            T1 = c("g1", "g2"),
            T2 = c("g2", "g3")
        ),
        geneList = c(g1 = 1.2, g2 = 0.8, g3 = -0.5),
        keytype = "UNKNOWN",
        permScores = matrix(0, 0, 0),
        params = list(),
        gene2Symbol = character(),
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list(),
        multilayer_network = list(
            intra_matrices = list(
                rna = rna_adj,
                protein = protein_adj
            )
        ),
        layer_scores = list(
            rna = c(g1 = 1.2, g2 = 0.8, g3 = -0.5),
            protein = c(g1 = -0.4, g2 = 1.0, g3 = -0.9)
        ),
        collapsed_scores = c(g1 = 0.8, g2 = 0.9, g3 = -0.7),
        layer_weights = c(rna = 1, protein = 1.5),
        coupling_table = coupling_table,
        mode = "signed",
        iterations = as.integer(12),
        restart_prob = 0.7,
        collapse_method = "weighted_mean",
        target_layer = "",
        output_space = "union",
        pathway_contribution = pathway_contribution,
        feature_contribution = feature_contribution
    )
}

## Regression fixture for #350: Tneg has NES < 0 and its running-sum minimum
## falls on the non-member gene at rank 8. Among member rows alone the lowest
## running score belongs to g07 (rank 7), before that minimum, so a leading
## edge computed after subsetting to members wrongly includes g07 as well.
mock_gsearank_negative_result <- function() {
    gene_list <- c(
        g01 = 1.0, g02 = 0.5, g03 = 0.4, g04 = 0.3,
        g05 = 0.2, g06 = 0.1, g07 = -0.1, g08 = -1,
        g09 = -5, g10 = -6, g11 = -7, g12 = -8
    )
    gene_sets <- list(
        Tneg = c("g02", "g07", "g09"),
        Tpos = c("g01", "g02", "g03")
    )
    result <- data.frame(
        ID = c("Tneg", "Tpos"),
        Description = c("negative set", "positive set"),
        setSize = c(3L, 3L),
        enrichmentScore = c(-0.5595238, 1),
        NES = c(-1.2, 1.3),
        pvalue = c(0.01, 0.01),
        p.adjust = c(0.02, 0.02),
        qvalue = c(0.02, 0.02),
        rank = c(5L, 3L),
        leading_edge = c(
            "tags=33%, list=42%, signal=26%",
            "tags=100%, list=25%, signal=100%"
        ),
        core_enrichment = c("g09", "g01/g02/g03"),
        stringsAsFactors = FALSE
    )
    rownames(result) <- result$ID

    methods::new(
        "gseaResult",
        result = result,
        organism = "mock",
        setType = "mock",
        geneSets = gene_sets,
        geneList = gene_list,
        keytype = "UNKNOWN",
        permScores = matrix(0, 0, 0),
        params = list(exponent = 1),
        gene2Symbol = character(),
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list()
    )
}

mock_nsea_result <- function() {
    result <- data.frame(
        ID = c("T1", "T2"),
        Description = c("Network Pathway 1", "Network Pathway 2"),
        setSize = c(2L, 2L),
        enrichmentScore = c(0.8, -0.5),
        NES = c(1.4, -1.1),
        pvalue = c(0.01, 0.03),
        p.adjust = c(0.02, 0.04),
        qvalue = c(0.02, 0.04),
        rank = c(1L, 2L),
        leading_edge = c("tags=50%, list=40%, signal=30%", "tags=50%, list=20%, signal=10%"),
        core_enrichment = c("g1/g2", "g2/g3"),
        stringsAsFactors = FALSE
    )
    rownames(result) <- result$ID

    adj <- Matrix::Matrix(
        matrix(
            c(
                0, 1, 0,
                1, 0, 1,
                0, 1, 0
            ),
            nrow = 3,
            byrow = TRUE,
            dimnames = list(c("g1", "g2", "g3"), c("g1", "g2", "g3"))
        ),
        sparse = TRUE
    )

    methods::new(
        "nseaResult",
        result = result,
        organism = "mock",
        setType = "mock",
        geneSets = list(
            T1 = c("g1", "g2"),
            T2 = c("g2", "g3")
        ),
        geneList = c(g1 = 1.2, g2 = 0.8, g3 = -0.5),
        keytype = "UNKNOWN",
        permScores = matrix(0, 0, 0),
        params = list(),
        gene2Symbol = character(),
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list(),
        network = adj,
        diffusion_scores = c(g1 = 1.2, g2 = 0.8, g3 = -0.5),
        mode = "signed",
        iterations = as.integer(15),
        restart_prob = 0.7
    )
}
