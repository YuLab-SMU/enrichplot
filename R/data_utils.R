#' Data processing utility functions for enrichplot package
#'
#' This file contains data manipulation and processing helper functions

#' Resolve a numeric showCategory count to a bounded integer
#'
#' `showCategory = Inf` is the historical spelling for "all categories", but
#' `as.integer(Inf)` is `NA`, which breaks count arithmetic (`head()`,
#' `seq_len()`, comparisons). This helper turns a numeric selection into a
#' finite integer bounded by the number of available categories.
#'
#' @param showCategory a numeric count, possibly `Inf`
#' @param total number of available categories/rows
#' @return a non-negative integer, or `NA_integer_` when `showCategory` is
#'   not a single non-missing number (callers then apply their own handling)
#' @noRd
resolve_show_n <- function(showCategory, total) {
    if (!is.numeric(showCategory) || length(showCategory) != 1L ||
        is.na(showCategory)) {
        return(NA_integer_)
    }
    ## Clamp before as.integer() so a large finite count cannot overflow.
    ## Inf becomes `total`; -Inf (and other negatives) become 0.
    as.integer(max(0, min(showCategory, total)))
}

#' Update showCategory parameter
#'
#' @param x input object
#' @param showCategory category specification
#' @return updated category specification
#' @noRd
update_n <- function(x, showCategory) {
    ## Input validation
    check_input(x, arg_name = "x")
    check_input(showCategory, arg_name = "showCategory")

    if (!is.numeric(showCategory)) {
        if (inherits(x, 'list')) {
            showCategory <- showCategory[showCategory %in% names(x)]
        } else {
            result_df <- .result_data(x)
            if (!all(c("ID", "Description") %in% colnames(result_df))) {
                yulab_abort(
                    "Input data must have 'ID' and 'Description' columns",
                    class = "missing_column_error"
                )
            }
            mapping <- get_term_mapping(x)
            valid_terms <- unique(c(
                mapping$ID,
                mapping$Description,
                mapping$label
            ))
            showCategory <- showCategory[showCategory %in% valid_terms]
        }
        return(showCategory)
    }

    n <- showCategory
    if (inherits(x, 'list')) {
        nn <- length(x)
    } else {
        nn <- nrow(.result_data(x))
    }
    ## Inf means "all categories": clamp without warning about being larger
    ## than the available items, and let -Inf select none.
    if (is.infinite(n)) {
        return(if (n > 0) nn else 0)
    }
    if (nn < n) {
        yulab_warn(
            paste0(
                "showCategory (",
                n,
                ") is larger than available items (",
                nn,
                "). Using ",
                nn
            ),
            class = "showCategory_warning"
        )
        n <- nn
    }

    return(n)
}

get_term_mapping <- function(x) {
    y <- .result_data(x)
    if (!all(c("ID", "Description") %in% colnames(y))) {
        yulab_abort(
            "Input data must have 'ID' and 'Description' columns",
            class = "missing_column_error"
        )
    }

    ids <- as.character(y$ID)
    descriptions <- as.character(y$Description)
    labels <- descriptions
    duplicated_desc <- duplicated(descriptions) |
        duplicated(descriptions, fromLast = TRUE)
    labels[duplicated_desc] <- paste0(
        descriptions[duplicated_desc],
        " [",
        ids[duplicated_desc],
        "]"
    )

    data.frame(
        ID = ids,
        Description = descriptions,
        label = labels,
        stringsAsFactors = FALSE
    )
}

.disambiguate_by_id <- function(df) {
    ids <- as.character(df$ID)
    descriptions <- as.character(df$Description)
    if (length(ids) == 0L) {
        return(descriptions)
    }
    u_pairs <- unique(data.frame(
        ID = ids,
        Description = descriptions,
        stringsAsFactors = FALSE
    ))
    ambig <- unique(u_pairs$Description[duplicated(u_pairs$Description)])
    if (length(ambig) > 0L) {
        hit <- descriptions %in% ambig
        descriptions[hit] <- paste0(descriptions[hit], " [", ids[hit], "]")
    }
    descriptions
}

resolve_term_rows <- function(x, terms) {
    mapping <- get_term_mapping(x)
    terms <- as.character(terms)
    terms <- terms[!is.na(terms)]
    n_rows <- nrow(mapping)
    if (length(terms) == 0L || n_rows == 0L) {
        return(integer(0))
    }

    rows <- seq_len(n_rows)
    build_index_env <- function(keys) {
        non_empty <- nzchar(keys) & !is.na(keys)
        if (!any(non_empty)) {
            return(new.env(hash = TRUE, parent = emptyenv()))
        }
        list2env(
            split(rows[non_empty], keys[non_empty]),
            hash = TRUE,
            parent = emptyenv()
        )
    }

    id_env <- build_index_env(mapping$ID)
    label_env <- build_index_env(mapping$label)
    desc_env <- build_index_env(mapping$Description)

    hits <- lapply(unique(terms), function(term) {
        if (!nzchar(term)) {
            id_h <- which(mapping$ID == "")
            if (length(id_h) > 0L) return(id_h)
            lb_h <- which(mapping$label == "")
            if (length(lb_h) > 0L) return(lb_h)
            return(which(mapping$Description == ""))
        }
        h <- get0(term, envir = id_env, inherits = FALSE)
        if (!is.null(h)) return(h)
        h <- get0(term, envir = label_env, inherits = FALSE)
        if (!is.null(h)) return(h)
        h <- get0(term, envir = desc_env, inherits = FALSE)
        if (!is.null(h)) return(h)
        integer(0)
    })

    unique(unlist(hits, use.names = FALSE))
}

#' Subset enrichment categories uniformly across result classes
#'
#' Unified category selector supporting numeric top-N counts (including `Inf`
#' and `0`), term IDs, disambiguated `"Description [ID]"` labels, or term
#' descriptions, with optional per-group `split` selection.
#'
#' @param x An `enrichResult`, `gseaResult`, `nseaResult`,
#'   `compareClusterResult`, `data.frame`, or named `list` of gene sets.
#' @param showCategory Number of top categories to retain, `NULL` for all
#'   categories, or a character vector of term IDs, descriptions, or labels.
#' @param split Optional column name in `x` used to select top `showCategory`
#'   categories within each group.
#' @param includeAll Logical; for multi-cluster tables containing `Cluster` and
#'   `ID` columns, retain all cluster rows matching the selected term IDs when
#'   `TRUE`.
#' @return A subsetted `list` when `x` is a gene-set list, or a subsetted
#'   `data.frame` otherwise.
#' @export
subset_category <- function(
    x,
    showCategory = 5,
    split = NULL,
    includeAll = TRUE
) {
    check_input(x, arg_name = "x")
    if (inherits(x, "list") && !is.data.frame(x)) {
        if (is.null(showCategory)) {
            return(x)
        }
        return(select_terms(x, showCategory)$geneSets)
    }

    df <- if (inherits(x, "compareClusterResult")) {
        as.data.frame(x, stringsAsFactors = FALSE)
    } else if (is.data.frame(x)) {
        x
    } else {
        .result_data(x)
    }

    if (nrow(df) == 0L || is.null(showCategory)) {
        return(df)
    }

    has_cluster <- "Cluster" %in% colnames(df)

    top_n_block <- function(sub_df, n_spec) {
        if (nrow(sub_df) == 0L) {
            return(sub_df)
        }
        if (has_cluster) {
            if ("pvalue" %in% colnames(sub_df)) {
                sub_df <- arrange(sub_df, .data$pvalue)
            } else if ("Count" %in% colnames(sub_df)) {
                sub_df <- arrange(sub_df, desc(.data$Count))
            }
            n_take <- resolve_show_n(n_spec, nrow(sub_df))
            if (is.na(n_take) || n_take <= 0L) {
                return(sub_df[0L, , drop = FALSE])
            }
            return(
                sub_df %>%
                    group_by(.data$Cluster) %>%
                    slice_head(n = n_take) %>%
                    ungroup() %>%
                    as.data.frame()
            )
        }
        n_take <- resolve_show_n(n_spec, nrow(sub_df))
        if (is.na(n_take) || n_take <= 0L) {
            return(sub_df[0L, , drop = FALSE])
        }
        sub_df[seq_len(n_take), , drop = FALSE]
    }

    if (is.numeric(showCategory)) {
        if (!is.null(split) && split %in% colnames(df)) {
            lres <- base::split(df, as.character(df[[split]]))
            lres <- lapply(lres, top_n_block, n_spec = showCategory)
            res <- if (has_cluster) {
                as.data.frame(bind_rows(lres))
            } else {
                do.call("rbind", lres)
            }
        } else {
            res <- top_n_block(df, showCategory)
        }
    } else {
        select_matches <- function(sub_df) {
            if (nrow(sub_df) == 0L) {
                return(sub_df)
            }
            if (all(c("ID", "Description") %in% colnames(sub_df))) {
                idx <- resolve_term_rows(sub_df, showCategory)
                return(sub_df[idx, , drop = FALSE])
            }
            if ("Description" %in% colnames(sub_df)) {
                return(sub_df[sub_df$Description %in% showCategory, , drop = FALSE])
            }
            if ("ID" %in% colnames(sub_df)) {
                return(sub_df[sub_df$ID %in% showCategory, , drop = FALSE])
            }
            sub_df[0L, , drop = FALSE]
        }
        if (!is.null(split) && split %in% colnames(df) && !has_cluster) {
            lres <- base::split(df, as.character(df[[split]]))
            res <- do.call("rbind", lapply(lres, select_matches))
        } else {
            res <- select_matches(df)
        }
    }

    if (isTRUE(includeAll) && has_cluster && "ID" %in% colnames(df)) {
        if (nrow(res) > 0L) {
            res <- df[df$ID %in% res$ID, , drop = FALSE]
        }
    }
    res
}

get_term_labels <- function(x, ids) {
    mapping <- get_term_mapping(x)
    idx <- match(as.character(ids), mapping$ID)
    labels <- mapping$label[idx]
    names(labels) <- as.character(ids)
    labels
}

get_geneSet_labels <- function(geneSets) {
    labels <- attr(geneSets, "term_labels", exact = TRUE)
    if (is.null(labels)) {
        labels <- setNames(names(geneSets), names(geneSets))
    }
    labels
}

set_geneSet_labels <- function(geneSets, labels) {
    attr(geneSets, "term_labels") <- labels
    geneSets
}

attach_result_attributes <- function(geneSets, result_df) {
    if (is.null(result_df) || nrow(result_df) == 0) {
        return(geneSets)
    }
    for (col in colnames(result_df)) {
        if (is.numeric(result_df[[col]])) {
            attr(geneSets, col) <- result_df[[col]]
        }
    }
    geneSets
}

as_plot_geneSets <- function(geneSets) {
    plot_geneSets <- geneSets
    names(plot_geneSets) <- unname(get_geneSet_labels(geneSets))
    plot_geneSets
}

select_terms <- function(x, showCategory) {
    selection <- update_n(x, showCategory)

    if (inherits(x, "list")) {
        if (is.numeric(selection)) {
            geneSets <- x[seq_len(selection)]
        } else {
            geneSets <- x[selection]
        }
        labels <- get_geneSet_labels(geneSets)
        return(list(
            selection = selection,
            result = NULL,
            geneSets = geneSets,
            ids = names(geneSets),
            labels = labels
        ))
    }

    y <- .result_data(x)
    if (is.numeric(selection)) {
        selected <- y[seq_len(selection), , drop = FALSE]
    } else {
        idx <- resolve_term_rows(x, selection)
        selected <- y[idx, , drop = FALSE]
    }

    labels <- get_term_labels(x, selected$ID)
    geneSets <- geneInCategory(x)[as.character(selected$ID)]
    geneSets <- set_geneSet_labels(geneSets, labels)

    list(
        selection = selection,
        result = selected,
        geneSets = geneSets,
        ids = as.character(selected$ID),
        labels = labels
    )
}

#' Extract gene sets from enrichment result
#'
#' @param x enrichment result object
#' @param n number of categories or specific categories
#' @return gene sets list
#' @noRd
extract_geneSets <- function(x, n) {
    select_terms(x, n)$geneSets
}

#' Make fold change data readable
#'
#' @param x enrichment result object
#' @param foldChange fold change vector
#' @return readable fold change vector
#' @noRd
fc_readable <- function(x, foldChange = NULL) {
    if (is.null(foldChange)) {
        return(NULL)
    }

    if (is(x, 'gseaResult')) {
        universe <- names(x@geneList)
    } else {
        universe <- x@gene
    }

    if (x@readable && x@keytype != "SYMBOL") {
        gid <- names(foldChange)
        ii <- gid %in% universe
        gid[ii] <- x@gene2Symbol[gid[ii]]
        names(foldChange) <- gid
    }

    ## When none of the names can be matched the item nodes are drawn grey, which
    ## is easily misread as "foldChange was ignored" (issue #177). Say what went
    ## wrong instead of leaving the user to guess.
    expected <- universe
    if (x@readable && x@keytype != "SYMBOL") {
        expected <- unique(c(universe, unname(x@gene2Symbol[universe])))
    }
    if (length(universe) > 0 && length(foldChange) > 0 &&
        !any(names(foldChange) %in% expected)) {
        yulab_warn(paste0(
            "None of the names in `foldChange` match the genes of this result, ",
            "so the item nodes will be drawn grey. `foldChange` has to be named ",
            "with the same gene IDs as the enrichment result, e.g. ",
            paste(utils::head(universe, 3), collapse = ", "), "."
        ))
    }

    return(foldChange)
}

#' Calculate overlap ratio between two gene sets
#'
#' @param x first gene set
#' @param y second gene set
#' @return Jaccard similarity coefficient
#' @noRd
overlap_ratio <- function(x, y) {
    x <- unique(unlist(x))
    y <- unique(unlist(y))
    u_len <- length(union(x, y))
    if (u_len == 0L) {
        return(0)
    }
    length(intersect(x, y)) / u_len
}

#' Calculate Jaccard similarity matrix
#'
#' @param gsetlist list of gene sets
#' @param id gene set IDs
#' @param name gene set names
#' @return similarity matrix
#' @noRd
.cal_jc_similarity <- function(gsetlist, id = NULL, name = NULL) {
    if (is.null(id)) {
        id <- names(gsetlist)
    }
    n <- length(id)
    if (is.null(name)) {
        name <- id
    }
    if (n == 0L) {
        return(matrix(
            numeric(0),
            nrow = 0L,
            ncol = 0L,
            dimnames = list(name, name)
        ))
    }

    gsets <- lapply(gsetlist[id], function(g) {
        if (is.null(g)) return(character(0))
        ug <- unique(as.character(unlist(g, use.names = FALSE)))
        ug[!is.na(ug)]
    })
    lens <- lengths(gsets)
    all_genes <- unlist(gsets, use.names = FALSE)
    if (length(all_genes) == 0L) {
        jc_matrix <- matrix(0, nrow = n, ncol = n)
        diag(jc_matrix) <- 1
        colnames(jc_matrix) <- rownames(jc_matrix) <- name
        return(jc_matrix)
    }

    u_genes <- unique(all_genes)
    row_idx <- rep.int(seq_len(n), lens)
    col_idx <- match(all_genes, u_genes)
    if (requireNamespace("Matrix", quietly = TRUE)) {
        B <- Matrix::sparseMatrix(
            i = row_idx,
            j = col_idx,
            x = 1,
            dims = c(n, length(u_genes))
        )
        inter <- as.matrix(Matrix::tcrossprod(B))
    } else {
        dense_B <- matrix(0, nrow = n, ncol = length(u_genes))
        dense_B[cbind(row_idx, col_idx)] <- 1
        inter <- tcrossprod(dense_B)
    }

    union_mat <- outer(lens, lens, "+") - inter
    jc_matrix <- matrix(0, nrow = n, ncol = n)
    pos_union <- union_mat > 0
    jc_matrix[pos_union] <- inter[pos_union] / union_mat[pos_union]
    diag(jc_matrix) <- 1

    colnames(jc_matrix) <- rownames(jc_matrix) <- name
    return(jc_matrix)
}

#' Prepare pie data for genes in cnetplot (compareClusterResult only)
#'
#' @param y data frame from compareClusterResult
#' @return pie data
#' @importFrom rlang check_installed
#' @noRd
prepare_pie_gene <- function(y) {
    ## Input validation
    check_input(y, type = "data.frame", arg_name = "y")

    if (all(c("ID", "Description") %in% colnames(y)) && nrow(y) > 0L) {
        y$Description <- .disambiguate_by_id(y)
    }

    require_suggested(c('tibble', 'tidyr'), 'for `prepare_pie_gene()`.')
    gene_pie <- tibble::as_tibble(y[, c("Cluster", "Description", "geneID")])
    gene_pie$geneID <- strsplit(gene_pie$geneID, '/')
    gene_pie2 <- as.data.frame(tidyr::unnest(gene_pie, cols = geneID))
    gene_pie2 <- unique(gene_pie2)
    prepare_pie_data(gene_pie2, pie = "equal", type = "gene")
}

#' Prepare pie data for categories in cnetplot/emapplot
#'
#' @param enrichDf enrichment data frame
#' @param pie proportion type (equal, count, Count)
#' @return pie data matrix
#' @noRd
prepare_pie_category <- function(enrichDf, pie = "equal") {
    pie <- match.arg(pie, c("equal", "count", "Count"))
    if (pie == "count") {
        pie <- "Count"
    }

    if (all(c("ID", "Description") %in% colnames(enrichDf)) && nrow(enrichDf) > 0L) {
        enrichDf$Description <- .disambiguate_by_id(enrichDf)
    }

    pie_data <- enrichDf[, c("Cluster", "Description", "Count")]
    pie_data[, "Description"] <- as.character(pie_data[, "Description"])
    prepare_pie_data(pie_data, pie = pie)
}

#' Prepare pie data matrix
#'
#' @param pie_data input data
#' @param pie proportion type
#' @param type gene or category
#' @return pie data matrix
#' @noRd
prepare_pie_data <- function(pie_data, pie = "equal", type = "category") {
    if (type == "category") {
        ID_unique <- unique(pie_data[, 2])
    } else {
        ID_unique <- unique(pie_data[, 3])
    }

    Cluster_unique <- unique(pie_data[, 1])
    ID_Cluster_mat <- matrix(
        0,
        nrow = length(ID_unique),
        ncol = length(Cluster_unique)
    )
    rownames(ID_Cluster_mat) <- ID_unique
    colnames(ID_Cluster_mat) <- Cluster_unique
    ID_Cluster_mat <- as.data.frame(ID_Cluster_mat, stringsAsFactors = FALSE)

    if (pie == "Count") {
        # Vectorized matrix indexing
        idx <- cbind(
            match(pie_data[, 2], rownames(ID_Cluster_mat)),
            match(pie_data[, 1], colnames(ID_Cluster_mat))
        )
        ID_Cluster_mat[idx] <- pie_data[, 3]
        # Convert all columns to numeric at once
        ID_Cluster_mat[] <- lapply(ID_Cluster_mat, as.numeric)
        return(ID_Cluster_mat)
    }

    # Vectorized matrix indexing for equal pie
    if (type == "category") {
        idx <- cbind(
            match(pie_data[, 2], rownames(ID_Cluster_mat)),
            match(pie_data[, 1], colnames(ID_Cluster_mat))
        )
    } else {
        idx <- cbind(
            match(pie_data[, 3], rownames(ID_Cluster_mat)),
            match(pie_data[, 1], colnames(ID_Cluster_mat))
        )
    }
    ID_Cluster_mat[idx] <- 1
    return(ID_Cluster_mat)
}

#' Convert compareClusterResult to data frame
#'
#' @param x compareClusterResult object
#' @param ... additional parameters
#' @return data frame
#' @export
#' @method as.data.frame compareClusterResult
as.data.frame.compareClusterResult <- function(x, ...) {
    as.data.frame(x@compareClusterResult, ...)
}


