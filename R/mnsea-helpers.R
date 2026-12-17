#' Plot-facing helpers for `mnseaResult`
#'
#' These helpers convert explanation-ready outputs from `enrichit` into stable
#' data structures that are easier to consume in `enrichplot`.
#'
#' @param x A `mnseaResult` object.
#' @param level One of `"pathway"` or `"feature"`.
#' @param pathway_id Optional pathway ID.
#' @param layer Optional layer or layers to retain.
#' @param include_couplings Logical, whether to keep inter-layer coupling edges.
#' @param include_isolated Logical, whether to keep nodes without retained edges.
#' @param ... Additional parameters reserved for future extensions.
#'
#' @return `fortify_mnsea_contribution()` returns a `data.frame`.
#' `fortify_mnsea_subnetwork()` returns a list containing standardized `nodes`
#' and `edges` tables together with the selected pathway metadata.
#' @importFrom enrichit extract_mnsea_subnetwork get_mnsea_contribution
#' @export
fortify_mnsea_contribution <- function(
    x,
    level = c("pathway", "feature"),
    pathway_id = NULL,
    layer = NULL,
    ...
) {
    level <- match.arg(level)
    pathway_id <- resolve_mnsea_pathway_id(x, pathway_id, level = level)
    df <- get_mnsea_contribution(x, pathway_id = pathway_id, level = level)
    df <- as.data.frame(df, stringsAsFactors = FALSE)

    if (nrow(df) == 0) {
        return(df)
    }

    if (level == "pathway") {
        keep <- c("ID", "Description", "layer", "contribution", "share", "n_feature")
        df <- df[, intersect(keep, colnames(df)), drop = FALSE]
        df$Description <- as.character(df$Description)
        df$layer <- as.character(df$layer)
        df <- filter_mnsea_layers(df, layer = layer)
        if (nrow(df) == 0) {
            return(df)
        }
        df <- df[order(df$Description, -df$contribution, df$layer), , drop = FALSE]
        rownames(df) <- NULL
        return(df)
    }

    df$Description <- as.character(df$Description)
    df$layer <- as.character(df$layer)
    df$Feature <- as.character(df$Feature)
    df <- filter_mnsea_layers(df, layer = layer)
    if (nrow(df) == 0) {
        return(df)
    }
    df$sign <- ifelse(
        df$score < 0,
        "suppressed",
        ifelse(df$score > 0, "activated", "neutral")
    )
    df$pathway_id <- as.character(df$ID)
    df$pathway_description <- as.character(df$Description)
    df <- df[order(-df$abs_score, df$layer, df$Feature), , drop = FALSE]
    rownames(df) <- NULL
    df
}

#' @rdname fortify_mnsea_contribution
#' @export
fortify_mnsea_subnetwork <- function(
    x,
    pathway_id = NULL,
    layer = NULL,
    include_couplings = TRUE,
    include_isolated = FALSE,
    ...
) {
    pathway_id <- resolve_mnsea_pathway_id(x, pathway_id, level = "feature")
    subnet <- extract_mnsea_subnetwork(
        x,
        pathway_id = pathway_id,
        include_couplings = include_couplings,
        include_isolated = include_isolated
    )

    if (!is.null(subnet$pathway) && nrow(subnet$pathway) > 0) {
        pathway_id <- as.character(subnet$pathway$ID[1])
        pathway_description <- as.character(subnet$pathway$Description[1])
    } else {
        pathway_id <- NA_character_
        pathway_description <- NA_character_
    }

    nodes <- as.data.frame(subnet$nodes, stringsAsFactors = FALSE)
    edges <- as.data.frame(subnet$edges, stringsAsFactors = FALSE)

    if (nrow(nodes) > 0) {
        nodes$layer <- as.character(nodes$layer)
        nodes$Feature <- as.character(nodes$Feature)
        nodes$node <- nodes$node_key
        nodes$label <- nodes$Feature
        nodes$node_type <- "feature"
        if (!"abs_score" %in% colnames(nodes) && "score" %in% colnames(nodes)) {
            nodes$abs_score <- abs(nodes$score)
        }
        nodes$sign <- ifelse(
            nodes$score < 0,
            "suppressed",
            ifelse(nodes$score > 0, "activated", "neutral")
        )
        nodes$pathway_id <- pathway_id
        nodes$pathway_description <- pathway_description
    }

    if (nrow(edges) > 0) {
        edges$edge_type <- as.character(edges$edge_type)
        edges$abs_weight <- abs(edges$weight)
    }

    if (nrow(nodes) > 0) {
        pathway_nes <- if (!is.null(subnet$pathway$NES)) {
            subnet$pathway$NES[1]
        } else {
            NA_real_
        }
        pathway_abs_score <- if (is.finite(pathway_nes)) {
            abs(pathway_nes)
        } else {
            max(nodes$abs_score, na.rm = TRUE)
        }
        pathway_node <- data.frame(
            ID = pathway_id,
            Description = pathway_description,
            Feature = pathway_description,
            layer = "pathway",
            score = pathway_nes,
            abs_score = pathway_abs_score,
            is_core = TRUE,
            node_key = paste0("pathway::", pathway_id),
            collapsed_score = pathway_nes,
            layer_weight = 1,
            node = paste0("pathway::", pathway_id),
            label = pathway_description,
            node_type = "pathway",
            sign = ifelse(
                is.na(pathway_nes),
                "neutral",
                ifelse(pathway_nes < 0, "suppressed", "activated")
            ),
            pathway_id = pathway_id,
            pathway_description = pathway_description,
            stringsAsFactors = FALSE
        )

        membership_edges <- data.frame(
            from = pathway_node$node_key,
            to = nodes$node_key,
            from_layer = "pathway",
            to_layer = nodes$layer,
            from_feature = pathway_id,
            to_feature = nodes$Feature,
            weight = nodes$abs_score,
            edge_type = "membership",
            abs_weight = nodes$abs_score,
            stringsAsFactors = FALSE
        )

        nodes <- rbind(pathway_node, nodes)
        edges <- rbind(membership_edges, edges)
    }

    if (!is.null(layer) && nrow(nodes) > 0) {
        keep_layers <- resolve_mnsea_layers(nodes$layer[nodes$node_type == "feature"], layer = layer)
        if (length(keep_layers) == 0) {
            nodes <- nodes[0, , drop = FALSE]
            edges <- edges[0, , drop = FALSE]
        } else {
            keep_nodes <- nodes$node_type == "pathway" | nodes$layer %in% keep_layers
            nodes <- nodes[keep_nodes, , drop = FALSE]
            keep_keys <- nodes$node_key
            if (nrow(edges) > 0) {
                edges <- edges[edges$from %in% keep_keys & edges$to %in% keep_keys, , drop = FALSE]
            }
            nodes <- filter_mnsea_layers(nodes, layer = keep_layers, keep_pathway = TRUE)
        }
    }

    subnet$nodes <- nodes
    subnet$edges <- edges
    subnet
}

.result_data <- function(x) {
    ## For ORA/GSEA results, `@result` holds every term that was tested, while
    ## `as.data.frame()` applies the object's pvalue/qvalue cutoffs and is what
    ## users see as the reported result. Term selection for plots must use the
    ## filtered table: reading `@result` lets `showCategory` draw terms that
    ## failed the cutoffs and can ask for more terms than the similarity
    ## matrix has (emapplot/treeplot/ssplot: "subscript out of bounds", #349).
    ## When no term passes the cutoffs, fall back to the raw rows so that
    ## pairwise_termsim()/emapplot() still work for such results (#269).
    if (inherits(x, "enrichResult") || inherits(x, "gseaResult")) {
        df <- as.data.frame(x, stringsAsFactors = FALSE)
        if (nrow(df) > 0L) {
            return(df)
        }
        return(as.data.frame(x@result, stringsAsFactors = FALSE))
    }
    if (isS4(x) && "result" %in% methods::slotNames(x)) {
        return(as.data.frame(x@result, stringsAsFactors = FALSE))
    }
    as.data.frame(x, stringsAsFactors = FALSE)
}

default_mnsea_pathway_id <- function(x) {
    result_df <- .result_data(x)
    if (!"ID" %in% colnames(result_df) || nrow(result_df) == 0) {
        yulab.utils::yulab_abort("No mnsea pathways available for plotting.")
    }
    as.character(result_df$ID[1])
}

resolve_mnsea_pathway_id <- function(x, pathway_id = NULL, level = c("pathway", "feature")) {
    level <- match.arg(level)
    if (!is.null(pathway_id)) {
        return(as.character(pathway_id))
    }
    if (level == "pathway") {
        return(NULL)
    }
    default_mnsea_pathway_id(x)
}

resolve_mnsea_layers <- function(layers, layer = NULL) {
    layers <- unique(as.character(layers))
    layers <- layers[!is.na(layers)]
    layers <- layers[layers != "pathway"]

    if (is.null(layer)) {
        return(layers)
    }

    requested <- unique(as.character(layer))
    keep <- intersect(requested, layers)
    keep
}

filter_mnsea_layers <- function(df, layer = NULL, layer_col = "layer", keep_pathway = FALSE) {
    if (is.null(df) || nrow(df) == 0 || !layer_col %in% colnames(df)) {
        return(df)
    }

    keep_layers <- resolve_mnsea_layers(df[[layer_col]], layer = layer)
    if (!is.null(layer) && length(keep_layers) == 0) {
        return(df[0, , drop = FALSE])
    }

    layer_values <- as.character(df[[layer_col]])
    keep <- layer_values %in% keep_layers
    if (keep_pathway) {
        keep <- keep | layer_values == "pathway"
    }
    df <- df[keep, , drop = FALSE]
    if (nrow(df) == 0) {
        return(df)
    }

    final_levels <- keep_layers
    if (is.null(layer)) {
        final_levels <- resolve_mnsea_layers(df[[layer_col]], layer = NULL)
    }
    if (keep_pathway && any(as.character(df[[layer_col]]) == "pathway")) {
        final_levels <- c("pathway", final_levels)
    }
    df[[layer_col]] <- factor(as.character(df[[layer_col]]), levels = unique(final_levels))
    df
}

mnsea_plot_label <- function(name) {
    switch(
        as.character(name),
        contribution = "Contribution",
        share = "Layer share",
        n_feature = "Feature count",
        score = "Feature score",
        abs_score = "Feature magnitude",
        pvalue = "P-value",
        p.adjust = "Adjusted p-value",
        qvalue = "Q-value",
        NES = "NES",
        as.character(name)
    )
}

.rank_mnsea_terms <- function(df, by = c("p.adjust", "NES", "contribution", "share")) {
    by <- match.arg(by)

    if (nrow(df) == 0) {
        return(df[, c("ID", "Description"), drop = FALSE])
    }

    if (by %in% c("contribution", "share")) {
        rank_df <- stats::aggregate(
            df[[by]],
            by = list(ID = df$ID, Description = df$Description),
            FUN = max,
            na.rm = TRUE
        )
        colnames(rank_df)[3] <- ".rank"
        rank_df <- rank_df[order(rank_df$.rank, decreasing = TRUE), , drop = FALSE]
        return(rank_df)
    }

    keep <- c("ID", "Description", by)
    rank_df <- unique(df[, keep, drop = FALSE])
    if (by == "NES") {
        rank_df$.rank <- abs(rank_df$NES)
        rank_df <- rank_df[order(rank_df$.rank, decreasing = TRUE), , drop = FALSE]
    } else {
        rank_df$.rank <- rank_df[[by]]
        rank_df <- rank_df[order(rank_df$.rank, decreasing = FALSE), , drop = FALSE]
    }
    rank_df
}
