#' Tree plot for enrichment results
#'
#' Creates hierarchical tree visualization of enriched terms based on similarity
#'
#' @rdname treeplot
#' @exportMethod treeplot
setMethod("treeplot", signature(x = "enrichResult"), function(x, ...) {
    treeplot_internal(x, size_var = "Count", ...)
})


#' @rdname treeplot
#' @exportMethod treeplot
setMethod("treeplot", signature(x = "gseaResult"), function(x, ...) {
    treeplot_internal(x, size_var = "setSize", ...)
})

#' @rdname treeplot
#' @details
#' For `compareClusterResult` with `cluster_panel = "heatMap"`, the heatmap
#' widens as more columns are added. Set `heatmap_col_width` to a positive
#' number to specify the width of each column as a fraction of the tree's
#' horizontal span. Labels are horizontal for up to two columns and vertical
#' for more columns. Set `colnames_angle` to override the angle in degrees.
#' Cells without reported enrichment are drawn in grey. A cluster that holds a
#' single term gets no clade label, so its term name is shown only once. Long
#' term names can be clipped at the panel edge: increase `hexpand` to make
#' room. Clade labels are drawn `cladelab_offset` past the term label anchors,
#' so they may still overlap long term names; raise `cladelab_offset` as well.
#' @exportMethod treeplot
setMethod("treeplot", signature(x = "compareClusterResult"), function(x, ...) {
    treeplot_compareCluster(x, ...)
})


#' @rdname treeplot
#' @param showCategory number of enriched terms to display
#' @param color variable to color nodes, e.g. 'p.adjust', 'pvalue', or 'qvalue'
#' @param size_var variable for node size, e.g. 'Count' (for enrichResult) or 'setSize' (for gseaResult)
#' @param split optional result column used to keep split metadata available for faceting
#' @param nCluster number of clusters for tree cutting
#' @param cluster_method hierarchical clustering method
#' @param label_format wrap length for labels or custom formatting function
#' @param fontsize_tiplab font size for tip labels
#' @param fontsize_cladelab font size for clade labels
#' @param group_color vector of colors for groups
#' @param extend extend length for clade labels
#' @param hilight whether to highlight clades
#' @param align alignment for highlight rectangles
#' @param hexpand expand x limits by amount of xrange * hexpand
#' @param tiplab_offset offset for tip labels
#' @param cladelab_offset offset for clade labels
#' @param cluster_label optional function `(node_data, nWords)` returning named
#' cluster tags; see [llm_cluster_labels()]. Tags are cached in `x`.
#' @return ggplot2 object representing the tree plot
#' @importFrom ggtree ggtree geom_tiplab geom_tippoint groupClade geom_cladelab geom_hilight
#' @importFrom ggplot2 scale_size_continuous guides guide_legend guide_colorbar
#' @importFrom stats hclust cutree as.dist
treeplot_internal <- function(
    x,
    showCategory = 30,
    color = "p.adjust",
    size_var = c("Count", "setSize"),
    split = NULL,
    nCluster = 5,
    cluster_method = "ward.D",
    label_format = 30,
    fontsize_tiplab = 4,
    fontsize_cladelab = 4,
    group_color = NULL,
    extend = 0.3,
    hilight = TRUE,
    align = "both",
    hexpand = 0.1,
    tiplab_offset = 0.2,
    cladelab_offset = 1,
    cluster_label = NULL
) {
    # Input validation
    if (!inherits(x, c("enrichResult", "gseaResult", "compareClusterResult"))) {
        stop(
            "x must be an enrichResult, gseaResult, or compareClusterResult object"
        )
    }

    selected_terms <- NULL

    # Get selected categories
    if (!is.null(split)) {
        available_terms <- fortify(x, showCategory = NULL)
        if (!split %in% colnames(available_terms)) {
            stop("split column not found in enrichment result: ", split)
        }
        selected_terms <- fortify(x, showCategory = showCategory, split = split)
        keep <- unique(as.character(selected_terms$Description))
    } else {
        n <- update_n(x, showCategory)
        if (is.numeric(n)) {
            keep <- seq_len(n)
        } else {
            keep <- match(n, rownames(x@termsim))
        }
    }
    keep <- keep[!is.na(keep)]

    if (length(keep) == 0) {
        stop("no enriched term found...")
    }

    # Prepare similarity matrix
    termsim2 <- fill_termsim(x, keep)

    # Single-pathway boundary: hierarchical clustering needs at least two objects.
    if (length(keep) == 1) {
        d <- data.frame(
            label = rownames(termsim2),
            stringsAsFactors = FALSE
        )
        if (!is.null(split) && !is.null(selected_terms)) {
            split_df <- unique(selected_terms[, c("Description", split), drop = FALSE])
            split_map <- stats::setNames(
                as.character(split_df[[split]]),
                as.character(split_df$Description)
            )
            d[[split]] <- unname(split_map[d$label])
        }
        return(
            ggplot(d, aes(x = 0, y = 0, label = .data$label)) +
                geom_text() +
                theme_void()
        )
    }

    # Hierarchical clustering
    hc <- hclust(as.dist(1 - termsim2), method = cluster_method)
    nCluster <- min(nCluster, max(1, length(keep)))
    clus <- cutree(hc, nCluster)

    # Prepare data for plotting
    size_var <- intersect(size_var, colnames(x[]))[1]
    if (is.na(size_var)) {
        stop("size_var not found in enrichment result")
    }
    
    # Extract columns and ensure they exist
    d <- x[keep, c(color, size_var)]
    
    # Handle case where columns are collapsed (e.g. tibble with duplicate columns)
    if (ncol(d) == 1 && color == size_var) {
        d <- data.frame(d, d)
        names(d) <- c(color, size_var)
    }

    # Determine safe size column name
    size_col <- "size"
    if (color == "size") {
        size_col <- "size_value"
    }

    # Rename size column
    names(d)[2] <- size_col
    
    # Add label column from cluster names
    d$label <- names(clus)
    
    # Select columns safely
    keep_cols <- c("label", color, size_col)
    if (!is.null(split) && !is.null(selected_terms)) {
        split_df <- unique(selected_terms[, c("Description", split), drop = FALSE])
        split_map <- stats::setNames(
            as.character(split_df[[split]]),
            as.character(split_df$Description)
        )
        d[[split]] <- unname(split_map[d$label])
        keep_cols <- c(keep_cols, split)
    }
    d <- d[, keep_cols]

    # Create tree plot
    p <- create_tree_plot(
        hc = hc,
        clus = clus,
        data = d,
        label_format = label_format,
        fontsize_tiplab = fontsize_tiplab,
        fontsize_cladelab = fontsize_cladelab,
        group_color = group_color,
        extend = extend,
        hilight = hilight,
        align = align,
        color_var = color,
        size_var = size_col,
        split_var = split,
        tiplab_offset = tiplab_offset,
        cladelab_offset = cladelab_offset,
        cluster_label = cluster_label,
        label_cache = .get_label_cache(x)
    )

    # Add styling
    p <- p +
        scale_size_continuous(
            name = size_var,
            range = c(3, 8)
        ) +
        ggtree::hexpand(ratio = hexpand) +
        guides(
            size = guide_legend(order = 1),
            color = guide_colorbar(order = 2)
        )

    return(p)
}

#' Tree plot for compareClusterResult objects
#'
#' @param x compareClusterResult object
#' @param showCategory number of enriched terms to display
#' @param color variable to color nodes
#' @param nCluster number of clusters
#' @param cluster_method hierarchical clustering method
#' @param label_format label formatting
#' @param fontsize_tiplab tip label font size
#' @param fontsize_cladelab clade label font size
#' @param group_color group colors
#' @param extend extend length
#' @param hilight whether to highlight clades
#' @param align highlight alignment
#' @param hexpand expand x limits
#' @param tiplab_offset tip label offset
#' @param cladelab_offset clade label offset
#' @param pie proportion method for pie charts ("equal" or "Count")
#' @param cluster_panel panel type for clusters ("pie", "heatMap", or "dotplot")
#' @param legend_n number of legend items for pie charts
#' @param colnames_angle column label angle in degrees. `NULL` uses the default
#'   for the selected panel.
#' @param heatmap_col_width width of each heatmap column relative to the tree's
#'   horizontal span. `NULL` uses one eighth of the span per column, with a
#'   minimum total heatmap width of half the span.
#' @importFrom ggtree gheatmap
#' @importFrom scatterpie geom_scatterpie geom_scatterpie_legend
#' @importFrom ggnewscale new_scale_fill new_scale_colour
#' @noRd
treeplot_compareCluster <- function(
    x,
    showCategory = 30,
    color = "p.adjust",
    nCluster = 5,
    cluster_method = "ward.D",
    label_format = 30,
    fontsize_tiplab = 4,
    fontsize_cladelab = 4,
    group_color = NULL,
    extend = 0.3,
    hilight = TRUE,
    align = "both",
    hexpand = 0.1,
    tiplab_offset = 0.2,
    cladelab_offset = 1,
    pie = "equal",
    cluster_panel = "pie",
    legend_n = 3,
    colnames_angle = NULL,
    heatmap_col_width = NULL,
    cluster_label = NULL
) {
    # Prepare data for compareClusterResult
    y <- fortify(
        x,
        showCategory = showCategory,
        includeAll = TRUE,
        split = NULL
    )
    y$Cluster <- sub("\n.*", "", y$Cluster)

    if ("core_enrichment" %in% colnames(y)) {
        y$geneID <- y$core_enrichment
    }

    # Prepare cluster matrix
    ID_Cluster_mat <- prepare_pie_category(y, pie = pie)

    # Get selected categories
    keep <- rownames(ID_Cluster_mat)

    if (length(keep) == 0) {
        stop("no enriched term found...")
    }

    # Prepare similarity matrix
    termsim2 <- fill_termsim(x, keep)

    # Hierarchical clustering
    hc <- hclust(as.dist(1 - termsim2), method = cluster_method)
    nCluster <- min(nCluster, max(1, length(keep)))
    clus <- cutree(hc, nCluster)

    # Prepare data for plotting
    merged_ggData <- merge_compareClusterResult(y)
    rownames(merged_ggData) <- merged_ggData$Description
    d <- data.frame(
        label = names(clus),
        count = merged_ggData[names(clus), "Count"]
    )

    n_columns <- ncol(ID_Cluster_mat)
    heatmap_width <- 0
    label_offset <- 0
    if (!is.null(heatmap_col_width) && cluster_panel != "heatMap") {
        yulab_warn(paste0(
            "`heatmap_col_width` only applies to `cluster_panel = \"heatMap\"`; ",
            "it is ignored here."
        ))
    }
    if (cluster_panel == "heatMap") {
        if (is.null(heatmap_col_width)) {
            # Keep the historical half-span total for up to four columns, then
            # hold each column at one eighth of the span.
            heatmap_width <- max(0.5, n_columns / 8)
        } else {
            if (length(heatmap_col_width) != 1L || !is.numeric(heatmap_col_width) ||
                !is.finite(heatmap_col_width) || heatmap_col_width <= 0) {
                yulab_abort(
                    "`heatmap_col_width` must be a positive finite number.",
                    class = "enrichplot_param_error"
                )
            }
            heatmap_width <- n_columns * heatmap_col_width
        }
        # gheatmap centers the first tile one column width past the tree.
        label_offset <- heatmap_width * (1 + 0.5 / n_columns)
    }
    if (is.null(colnames_angle)) {
        colnames_angle <- if (cluster_panel == "heatMap" && n_columns > 2L) 90 else 0
    }

    # Create base tree plot
    p <- create_tree_plot(
        hc = hc,
        clus = clus,
        data = d,
        label_format = label_format,
        fontsize_tiplab = fontsize_tiplab,
        fontsize_cladelab = fontsize_cladelab,
        group_color = group_color,
        extend = extend,
        hilight = hilight,
        align = align,
        color_var = color,
        tiplab_offset = tiplab_offset,
        cladelab_offset = cladelab_offset,
        label_offset = label_offset,
        add_tippoint = FALSE, # Don't add tip points for compareCluster
        cluster_label = cluster_label,
        label_cache = .get_label_cache(x)
    )

    # Add cluster panel based on type
    p <- add_cluster_panel(
        p = p,
        cluster_panel = cluster_panel,
        ID_Cluster_mat = ID_Cluster_mat,
        x = x,
        color = color,
        legend_n = legend_n,
        colnames_angle = colnames_angle,
        hexpand = hexpand,
        heatmap_width = heatmap_width
    )

    return(p)
}

#' Add cluster panel to tree plot
#'
#' @param p tree plot
#' @param cluster_panel panel type
#' @param ID_Cluster_mat cluster matrix
#' @param x compareClusterResult object
#' @param color color variable
#' @param legend_n legend items count
#' @param colnames_angle column names angle
#' @param hexpand expand ratio
#' @param heatmap_width total heatmap width relative to the tree's span
#' @importFrom rlang sym
#' @noRd
add_cluster_panel <- function(
    p,
    cluster_panel,
    ID_Cluster_mat,
    x,
    color,
    legend_n,
    colnames_angle,
    hexpand,
    heatmap_width
) {
    p_data <- as.data.frame(p$data)
    p_data <- p_data[which(!is.na(p_data$label)), ]
    rownames(p_data) <- p_data$label
    p_data <- p_data[rownames(ID_Cluster_mat), ]

    if (cluster_panel == "pie") {
        # Add pie chart panel
        ID_Cluster_mat$radius <- sqrt(p_data$count / sum(p_data$count))
        ID_Cluster_mat$x <- p_data$x
        ID_Cluster_mat$y <- p_data$y
        ID_Cluster_mat$node <- p_data$node

        p <- p +
            ggnewscale::new_scale_fill() +
            scatterpie::geom_scatterpie(
                aes(x = .data$x, y = .data$y, r = .data$radius),
                data = ID_Cluster_mat,
                cols = colnames(ID_Cluster_mat)[1:(ncol(ID_Cluster_mat) - 4)],
                color = NA
            ) +
            scatterpie::geom_scatterpie_legend(
                ID_Cluster_mat$radius,
                x = 0.8,
                y = 0.1,
                n = legend_n,
                labeller = function(x) round(sum(p_data$count) * x^2)
            ) +
            labs(fill = "Cluster") +
            coord_equal()
    } else if (cluster_panel == "heatMap") {
        # Add heatmap panel
        heatMapData <- as.data.frame(x)
        heatMapData$Cluster <- as.character(heatMapData$Cluster)
        heatMapData <- heatMapData[
            heatMapData$Cluster %in% colnames(ID_Cluster_mat),
        ]
        heatMapData <- heatMapData[
            heatMapData$Description %in% rownames(ID_Cluster_mat),
        ]

        ID_Cluster_mat[] <- NA_real_
        for (i in seq_len(nrow(heatMapData))) {
            ID_Cluster_mat[
                heatMapData[i, "Description"],
                heatMapData[i, "Cluster"]
            ] <- heatMapData[i, color]
        }

        # `colnames = FALSE` makes gheatmap() add its own y scale, which
        # replaces the tree scale and announces that on every call.
        p <- suppressMessages(ggtree::gheatmap(
            p + ggnewscale::new_scale_fill(),
            ID_Cluster_mat,
            colnames = FALSE,
            width = heatmap_width
        ))
        # gheatmap() records the column layout in `data_axis`; older versions
        # do not, so reproduce its placement (one column width past the tree).
        column_positions <- attr(p, "data_axis", exact = TRUE)
        if (is.null(column_positions)) {
            tree_span <- diff(range(p$data$x, na.rm = TRUE))
            tile_width <- heatmap_width * tree_span / ncol(ID_Cluster_mat)
            column_positions <- data.frame(
                from = colnames(ID_Cluster_mat),
                to = max(p$data$x, na.rm = TRUE) +
                    seq_len(ncol(ID_Cluster_mat)) * tile_width
            )
        }
        if (length(column_positions$to) != ncol(ID_Cluster_mat)) {
            yulab_abort(
                paste0(
                    "Could not locate the heatmap columns; ",
                    "please update ggtree."
                ),
                class = "enrichplot_ggtree_error"
            )
        }

        # Axis labels reserve space below the tiles, including for long names.
        p <- suppressMessages(
            p +
                scale_x_continuous(
                    breaks = column_positions$to,
                    labels = as.character(column_positions$from),
                    guide = ggplot2::guide_axis(angle = colnames_angle)
                ) +
                theme(
                    axis.text.x = element_text(
                        size = 9, color = "black", margin = ggplot2::margin(t = 3)
                    )
                ) +
                set_enrichplot_color(
                    type = "fill",
                    transform = "log10",
                    name = color,
                    na.value = "grey90"
                )
        )
    } else if (cluster_panel == "dotplot") {
        # Add dotplot panel
        require_suggested('ggtreeExtra', 'for `treeplot(cluster_panel = \"dotplot\")`.')
        ggplot2_attached <- "package:ggplot2" %in% search()
        if (!ggplot2_attached) {
            suppressPackageStartupMessages(base::library("ggplot2"))
            on.exit(base::detach("package:ggplot2"), add = TRUE)
        }
        dotdata <- as.data.frame(x)
        pData <- as.data.frame(p$data)
        paths <- pData$label[order(pData$y, decreasing = TRUE)]
        paths <- paths[!is.na(paths)]
        dotdata <- dotdata[dotdata$Description %in% paths, ]
        dotdata <- dplyr::select(dotdata, "Description", dplyr::everything())

        p <- p +
            ggnewscale::new_scale_colour() +
            ggtreeExtra::geom_fruit(
                data = dotdata,
                geom = "geom_point",
                mapping = aes(
                    x = !!sym("Cluster"),
                    y = !!sym("Description"),
                    size = !!sym("Count"),
                    color = .data[[color]]
                ),
                pwidth = 0.06 * ncol(ID_Cluster_mat),
                axis.params = list(
                    axis = "x",
                    text.size = 3,
                    line.alpha = 0,
                    text.angle = colnames_angle
                )
            ) +
            set_enrichplot_color(transform = "log10", name = color)
    }

    return(p + ggtree::hexpand(ratio = hexpand))
}

#' Create tree plot from clustering results
#'
#' @param hc hierarchical clustering result
#' @param clus cluster assignments
#' @param data node data
#' @param label_format label formatting
#' @param fontsize_tiplab tip label font size
#' @param fontsize_cladelab clade label font size
#' @param group_color group colors
#' @param extend extend length
#' @param hilight whether to highlight
#' @param align highlight alignment
#' @param color_var color variable name
#' @param tiplab_offset tip label offset
#' @param cladelab_offset clade label offset
#' @param add_tippoint whether to add tip points (default: TRUE)
#' @param label_offset extra space for labels, relative to the tree's span
#' @noRd
#' @importFrom ggfun %<+%
create_tree_plot <- function(
    hc,
    clus,
    data,
    label_format,
    fontsize_tiplab,
    fontsize_cladelab,
    group_color,
    extend,
    hilight,
    align = 'left',
    color_var,
    size_var = 'size',
    split_var = NULL,
    tiplab_offset = 0.2,
    cladelab_offset,
    add_tippoint = TRUE,
    label_offset = 0,
    cluster_label = NULL,
    label_cache = NULL
) {
    # Set colors
    cluster_levels <- paste0("cluster_", sort(unique(as.numeric(clus))))
    if (is.null(group_color)) {
        require_suggested('scales', 'for `treeplot()`.')
        n_clusters <- length(unique(clus))
        group_color <- scales::hue_pal()(n_clusters)
    }
    if (is.null(names(group_color))) {
        names(group_color) <- cluster_levels
    }

    # Create base tree
    p <- ggtree(hc, hang = -1, branch.length = "none")
    label_shift <- label_offset * diff(range(p$data$x, na.rm = TRUE))

    # Group nodes
    dat <- data.frame(
        name = names(clus),
        cls = factor(
            paste0("cluster_", as.numeric(clus)),
            levels = names(group_color)
        )
    )
    grp <- apply(table(dat), 2, function(x) names(x[x == 1]))
    clades <- vapply(grp, \(nodes) ggtree::MRCA(p, nodes), numeric(1))
    p <- groupClade(p, clades, "group") +
        aes(color = .data$group) +
        scale_color_manual(
            values = group_color,
            breaks = names(group_color),
            na.value = "grey50"
        )

    # Add tip points and labels
    p <- p %<+% data
    if (!is.null(split_var) && split_var %in% colnames(data)) {
        p <- annotate_tree_splits(p, split_var)
    }

    # Add clade labels and highlights
    if (hilight) {
        p <- add_clade_labels(
            p,
            clades,
            label_format,
            fontsize_cladelab,
            group_color,
            extend,
            align,
            split_var = split_var,
            offset = cladelab_offset + label_shift,
            # A single-tip clade already shows its term label; skip the
            # truncated cluster label that would sit next to it.
            omit_singleton_labels = label_offset > 0,
            cluster_label = cluster_label,
            label_cache = label_cache
        )
    }

    if (add_tippoint) {
        p <- p +
            ggnewscale::new_scale_colour() +
            geom_tippoint(aes(
                color = .data[[color_var]],
                size = .data[[size_var]]
            ))
        if (color_var %in% c("pvalue", "qvalue", "p.adjust")) {
            p <- p + set_enrichplot_color(transform = 'log10')
        } else {
            p <- p +
                set_enrichplot_color(
                    colors = rev(get_enrichplot_color(3)),
                )
        }
    }

    # Tip labels are geom_tiplab() text, not y-axis tick labels, so a ggplot2
    # scale_y_discrete(labels = ...) cannot reach them (#197). Wrap the tree
    # data before the layer is built so `label_format` works here too.
    if (!is.null(label_format)) {
        label_func <- .label_format(label_format)
        is_tip <- p$data$isTip
        p$data$label[is_tip] <- label_func(p$data$label[is_tip])
    }

    p <- p +
        geom_tiplab(
            offset = tiplab_offset + label_shift,
            hjust = 0,
            size = fontsize_tiplab
        )

    return(p)
}


#' Add clade labels and highlights to tree plot
#'
#' @param p tree plot
#' @param clades clade definitions
#' @param label_format label formatting
#' @param fontsize font size
#' @param group_color group colors
#' @param extend extend length
#' @param align highlight alignment
#' @param split_var optional split column
#' @param offset clade label offset
#' @param omit_singleton_labels whether to label only clades with several tips
#' @importFrom ggplot2 scale_fill_manual
#' @noRd
add_clade_labels <- function(
    p,
    clades,
    label_format,
    fontsize,
    group_color,
    extend,
    align,
    split_var = NULL,
    offset,
    omit_singleton_labels = FALSE,
    cluster_label = NULL,
    label_cache = NULL
) {
    # Prepare clade label data
    df <- data.frame(
        node = as.numeric(clades),
        labels = names(clades),
        cluster = factor(names(clades), levels = names(group_color))
    )

    # Get the tree data to access tip labels
    pdata <- as.data.frame(p$data)
    pdata <- pdata[!is.na(pdata$label), ]

    # Cluster tags are display-only: the clade itself is keyed by node.
    wordcloud_data <- data.frame(
        name = pdata$label,
        color2 = pdata$group
    )
    cluster_labels <- .get_cluster_tags(
        wordcloud_data,
        cluster_label = cluster_label,
        cache = label_cache,
        nWords = 4
    )
    df$labels <- unname(cluster_labels[as.character(df$cluster)])

    # Apply label formatting
    label_func <- default_labeller(label_format)
    if (is.function(label_format)) {
        label_func <- label_format
    }
    df$labels <- label_func(df$labels)

    df$color <- group_color
    if (!is.null(split_var) && split_var %in% colnames(p$data)) {
        node_split <- stats::setNames(
            as.character(p$data[[split_var]]),
            as.character(p$data$node)
        )
        df[[split_var]] <- unname(node_split[as.character(df$node)])
        df <- df[!is.na(df[[split_var]]), , drop = FALSE]
    }
    if (nrow(df) == 0) {
        return(p)
    }

    # Single-tip clades keep their term label and skip the cluster label.
    label_df <- df
    if (omit_singleton_labels) {
        tip_nodes <- as.data.frame(p$data)
        tip_nodes <- tip_nodes$node[tip_nodes$isTip]
        label_df <- df[!df$node %in% tip_nodes, , drop = FALSE]
    }

    # Add clade labels and highlights
    p <- p + ggnewscale::new_scale_colour()
    if (nrow(label_df) > 0) {
        p <- p +
            geom_cladelab(
                data = label_df,
                mapping = aes(
                    node = !!sym('node'),
                    label = !!sym('labels'),
                    color = !!sym('cluster')
                ),
                textcolor = "black",
                extend = extend,
                show.legend = FALSE,
                fontsize = fontsize,
                offset = offset
            ) +
            scale_color_manual(values = group_color, guide = 'none')
    }
    p <- p +
        geom_hilight(
            data = df,
            mapping = aes(node = !!sym('node'), fill = !!sym('cluster')),
            show.legend = FALSE,
            align = align
        ) +
        scale_fill_manual(values = group_color, guide = 'none')

    return(p)
}


#' Annotate tree nodes with split metadata
#'
#' @param p ggtree object
#' @param split_var split column name
#' @return ggtree object with split assignments for tips and pure internal clades
#' @noRd
annotate_tree_splits <- function(p, split_var) {
    pdata <- as.data.frame(p$data)
    node_split <- stats::setNames(
        as.character(pdata[[split_var]]),
        as.character(pdata$node)
    )
    internal_nodes <- sort(unique(pdata$node[!pdata$isTip]))

    for (node in internal_nodes) {
        child_nodes <- as.character(pdata$node[pdata$parent == node])
        child_splits <- unique(stats::na.omit(node_split[child_nodes]))
        node_split[as.character(node)] <- if (length(child_splits) == 1) {
            child_splits
        } else {
            NA_character_
        }
    }

    p$data[[split_var]] <- unname(node_split[as.character(p$data$node)])
    p
}


#' Fill the upper triangular matrix completely
#'
#' @param x enrichment result
#' @param keep selected categories
#' @return filled similarity matrix
#' @noRd
fill_termsim <- function(x, keep) {
    ## Subsetting an unpopulated termsim used to fail with the cryptic
    ## "no 'dimnames' attribute for array"; say what is actually missing instead.
    has_pairsim(x)
    termsim <- x@termsim[keep, keep, drop = FALSE]
    termsim[which(is.na(termsim))] <- 0
    termsim2 <- termsim + t(termsim)
    dimnames(termsim2) <- dimnames(termsim)
    diag(termsim2) <- 1
    return(termsim2)
}
