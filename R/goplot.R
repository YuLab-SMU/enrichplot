#' @rdname goplot
#' @exportMethod goplot
setMethod("goplot", signature(x = "enrichResult"),
          function(x, showCategory = 10, color = "p.adjust",
                   layout = igraph::layout_with_sugiyama, geom="text",
                   node_label = "term", colors = NULL, ...) {
              goplot.enrichResult(x, showCategory = showCategory,
                  color = color, layout = layout, geom = geom,
                  node_label = node_label, colors = colors, ...)
          })

#' @rdname goplot
#' @exportMethod goplot
setMethod("goplot", signature(x = "gseaResult"),
          function(x, showCategory = 10, color = "p.adjust",
                   layout = igraph::layout_with_sugiyama, geom="text",
                   node_label = "term", colors = NULL, ...) {
              goplot.enrichResult(x, showCategory = showCategory,
                  color = color, layout = layout, geom = geom,
                  node_label = node_label, colors = colors, ...)
          })



#' @importFrom utils data
#' @import GOSemSim
#' @importFrom ggplot2 scale_fill_gradientn
#' @importFrom grid arrow
#' @importFrom grid unit
#' @importFrom rlang check_installed
#' @importFrom yulab.utils get_cache_item
goplot.enrichResult <- function(x, showCategory = 10, color = "p.adjust",
                                layout = igraph::layout_with_sugiyama, geom = "text", 
                                ID = "Description", node_label = "term",
                                colors = NULL, ...) {
    ## validate before any expensive setup (GOSemSim cache, term selection)
    onto <- goplot_ontology(x)

    segment.size <- get_ggrepel_segsize()
    require_suggested('glue', 'for `goplot()`.')
    geneSets <- geneInCategory(x) ## use core gene for gsea result
    selected <- select_terms(x, showCategory)
    id <- selected$ids

    GOSemSim_initial()
    .GOSemSimEnv <- get_cache_item(".GOSemSimEnv")
    gotbl <- .GOSemSimEnv$gotbl

    if (inherits(gotbl, "character")) {
        utils::data("gotbl", package = "GOSemSim", envir = environment())
        gotbl <- get("gotbl")
    }

    GOANCESTOR <- getAncestors(onto)

    anc <- GOANCESTOR[id]
    ca <- anc[[1]]
    for (i in seq_along(anc)[-1L]) {
        ca <- intersect(ca, anc[[i]])
    }

    uanc <- unique(unlist(anc))
    uanc <- uanc[!uanc %in% ca]
    dag_ids <- unique(c(id, uanc))
    dag <- gotbl[gotbl$go_id %in% dag_ids,]

    edge <- dag[, c(5, 1, 4)]
    node <- unique(gotbl[gotbl$go_id %in% dag_ids, 1:3])
    valid_vertices <- node$go_id
    edge <- edge[
        edge[, 1] %in% valid_vertices &
        edge[, 2] %in% valid_vertices,
        ,
        drop = FALSE
    ]
    node$color <- x[node$go_id, color]
    node$size <- sapply(geneSets[node$go_id], length)
    node$plot_label <- make_goplot_label(node, node_label, ID)

    g <- graph_from_data_frame(edge, directed=TRUE, vertices=node)
    E(g)$relationship <- edge[,3]

    require_suggested('ggarchery', 'for `goplot()`.')

    position = ggarchery::position_attractsegment(
            start_shave=.03, 
            end_shave=.03,
            type_shave="proportion"
        )
    p <- ggplot(g, layout = layout)
    if (nrow(edge) > 0L) {
        p <- p + geom_edge(aes(linetype = .data$relationship),
            arrow = arrow(length = unit(2, 'mm')),
            colour="darkgrey", position=position, linewidth = 1)
    }

    if (geom == "label") {
        p <- p + geom_label_repel(aes(label = .data$plot_label,
                                      fill = .data$color,
                                      segment.size = segment.size))
        if (is.null(colors)) {
            p <- p + set_enrichplot_color(type = "fill", name = color,
                                          na.value = "white")
        } else {
            p <- p + set_enrichplot_color(colors = colors, type = "fill",
                                          name = color, na.value = "white")
        }
    } else {
        p <- p + geom_point(aes(color = .data$color), size = 5) +
            geom_text_repel(aes(label = .data$plot_label),
                    segment.size = segment.size, bg.color = "white", bg.r = .1)
        if (is.null(colors)) {
            p <- p + set_enrichplot_color(type = "color", name = color,
                                          na.value = "grey")
        } else {
            p <- p + set_enrichplot_color(colors = colors, type = "color",
                                          name = color, na.value = "grey")
        }
    }

    return(p)
}

#' Build the text shown inside goplot term nodes
#'
#' @param node data.frame of GO terms with columns `go_id`, `Term`, `size`
#'   and `color`.
#' @param node_label one of "term", "id" or "all".
#' @param ID legacy label selector, "Description" or "ID".
#' @return character vector of labels, one per node.
#' @noRd
make_goplot_label <- function(node, node_label, ID) {
    node_label <- match.arg(node_label, c("term", "id", "all"))

    if (node_label == "all") {
        padj <- format.pval(node$color, digits = 2L, eps = 1e-4)
        stats <- ifelse(is.na(node$color), "",
                        paste0("\n", node$size, " genes (padj = ", padj, ")"))
        return(glue::glue("{go_id}\n{Term}{stats}",
                          go_id = node$go_id, Term = node$Term, stats = stats))
    }

    spec <- if (node_label == "id") "ID" else ID
    if (!spec %in% c("ID", "Description")) {
        return(glue::glue(spec, ID = node$go_id, Description = node$Term))
    }
    glue::glue(sprintf("{%s}", spec), ID = node$go_id, Description = node$Term)
}

#' Resolve and validate the ontology of a result passed to goplot
#'
#' `goplot()` draws a single GO DAG, so results spanning several ontologies
#' cannot be shown. The check runs before any expensive setup to fail early
#' with an actionable message.
#'
#' @param x an `enrichResult` or `gseaResult`.
#' @return one of "BP", "MF" or "CC".
#' @noRd
goplot_ontology <- function(x) {
    onto <- if (inherits(x, "gseaResult")) x@setType else x@ontology
    onto <- toupper(as.character(onto)[1L])

    if (onto %in% c("BP", "MF", "CC")) {
        return(onto)
    }

    msg <- sprintf(
        paste0(
            "`goplot()` draws a single GO DAG and needs a result for one ",
            "ontology (BP, MF or CC), but the result ontology is `%s`."
        ),
        onto
    )
    if ("ONTOLOGY" %in% colnames(x@result)) {
        msg <- paste0(
            msg,
            " Re-run the enrichment with `ont = \"BP\"`, `\"MF\"` or `\"CC\"`, ",
            "or keep one ontology from this result with ",
            "`subset_ontology(x, \"BP\")`."
        )
    } else {
        msg <- paste0(msg, " `goplot()` supports GO enrichment results only.")
    }
    yulab_abort(msg, class = "goplot_ontology_error")
}

#' @importFrom utils getFromNamespace
GOSemSim_initial <- getFromNamespace(".initial", "GOSemSim")
getAncestors <- getFromNamespace("getAncestors", "GOSemSim")
