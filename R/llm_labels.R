#' Create an LLM-based cluster labeler
#'
#' The returned function has the same contract as `get_wordcloud()`: given a
#' data frame with `name` (term descriptions) and `color2` (cluster id), it
#' returns a named character vector of short cluster tags. It can be passed as
#' `cluster_label` to `treeplot()` or `emapplot()`.
#'
#' Labels are cached in the enrichment object (see [init_label_cache()]), so
#' repeating a plot does not call the model again.
#'
#' @param model model id understood by `aisdk` (e.g. `"deepseek:deepseek-chat"`).
#' `NULL` uses the current `aisdk` default.
#' @param temperature sampling temperature; `0` gives the most stable labels.
#' @param prompt_version bump this when the prompt changes, to invalidate old
#' cache entries.
#' @param max_tokens token cap for one request covering all clusters.
#' @return a function suitable for the `cluster_label` argument.
#' @export
llm_cluster_labels <- function(model = NULL, temperature = 0,
                               prompt_version = "cluster-namer-v1",
                               max_tokens = 300) {
    if (!requireNamespace("aisdk", quietly = TRUE)) {
        yulab_abort(
            "`llm_cluster_labels()` requires the 'aisdk' package; install it with install.packages('aisdk').",
            class = "enrichplot_dep_error"
        )
    }
    model_id <- if (is.null(model)) {
        "aisdk-default"
    } else if (is.character(model)) {
        model[1L]
    } else {
        paste(class(model), collapse = "/")
    }

    labeler <- function(node_data, nWords = 4, ...) {
        ids <- as.character(node_data[["color2"]])
        clusters <- split(as.character(node_data[["name"]]), ids)
        lines <- vapply(names(clusters), function(cl) {
            terms <- sub("\\s+\\[[^]]+\\]$", "", clusters[[cl]])
            terms <- sort(unique(terms))
            sprintf("- %s: %s", cl, paste(terms, collapse = "; "))
        }, character(1))
        prompt <- paste0(
            "You are naming clusters of Gene Ontology biological process terms.\n",
            "For each cluster, give ONE concise noun phrase (at most 5 words) ",
            "that names the common biological theme of all its terms.\n",
            "Use standard biological wording; do not quote, do not invent new ",
            "biology, and do not just repeat the longest term. If the terms ",
            "have no common theme, use the exact text NO COMMON THEME.\n\n",
            paste(lines, collapse = "\n")
        )
        schema <- aisdk::z_object(
            labels = aisdk::z_array(
                aisdk::z_object(
                    id = aisdk::z_string(
                        description = "cluster id, exactly as given"
                    ),
                    label = aisdk::z_string(
                        description = "short noun phrase, at most 5 words",
                        max_length = 60
                    )
                ),
                min_items = length(clusters)
            )
        )
        result <- aisdk::generate_object(
            model = model, prompt = prompt, schema = schema,
            temperature = temperature, max_tokens = max_tokens, mode = "json"
        )
        raw <- result$object$labels
        stats::setNames(
            vapply(raw, function(z) as.character(z$label), character(1)),
            vapply(raw, function(z) as.character(z$id), character(1))
        )
    }
    attr(labeler, "labeler_meta") <- list(
        type = "llm", model = model_id, temperature = temperature,
        prompt_version = prompt_version
    )
    labeler
}
