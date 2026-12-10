#' Use wordcloud algorithm to get group tags
#'
#' Returns one short tag per cluster. The cluster id is kept as the name of
#' the result so callers can use it for grouping and the tag for display.
#'
#' @param node_data data frame with a cluster column and a term column.
#' @param nWords the number of words in each cluster tag.
#' @param cluster_col column holding the cluster id.
#' @param label_col column holding the term descriptions.
#' @return a named character vector (names are cluster ids).
#' @importFrom utils head
#' @noRd
get_wordcloud <- function(node_data, nWords = 4, cluster_col = "color2",
                          label_col = "name") {
    if (!is.numeric(nWords) || length(nWords) != 1L ||
        is.na(nWords) || nWords < 1) {
        nWords <- 4L
    }

    clusters <- unique(as.character(node_data[[cluster_col]]))
    labels <- vapply(clusters, function(cluster) {
        is_member <- as.character(node_data[[cluster_col]]) == cluster
        terms <- node_data[[label_col]][is_member]
        if (length(terms) == 0 || all(is.na(terms))) {
            return(cluster)
        }

        cleaned <- tolower(terms) |>
            gsub(" in ", " ", x = _) |>
            gsub(" [0-9]+ ", " ", x = _) |>
            gsub("^[0-9]+ ", "", x = _) |>
            gsub(" [0-9]+$", "", x = _) |>
            gsub(" [a-z] ", " ", x = _) |>
            gsub("^[a-z] ", "", x = _) |>
            gsub(" [a-z]$", "", x = _) |>
            gsub(" / ", " ", x = _) |>
            gsub(" and ", " ", x = _) |>
            gsub(" of ", " ", x = _) |>
            gsub(",", " ", x = _) |>
            gsub(" - ", " ", x = _) |>
            gsub("\\s+", " ", x = _) |>
            trimws()

        tokens <- strsplit(cleaned, "\\s+")
        words <- unlist(tokens)
        words <- words[!is.na(words) & nzchar(words)]
        if (length(words) == 0) {
            return(cluster)
        }

        stop_words <- c("the", "and", "for", "with", "via", "by", "to",
                        "a", "an", "in", "of", "on", "at")
        freq <- table(words)
        meaningful <- names(freq)[!names(freq) %in% stop_words]
        if (length(meaningful) == 0) {
            return(cluster)
        }
        top_words <- head(
            meaningful[order(freq[meaningful], decreasing = TRUE)],
            nWords
        )
        ordered <- calculate_word_positions(tokens, top_words)
        paste(if (is.null(ordered)) top_words else ordered, collapse = " ")
    }, character(1))
    names(labels) <- clusters

    ## Two clusters can share the same top words; keep their tags distinct.
    dup <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
    labels[dup] <- paste0(labels[dup], " [", names(labels)[dup], "]")
    labels
}


#' Order candidate words by their average position in cleaned terms
#'
#' @param tokens a list of character vectors, one vector of words per term.
#' @param candidate_words words to order.
#' @return the candidate words in position order, or NULL when either input
#' is empty.
#' @noRd
calculate_word_positions <- function(tokens, candidate_words) {
    if (length(tokens) == 0 || length(candidate_words) == 0) {
        return(NULL)
    }
    ranks <- setNames(vapply(candidate_words, function(word) {
        positions <- unlist(lapply(tokens, function(w) which(w == word)),
                            use.names = FALSE)
        if (length(positions)) mean(positions) else Inf
    }, numeric(1), USE.NAMES = FALSE), candidate_words)
    names(sort(ranks))
}
