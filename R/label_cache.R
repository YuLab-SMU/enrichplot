#' Initialise the cluster-label cache on an enrichment object
#'
#' The cache is an environment stored as an attribute of `x`. Because an
#' environment has reference semantics, plot methods can write to it without
#' the caller re-assigning the object, and it survives `saveRDS()`/`readRDS()`.
#'
#' @param x an S4 enrichment result.
#' @return `x` with the cache attached.
#' @export
init_label_cache <- function(x) {
    cache <- attr(x, LABEL_CACHE_ATTR, exact = TRUE)
    if (!.valid_label_cache(cache)) {
        attr(x, LABEL_CACHE_ATTR) <- .new_label_cache()
    }
    x
}

#' Clear the cluster-label cache of an enrichment object
#'
#' @param x an S4 enrichment result.
#' @return `x` invisibly; the change is visible in the caller's object.
#' @export
clear_label_cache <- function(x) {
    cache <- attr(x, LABEL_CACHE_ATTR, exact = TRUE)
    if (.valid_label_cache(cache)) {
        rm(list = ls(cache$entries, all.names = TRUE), envir = cache$entries)
        cache$order <- character()
    }
    invisible(x)
}

LABEL_CACHE_ATTR <- "enrichplot_label_cache"
LABEL_CACHE_VERSION <- 1L
LABEL_CACHE_MAX <- 100L

.new_label_cache <- function() {
    cache <- new.env(parent = emptyenv())
    cache$version <- LABEL_CACHE_VERSION
    cache$entries <- new.env(parent = emptyenv())
    cache$order <- character()
    cache$max_entries <- LABEL_CACHE_MAX
    cache
}

.valid_label_cache <- function(cache) {
    is.environment(cache) &&
        identical(cache$version, LABEL_CACHE_VERSION) &&
        is.environment(cache$entries) &&
        is.character(cache$order)
}

.get_label_cache <- function(x) {
    cache <- attr(x, LABEL_CACHE_ATTR, exact = TRUE)
    if (.valid_label_cache(cache)) cache else NULL
}

.label_cache_key <- function(meta, clusters, nWords) {
    rlang::hash(list(
        version = LABEL_CACHE_VERSION,
        meta = meta,
        clusters = lapply(clusters, function(z) sort(unique(as.character(z)))),
        nWords = nWords
    ))
}

.cache_get <- function(cache, key) {
    if (is.null(cache) || !exists(key, envir = cache$entries, inherits = FALSE)) {
        return(NULL)
    }
    ## Move the hit to the end so the order stays least-recently-used first.
    cache$order <- c(setdiff(cache$order, key), key)
    cache$entries[[key]]
}

.cache_set <- function(cache, key, entry) {
    if (is.null(cache)) {
        return(invisible(NULL))
    }
    cache$entries[[key]] <- entry
    cache$order <- c(setdiff(cache$order, key), key)
    if (length(cache$order) > cache$max_entries) {
        drop <- head(cache$order, length(cache$order) - cache$max_entries)
        rm(list = drop, envir = cache$entries)
        cache$order <- utils::tail(cache$order, cache$max_entries)
    }
    invisible(NULL)
}

.labeler_meta <- function(cluster_label) {
    if (is.null(cluster_label)) {
        return(list(type = "wordcloud", version = LABEL_CACHE_VERSION))
    }
    meta <- attr(cluster_label, "labeler_meta", exact = TRUE)
    if (is.list(meta)) {
        return(meta)
    }
    list(type = "function", hash = rlang::hash(deparse(cluster_label)))
}

## Turn any labeler's output into a checked, named character vector. Missing,
## NA and duplicate tags fall back to the word-cloud labels.
.validate_cluster_tags <- function(labels, clusters, node_data, nWords = 4) {
    ids <- names(clusters)
    fallback <- get_wordcloud(node_data, nWords = nWords)
    out <- if (is.character(labels) && !is.null(names(labels))) {
        labels[ids]
    } else {
        rep(NA_character_, length(ids))
    }
    names(out) <- ids
    bad <- is.na(out) | !nzchar(out) |
        out %in% c("NO COMMON THEME", "NA", "NULL")
    if (any(bad)) {
        out[bad] <- fallback[ids[bad]]
    }
    dup <- duplicated(out) | duplicated(out, fromLast = TRUE)
    if (any(dup)) {
        out[dup] <- paste0(out[dup], " [", ids[dup], "]")
    }
    out
}

## Resolve tags for one set of clusters: cache hit, labeler call, then store.
## `node_data` must have `name` (term descriptions) and `color2` (cluster id).
.get_cluster_tags <- function(node_data, cluster_label = NULL, cache = NULL,
                              nWords = 4) {
    if (!is.null(cluster_label) && !is.function(cluster_label)) {
        yulab_abort(
            "`cluster_label` must be a function or NULL.",
            class = "enrichplot_param_error"
        )
    }
    ## Word-cloud tags are free and deterministic; no cache entry is needed.
    if (is.null(cluster_label)) {
        return(get_wordcloud(node_data, nWords = nWords))
    }

    member_ids <- as.character(node_data[["color2"]])
    clusters <- split(as.character(node_data[["name"]]), member_ids)
    meta <- .labeler_meta(cluster_label)
    key <- .label_cache_key(meta, clusters, nWords)

    hit <- .cache_get(cache, key)
    if (!is.null(hit)) {
        return(hit$labels)
    }

    ## A failed labeler must not be cached: the next plot should retry it.
    failed <- FALSE
    labels <- tryCatch(
        cluster_label(node_data, nWords = nWords),
        error = function(e) {
            yulab_warn(paste0(
                "The cluster labeler failed (", conditionMessage(e),
                "); falling back to word-cloud tags."
            ))
            failed <<- TRUE
            NULL
        }
    )
    labels <- .validate_cluster_tags(labels, clusters, node_data, nWords)
    labels <- stats::setNames(as.character(labels), names(clusters))

    if (!failed) {
        .cache_set(cache, key, list(
            labels = labels, meta = meta, created = Sys.time()
        ))
    }
    labels
}
