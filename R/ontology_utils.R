#' Subset an enrichment result to a single GO ontology
#'
#' `enrichGO(ont = "ALL")` and `gseGO(ont = "ALL")` return one result that
#' mixes BP, MF and CC terms. Plot functions such as [goplot()] draw one GO
#' DAG at a time. This helper keeps only the terms of `ontology` and updates
#' the result's ontology slot, so the subset can be passed straight to those
#' functions.
#'
#' @param x an `enrichResult` or `gseaResult` with an `ONTOLOGY` column.
#' @param ontology one of `"BP"`, `"MF"` or `"CC"`.
#' @return an object of the same class as `x`, restricted to `ontology`.
#' @export
#' @examples
#' \dontrun{
#'     ego <- enrichGO(gene, OrgDb = org.Hs.eg.db, ont = "ALL")
#'     goplot(subset_ontology(ego, "BP"))
#' }
#' @author Guangchuang Yu
subset_ontology <- function(x, ontology) {
    ontology <- match.arg(ontology, c("BP", "MF", "CC"))

    if (!methods::is(x, "enrichResult") && !methods::is(x, "gseaResult")) {
        yulab_abort(
            "`x` must be an `enrichResult` or `gseaResult`.",
            class = "invalid_x_error"
        )
    }

    result <- x@result
    if (!"ONTOLOGY" %in% colnames(result)) {
        yulab_abort(
            "`x` has no `ONTOLOGY` column, so it is not a mixed-ontology result.",
            class = "missing_column_error"
        )
    }

    keep <- which(as.character(result$ONTOLOGY) == ontology)
    if (length(keep) == 0L) {
        yulab_abort(
            sprintf("No `%s` terms were found in `x`.", ontology),
            class = "empty_ontology_error"
        )
    }
    ids <- as.character(result$ID[keep])

    x@result <- result[keep, , drop = FALSE]
    if (methods::is(x, "gseaResult")) {
        x@setType <- ontology
        if (ncol(x@permScores) == nrow(result)) {
            x@permScores <- x@permScores[, keep, drop = FALSE]
        }
    } else {
        x@ontology <- ontology
    }
    x@geneSets <- x@geneSets[ids]

    if (length(x@termsim) > 0L) {
        if (nrow(x@termsim) == nrow(result)) {
            x@termsim <- x@termsim[keep, keep, drop = FALSE]
        } else {
            ## similarity was computed on a different set of terms, so its
            ## labels cannot be mapped to the subset; drop it rather than
            ## leave stale labels behind
            x@termsim <- matrix(0, 0, 0)
        }
    }

    x
}
