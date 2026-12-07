#' Color utility functions for enrichplot package
#'
#' This file contains all color-related helper functions

#' Get default enrichplot colors
#'
#' @param n number of colors (2 or 3)
#' @return color vector
#' @export
get_enrichplot_color <- function(n = 2) {
    colors <- getOption("enrichplot.colours")
    if (!is.null(colors)) {
        colors <- as.character(colors)
        if (length(colors) < 2) {
            rlang::abort(
                "`options(enrichplot.colours = ...)` must provide at least 2 colors."
            )
        }
        if (n == 2) {
            return(colors[seq_len(2)])
        }
        if (n == 3) {
            if (length(colors) == 2) {
                return(c(colors[1], "white", colors[2]))
            }
            return(colors[seq_len(3)])
        }
        return(colors)
    }

    if (n != 2 && n != 3) {
        rlang::abort("'n' should be 2 or 3", .arg = "n")
    }

    colors = c("#e06663", "#327eba")
    if (n == 2) {
        return(colors)
    }

    if (n == 3) return(c(colors[1], "white", colors[2]))
}

#' Helper function to set color scale for enrichplot
#'
#' @param colors user provided color vector
#' @param type one of 'color', 'colour' or 'fill'
#' @param name name of the color legend
#' @param .fun force to use user provided color scale function
#' @param reverse whether reverse the color scheme
#' @param transform transform the color scale
#' @param limits limits of the color scale in the original data scale, before
#'   `transform` is applied. `NULL` keeps the default ggplot2 behaviour.
#' @param ... additional parameters
#' @return a color scale
#' @importFrom ggplot2 scale_fill_continuous
#' @importFrom ggplot2 scale_color_continuous
#' @importFrom ggplot2 scale_fill_gradientn
#' @importFrom ggplot2 scale_color_gradientn
#' @importFrom ggplot2 guide_colorbar
#' @importFrom yulab.utils yulab_abort
#' @importFrom yulab.utils yulab_warn
#' @importFrom yulab.utils check_input
#' @author Guangchuang Yu
#' @export
set_enrichplot_color <- function(
    colors = get_enrichplot_color(2),
    type = "color",
    name = NULL,
    .fun = NULL,
    reverse = TRUE,
    transform = 'identity',
    limits = NULL,
    ...
) {
    type <- match.arg(type, c("color", "colour", "fill"))
    if (reverse) {
        colors = rev(colors)
    }
    n <- length(colors)
    ## Input validation
    check_input(colors, type = "character", min_length = 2, arg_name = "colors")
    check_input(type, type = "character", arg_name = "type")
    
    if (n < 2) {
        yulab_abort("'colors' should be of length >= 2", class = "color_length_error")
    } else if (n == 2) {
        params <- list(low = colors[1], high = colors[2])
        fn_suffix <- "continuous"
    } else if (n == 3) {
        params <- list(low = colors[1], mid = colors[2], high = colors[3])
        fn_suffix <- "gradient2"
    } else {
        params <- list(colors = colors)
        fn_suffix <- "gradientn"
    }

    if (!is.null(.fun)) {
        if (n == 3) {
            fn_type <- which_scale_fun(.fun)
            if (fn_type == "gradientn") {
                params <- list(colors = colors)
            } else {
                params <- list(
                    low = colors[1],
                    mid = colors[2], 
                    high = colors[3]
                )
            }
        }
    } else {
        fn <- sprintf("scale_%s_%s", type, fn_suffix)
        .fun <- getFromNamespace(fn, "ggplot2")
    }

    validate_scale_limits(limits = limits, transform = transform)

    params$guide <- guide_colorbar(reverse = reverse, order = 1)
    params$name <- name
    params$transform <- transform
    params$limits <- limits

    params <- modifyList(params, list(...))

    do.call(.fun, params)
}

#' Validate transform-domain compatibility for scale limits
#'
#' @param limits optional scale limits in the original data scale
#' @param transform scale transform name or object
#' @return invisibly `TRUE` when the limits are compatible
#' @noRd
validate_scale_limits <- function(limits, transform) {
    if (is.null(limits)) {
        return(invisible(TRUE))
    }

    if (!is.numeric(limits) || length(limits) != 2) {
        yulab_abort(
            "`limits` must be a numeric vector of length 2.",
            class = "invalid_limits_error"
        )
    }

    if (anyNA(limits)) {
        yulab_abort("`limits` must not contain `NA` values.", class = "invalid_limits_error")
    }

    if (limits[1] > limits[2]) {
        yulab_abort(
            "`limits[1]` must be less than or equal to `limits[2]`.",
            class = "invalid_limits_error"
        )
    }

    trans_obj <- scales::as.transform(transform)
    domain <- trans_obj$domain
    lower_bad <- length(domain) >= 1 && is.finite(domain[1]) && limits[1] < domain[1]
    upper_bad <- length(domain) >= 2 && is.finite(domain[2]) && limits[2] > domain[2]

    if (lower_bad || upper_bad) {
        domain_txt <- paste0(
            if (is.finite(domain[1])) format(domain[1], scientific = FALSE) else "-Inf",
            ", ",
            if (length(domain) >= 2 && is.finite(domain[2])) format(domain[2], scientific = FALSE) else "Inf"
        )
        yulab_abort(
            paste0(
                "`limits` are specified in the original data scale. ",
                "`limits = c(",
                format(limits[1], scientific = FALSE),
                ", ",
                format(limits[2], scientific = FALSE),
                ")` is incompatible with `transform = \"",
                trans_obj$name,
                "\"` because that transform only supports values in [",
                domain_txt,
                "]. ",
                "Use limits inside that domain (for example a strictly positive ",
                "lower bound for log transforms) or switch to `transform = \"identity\"`."
            ),
            class = "limits_transform_error"
        )
    }

    invisible(TRUE)
}

#' Determine which scale function to use
#'
#' @param .fun function to check
#' @return scale function type
#' @noRd
which_scale_fun <- function(.fun) {
    params <- args(.fun) |> as.list() |> names()
    if ("colours" %in% params) {
        return("gradientn")
    }
    if ("mid" %in% params) {
        return("gradient2")
    }
    return("continuous")
}

#' Create color palette for continuous data
#'
#' @param colors colors of length >=2
#' @return color vector
#' @importFrom rlang check_installed
#' @importFrom yulab.utils check_input
#' @export
#' @examples
#' color_palette(c("red", "yellow", "green"))
#' @author guangchuang yu
color_palette <- function(colors) {
    ## Check input validity
    yulab.utils::check_input(colors, type = "character", min_length = 2, arg_name = "colors")
    
    require_suggested('grDevices', 'for `color_palette()`.')
    grDevices::colorRampPalette(colors)(n = 299)
}

#' Predefined color palettes
enrichplot_point_shape <- ggfun:::enrichplot_point_shape
sig_palette <- color_palette(c("red", "yellow", "blue"))
heatmap_palette <- color_palette(c("red", "yellow", "green"))
