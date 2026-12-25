#' Plot the density landscape of a variable
#'
#' \code{plotLandscape()} draws the density of a variable over all
#' samples, or its potential, the negative log density. Peaks of the
#' density, valleys of the potential, suggest alternative states.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param y \code{Character scalar}. Specifies the variable: a column of
#'   \code{colData(x)}, a row of \code{assay(x, assay.type)}, or
#'   \code{"<dimred>:<component>"}.
#'
#' @param assay.type \code{Character scalar}. Specifies the assay to
#'   retrieve \code{y} from when \code{y} is a feature name.
#'   (Default: \code{"counts"})
#'
#' @param scale \code{Character scalar}. Draws the density
#'   (\code{"density"}) or the potential (\code{"potential"}).
#'   (Default: \code{"density"})
#'
#' @param group.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that splits the samples into curves.
#'   (Default: \code{NULL})
#'
#' @param bw \code{Numeric scalar} or \code{Character scalar}. Bandwidth
#'   of the kernel, passed to \code{\link[stats:density]{density}}.
#'   (Default: \code{"nrd0"})
#'
#' @param adjust \code{Numeric scalar}. Multiplies the bandwidth.
#'   (Default: \code{1})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_line]{geom_line}}.
#'
#' @details
#' Densities are Gaussian kernel estimates, drawn from the smallest to the
#' largest value; the bandwidth sets how many states can appear. Each
#' sample counts once, so subjects with more samples weigh more. Ticks on
#' the x axis mark the samples. A group needs two different values for a
#' curve.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Lahti L, et al. (2014). Tipping elements in the human intestinal
#' ecosystem. \emph{Nature Communications} 5:4344.
#'
#' @name plotLandscape
#'
#' @examples
#' # Prevotella abundance at the first sample of each subject
#' data("hitchip1006", package = "miaTime")
#' tse <- hitchip1006[, hitchip1006$time == 0]
#' tse <- mia::transformAssay(tse, method = "relabundance")
#' tse <- mia::transformAssay(tse, assay.type = "relabundance",
#'     method = "log10", pseudocount = 1e-4, name = "log10")
#' plotLandscape(tse, y = "Prevotella melaninogenica et rel.",
#'     assay.type = "log10", scale = "potential") +
#'     ggplot2::labs(
#'         x = "P. melaninogenica et rel. (log10 relative abundance)")
NULL

#' @rdname plotLandscape
#' @importFrom stats density
#' @importFrom methods setMethod
#' @export
setMethod("plotLandscape", signature = c(x = "SummarizedExperiment"),
    function(x, y, assay.type = "counts",
            scale = c("density", "potential"),
            group.by = NULL, bw = "nrd0", adjust = 1, ...) {
        scale <- match.arg(scale)
        .check_column(x, group.by)
        value <- unname(.resolve_y(x, y, assay.type))
        by <- if (is.null(group.by)) factor(rep("", ncol(x))) else
            .group_factor(x, group.by)
        keep <- !is.na(value) & !is.na(by)
        groups <- split(value[keep], by[keep])
        varies <- vapply(groups, function(v) length(unique(v)) > 1L,
            logical(1L))
        if (!any(varies)) {
            stop("'y' needs at least two different values in a group.",
                call. = FALSE)
        }
        if (!all(varies)) {
            message("No curve for groups without two different values of '",
                y, "': ", toString(names(groups)[!varies]))
        }
        groups <- groups[varies]
        curves <- do.call(rbind, lapply(seq_along(groups), function(i) {
            v <- groups[[i]]
            # Beyond the data there are only tails of the kernel.
            d <- density(v, bw = bw, adjust = adjust, from = min(v),
                to = max(v))
            data.frame(.by = factor(names(groups)[i], levels(by)),
                .x = d$x, .y = d$y)
        }))
        if (scale == "potential") {
            curves <- curves[curves$.y > 0, , drop = FALSE]
            curves$.y <- -log(curves$.y)
        }
        samples <- data.frame(.by = by[keep], .x = value[keep])
        xlab <- if (y %in% rownames(x)) {
            paste0(y, " (", assay.type, ")")
        } else {
            y
        }
        .plot_landscape(curves, samples, xlab, scale, group.by, ...)
    }
)

#' @importFrom ggplot2 ggplot aes .data geom_line geom_rug labs
#' @importFrom utils modifyList
.plot_landscape <- function(curves, samples, xlab, scale, group.by, ...) {
    colour <- if (!is.null(group.by)) aes(colour = .data$.by)
    ggplot(curves, aes(x = .data$.x, y = .data$.y, group = .data$.by)) +
        do.call(geom_line, modifyList(list(colour, linewidth = 1),
            list(...))) +
        geom_rug(aes(x = .data$.x, colour = if (!is.null(group.by))
            .data$.by), data = samples, inherit.aes = FALSE, sides = "b",
            alpha = 0.3) +
        .scale_categorical("colour") +
        labs(x = xlab, y = if (scale == "density") "density" else
            "potential (-log density)", colour = group.by) +
        .theme_tempoPlot()
}
