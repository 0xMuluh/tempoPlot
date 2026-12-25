#' Plot trajectories of subjects in two dimensions
#'
#' \code{plotPath()} joins each subject's samples in time order in a
#' two-dimensional space: two components of an ordination, or two variables
#' such as features or colData columns.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits. Time differences, as in
#'   \code{max.gap}, are in days for \code{Date} and hours for
#'   \code{POSIXct} times.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects. If \code{NULL}, all samples
#'   form one path. (Default: \code{NULL})
#'
#' @param dimred \code{Character scalar}. Specifies the
#'   \code{reducedDim(x)} to plot. (Default: \code{NULL})
#'
#' @param ncomponents \code{Numeric scalar} or \code{vector}. The two
#'   components of \code{dimred} to plot: \code{2} for the first two, or
#'   two components by index or name. (Default: \code{2})
#'
#' @param x.var,y.var \code{Character scalar}. Variables to plot instead of
#'   \code{dimred}: a column of \code{colData(x)} or a feature of
#'   \code{assay.type}. (Default: \code{NULL})
#'
#' @param assay.type \code{Character scalar}. Specifies the assay that holds
#'   features named in \code{x.var} or \code{y.var}.
#'   (Default: \code{"counts"})
#'
#' @param origin \code{Character scalar}. Whether paths start where the
#'   first sample lies (\code{"none"}) or at zero, by subtracting each
#'   subject's first sample (\code{"baseline"}). (Default: \code{"none"})
#'
#' @param arrows \code{Logical scalar}. Whether paths end in an arrow
#'   pointing forward in time. (Default: \code{TRUE})
#'
#' @param colour.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that colours the paths. If \code{NULL}, paths with
#'   \code{centroids} have the colours of \code{group.by}.
#'   (Default: \code{NULL})
#'
#' @param group.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that groups subjects for \code{centroids}, which it
#'   requires. The mean paths have the colours of the groups, or are black
#'   with a line type per group when \code{colour.by} is another column.
#'   Samples without a group are left out of all paths, with a message.
#'   (Default: \code{NULL})
#'
#' @param centroids \code{Logical scalar}. Draws the mean path of each
#'   \code{group.by} group, or of all subjects: the mean position at each
#'   time. Best with times shared by the subjects, such as visits.
#'   (Default: \code{FALSE})
#'
#' @param field \code{Integer scalar}. Draws the mean movement to the next
#'   sample from each cell of a \code{field} by \code{field} grid as an
#'   arrow, which starts at the mean position of the samples that move. If
#'   \code{NULL}, draws no field. (Default: \code{NULL})
#'
#' @param lag \code{Integer scalar}. Instead of paths, draws the value of
#'   \code{x.var}, or the first component of \code{dimred}, against its
#'   value \code{lag} samples later in the same path, with the identity
#'   line. (Default: \code{NULL})
#'
#' @param animate \code{Logical scalar}. Reveals the paths over time with
#'   \code{\link[gganimate:transition_reveal]{gganimate::transition_reveal()}};
#'   requires gganimate. (Default: \code{FALSE})
#'
#' @param max.gap \code{Numeric scalar}. Breaks a path where consecutive
#'   samples of a subject are further apart than this, in \code{time.col}
#'   units. For visits, \code{NULL} breaks paths at visits without a
#'   sample; otherwise \code{NULL} never breaks paths. The movement field
#'   and lag plots pair samples within paths only. (Default: \code{NULL})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_path]{geom_path}}.
#'
#' @details
#' Give either \code{dimred} or both \code{x.var} and \code{y.var}; with
#' \code{lag}, \code{x.var} alone is enough. Points near the identity line
#' of a lag plot change little over \code{lag} samples. Ordinations and lag
#' plots have equal axis scales.
#'
#' The axis titles of an ordination give the percentage of variance of each
#' component when \code{reducedDim(x, dimred)} has an attribute
#' \code{percentVar}, as from \code{scater::runPCA()}, or \code{eig}, as from
#' \code{\link[mia:addMDS]{mia::addMDS()}}: the eigenvalue as a share of the
#' sum of the positive eigenvalues. The attributes are lost when samples are
#' selected after the ordination.
#'
#' The arrows of a \code{field} tend to point to the middle of the samples
#' even when subjects only vary at random around a stable state: an extreme
#' sample is usually followed by a less extreme one (regression to the
#' mean). Arrows to the middle alone are therefore no sign of attraction,
#' and an arrow from few samples may show the path of one subject.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @name plotPath
#'
#' @examples
#' data("hitchip1006", package = "miaTime")
#' cohort <- mia::transformAssay(hitchip1006, method = "relabundance")
#' # Some profiles are stored twice; keep the first copy
#' counts <- SummarizedExperiment::assay(cohort, "counts")
#' cohort <- cohort[, !duplicated(t(counts))]
#' samples <- table(cohort$subject)
#'
#' # Paths of the subjects sampled five times in a PCoA of Bray-Curtis
#' # dissimilarities
#' tse <- cohort[, cohort$subject %in% names(which(samples == 5))]
#' tse <- mia::addMDS(tse, assay.type = "relabundance", method = "bray",
#'     name = "PCoA")
#' plotPath(tse, time.col = "time", group = "subject", dimred = "PCoA",
#'     colour.by = "subject")
#'
#' # The same paths, all starting at zero, to compare their directions
#' plotPath(tse, time.col = "time", group = "subject", dimred = "PCoA",
#'     origin = "baseline", colour.by = "subject")
#'
#' # Two genera against each other
#' plotPath(tse, time.col = "time", group = "subject",
#'     x.var = "Bacteroides vulgatus et rel.",
#'     y.var = "Prevotella melaninogenica et rel.",
#'     assay.type = "relabundance", colour.by = "subject")
#'
#' # Diversity against diversity at the next sample
#' plotPath(tse, time.col = "time", group = "subject", x.var = "diversity",
#'     lag = 1)
#'
#' # Mean path of each sex over the first three visits, from the subjects
#' # sampled at least three times
#' tse <- cohort[, cohort$subject %in% names(which(samples > 2))]
#' tse$visit <- factor(ave(tse$time, tse$subject, FUN = rank))
#' tse <- tse[, tse$visit %in% c("1", "2", "3")]
#' tse <- mia::addMDS(tse, assay.type = "relabundance", method = "bray",
#'     name = "PCoA")
#' plotPath(tse, time.col = "visit", group = "subject", dimred = "PCoA",
#'     group.by = "sex", centroids = TRUE)
#'
#' # Mean movement over a 6 x 6 grid of the PCoA, from all subjects sampled
#' # at least twice, with fainter paths behind the arrows
#' tse <- cohort[, cohort$subject %in% names(which(samples > 1))]
#' tse <- mia::addMDS(tse, assay.type = "relabundance", method = "bray",
#'     name = "PCoA")
#' plotPath(tse, time.col = "time", group = "subject", dimred = "PCoA",
#'     field = 6, arrows = FALSE, alpha = 0.1)
NULL

#' @rdname plotPath
#' @importFrom ggplot2 coord_equal
#' @importFrom methods setMethod
#' @export
setMethod("plotPath", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, group = NULL, dimred = NULL, ncomponents = 2,
            x.var = NULL, y.var = NULL, assay.type = "counts",
            origin = c("none", "baseline"), arrows = TRUE, colour.by = NULL,
            group.by = NULL, centroids = FALSE, field = NULL, lag = NULL,
            animate = FALSE, max.gap = NULL, ...) {
        origin <- match.arg(origin)
        .check_path_args(arrows, centroids, animate, field, lag, origin,
            group.by)
        if (!is.null(lag) && is.null(dimred) && !is.null(x.var)) {
            y.var <- x.var
        }
        df <- .path_table(x, time.col, group, dimred, ncomponents, x.var,
            y.var, assay.type, colour.by, group.by, origin, max.gap)
        labels <- if (is.null(dimred)) c(x.var, y.var) else
            .ordination_labels(x, dimred, ncomponents,
                share = is.null(lag) && origin == "none")
        if (origin == "baseline") {
            labels <- paste("change in", labels)
        }
        if (!is.null(lag)) {
            return(.plot_lag(df, labels[1L], as.integer(lag), colour.by,
                ...))
        }
        # Paths without a colour of their own have that of their mean path.
        by_group <- !is.null(group.by) &&
            (is.null(colour.by) || identical(colour.by, group.by))
        p <- .plot_path(df, labels, arrows,
            if (by_group) ".group" else colour.by,
            if (by_group) group.by else colour.by,
            fade = centroids || !is.null(field), ...)
        if (!is.null(dimred)) {
            p <- p + coord_equal()
        }
        if (!is.null(field)) {
            p <- p + .field_layer(df, as.integer(field))
        }
        if (centroids) {
            if (!is.null(group)) {
                .single_sample_means(df[[time.col]], df[[".group"]],
                    "'centroids'")
            }
            p <- p + .centroid_layer(df, group.by, by_group, arrows)
        }
        if (animate) {
            p <- p + gganimate::transition_reveal(.data$.t)
        }
        p
    }
)

# Errors on bad flags and numbers of plotPath(), on combinations that lag
# plots do not support and on groups without centroids.
.check_path_args <- function(arrows, centroids, animate, field, lag,
        origin, group.by) {
    .check_flag(arrows)
    .check_flag(centroids)
    .check_flag(animate)
    .check_number(field, 1, null = TRUE)
    .check_number(lag, 1, null = TRUE)
    if (!is.null(lag) && (centroids || !is.null(field) || animate ||
            origin != "none")) {
        stop("'lag' cannot be combined with 'centroids', 'field', ",
            "'animate' or 'origin'.", call. = FALSE)
    }
    if (!is.null(group.by) && !centroids) {
        stop("'group.by' gives the groups for 'centroids = TRUE'; to colour ",
            "the paths, use 'colour.by'.", call. = FALSE)
    }
    if (animate && !requireNamespace("gganimate", quietly = TRUE)) {
        stop("'animate' requires the gganimate package.", call. = FALSE)
    }
}

# Samples in path order with the columns used for colour and groups, the
# coordinates .x and .y, the path segment .line, numeric time .t and, with
# group.by, the factor .group. Samples without a group are left out.
#' @importFrom SummarizedExperiment colData
#' @importFrom stats ave
.path_table <- function(x, time.col, group, dimred, ncomponents, x.var,
        y.var, assay.type, colour.by, group.by, origin, max.gap) {
    .check_longitudinal(x, time.col, group)
    .check_column(x, colour.by)
    .check_column(x, group.by)
    if (is.null(dimred) == (is.null(x.var) || is.null(y.var))) {
        stop("Give either 'dimred' or both 'x.var' and 'y.var'.",
            call. = FALSE)
    }
    cols <- unique(c(time.col, group, colour.by, group.by))
    df <- as.data.frame(colData(x)[, cols, drop = FALSE], optional = TRUE)
    if (is.null(dimred)) {
        df$.x <- unname(.resolve_y(x, x.var, assay.type, "x.var"))
        df$.y <- unname(.resolve_y(x, y.var, assay.type, "y.var"))
    } else {
        rd <- .get_reduced_dim(x, dimred, ncomponents, n = 2L)
        df$.x <- rd[, 1L]
        df$.y <- rd[, 2L]
    }
    if (!is.null(group.by)) {
        df$.group <- .group_factor(x, group.by)
        df <- df[!is.na(df$.group), , drop = FALSE]
    }
    df <- .order_time(df, time.col, group)
    df <- .break_gaps(df, time.col, group, max.gap)
    ids <- if (is.null(group)) rep("", nrow(df)) else df[[group]]
    if (origin == "baseline") {
        first <- function(v) ave(v, ids, FUN = function(u) u[1L])
        df$.x <- df$.x - first(df$.x)
        df$.y <- df$.y - first(df$.y)
    }
    df$.line <- interaction(ids, df$.segment, drop = TRUE)
    df$.t <- .time_numeric(df[[time.col]])
    df
}

# Axis titles of the components of a reducedDim checked by
# .get_reduced_dim(). With share, they give the percentage of variance, as
# in "PCoA 1 (32%)", when it is known: from the attribute percentVar of
# scater::runPCA(), or from eig of mia::addMDS() as the share of the
# positive eigenvalues.
#' @importFrom SingleCellExperiment reducedDim
.ordination_labels <- function(x, dimred, ncomponents, share = TRUE) {
    rd <- reducedDim(x, dimred)
    j <- .components(ncomponents, as.matrix(rd), 2L)
    labels <- paste(dimred, j)
    if (!share) {
        return(labels)
    }
    percent <- attr(rd, "percentVar", exact = TRUE)
    if (is.null(percent)) {
        eig <- as.numeric(attr(rd, "eig", exact = TRUE))
        percent <- 100 * eig / sum(eig[eig > 0])
    }
    percent <- as.numeric(percent)[j]
    known <- !is.na(percent) & percent > 0
    text <- ifelse(percent < 1, "<1%", sprintf("%.0f%%", percent))
    labels[known] <- paste0(labels[known], " (", text[known], ")")
    labels
}

# Paths coloured by the column colour.col of df (may be NULL), named title in
# the legend. In aes(), a column named colour would hide an argument colour.
#' @importFrom ggplot2 ggplot aes .data geom_path geom_point labs arrow unit
#' @importFrom utils modifyList
.plot_path <- function(df, labels, arrows, colour.col, title,
        fade = FALSE, ...) {
    alpha <- if (fade) list(alpha = 0.3) else list()
    ggplot(df, aes(x = .data$.x, y = .data$.y,
            colour = if (!is.null(colour.col)) .data[[colour.col]])) +
        do.call(geom_path, c(list(aes(group = .data$.line),
            arrow = if (arrows) arrow(length = unit(0.2, "cm"))),
            modifyList(alpha, list(...)))) +
        do.call(geom_point, c(list(size = 1), alpha)) +
        .scale_by(df, colour.col, "colour") +
        labs(x = labels[1L], y = labels[2L], colour = title) +
        .theme_tempoPlot()
}

# Mean path of each group.by group (or of all subjects) over time: in the
# colour of its group with by_group, else black with a line type per group.
#' @importFrom ggplot2 geom_path aes .data arrow unit labs
#' @importFrom stats aggregate
.centroid_layer <- function(df, group.by, by_group, arrows) {
    cen <- aggregate(cbind(.x, .y) ~ .by + .t,
        data = data.frame(.x = df$.x, .y = df$.y, .t = df$.t,
            .by = if (is.null(group.by)) "" else df$.group), FUN = mean)
    cen <- cen[order(cen$.by, cen$.t), , drop = FALSE]
    dashed <- !is.null(group.by) && !by_group
    layer <- do.call(geom_path, c(list(aes(x = .data$.x, y = .data$.y,
        group = .data$.by, colour = if (by_group) .data$.by,
        linetype = if (dashed) .data$.by), data = cen, inherit.aes = FALSE,
        linewidth = 1.2, arrow = if (arrows) arrow(length = unit(0.3, "cm"))),
        if (!by_group) list(colour = "black")))
    list(layer, if (dashed) labs(linetype = group.by))
}

# Mean movement to the next sample of the same path segment, from each
# cell of a bins x bins grid, drawn from the mean position of the samples
# that move.
#' @importFrom ggplot2 geom_segment aes .data arrow unit
#' @importFrom stats aggregate
.field_layer <- function(df, bins) {
    i <- .next_in_subject(df$.line)
    if (length(i) == 0L) {
        return(list())
    }
    cell <- function(v) {
        limits <- range(v, na.rm = TRUE)
        br <- seq(limits[1L], limits[2L], length.out = bins + 1L)
        findInterval(v, br, rightmost.closed = TRUE, all.inside = TRUE)
    }
    move <- data.frame(.cx = cell(df$.x)[i], .cy = cell(df$.y)[i],
        .x = df$.x[i], .y = df$.y[i],
        .dx = df$.x[i + 1L] - df$.x[i], .dy = df$.y[i + 1L] - df$.y[i])
    move <- aggregate(cbind(.x, .y, .dx, .dy) ~ .cx + .cy, data = move,
        FUN = mean)
    geom_segment(aes(x = .data$.x, y = .data$.y,
            xend = .data$.x + .data$.dx, yend = .data$.y + .data$.dy),
        data = move, inherit.aes = FALSE, colour = "grey20",
        arrow = arrow(length = unit(0.15, "cm")))
}

# Value at each sample against the value lag samples later in the same
# path segment, with the identity line.
#' @importFrom ggplot2 ggplot aes .data geom_point geom_abline labs
#'   coord_equal
.plot_lag <- function(df, label, lag, colour.by, ...) {
    i <- .next_in_subject(df$.line, lag)
    if (length(i) == 0L) {
        stop("No path has more than 'lag' samples.", call. = FALSE)
    }
    pairs <- df[i, , drop = FALSE]
    pairs$.later <- df$.x[i + lag]
    ggplot(pairs, aes(x = .data$.x, y = .data$.later,
            colour = if (!is.null(colour.by)) .data[[colour.by]])) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed",
            colour = "grey40") +
        geom_point(...) +
        .scale_by(pairs, colour.by, "colour") +
        coord_equal() +
        labs(x = paste(label, "at a sample"),
            y = paste0(label, ", ", lag, if (lag == 1L) " sample" else
                " samples", " later"),
            colour = colour.by) +
        .theme_tempoPlot()
}
