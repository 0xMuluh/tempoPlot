#' Plot two statistics of each feature with a fit
#'
#' \code{plotFeatureScatter()} draws one point per feature from two
#' statistics, computed from an assay or read from \code{rowData(x)}, and
#' optionally a fitted curve: Taylor's power law of mean and variance, or
#' the neutral model of occupancy and mean relative abundance. With
#' \code{time.point}, it draws one statistic at two times instead, the first
#' time on x and the second on y.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param x.stat,y.stat \code{Character scalar}. Statistics on the axes:
#'   \code{"mean"}, \code{"variance"}, \code{"cv"} (coefficient of
#'   variation) or \code{"occupancy"} (share of samples with a value above
#'   zero) of \code{assay.type}, or a numeric column of \code{rowData(x)}.
#'   With \code{time.point}, \code{x.stat} is one of the four computed
#'   statistics and is used for both axes; \code{y.stat} can be left out.
#'
#' @param assay.type \code{Character scalar}. Specifies the assay the
#'   statistics are computed from. (Default: \code{"counts"})
#'
#' @param fit \code{Character scalar}. Draws no fit (\code{"none"}), a
#'   straight line on log-log axes (\code{"power"}, Taylor's law), or the
#'   neutral model (\code{"neutral"}), which needs \code{x.stat = "mean"}
#'   and \code{y.stat = "occupancy"} of counts. (Default: \code{"none"})
#'
#' @param group.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that splits the samples; statistics and fits are
#'   computed within each group. (Default: \code{NULL})
#'
#' @param label \code{Character vector} or \code{Logical scalar}. Features
#'   to name in the plot, or \code{TRUE} for all. (Default: \code{NULL})
#'
#' @param time.point \code{Vector} of two values of \code{time.col}. Draws
#'   \code{x.stat} of the samples at the first time on x and of those at the
#'   second time on y. (Default: \code{NULL})
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits. Needed with \code{time.point}.
#'   (Default: \code{NULL})
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects. With \code{time.point}, only
#'   subjects sampled at both times are kept, and a message says how many
#'   were left out. (Default: \code{NULL}, all samples at each time)
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_point]{geom_point}}.
#'
#' @details
#' With \code{fit = "power"}, both axes are log10 and the slope is given.
#' With \code{fit = "neutral"}, the mean is of relative abundances and the
#' curve is \eqn{1 - F(1/N; Nmp, Nm(1-p))}, with \eqn{F} the beta
#' distribution function, \eqn{N} the mean sample total, \eqn{p} the mean
#' relative abundance and the migration rate \eqn{m}, at most 1, fitted by
#' least squares; \eqn{m} is given. Samples with a total of zero are
#' removed first.
#'
#' With \code{group.by}, each group has its own curve in its colour and its
#' estimate is in the legend; otherwise the estimate is in the subtitle.
#' With a fit, points are drawn with transparency, and features with a zero
#' statistic on a log axis are not drawn and are left out of the fit.
#'
#' @section One statistic at two times:
#' With \code{time.point}, each point is a feature. Both axes have the same
#' range, and features on the dashed line have the same value at both times.
#' The statistic is computed over the samples at each time, whose number
#' \code{n} is in the axis titles; with \code{group}, these are the same
#' subjects at both times. With \code{group.by}, it is computed within each
#' group, whose \code{n} is in the legend (two numbers if they differ
#' between the times); with \code{group}, a subject has the group of its
#' first time, and subjects without a group at that time are left out.
#'
#' The mean and the variance have log10 axes. Features with a value of zero
#' at one time are in the grey margin marked 0: at the left those with zero
#' at the first time, at the bottom those with zero at the second. A mean of
#' zero is a feature that was not detected; a variance of zero is a feature
#' with the same value in all samples. The other statistics, and the mean of
#' an assay with negative values such as log ratios, have linear axes
#' without a margin. Many features can have the same occupancy, so its
#' points are sized by their number.
#'
#' A message gives the number of features that are not drawn: those with an
#' occupancy or, on log axes, a mean or variance of zero at both times, and
#' those whose statistic cannot be computed at one or both times, such as
#' the coefficient of variation of a feature that is absent. With
#' \code{group.by}, it gives the number left out in every group and the
#' number left out in some groups, which are drawn in the others if they
#' have a value there.
#'
#' Features that are extreme at the first time move towards the mean at the
#' second time by chance alone (regression to the mean). Abundant features
#' below the line and rare features above it are therefore no proof of a
#' change; compare with subjects or times without an intervention. The plot
#' shows statistics over subjects, not the change of each subject, and it
#' tests nothing. Whether a rare feature is detected depends on sequencing
#' depth, and means of raw counts also differ when the depth differs between
#' the times: use relative or absolute abundances. No fit is drawn.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Taylor LR (1961). Aggregation, variance and the mean. \emph{Nature}
#' 189:732-735.
#'
#' Sloan WT, et al. (2006). Quantifying the roles of immigration and chance
#' in shaping prokaryote community structure. \emph{Environmental
#' Microbiology} 8(4):732-740.
#'
#' @name plotFeatureScatter
#'
#' @examples
#' data("hitchip1006", package = "miaTime")
#' tse <- hitchip1006[, hitchip1006$time == 0]
#'
#' # Taylor's law of the genera
#' plotFeatureScatter(tse, x.stat = "mean", y.stat = "variance",
#'     fit = "power")
#'
#' # Occupancy against mean relative abundance in four artificial guts
#' data("SilvermanAGutData", package = "miaTime")
#' plotFeatureScatter(SilvermanAGutData, x.stat = "mean",
#'     y.stat = "occupancy", fit = "neutral", group.by = "Vessel")
#'
#' # Stability against bimodality of each species in one bioreactor, both
#' # computed by miaTime
#' data("minimalgut", package = "miaTime")
#' tse <- minimalgut[, minimalgut$StudyIdentifier == "Bioreactor A"]
#' tse <- mia::transformAssay(tse, method = "clr", pseudocount = 1)
#' tse <- miaTime::addStability(tse, time.col = "Time.hr",
#'     assay.type = "clr")
#' tse <- miaTime::addBimodality(tse, assay.type = "clr")
#' plotFeatureScatter(tse, x.stat = "stability", y.stat = "bimodality",
#'     label = TRUE)
#'
#' # Mean relative abundance of each species before (T0) and after (T1)
#' # treatment in 19 subjects with inflammatory bowel disease
#' data("HMP_2019_ibdmdb", package = "miaTime")
#' tse <- HMP_2019_ibdmdb
#' tse$visit <- factor(tse$time_point, levels = c("T0", "T1"))
#' plotFeatureScatter(tse, x.stat = "mean", assay.type = "relabundance",
#'     time.point = c("T0", "T1"), time.col = "visit", group = "subject_id")
#'
#' # The same within each type of the disease
#' plotFeatureScatter(tse, x.stat = "mean", assay.type = "relabundance",
#'     time.point = c("T0", "T1"), time.col = "visit", group = "subject_id",
#'     group.by = "disease_subtype") +
#'     ggplot2::labs(colour = "Disease")
#'
#' # Share of the subjects with each species
#' plotFeatureScatter(tse, x.stat = "occupancy",
#'     assay.type = "relabundance", time.point = c("T0", "T1"),
#'     time.col = "visit", group = "subject_id")
#'
#' # The same within each type of the disease
#' plotFeatureScatter(tse, x.stat = "occupancy",
#'     assay.type = "relabundance", time.point = c("T0", "T1"),
#'     time.col = "visit", group = "subject_id",
#'     group.by = "disease_subtype") +
#'     ggplot2::labs(colour = "Disease")
NULL

#' @rdname plotFeatureScatter
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotFeatureScatter", signature = c(x = "SummarizedExperiment"),
    function(x, x.stat, y.stat, assay.type = "counts",
            fit = c("none", "power", "neutral"), group.by = NULL,
            label = NULL, time.point = NULL, time.col = NULL,
            group = NULL, ...) {
        fit <- match.arg(fit)
        .check_column(x, group.by)
        if (!is.null(time.point)) {
            if (missing(y.stat)) {
                y.stat <- x.stat
            }
            .check_two_times(x, x.stat, y.stat, fit, time.col, group)
            return(.feature_scatter_times(x, x.stat, assay.type, group.by,
                label, time.point, time.col, group, ...))
        }
        if (!is.null(time.col)) {
            stop("'time.col' needs 'time.point'.", call. = FALSE)
        }
        if (!is.null(group)) {
            stop("'group' needs 'time.point'; study groups go in ",
                "'group.by'.", call. = FALSE)
        }
        mat <- .get_assay(x, assay.type)
        .check_feature_stats(x, x.stat, y.stat, fit, mat)
        features <- rownames(x) %||% as.character(seq_len(nrow(x)))
        label <- .check_label(label, features)
        if (fit == "neutral") {
            x <- .drop_empty_samples(mat, x)
            mat <- .get_assay(x, assay.type)
        }
        by <- if (is.null(group.by)) factor(rep("", ncol(x))) else
            .group_factor(x, group.by)
        if (all(is.na(by))) {
            stop("No samples to compute the statistics from.",
                call. = FALSE)
        }
        res <- lapply(split(seq_len(ncol(x)), by), function(i) {
            m <- mat[, i, drop = FALSE]
            df <- data.frame(
                .feature = features,
                .x = .feature_stat(x, m, x.stat, fit),
                .y = .feature_stat(x, m, y.stat, fit))
            curve <- switch(fit, none = NULL,
                power = .fit_power(df),
                neutral = .fit_neutral(df, mean(colSums(m, na.rm = TRUE))))
            list(points = df, curve = curve)
        })
        points <- .bind_groups(res, "points")
        curves <- .bind_groups(res, "curve")
        # Log axes cannot show zeros.
        if (fit != "none") {
            keep <- points$.x > 0 & (fit == "neutral" | points$.y > 0)
            points <- points[!is.na(keep) & keep, , drop = FALSE]
        }
        .plot_feature_scatter(points, curves, x.stat, y.stat, fit,
            group.by, label, ...)
    }
)

# The features to name: label, checked against names, or all for TRUE.
.check_label <- function(label, names) {
    if (is.null(label) || isFALSE(label)) {
        return(character())
    }
    if (isTRUE(label)) {
        return(names)
    }
    if (!is.character(label) || !all(label %in% names)) {
        stop("'label' must be TRUE or row names of 'x'.", call. = FALSE)
    }
    label
}

# Statistics computed from the assay; other names are rowData columns.
.computed_stats <- c("mean", "variance", "cv", "occupancy")

#' @importFrom SummarizedExperiment rowData
.check_feature_stats <- function(x, x.stat, y.stat, fit, mat) {
    for (arg in c("x.stat", "y.stat")) {
        v <- get(arg)
        if (!.is_one_name(v) || !(v %in% .computed_stats ||
                (v %in% names(rowData(x)) && is.numeric(rowData(x)[[v]])))) {
            stop("'", arg, "' must be one of ",
                paste(.computed_stats, collapse = ", "),
                " or a numeric column of rowData(x).", call. = FALSE)
        }
    }
    if (fit == "neutral" && !(x.stat == "mean" && y.stat == "occupancy")) {
        stop("fit = \"neutral\" needs x.stat = \"mean\" and ",
            "y.stat = \"occupancy\".", call. = FALSE)
    }
    if (fit == "neutral" && any(mat != round(mat), na.rm = TRUE)) {
        stop("fit = \"neutral\" needs an 'assay.type' of counts.",
            call. = FALSE)
    }
}

# Statistic s of each row of the samples m, or the rowData column s of x.
# For the neutral model, the mean is of relative abundances.
#' @importFrom SummarizedExperiment rowData
#' @importFrom stats sd var
.feature_stat <- function(x, m, s, fit) {
    switch(s,
        mean = rowMeans(if (fit == "neutral") prop.table(m, 2L) else m,
            na.rm = TRUE),
        variance = apply(m, 1L, var, na.rm = TRUE),
        cv = apply(m, 1L, sd, na.rm = TRUE) / rowMeans(m, na.rm = TRUE),
        occupancy = rowMeans(.present(m), na.rm = TRUE),
        rowData(x)[[s]])
}

# Row-bind one element of each group's results, adding the group as .by, a
# factor in the order of the results.
.bind_groups <- function(res, what) {
    parts <- lapply(seq_along(res), function(i) {
        d <- res[[i]][[what]]
        if (is.null(d) || nrow(d) == 0L) return(NULL)
        cbind(.by = factor(names(res)[i], names(res)), d)
    })
    do.call(rbind, parts)
}

# Straight line on log10 axes; .label gives the slope.
#' @importFrom stats lm coef
.fit_power <- function(df) {
    ok <- is.finite(log10(df$.x)) & is.finite(log10(df$.y))
    if (sum(ok) < 3L) return(NULL)
    b <- coef(lm(log10(df$.y[ok]) ~ log10(df$.x[ok])))
    x <- 10^seq(min(log10(df$.x[ok])), max(log10(df$.x[ok])),
        length.out = 100L)
    data.frame(.x = x, .y = 10^(b[[1L]] + b[[2L]] * log10(x)),
        .label = sprintf("slope %.2f", b[[2L]]))
}

# Neutral model of Sloan et al. (2006) with the migration rate m, a
# probability, fitted by least squares on log10(m).
#' @importFrom stats pbeta optimize
.fit_neutral <- function(df, n) {
    ok <- df$.x > 0 & df$.x < 1 & !is.na(df$.y)
    if (sum(ok) < 3L || !is.finite(n) || n <= 0) return(NULL)
    p <- df$.x[ok]
    occ <- df$.y[ok]
    model <- function(m, p) 1 - pbeta(1 / n, n * m * p, n * m * (1 - p))
    loss <- function(log.m) sum((occ - model(10^log.m, p))^2)
    log.m <- optimize(loss, c(-8, 0))$minimum
    # optimize() stops just short of a bound.
    if (log.m < -7.99 || log.m > -0.01) {
        warning("The neutral model fit reached the bound of the migration ",
            "rate; the curve does not describe the data.", call. = FALSE)
    }
    m <- 10^log.m
    x <- 10^seq(log10(min(p)), log10(max(p)), length.out = 100L)
    data.frame(.x = x, .y = model(m, x), .label = sprintf("m = %.2g", m))
}

# label are the features to name. The estimates of curves are added to the
# groups in the legend, or are the subtitle without groups.
#' @importFrom ggplot2 ggplot aes .data geom_point geom_line labs waiver
#'   scale_x_log10 scale_y_log10
#' @importFrom utils modifyList
.plot_feature_scatter <- function(points, curves, x.stat, y.stat, fit,
        group.by, label = character(), ...) {
    defaults <- if (fit == "none") list() else list(alpha = 0.4)
    p <- ggplot(points, aes(x = .data$.x, y = .data$.y,
            colour = if (!is.null(group.by)) .data$.by)) +
        do.call(geom_point, modifyList(defaults, list(...)))
    keys <- waiver()
    if (!is.null(curves)) {
        fits <- unique(curves[c(".by", ".label")])
        p <- p + geom_line(aes(x = .data$.x, y = .data$.y,
                group = .data$.by, colour = if (!is.null(group.by))
                    .data$.by), data = curves, inherit.aes = FALSE)
        if (is.null(group.by)) {
            p <- p + labs(subtitle = fits$.label)
        } else {
            keys <- function(groups) {
                est <- fits$.label[match(groups, fits$.by)]
                ifelse(is.na(est), groups, paste0(groups, " (", est, ")"))
            }
        }
    }
    p <- p + .feature_labels(points, label)
    if (fit == "power") {
        p <- p + scale_y_log10()
    }
    if (fit %in% c("power", "neutral")) {
        p <- p + scale_x_log10()
    }
    xlab <- if (fit == "neutral") "mean relative abundance" else x.stat
    p + .scale_categorical("colour", labels = keys) +
        labs(x = xlab, y = y.stat, colour = group.by) +
        .theme_tempoPlot()
}

# Names of the features in label, at the x and y of the plot. They keep clear
# of all points, also of those without a name.
#' @importFrom ggplot2 aes .data
#' @importFrom ggrepel geom_text_repel
.feature_labels <- function(points, label) {
    if (length(label) == 0L) {
        return(NULL)
    }
    points$.label <- ifelse(points$.feature %in% label, points$.feature, "")
    geom_text_repel(aes(label = .data$.label), data = points,
        size = .text_size(), max.overlaps = Inf, min.segment.length = 0,
        show.legend = FALSE)
}

# Checks of the arguments used with time.point. Without group, several
# samples may share a time.
#' @importFrom SummarizedExperiment colData
.check_two_times <- function(x, x.stat, y.stat, fit, time.col, group) {
    if (!.is_one_name(x.stat) || !x.stat %in% .computed_stats) {
        stop("With 'time.point', 'x.stat' must be one of ",
            paste(.computed_stats, collapse = ", "), ".", call. = FALSE)
    }
    if (!identical(y.stat, x.stat)) {
        stop("With 'time.point', both axes show 'x.stat'; leave out ",
            "'y.stat'.", call. = FALSE)
    }
    if (fit != "none") {
        stop("With 'time.point', 'fit' must be \"none\".", call. = FALSE)
    }
    .require_column(x, time.col)
    if (!is.null(group)) {
        .check_longitudinal(x, time.col, group)
        return(invisible())
    }
    time <- colData(x)[[time.col]]
    if (anyNA(time)) {
        stop("'time.col' must not contain NA values; ", sum(is.na(time)),
            " of ", ncol(x), " samples have none.", call. = FALSE)
    }
    .time_type(time)
    invisible()
}

# Statistic stat of each feature at the two times, within each group.
.feature_scatter_times <- function(x, stat, assay.type, group.by, label,
        time.point, time.col, group, ...) {
    features <- rownames(x) %||% as.character(seq_len(nrow(x)))
    label <- .check_label(label, features)
    i <- .time_point_index(x, time.col, time.point)
    if (!is.null(group)) {
        i <- .paired_samples(x, i, group)
    }
    sets <- .two_time_groups(x, i, group.by, paired = !is.null(group))
    used <- unlist(i)
    mat <- .get_assay(x[, used], assay.type)
    points <- .bind_groups(lapply(sets, function(s) {
        at <- lapply(s, function(j) .feature_stat(x,
            mat[, match(j, used), drop = FALSE], stat, fit = "none"))
        list(points = data.frame(.feature = features,
            .row = seq_along(features), .x = at[[1L]], .y = at[[2L]]))
    }), "points")
    # Log axes, unless the values can be negative.
    log <- stat == "variance" ||
        (stat == "mean" && !any(mat < 0, na.rm = TRUE))
    points <- .drawn_features(points, stat, log, length(sets),
        !is.null(group.by))
    n <- vapply(sets, lengths, integer(2L))
    titles <- sprintf("%s at %s %s (n = %d)", stat, time.col,
        as.character(time.point), as.integer(rowSums(n)))
    .plot_feature_scatter_times(points, stat, log, titles, n, group.by,
        label, ...)
}

# The samples i at the two times of the subjects sampled at both, in the
# same order of subjects.
#' @importFrom SummarizedExperiment colData
.paired_samples <- function(x, i, group) {
    subject <- as.character(colData(x)[[group]])
    both <- intersect(subject[i[[1L]]], subject[i[[2L]]])
    if (length(both) == 0L) {
        stop("No subject has samples at both values of 'time.point'.",
            call. = FALSE)
    }
    total <- length(unique(subject))
    if (length(both) < total) {
        message("Left out ", total - length(both), " of ", total,
            " subjects, which have no sample at one or both values of ",
            "'time.point'.")
    }
    lapply(i, function(j) j[match(both, subject[j])])
}

# For each group of group.by, a list of its samples at the two times i. The
# group of a subject (paired samples) is that of its first time. Subjects
# without a group, and groups without samples at one of the times, are left
# out with a message.
#' @importFrom SummarizedExperiment colData
.two_time_groups <- function(x, i, group.by, paired) {
    if (is.null(group.by)) {
        # One group, named as split() names it above.
        return(structure(list(i), names = ""))
    }
    if (paired) {
        none <- is.na(colData(x)[[group.by]][i[[1L]]])
        if (any(none)) {
            message("Left out ", sum(none), " subjects with a missing '",
                group.by, "' at the first value of 'time.point'.")
            i <- lapply(i, function(j) j[!none])
        }
        by <- .group_factor(x[, i[[1L]]], group.by)
        by <- list(by, by)
    } else {
        by <- .group_factor(x[, unlist(i)], group.by)
        by <- split(by, rep(seq_along(i), lengths(i)))
    }
    groups <- levels(by[[1L]])
    sets <- lapply(groups, function(g) {
        lapply(seq_along(i), function(k) i[[k]][which(by[[k]] == g)])
    })
    names(sets) <- groups
    ok <- vapply(sets, function(s) all(lengths(s) > 0L), logical(1L))
    if (!any(ok)) {
        stop("No group of '", group.by, "' has samples at both values of ",
            "'time.point'.", call. = FALSE)
    }
    if (!all(ok)) {
        message("Left out groups without samples at both values of ",
            "'time.point': ", toString(groups[!ok]), ".")
    }
    sets[ok]
}

# The points that can be drawn, with a message on the number of the other
# features. points has one row for each feature in each of n.groups groups. A
# feature left out in some groups only can still be in the plot, so these are
# counted apart.
.drawn_features <- function(points, stat, log, n.groups, grouped) {
    left.out <- function(drop, why) {
        times <- table(points$.row[drop])
        every <- sum(times == n.groups)
        some <- sum(times < n.groups)
        if (!grouped && every > 0L) {
            message("Left out ", every, " features ", why, ".")
        } else if (every > 0L) {
            message("Left out ", every, " features ", why, " in every group",
                if (some > 0L) paste0(", and ", some, " in some groups"),
                ".")
        } else if (some > 0L) {
            message("Left out ", some, " features ", why,
                " in some groups.")
        }
        points[!drop, , drop = FALSE]
    }
    points <- left.out(!is.finite(points$.x) | !is.finite(points$.y),
        paste0("whose ", stat, " cannot be computed at one or both times"))
    if (log || stat == "occupancy") {
        points <- left.out(points$.x == 0 & points$.y == 0,
            paste0("whose ", stat, " is zero at both times"))
    }
    if (NROW(points) == 0L) {
        stop("No feature has a ", stat, " to draw at both values of ",
            "'time.point'.", call. = FALSE)
    }
    points
}

# Geometry of two equal log10 axes for the values v, in the units of v: the
# limits, breaks and labels and, if some values are zero, the place of the
# zeros and the inner edge of their margin. The axes span at least a factor
# of ten.
.log_axis <- function(v) {
    r <- range(log10(v[v > 0]))
    if (diff(r) < 1) {
        r <- mean(r) + c(-0.5, 0.5)
    }
    span <- diff(r)
    breaks <- .log_breaks(r[1L], r[2L])
    labels <- vapply(breaks, format, "")
    if (all(v > 0)) {
        return(list(limits = 10^(r + c(-0.04, 0.04) * span),
            breaks = breaks, labels = labels))
    }
    zero <- 10^(r[1L] - 0.12 * span)
    list(limits = 10^(r + c(-0.18, 0.04) * span),
        breaks = c(zero, breaks), labels = c("0", labels), zero = zero,
        edge = 10^(r[1L] - 0.06 * span))
}

# At most six breaks between 10^from and 10^to: powers of ten, with 3 times
# these, or 2 and 5 times, on a shorter axis.
.log_breaks <- function(from, to) {
    power <- 10^seq(floor(from), ceiling(to))
    steps <- if (to - from < 1.5) c(1, 2, 5) else if (to - from < 3)
        c(1, 3) else 1
    breaks <- sort(as.vector(outer(steps, power)))
    inside <- log10(breaks) > from - 1e-6 & log10(breaks) < to + 1e-6
    breaks <- breaks[inside]
    breaks[seq(1, length(breaks), by = ceiling(length(breaks) / 6))]
}

# points are the features drawn, with their statistic at the first (.x) and
# the second time (.y); n is the number of samples per time (rows) and group
# (columns); titles are the axis titles.
#' @importFrom ggplot2 ggplot aes .data annotate geom_abline geom_point labs
#'   coord_equal scale_size scale_x_log10 scale_y_log10 waiver
#' @importFrom utils modifyList
.plot_feature_scatter_times <- function(points, stat, log, titles, n,
        group.by, label, ...) {
    values <- c(points$.x, points$.y)
    if (log) {
        axis <- .log_axis(values)
        lim <- axis$limits
    } else {
        lim <- if (stat == "occupancy") c(0, 1) else
            range(values, if (stat == "cv") 0)
    }
    # Zeros on a log axis are drawn in the margin.
    place <- function(v) if (log && any(v == 0))
        ifelse(v == 0, axis$zero, v) else v
    points$.x.drawn <- place(points$.x)
    points$.y.drawn <- place(points$.y)
    p <- ggplot(points, aes(x = .data$.x.drawn, y = .data$.y.drawn,
        colour = if (!is.null(group.by)) .data$.by))
    if (log && !is.null(axis$zero)) {
        p <- p + annotate("rect", xmin = lim[c(1L, 1L)],
            xmax = c(axis$edge, lim[2L]), ymin = lim[c(1L, 1L)],
            ymax = c(lim[2L], axis$edge), fill = "grey90")
    }
    # Shares of few subjects are often equal: one point for each place, sized
    # by its number of features.
    defaults <- c(list(alpha = 0.5), if (stat == "occupancy")
        list(stat = "sum"))
    p <- p + geom_abline(slope = 1, intercept = 0, linetype = "dashed",
            colour = "grey40") +
        do.call(geom_point, modifyList(defaults, list(...))) +
        .feature_labels(points, label)
    if (stat == "occupancy") {
        p <- p + scale_size(range = c(0.4, 1.6) * .text_size(),
            breaks = .whole_breaks) + labs(size = "features")
    }
    if (log) {
        p <- p + scale_x_log10(breaks = axis$breaks, labels = axis$labels) +
            scale_y_log10(breaks = axis$breaks, labels = axis$labels)
    }
    keys <- if (is.null(group.by)) waiver() else function(groups) {
        n <- n[, match(groups, colnames(n)), drop = FALSE]
        paste0(groups, " (n = ", ifelse(n[1L, ] == n[2L, ], n[1L, ],
            paste(n[1L, ], n[2L, ], sep = ", ")), ")")
    }
    p + .scale_categorical("colour", labels = keys) +
        coord_equal(xlim = lim, ylim = lim, expand = !log) +
        labs(x = titles[1L], y = titles[2L], colour = group.by) +
        .theme_tempoPlot()
}
