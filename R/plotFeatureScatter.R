#' Plot two statistics of each feature with a fit
#'
#' \code{plotFeatureScatter()} draws one point per feature from two
#' statistics, computed from an assay or read from \code{rowData(x)}, and
#' optionally a fitted curve: Taylor's power law of mean and variance, or
#' the neutral model of occupancy and mean relative abundance.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param x.stat,y.stat \code{Character scalar}. Statistics on the axes:
#'   \code{"mean"}, \code{"variance"}, \code{"cv"} (coefficient of
#'   variation) or \code{"occupancy"} (share of samples with a value above
#'   zero) of \code{assay.type}, or a numeric column of \code{rowData(x)}.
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
NULL

#' @rdname plotFeatureScatter
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotFeatureScatter", signature = c(x = "SummarizedExperiment"),
    function(x, x.stat, y.stat, assay.type = "counts",
            fit = c("none", "power", "neutral"), group.by = NULL,
            label = NULL, ...) {
        fit <- match.arg(fit)
        .check_column(x, group.by)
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
#' @importFrom ggrepel geom_text_repel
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
    if (length(label) > 0L) {
        # Names keep clear of all points, also of those without a name.
        points$.label <- ifelse(points$.feature %in% label,
            points$.feature, "")
        p <- p + geom_text_repel(aes(label = .data$.label), data = points,
            size = .text_size(), max.overlaps = Inf, min.segment.length = 0,
            show.legend = FALSE)
    }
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
