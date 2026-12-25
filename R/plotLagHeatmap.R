#' Plot lagged correlations of features with a target
#'
#' \code{plotLagHeatmap()} correlates each feature with a target series
#' shifted by a number of samples within each subject, and draws the
#' correlations as features by lag tiles.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   or \code{\link[MultiAssayExperiment]{MultiAssayExperiment}} object.
#'   For a \code{MultiAssayExperiment}, \code{time.col} and \code{group}
#'   are columns of its \code{colData}.
#'
#' @param target \code{Character scalar}. Specifies the target series: a
#'   column of \code{colData(x)}, a row of \code{assay(x, assay.type)}, or
#'   \code{"<dimred>:<component>"}.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects. If \code{NULL}, all samples
#'   form one series. (Default: \code{NULL})
#'
#' @param assay.type \code{Character scalar}. Specifies the assay of the
#'   features. (Default: \code{"counts"})
#'
#' @param features \code{Character vector}. Features to correlate. If
#'   \code{NULL}, uses the \code{top} features with the largest mean.
#'   (Default: \code{NULL})
#'
#' @param top \code{Integer scalar}. Number of features when
#'   \code{features} is \code{NULL}. (Default: \code{20})
#'
#' @param max.lag \code{Integer scalar}. Largest lag in both directions, in
#'   samples or, for visits, in visits. (Default: \code{3})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_tile]{geom_tile}}.
#'
#' @details
#' At lag \eqn{k}, each feature at a sample is paired with the target
#' \eqn{k} samples later in the same subject. For visits (a factor
#' \code{time.col}), it is paired with the target \eqn{k} visits later, and
#' samples without a sample \eqn{k} visits away are left out. Feature and
#' target are centred on their mean over the pairs of each subject, so that
#' differences between subjects do not drive the correlation, and the
#' Spearman correlation is computed over all pairs. Positive lags show
#' features that change before the target, negative lags features that
#' follow it. For other times, lags count samples, so they are comparable
#' across subjects only for even sampling. The caption gives the smallest
#' and the largest number of pairs behind a cell.
#'
#' Series that change slowly resemble themselves at the next samples. A
#' correlation at one lag is then seen at the lags beside it, and two series
#' that have nothing to do with each other can correlate strongly (Dean and
#' Dunsmuir 2016). Read a row of similar colours as a shared slow trend, not
#' as evidence of which came first, and look at the changes between samples
#' instead, for example with an assay of differences.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Dean RT, Dunsmuir WTM (2016). Dangers and uses of cross-correlation in
#' analyzing time series in perception, performance, movement, and
#' neuroscience: The importance of constructing transfer function
#' autoregressive models. \emph{Behavior Research Methods} 48(2):783-802.
#' \doi{10.3758/s13428-015-0611-2}
#'
#' @name plotLagHeatmap
#'
#' @examples
#' # Species that change before or after acetate in three bioreactors
#' data("minimalgut", package = "miaTime")
#' tse <- mia::transformAssay(minimalgut, method = "clr", pseudocount = 1)
#' plotLagHeatmap(tse, target = "Acetate", time.col = "Time.hr",
#'     group = "StudyIdentifier", assay.type = "clr")
#'
#' # The same with acetate from a separate experiment
#' cd <- SummarizedExperiment::colData(minimalgut)
#' scfa <- SummarizedExperiment::SummarizedExperiment(
#'     t(as.matrix(cd[, c("Acetate", "Butyrate", "Propionate")])))
#' mae <- MultiAssayExperiment::MultiAssayExperiment(
#'     experiments = list(species = tse, SCFA = scfa), colData = cd)
#' plotLagHeatmap(mae, target = "Acetate", time.col = "Time.hr",
#'     group = "StudyIdentifier", experiment = "species",
#'     target.experiment = "SCFA", assay.type = "clr")
NULL

#' @rdname plotLagHeatmap
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotLagHeatmap", signature = c(x = "SummarizedExperiment"),
    function(x, target, time.col, group = NULL, assay.type = "counts",
            features = NULL, top = 20, max.lag = 3, ...) {
        .check_longitudinal(x, time.col, group)
        mat <- .get_assay(x, assay.type)
        mat <- mat[.select_features(mat, features, top), , drop = FALSE]
        y <- unname(.resolve_y(x, target, assay.type, "target"))
        time <- colData(x)[[time.col]]
        subject <- if (is.null(group)) rep("", ncol(x)) else
            as.character(colData(x)[[group]])
        res <- .lag_correlations(mat, y, .time_numeric(time), subject,
            max.lag, visit = is.factor(time))
        .plot_lag_heatmap(res, target, if (is.factor(time)) "visits" else
            "samples", ...)
    }
)

# Spearman correlation of each feature (rows of mat) with y at lags of
# -max.lag to max.lag samples, or visits (time as level codes), within
# each subject, after centring both within subjects. Positive lags pair a
# feature with y later in the subject. Columns .feature, .lag, .r and the
# number of complete pairs .n.
#' @importFrom stats ave
.lag_correlations <- function(mat, y, time, subject, max.lag,
        visit = FALSE) {
    .check_number(max.lag, 0)
    max.lag <- as.integer(max.lag)
    ord <- order(subject, time)
    n <- length(ord)
    rank <- integer(n)
    rank[ord] <- seq_len(n)
    key <- paste(subject, time, sep = "\r")
    res <- do.call(rbind, lapply(-max.lag:max.lag, function(k) {
        # The sample of the same subject k visits, or k samples, later.
        if (visit) {
            b <- match(paste(subject, time + k, sep = "\r"), key)
        } else {
            j <- rank + k
            b <- ord[ifelse(j >= 1L & j <= n, j, NA)]
            b[which(subject[b] != subject)] <- NA
        }
        a <- which(!is.na(b))
        b <- b[a]
        if (length(a) < 3L) return(NULL)
        # Centre within subjects over the pairs of this lag.
        centre <- function(v) v - ave(v, subject[a],
            FUN = function(u) mean(u, na.rm = TRUE))
        yb <- centre(y[b])
        res <- apply(mat[, a, drop = FALSE], 1L, function(f) {
            f <- centre(f)
            c(.spearman(f, yb), sum(!is.na(f) & !is.na(yb)))
        })
        data.frame(.feature = rownames(mat), .lag = k, .r = res[1L, ],
            .n = as.integer(res[2L, ]))
    }))
    if (is.null(res)) {
        stop("Too few pairs of samples for the lags.", call. = FALSE)
    }
    res$.feature <- factor(res$.feature, levels = rev(rownames(mat)))
    res
}

# Spearman correlation over the complete pairs; NA, without the warning of
# cor(), when either side is constant.
#' @importFrom stats cor
.spearman <- function(a, b) {
    ok <- !is.na(a) & !is.na(b)
    if (length(unique(a[ok])) < 2L || length(unique(b[ok])) < 2L) {
        return(NA_real_)
    }
    cor(a[ok], b[ok], method = "spearman")
}

#' @importFrom ggplot2 ggplot aes .data geom_tile labs scale_x_continuous
#'   scale_y_discrete guide_axis
.plot_lag_heatmap <- function(df, target, unit, ...) {
    pairs <- unique(range(df$.n))
    ggplot(df, aes(x = .data$.lag, y = .data$.feature, fill = .data$.r)) +
        geom_tile(...) +
        .scale_diverging("fill", limits = c(-1, 1)) +
        # Labels of many lags may overlap.
        scale_x_continuous(breaks = unique(df$.lag), expand = c(0, 0),
            guide = guide_axis(check.overlap = TRUE)) +
        scale_y_discrete(expand = c(0, 0)) +
        labs(x = paste0("lag in ", unit, "\n(> 0: feature before ", target,
            ", < 0: after)"), y = NULL, fill = "Spearman",
            caption = paste("Pairs per cell:",
                paste(pairs, collapse = " to "))) +
        .theme_tempoPlot()
}
