#' Plot the repeated-measures correlation of two variables
#'
#' \code{plotRmcorr()} draws two variables of the same samples against each
#' other with one fitted line per subject. The lines share the common
#' within-subject slope, and the subtitle gives the repeated-measures
#' correlation with its 95% confidence interval.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param x.var,y.var \code{Character scalar}. Variables on the x and y
#'   axes: a column of \code{colData(x)}, a feature of \code{assay.type}, or
#'   \code{"<dimred>:<component>"}.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects.
#'
#' @param assay.type \code{Character scalar}. Specifies the assay that holds
#'   features named in \code{x.var} or \code{y.var}.
#'   (Default: \code{"counts"})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_point]{geom_point}}.
#'
#' @details
#' The repeated-measures correlation of Bakdash and Marusich (2017,
#' doi:10.3389/fpsyg.2017.00456) is the association of the two variables
#' within subjects. It comes from the analysis of covariance
#' \code{lm(y.var ~ group + x.var)}:
#' \eqn{r_{rm} = \pm\sqrt{SS_x / (SS_x + SS_{error})}}, with the sign of
#' the common slope, and its p-value from the F test of \code{x.var} with
#' \eqn{L - N - 1} error degrees of freedom, for \eqn{L} samples of
#' \eqn{N} subjects. This equals the Pearson correlation of the two
#' variables after centring each on its subject means. The confidence
#' interval is that of the Fisher z transformation with standard error
#' \eqn{1 / \sqrt{df - 1}}, as in the rmcorr package; it needs two degrees
#' of freedom. Each line passes through its subject's means and spans the
#' subject's values of \code{x.var}. Samples with a missing value are
#' dropped. Subjects with a single sample are drawn without a line; they do
#' not contribute to the correlation and are counted separately.
#'
#' The test treats the samples of a subject as independent given the
#' subject, so serial correlation in densely sampled time series makes the
#' p-value too small and the interval too narrow. Zhou et al. (2019,
#' doi:10.1038/s41586-019-1236-x, Fig. 5b) use the plot to relate host and
#' microbial measures within participants.
#'
#' Up to six subjects are told apart by colour. With more, the points are
#' grey, those of subjects with a single sample fainter, and the lines are
#' drawn on top in one colour.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Bakdash JZ, Marusich LR (2017). Repeated measures correlation.
#' \emph{Frontiers in Psychology} 8:456.
#'
#' @name plotRmcorr
#'
#' @examples
#' # Diversity against the relative abundance of a genus within subjects
#' data("hitchip1006", package = "miaTime")
#' tse <- hitchip1006
#' # Some profiles are stored twice; keep the first copy
#' tse <- tse[, !duplicated(t(SummarizedExperiment::assay(tse, "counts")))]
#' tse <- mia::transformAssay(tse, method = "relabundance")
#' plotRmcorr(tse, x.var = "Bacteroides vulgatus et rel.",
#'     y.var = "diversity", group = "subject",
#'     assay.type = "relabundance") +
#'     ggplot2::labs(x = "relative abundance of Bacteroides vulgatus et rel.")
#'
#' # Two species within three bioreactors, sampled three times a day. The
#' # samples follow each other closely, so they are not independent: the
#' # p-value is far too small and the interval too narrow
#' data("minimalgut", package = "miaTime")
#' tse <- mia::transformAssay(minimalgut, method = "clr", pseudocount = 1)
#' plotRmcorr(tse, x.var = rownames(tse)[1L], y.var = rownames(tse)[2L],
#'     group = "StudyIdentifier", assay.type = "clr") +
#'     ggplot2::labs(x = "Akkermansia muciniphila (clr)",
#'         y = "Bacteroides xylanisolvens (clr)", colour = "bioreactor")
NULL

#' @rdname plotRmcorr
#' @importFrom SummarizedExperiment colData
#' @importFrom stats ave complete.cases
#' @importFrom methods setMethod
#' @export
setMethod("plotRmcorr", signature = c(x = "SummarizedExperiment"),
    function(x, x.var, y.var, group, assay.type = "counts", ...) {
        .require_column(x, group)
        df <- data.frame(
            .subject = colData(x)[[group]],
            .x = unname(.resolve_y(x, x.var, assay.type, "x.var")),
            .y = unname(.resolve_y(x, y.var, assay.type, "y.var")))
        df <- df[complete.cases(df), , drop = FALSE]
        df$.subject <- factor(df$.subject)
        fit <- .rmcorr(df$.x, df$.y, df$.subject)
        df$.fit <- ave(df$.y, df$.subject) +
            fit$slope * (df$.x - ave(df$.x, df$.subject))
        df$.single <- ave(df$.x, df$.subject, FUN = length) == 1
        .plot_rmcorr(df, fit, x.var, y.var, group, ...)
    }
)

# Repeated-measures correlation r of x and y within subjects (a factor
# without unused levels): the Pearson correlation after centring both on
# the subject means, which is the partial correlation of y ~ subject + x.
# Also the common slope, the t test of r with length(x) - subjects - 1
# degrees of freedom, which equals the F test of x in that model, and the 95%
# confidence interval ci of r, NA with a single degree of freedom. The Pearson
# correlation of n pairs has n - 2 degrees of freedom and a Fisher z with
# standard error 1 / sqrt(n - 3), here 1 / sqrt(df - 1).
#' @importFrom stats ave pt qnorm
.rmcorr <- function(x, y, subject) {
    xc <- x - ave(x, subject)
    yc <- y - ave(y, subject)
    df <- length(x) - nlevels(subject) - 1L
    if (df < 1L || sum(xc^2) == 0 || sum(yc^2) == 0) {
        stop("'x.var' and 'y.var' must have values that vary within ",
            "subjects of 'group'.", call. = FALSE)
    }
    r <- sum(xc * yc) / sqrt(sum(xc^2) * sum(yc^2))
    # Rounding can take a perfect correlation beyond 1.
    r <- max(-1, min(1, r))
    t <- r * sqrt(df / (1 - r^2))
    list(r = r, df = df, p = 2 * pt(-abs(t), df),
        slope = sum(xc * yc) / sum(xc^2),
        ci = if (df > 1L) tanh(atanh(r) + qnorm(c(0.025, 0.975)) /
            sqrt(df - 1)) else c(NA_real_, NA_real_))
}

# Two lines: the correlation, then the numbers of subjects and samples that
# contribute to it, and of subjects with a single sample.
.rmcorr_subtitle <- function(df, fit) {
    interval <- if (!anyNA(fit$ci)) {
        sprintf(" (95%% CI %.2f to %.2f)", fit$ci[1L], fit$ci[2L])
    }
    used <- df[!df$.single, , drop = FALSE]
    subjects <- length(unique(used$.subject))
    singles <- sum(df$.single)
    paste0(sprintf("r_rm = %.2f", fit$r), interval,
        sprintf(", p = %.2g\n%d %s, %d samples", fit$p, subjects,
            ngettext(subjects, "subject", "subjects"), nrow(used)),
        if (singles > 0L) sprintf("; %d more %s with one sample", singles,
            ngettext(singles, "subject", "subjects")))
}

#' @importFrom ggplot2 ggplot aes .data geom_point geom_line labs
#' @importFrom utils modifyList
.plot_rmcorr <- function(df, fit, x.var, y.var, group, ...) {
    p <- ggplot(df, aes(x = .data$.x)) +
        labs(x = x.var, y = y.var, subtitle = .rmcorr_subtitle(df, fit)) +
        .theme_tempoPlot()
    lines <- df[!df$.single, , drop = FALSE]
    if (nlevels(df$.subject) <= length(.okabe_ito)) {
        return(p + geom_line(aes(y = .data$.fit, group = .data$.subject,
                colour = .data$.subject), data = lines) +
            geom_point(aes(y = .data$.y, colour = .data$.subject), ...) +
            .scale_categorical("colour") +
            labs(colour = group))
    }
    p + do.call(geom_point, modifyList(list(aes(y = .data$.y,
            alpha = I(ifelse(.data$.single, 0.1, 0.3))),
            colour = .na_colour), list(...))) +
        geom_line(aes(y = .data$.fit, group = .data$.subject),
            data = lines, colour = .okabe_ito[1L])
}
