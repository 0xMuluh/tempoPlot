#' Plot repeated-measures correlations
#'
#' \code{plotRmcorr()} draws two variables of the same samples against each
#' other with one fitted line per subject. The lines share the common
#' within-subject slope, and the subtitle gives the repeated-measures
#' correlation with its 95% confidence interval. Several variables give a
#' heatmap of the correlation of each pair, such as genera by metabolites.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param x.var,y.var \code{Character scalar} or \code{character vector}.
#'   Variables on the x and y axes: columns of \code{colData(x)}, features of
#'   \code{assay.type}, or \code{"<dimred>:<component>"}. If either has
#'   several names, a heatmap has the variables of \code{x.var} in columns
#'   and those of \code{y.var} in rows, in the order given. Long names are
#'   easier to read in rows.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects.
#'
#' @param assay.type \code{Character scalar}. Specifies the assay that holds
#'   features named in \code{x.var} or \code{y.var}.
#'   (Default: \code{"counts"})
#'
#' @param threshold \code{Numeric scalar}. In the heatmap, pairs with an
#'   adjusted p-value below this are marked with a dot. Not used for a single
#'   pair. (Default: \code{0.05})
#'
#' @param p.adj.method \code{Character scalar}. Adjustment of the p-values in
#'   the heatmap, one of \code{\link[stats]{p.adjust.methods}}. Not used for
#'   a single pair. (Default: \code{"fdr"}, Benjamini-Hochberg)
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_point]{geom_point}}, or for the heatmap to
#'   \code{\link[ggplot2:geom_tile]{geom_tile}}.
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
#' @section Heatmap of several variables:
#' Each tile is the correlation described above, computed for its pair alone
#' from the samples with both values, so pairs can rest on different samples.
#' The colours run from -1 to 1 in every plot, light grey at zero. The caption
#' gives the numbers of subjects with at least two such samples and the error
#' degrees of freedom, \eqn{L - N - 1}. These, not the number of samples, say
#' how much a tile can be trusted: with few of them, strong colours arise by
#' chance.
#'
#' Pairs that cannot be computed are dark grey: a variable that is constant
#' within all subjects, such as the age at enrolment, infinite values, such as
#' the logarithm of zero, or no error degree of freedom because too few samples
#' are repeated. The caption gives their number. A variable with itself is left
#' blank.
#'
#' The p-values are adjusted over all pairs that were computed in the plot,
#' and the caption gives their number. A pair that is there twice, as a-b and
#' b-a, counts once in both numbers. The adjustment knows only the pairs in
#' the plot: if they were chosen from more variables because they correlate,
#' it is too weak. It does not repair p-values that are too small because of
#' serial correlation.
#'
#' The correlation is linear, so skewed abundances and concentrations are
#' better given as logarithms or log ratios. Two variables that both rise or
#' fall with time, such as with the age of infants, correlate within subjects
#' without any other link. The heatmap shows neither the points behind a tile
#' nor whether subjects differ in slope; draw a pair of interest alone to see
#' them. Laursen et al. (2023, Fig. 4) show bacteria and metabolites of
#' infants in this way, with false discovery rates.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Bakdash JZ, Marusich LR (2017). Repeated measures correlation.
#' \emph{Frontiers in Psychology} 8:456.
#'
#' Laursen MF, Sinha AK, Pedersen M, Roager HM (2023). Key bacterial taxa
#' determine longitudinal dynamics of aromatic amino acid catabolism in
#' infants' gut. \emph{Gut Microbes} 15(1):2221426.
#' \doi{10.1080/19490976.2023.2221426}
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
#'
#' # The 15 most abundant genera against three short-chain fatty acids in the
#' # stool of people sampled in three seasons. The correlations are weak, and
#' # none is significant after adjustment
#' data("Kumaraswamy2024", package = "miaTime")
#' tse <- mia::transformAssay(Kumaraswamy2024, assay.type = "signal",
#'     method = "clr")
#' scfa <- SummarizedExperiment::assay(
#'     SingleCellExperiment::altExp(tse, "scfa"))
#' SummarizedExperiment::colData(tse) <- cbind(
#'     SummarizedExperiment::colData(tse),
#'     S4Vectors::DataFrame(log10(t(scfa))))
#' plotRmcorr(tse, x.var = rownames(scfa),
#'     y.var = mia::getTop(tse, top = 15, assay.type = "signal"),
#'     group = "subject", assay.type = "clr")
#'
#' # Invented data: 12 subjects with five samples each. Metabolites 1 to 3
#' # follow genera 1 to 3; age is constant within subjects
#' set.seed(1)
#' subject <- rep(seq_len(12), each = 5)
#' genera <- matrix(rnorm(8 * 60), 8)
#' metabolites <- genera[1:4, ] * c(1, -1, 0.5, 0) + rnorm(4 * 60)
#' values <- rbind(genera, metabolites)
#' rownames(values) <- c(paste("genus", 1:8), paste("metabolite", 1:4))
#' toy <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(log = values),
#'     colData = S4Vectors::DataFrame(subject, age = 20 + subject))
#' plotRmcorr(toy, x.var = c(paste("metabolite", 1:4), "age"),
#'     y.var = paste("genus", 1:8), group = "subject", assay.type = "log") +
#'     ggplot2::labs(title = "Invented data")
#'
#' # The same names in both arguments give every pair among them, here for
#' # some of the invented variables
#' vars <- c(paste("genus", 1:4), paste("metabolite", 1:4), "age")
#' plotRmcorr(toy, x.var = vars, y.var = vars, group = "subject",
#'     assay.type = "log") +
#'     ggplot2::labs(title = "Invented data")
NULL

#' @rdname plotRmcorr
#' @importFrom SummarizedExperiment colData
#' @importFrom stats ave complete.cases p.adjust.methods
#' @importFrom methods setMethod
#' @export
setMethod("plotRmcorr", signature = c(x = "SummarizedExperiment"),
    function(x, x.var, y.var, group, assay.type = "counts",
            threshold = 0.05, p.adj.method = "fdr", ...) {
        .require_column(x, group)
        if (length(x.var) > 1L || length(y.var) > 1L) {
            .check_number(threshold, 0, 1, open = TRUE)
            if (!.is_one_name(p.adj.method) ||
                    !p.adj.method %in% p.adjust.methods) {
                stop("'p.adj.method' must be one of p.adjust.methods.",
                    call. = FALSE)
            }
            df <- .rmcorr_pairs(.resolve_several(x, x.var, assay.type,
                "x.var"), .resolve_several(x, y.var, assay.type, "y.var"),
                colData(x)[[group]], p.adj.method)
            return(.plot_rmcorr_pairs(df, threshold, p.adj.method, ...))
        }
        df <- data.frame(
            .subject = colData(x)[[group]],
            .x = unname(.resolve_y(x, x.var, assay.type, "x.var")),
            .y = unname(.resolve_y(x, y.var, assay.type, "y.var")))
        df <- df[complete.cases(df), , drop = FALSE]
        df$.subject <- factor(df$.subject)
        fit <- .rmcorr(df$.x, df$.y, df$.subject)
        if (is.null(fit)) {
            stop("'x.var' and 'y.var' must have finite values that vary ",
                "within subjects of 'group'.", call. = FALSE)
        }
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
# standard error 1 / sqrt(n - 3), here 1 / sqrt(df - 1). NULL if it cannot be
# computed: no degree of freedom, a variable that is constant within subjects,
# or infinite values.
#' @importFrom stats ave pt qnorm
.rmcorr <- function(x, y, subject) {
    df <- length(x) - nlevels(subject) - 1L
    if (df < 1L) {
        return(NULL)
    }
    xc <- x - ave(x, subject)
    yc <- y - ave(y, subject)
    ss <- c(sum(xc^2), sum(yc^2))
    if (!all(is.finite(ss)) || any(ss == 0)) {
        return(NULL)
    }
    r <- sum(xc * yc) / sqrt(ss[1L] * ss[2L])
    # Rounding can take a perfect correlation beyond 1.
    r <- max(-1, min(1, r))
    t <- r * sqrt(df / (1 - r^2))
    list(r = r, df = df, p = 2 * pt(-abs(t), df),
        slope = sum(xc * yc) / ss[1L],
        ci = if (df > 1L) tanh(atanh(r) + qnorm(c(0.025, 0.975)) /
            sqrt(df - 1)) else c(NA_real_, NA_real_))
}

# The variables given as one vector or more, as a list named by them. Errors
# name the variable too: "'x.var' = 'age' was not found ...".
.resolve_several <- function(x, vars, assay.type, arg) {
    if (!is.character(vars) || length(vars) == 0L || anyNA(vars)) {
        stop("'", arg, "' must be column, feature or dimred names.",
            call. = FALSE)
    }
    vars <- unique(vars)
    values <- lapply(vars, function(v) {
        unname(.resolve_y(x, v, assay.type, paste0(arg, "' = '", v)))
    })
    names(values) <- vars
    values
}

# Repeated-measures correlation of each variable of the list xs with each of
# ys, by .rmcorr() from the samples with both values and a subject. One row
# per pair, without those of a variable with itself: factors .x and .y, the
# correlation .r, its error degrees of freedom .df, p-value .p, adjusted
# p-value .q and the subjects with at least two samples .subjects; NA if
# .rmcorr() is NULL. a-b and b-a are one pair, .first in its first row only.
# The adjustment is over the pairs with a p-value, .test.
#' @importFrom stats complete.cases p.adjust
.rmcorr_pairs <- function(xs, ys, subject, p.adj.method) {
    df <- expand.grid(.x = names(xs), .y = names(ys),
        stringsAsFactors = FALSE)
    df <- df[df$.x != df$.y, , drop = FALSE]
    fits <- vapply(seq_len(nrow(df)), function(i) {
        a <- xs[[df$.x[i]]]
        b <- ys[[df$.y[i]]]
        ok <- complete.cases(a, b, subject)
        s <- factor(subject[ok])
        fit <- .rmcorr(a[ok], b[ok], s)
        if (is.null(fit)) rep(NA_real_, 4L) else
            c(fit$r, fit$df, fit$p, sum(tabulate(s) > 1L))
    }, numeric(4))
    df[c(".r", ".df", ".p", ".subjects")] <- as.data.frame(t(fits))
    pair <- paste(pmin(df$.x, df$.y), pmax(df$.x, df$.y), sep = "\r")
    df$.first <- !duplicated(pair)
    df$.test <- df$.first & !is.na(df$.p)
    if (!any(df$.test)) {
        stop("No pair of 'x.var' and 'y.var' has finite values that vary ",
            "within subjects of 'group'.", call. = FALSE)
    }
    q <- rep(NA_real_, nrow(df))
    q[df$.test] <- p.adjust(df$.p[df$.test], method = p.adj.method)
    df$.q <- q[match(pair, pair)]
    df$.x <- factor(df$.x, levels = names(xs))
    df$.y <- factor(df$.y, levels = rev(names(ys)))
    df
}

# Lines on the marks and their adjustment, on what the tests rest on, and on
# the pairs that could not be computed.
.rmcorr_caption <- function(df, threshold, p.adj.method) {
    tests <- sum(df$.test)
    none <- sum(df$.first & is.na(df$.r))
    p <- if (p.adj.method == "none") "unadjusted p" else "adjusted p"
    method <- switch(p.adj.method, none = NULL,
        fdr = , BH = "Benjamini-Hochberg, ", BY = "Benjamini-Yekutieli, ",
        paste0(toupper(substring(p.adj.method, 1L, 1L)),
            substring(p.adj.method, 2L), ", "))
    span <- function(v) paste(unique(range(v, na.rm = TRUE)),
        collapse = " to ")
    paste(c(
        paste0(if (any(df$.q < threshold, na.rm = TRUE)) "Dots: " else
            "No pair with ", p, " < ", threshold, " (", method, tests,
            ngettext(tests, " test)", " tests)")),
        paste0("Per pair: ", span(df$.subjects),
            ngettext(max(df$.subjects, na.rm = TRUE), " subject, ",
                " subjects, "), span(df$.df), " error ",
            ngettext(max(df$.df, na.rm = TRUE), "degree", "degrees"),
            " of freedom"),
        if (none > 0L) paste0("Dark grey: not computable (", none,
            ngettext(none, " pair)", " pairs)"))), collapse = "\n")
}

# Heatmap of the table of .rmcorr_pairs().
#' @importFrom ggplot2 ggplot aes .data geom_tile geom_point labs theme
#'   scale_x_discrete scale_y_discrete element_text element_blank unit
.plot_rmcorr_pairs <- function(df, threshold, p.adj.method, ...) {
    p <- ggplot(df, aes(x = .data$.x, y = .data$.y)) +
        geom_tile(aes(fill = .data$.r), ...) +
        # The white edge keeps the dots visible on the darkest tiles.
        geom_point(data = df[which(df$.q < threshold), , drop = FALSE],
            shape = 21, fill = "black", colour = "white",
            size = .base_size() / 6, stroke = 0.3) +
        .scale_diverging("fill", limits = c(-1, 1)) +
        scale_x_discrete(expand = c(0, 0)) +
        scale_y_discrete(expand = c(0, 0)) +
        labs(x = NULL, y = NULL,
            fill = "repeated-measures correlation (r_rm)",
            caption = .rmcorr_caption(df, threshold, p.adj.method)) +
        .theme_tempoPlot() +
        # A bar about as wide as its title.
        theme(panel.grid = element_blank(),
            legend.key.width = unit(3 * .base_size(), "pt"),
            plot.caption = element_text(hjust = 0),
            plot.caption.position = "plot")
    # Names that do not fit side by side on a page of one column, about 80
    # characters with the names of the rows, are vertical.
    width <- (max(nchar(levels(df$.x))) + 2) * nlevels(df$.x)
    if (width > 80 - max(nchar(levels(df$.y)))) {
        p <- p + theme(axis.text.x = element_text(angle = 90, hjust = 1,
            vjust = 0.5))
    }
    p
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
