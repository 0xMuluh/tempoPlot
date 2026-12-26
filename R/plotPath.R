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
#' @param reference \code{Character scalar}. Specifies a column of
#'   \code{TRUE} and \code{FALSE} in \code{colData(x)} that marks reference
#'   samples, such as healthy donors, the rest of a cohort or the samples
#'   before a treatment. They belong to no path and are drawn behind the
#'   paths, as grey points and the region that holds 90% of them. The column
#'   must not have missing values. Cannot be combined with \code{lag} or
#'   \code{origin = "baseline"}. (Default: \code{NULL})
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
#' The region of the \code{reference} samples is where a Gaussian kernel
#' estimate of their density is highest, cut at the level that leaves at
#' least 90% of them inside. The kernel is narrower where the samples are
#' dense. The region can have several parts. With \code{x.var} and
#' \code{y.var} it ends at the smallest and largest values of the reference
#' samples, so that it covers no impossible values such as negative
#' abundances; samples at these values lie on its edge. The legend gives the
#' number of samples and of their subjects; each sample counts once, so
#' subjects with more samples weigh more. With fewer than 20 reference
#' samples only the points are drawn, with a message.
#'
#' The time of a reference sample is used only to break the path of its
#' subject there; at the time of another sample of the subject, the path
#' breaks before that sample. Without \code{group}, it is not known whose
#' the reference samples are, and they break no path.
#'
#' The region describes the reference samples and is no test. One reference
#' sample in ten lies outside it, so a path that leaves it is not unusual by
#' that alone. It is drawn in two axes only: a sample inside it can be far
#' from all reference samples on the other axes. Nor does \code{plotPath()}
#' compute the ordination again: the positions depend on which samples made
#' it, so compute it from the reference samples and the followed samples
#' together, and expect other positions with other samples. Density contours
#' of samples before treatment, with paths over them, are in Anthony et al.
#' (2022, doi:10.1016/j.celrep.2022.110649, Fig 5A).
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Anthony WE, et al. (2022). Acute and persistent effects of commonly used
#' antibiotics on the gut microbiome and resistome in healthy adults.
#' \emph{Cell Reports} 39(2):110649.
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
#' # Mean path per visit and sex; only one of the five subjects is male, so
#' # that mean path is his own
#' tse$visit <- factor(ave(tse$time, tse$subject, FUN = rank))
#' plotPath(tse, time.col = "visit", group = "subject", dimred = "PCoA",
#'     group.by = "sex", centroids = TRUE)
#'
#' # Diversity against diversity at the next sample
#' plotPath(tse, time.col = "time", group = "subject", x.var = "diversity",
#'     lag = 1)
#'
#' # Mean movement over a 6 x 6 grid of the PCoA, from all subjects sampled
#' # at least twice, with fainter paths behind the arrows
#' tse <- cohort[, cohort$subject %in% names(which(samples > 1))]
#' tse <- mia::addMDS(tse, assay.type = "relabundance", method = "bray",
#'     name = "PCoA")
#' plotPath(tse, time.col = "time", group = "subject", dimred = "PCoA",
#'     field = 6, arrows = FALSE, alpha = 0.1)
#'
#' # The subjects sampled five times, among all other subjects of the cohort
#' cohort$others <- !cohort$subject %in% names(which(samples == 5))
#' tse <- mia::addMDS(cohort, assay.type = "relabundance", method = "bray",
#'     name = "PCoA")
#' plotPath(tse, time.col = "time", group = "subject", dimred = "PCoA",
#'     colour.by = "subject", reference = "others") +
#'     ggplot2::labs(colour = "Subject", fill = "Other subjects")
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
            animate = FALSE, max.gap = NULL, reference = NULL, ...) {
        origin <- match.arg(origin)
        .check_path_args(arrows, centroids, animate, field, lag, origin,
            group.by, reference)
        is_ref <- .path_reference(x, reference)
        if (!is.null(lag) && is.null(dimred) && !is.null(x.var)) {
            y.var <- x.var
        }
        df <- .path_table(x, time.col, group, dimred, ncomponents, x.var,
            y.var, assay.type, colour.by, group.by, origin, max.gap, is_ref)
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
            fade = centroids || !is.null(field),
            background = if (!is.null(reference)) .reference_layers(
                x[, is_ref], reference, group,
                .path_xy(x[, is_ref], dimred, ncomponents, x.var, y.var,
                    assay.type), cut = is.null(dimred)), ...)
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
# plots do not support, on groups without centroids and on reference samples
# without a place in the plot.
.check_path_args <- function(arrows, centroids, animate, field, lag,
        origin, group.by, reference) {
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
    if (!is.null(reference) && (!is.null(lag) || origin != "none")) {
        stop("'reference' cannot be combined with 'lag' or 'origin', which ",
            "do not draw samples at their own positions.", call. = FALSE)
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
# group.by, the factor .group. Samples without a group are left out, and so
# are those where reference is TRUE, which break the path of their subject.
#' @importFrom SummarizedExperiment colData
#' @importFrom stats ave
.path_table <- function(x, time.col, group, dimred, ncomponents, x.var,
        y.var, assay.type, colour.by, group.by, origin, max.gap,
        reference = NULL) {
    all <- x
    if (!is.null(reference)) {
        x <- x[, !reference]
    }
    .check_longitudinal(x, time.col, group)
    .check_column(x, colour.by)
    .check_column(x, group.by)
    if (is.null(dimred) == (is.null(x.var) || is.null(y.var))) {
        stop("Give either 'dimred' or both 'x.var' and 'y.var'.",
            call. = FALSE)
    }
    cols <- unique(c(time.col, group, colour.by, group.by))
    df <- as.data.frame(colData(x)[, cols, drop = FALSE], optional = TRUE)
    xy <- .path_xy(x, dimred, ncomponents, x.var, y.var, assay.type)
    df$.x <- xy$.x
    df$.y <- xy$.y
    if (!is.null(reference)) {
        df$.before <- .reference_before(all, reference, time.col, group)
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
    df$.line <- if (is.null(reference))
        interaction(ids, df$.segment, drop = TRUE) else
        interaction(ids, df$.segment, df$.before, drop = TRUE)
    df$.t <- .time_numeric(df[[time.col]])
    df
}

# Coordinates .x and .y of the samples of x: two components of dimred, or
# the variables x.var and y.var.
.path_xy <- function(x, dimred, ncomponents, x.var, y.var, assay.type) {
    if (is.null(dimred)) {
        return(list(
            .x = unname(.resolve_y(x, x.var, assay.type, "x.var")),
            .y = unname(.resolve_y(x, y.var, assay.type, "y.var"))))
    }
    rd <- .get_reduced_dim(x, dimred, ncomponents, n = 2L)
    list(.x = rd[, 1L], .y = rd[, 2L])
}

# Which samples the column reference of colData(x) marks, or NULL without
# reference. Some samples must be marked and some not.
#' @importFrom SummarizedExperiment colData
.path_reference <- function(x, reference) {
    if (is.null(reference)) {
        return(NULL)
    }
    .check_column(x, reference)
    v <- colData(x)[[reference]]
    if (!is.logical(v)) {
        stop("'reference' must be a logical column of colData(x); '",
            reference, "' is ", class(v)[1L], ".", call. = FALSE)
    }
    if (anyNA(v)) {
        stop("'reference' must not contain NA values; ", sum(is.na(v)),
            " of ", ncol(x), " samples have none.", call. = FALSE)
    }
    if (!any(v) || all(v)) {
        stop("'reference' is ", if (any(v)) "TRUE" else "FALSE", " for all ",
            "samples; it needs reference samples and samples for the paths.",
            call. = FALSE)
    }
    v
}

# For each sample of x that is no reference sample, the number of reference
# samples of the same subject before it or at the same time. Without group it
# is 0, as the reference samples may be of other subjects than the path.
#' @importFrom SummarizedExperiment colData
#' @importFrom stats ave
.reference_before <- function(x, reference, time.col, group) {
    if (is.null(group)) {
        return(integer(sum(!reference)))
    }
    ids <- as.character(colData(x)[[group]])
    ord <- order(ids, .time_numeric(colData(x)[[time.col]]), !reference)
    n <- integer(ncol(x))
    n[ord] <- ave(as.integer(reference[ord]), ids[ord], FUN = cumsum)
    n[!reference]
}

# The share of the reference samples inside their region, and the smallest
# number of samples with a region.
.region_share <- 0.9
.region_samples <- 20L

# Background of the reference samples x at the coordinates xy: points and
# the region that holds .region_share of them, with one key for both. With
# cut, the region ends at the smallest and largest coordinates.
#' @importFrom ggplot2 aes .data geom_point geom_polygon labs
#'   scale_fill_manual
#' @importFrom SummarizedExperiment colData
.reference_layers <- function(x, reference, group, xy, cut) {
    count <- function(n, what) paste0(n, " ", what, if (n != 1L) "s")
    known <- is.finite(xy$.x) & is.finite(xy$.y)
    if (!all(known)) {
        message("Left out ", count(sum(!known), "reference sample"),
            " without a position.")
    }
    df <- data.frame(.x = xy$.x[known], .y = xy$.y[known])
    n <- nrow(df)
    region <- if (n >= .region_samples)
        .density_region(df$.x, df$.y, .region_share, cut)
    if (is.null(region)) {
        message("No region around the reference samples, only points: ",
            if (n < .region_samples) paste0("a region needs ",
                .region_samples, " samples, and '", reference, "' has ", n)
            else "they do not differ on both axes", ".")
    }
    subjects <- if (!is.null(group)) unique(colData(x)[[group]][known])
    label <- paste0(count(n, "sample"),
        if (!is.null(group) && !anyNA(subjects)) paste(" of",
            count(length(subjects), "subject")),
        if (!is.null(region)) sprintf(", %g%% in the region",
            100 * .region_share))
    df$.label <- rep(label, n)
    # The fill of the region is see-through, so its points can be seen.
    list(geom_point(aes(x = .data$.x, y = .data$.y, fill = .data$.label),
            data = df, inherit.aes = FALSE, shape = 21, size = 0.8,
            stroke = 0, colour = "grey70"),
        if (!is.null(region)) geom_polygon(aes(x = .data$.x, y = .data$.y,
            subgroup = .data$.piece, fill = .data$.label),
            data = cbind(region, .label = label), inherit.aes = FALSE,
            alpha = 0.3, colour = "grey40", linewidth = 0.3),
        scale_fill_manual(values = "grey70", guide = .guide_names()),
        labs(fill = reference))
}

# Outline of the smallest region that holds at least share of the points
# (x, y) by a kernel estimate of their density: a table of .x, .y and the
# closed line .piece. With cut, it ends at the smallest and largest x and y.
# NULL if x or y is constant.
#
# Each point has its own kernel width (Abramson 1982): that of a first
# estimate times the root of its mean density over the density at the point.
# With one width for all, the region either covers the empty space beside a
# dense band or breaks into islands where points are sparse. The first
# estimate has half the width of the normal reference rule for two dimensions
# (Scott 1992), which suits one round cloud.
#' @importFrom grDevices contourLines
#' @importFrom stats IQR sd
.density_region <- function(x, y, share, cut = TRUE) {
    if (sd(x) == 0 || sd(y) == 0) {
        return(NULL)
    }
    width <- function(v) {
        s <- c(sd(v), IQR(v) / 1.34)
        rep(min(s[s > 0]) * length(v)^(-1 / 6) / 2, length(v))
    }
    # At least a hundredth of the range, so that the grid stays small.
    wide <- function(w, v) pmax(w, diff(range(v)) / 100)
    first <- .density_grid(x, y, wide(width(x), x), wide(width(y), y))
    at <- .interpolate(first, x, y)
    scale <- sqrt(exp(mean(log(at))) / at)
    d <- .density_grid(x, y, wide(width(x) * scale, x),
        wide(width(y) * scale, y))
    at <- .interpolate(d, x, y)
    enough <- ceiling(round(share * length(x), 6))
    # With zero at the edges, every contour is closed.
    d$z[c(1L, nrow(d$z)), ] <- 0
    d$z[, c(1L, ncol(d$z))] <- 0
    # The level is between the last point inside and the next one. The lines
    # of a contour are straight between those of the grid and can miss a
    # point by a hair; then the level goes down to the next point.
    steps <- at[at <= sort(at, decreasing = TRUE)[enough]]
    steps <- c(sort(unique(steps), decreasing = TRUE), 0)
    for (level in (steps[-1L] + steps[-length(steps)]) / 2) {
        pieces <- contourLines(d$x, d$y, d$z, levels = level)
        if (sum(.is_inside(x, y, pieces)) >= enough) {
            break
        }
    }
    ends <- function(v, of) if (cut) pmin(pmax(v, min(of)), max(of)) else v
    do.call(rbind, lapply(seq_along(pieces), function(i) data.frame(
        .x = ends(pieces[[i]]$x, x), .y = ends(pieces[[i]]$y, y),
        .piece = i)))
}

# Whether the points (x, y) are inside the closed lines of contourLines():
# a line to the right of such a point crosses them an odd number of times.
.is_inside <- function(x, y, pieces) {
    ends <- function(axis, drop) unlist(lapply(pieces, function(p)
        if (drop == "last") p[[axis]][-length(p[[axis]])] else
            p[[axis]][-1L]))
    x1 <- ends("x", "last")
    y1 <- ends("y", "last")
    x2 <- ends("x", "first")
    y2 <- ends("y", "first")
    vapply(seq_along(x), function(k) {
        i <- which((y1 > y[k]) != (y2 > y[k]))
        at <- x1[i] + (y[k] - y1[i]) / (y2[i] - y1[i]) * (x2[i] - x1[i])
        sum(at > x[k]) %% 2 == 1
    }, logical(1L))
}

# Density z of the points (x, y) on a grid of x and y that reaches beyond
# them, from Gaussian kernels with the widths wx and wy of each point. There
# are three steps of the grid in the narrowest kernel.
#' @importFrom stats dnorm median
.density_grid <- function(x, y, wx, wy) {
    grid <- function(v, w) {
        ends <- range(v) + c(-4, 4) * median(w)
        seq(ends[1L], ends[2L],
            length.out = max(101, ceiling(3 * diff(ends) / min(w))))
    }
    kernel <- function(g, v, w) {
        w <- rep(w, each = length(g))
        dnorm(outer(g, v, "-") / w) / w
    }
    gx <- grid(x, wx)
    gy <- grid(y, wy)
    list(x = gx, y = gy,
        z = tcrossprod(kernel(gx, x, wx), kernel(gy, y, wy)))
}

# Values of the density d of .density_grid() at the points (x, y), by
# bilinear interpolation.
.interpolate <- function(d, x, y) {
    i <- findInterval(x, d$x, all.inside = TRUE)
    j <- findInterval(y, d$y, all.inside = TRUE)
    u <- (x - d$x[i]) / (d$x[i + 1L] - d$x[i])
    v <- (y - d$y[j]) / (d$y[j + 1L] - d$y[j])
    z <- function(a, b) d$z[cbind(i + a, j + b)]
    (1 - v) * ((1 - u) * z(0L, 0L) + u * z(1L, 0L)) +
        v * ((1 - u) * z(0L, 1L) + u * z(1L, 1L))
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
# the legend, over the layers of background, if any. In aes(), a column named
# colour would hide an argument colour.
#' @importFrom ggplot2 ggplot aes .data geom_path geom_point labs arrow unit
#'   theme
#' @importFrom utils modifyList
.plot_path <- function(df, labels, arrows, colour.col, title,
        fade = FALSE, background = NULL, ...) {
    alpha <- if (fade) list(alpha = 0.3) else list()
    ggplot(df, aes(x = .data$.x, y = .data$.y,
            colour = if (!is.null(colour.col)) .data[[colour.col]])) +
        background +
        do.call(geom_path, c(list(aes(group = .data$.line),
            arrow = if (arrows) arrow(length = unit(0.2, "cm"))),
            modifyList(alpha, list(...)))) +
        do.call(geom_point, c(list(size = 1), alpha)) +
        .scale_by(df, colour.col, "colour") +
        labs(x = labels[1L], y = labels[2L], colour = title) +
        .theme_tempoPlot() +
        if (!is.null(background)) theme(legend.box = "vertical",
            legend.box.just = "left", legend.spacing.y = unit(0, "pt"))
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
