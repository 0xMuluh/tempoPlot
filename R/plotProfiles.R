#' Plot clusters of feature trajectories
#'
#' \code{plotProfiles()} draws one panel per cluster of features. Each
#' feature is a faint line of its mean value over the samples at each time,
#' and the mean of these lines in the cluster is a bold line. With
#' \code{highlight}, the features named are coloured over all others in grey,
#' in one panel per cluster or per subject.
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
#'   \code{colData(x)} that identifies subjects; it is checked for
#'   duplicated subject-time pairs, and gives the panels when
#'   \code{clust.col} is \code{NULL}. (Default: \code{NULL})
#'
#' @param assay.type \code{Character scalar}. Specifies the assay to plot.
#'   (Default: \code{"counts"})
#'
#' @param clust.col \code{Character scalar}. Specifies the column from
#'   \code{rowData(x)} with the cluster of each feature, as written by
#'   \code{mia::addCluster()}. Features without a cluster (\code{NA}) are
#'   left out. With \code{highlight}, \code{NULL} draws one panel per
#'   subject instead, with the values of its samples.
#'   (Default: \code{"cluster"})
#'
#' @param features \code{Character vector}. Features to plot. If
#'   \code{NULL}, plots the \code{top} features with the largest mean.
#'   (Default: \code{NULL})
#'
#' @param top \code{Integer scalar}. Number of features to plot when
#'   \code{features} is \code{NULL}. If \code{NULL}, plots all features.
#'   (Default: \code{NULL})
#'
#' @param scale \code{Logical scalar}. Should the mean trajectory of each
#'   feature be scaled to mean 0 and standard deviation 1, so that features
#'   of different abundance are compared by their shape?
#'   (Default: \code{TRUE})
#'
#' @param max.gap \code{Numeric scalar}. Breaks the lines where consecutive
#'   times are further apart than this, in \code{time.col} units. For
#'   visits, \code{NULL} breaks lines at visits without a sample; otherwise
#'   \code{NULL} never breaks lines. (Default: \code{NULL})
#'
#' @param events \code{data.frame}. Events or intervals to mark in every
#'   panel, one per row, with columns \code{start} and optionally
#'   \code{end} and \code{label}, in the units of \code{time.col} (visit
#'   levels for visits). Rows with an \code{end} are drawn as grey bands,
#'   the others as dashed vertical lines, with their label at the top.
#'   (Default: \code{NULL})
#'
#' @param highlight \code{Character vector}. Up to 12 features to colour, in
#'   the order of the legend. They are always drawn, also when they are not
#'   among \code{features} or the \code{top} ones; all other features are
#'   thin grey lines behind them. (Default: \code{NULL})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_line]{geom_line}} for the feature lines; with
#'   \code{highlight}, for the grey lines of the other features.
#'
#' @details
#' The value of a feature at a time is its mean over all samples at that
#' time, over subjects and groups alike; with irregular sampling, where
#' most times have a single sample, give the times as a factor of visits.
#' The clusters come from upstream, such as a clustering of the features
#' by \code{mia::addCluster()} on a scaled assay; they are drawn in the
#' order of the levels of \code{clust.col}, or sorted. The panel titles
#' give each cluster and its number of plotted features. Labelled
#' \code{events} set the y scale, for room above the lines; a y scale added
#' to the plot replaces it, so give that scale an \code{expand}.
#'
#' With \code{highlight} and \code{clust.col = NULL}, a line is the series of
#' one feature in one subject, and nothing is averaged. \code{scale = FALSE}
#' shows the values of the assay, such as relative abundances, and with them
#' which features took over; \code{scale = TRUE} scales each line in its own
#' panel, which shows shapes only. With clusters, the mean of each cluster
#' is a black line. A value without a neighbour to join is a point. The
#' legend gives the number of grey features drawn; lines at the same height,
#' such as those at zero, cover each other. The colours only point out the
#' features named: features chosen because they changed in the same data are
#' no evidence that they changed more than others.
#'
#' Coloured series over grey ones are used for mutations in evolving
#' bacterial populations: those of one clade per panel, all in the same
#' population, in Good et al. (2017, doi:10.1038/nature24287, Fig 3a), and
#' those that rose above a frequency of 95%, with one panel per mouse, in
#' Frazão et al. (2022, doi:10.1038/s41467-022-33412-8, Figs 2 and 3).
#'
#' The panels of clusters follow the trajectory clusters of Bodein et al. (2019,
#' doi:10.3389/fgene.2019.00963, Figs 6 and 7), where each line is the
#' scaled profile of a feature, and the clusters of taxa responding to a
#' diet in David et al. (2014, doi:10.1186/gb-2014-15-7-r89, Fig 3).
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Bodein A, et al. (2019). A generic multivariate framework for the
#' integration of microbiome longitudinal studies with other data types.
#' \emph{Frontiers in Genetics} 10:963.
#'
#' David LA, et al. (2014). Host lifestyle affects human microbiota on
#' daily timescales. \emph{Genome Biology} 15(7):R89.
#'
#' Frazão N, et al. (2022). Two modes of evolution shape bacterial strain
#' diversity in the mammalian gut for thousands of generations.
#' \emph{Nature Communications} 13:5604.
#'
#' Good BH, et al. (2017). The dynamics of molecular evolution over 60,000
#' generations. \emph{Nature} 551:45-50.
#'
#' @name plotProfiles
#'
#' @examples
#' # 16 species in three bioreactors, clustered by the shape of their
#' # profiles: hierarchical clustering of the abundances scaled per
#' # species, cut into four clusters
#' data("minimalgut", package = "miaTime")
#' tse <- mia::transformAssay(minimalgut, method = "relabundance")
#' z <- t(scale(t(SummarizedExperiment::assay(tse, "relabundance"))))
#' SummarizedExperiment::rowData(tse)$cluster <- factor(
#'     cutree(hclust(dist(z), method = "ward.D2"), k = 4))
#' plotProfiles(tse, time.col = "Time_hr_num", group = "StudyIdentifier",
#'     assay.type = "relabundance") +
#'     ggplot2::labs(x = "Time (h)", y = "Scaled mean relative abundance")
#'
#' # Unscaled relative abundances, with the batch phase and the addition
#' # of Blautia hydrogenotrophica at 152 h marked
#' events <- data.frame(start = c(0, 152), end = c(24, NA),
#'     label = c("batch", "Blautia added"))
#' plotProfiles(tse, time.col = "Time_hr_num", group = "StudyIdentifier",
#'     assay.type = "relabundance", scale = FALSE, events = events) +
#'     ggplot2::labs(x = "Time (h)", y = "Mean relative abundance")
#'
#' # Four species among all 16, in each bioreactor
#' rownames(tse) <- gsub("_", " ", rownames(tse))
#' plotProfiles(tse, time.col = "Time_hr_num", group = "StudyIdentifier",
#'     assay.type = "relabundance", clust.col = NULL, scale = FALSE,
#'     highlight = c("Bacteroides xylanisolvens", "Eubacterium siraeum",
#'         "Akkermansia muciniphila", "Blautia hydrogenotrophica")) +
#'     ggplot2::labs(x = "Time (h)", y = "Relative abundance",
#'         colour = "Species")
#'
#' # Two of them in the clusters of the first figure
#' plotProfiles(tse, time.col = "Time_hr_num", group = "StudyIdentifier",
#'     assay.type = "relabundance",
#'     highlight = c("Bacteroides xylanisolvens",
#'         "Blautia hydrogenotrophica")) +
#'     ggplot2::labs(x = "Time (h)", y = "Scaled mean relative abundance",
#'         colour = "Species")
NULL

#' @rdname plotProfiles
#' @importFrom SummarizedExperiment colData rowData
#' @importFrom stats aggregate ave na.pass
#' @importFrom ggplot2 facet_wrap vars
#' @importFrom methods setMethod
#' @export
setMethod("plotProfiles", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, group = NULL, assay.type = "counts",
            clust.col = "cluster", features = NULL, top = NULL,
            scale = TRUE, max.gap = NULL, events = NULL, highlight = NULL,
            ...) {
        # Without clusters, the panels are the subjects.
        clusters <- is.null(highlight) || !is.null(clust.col)
        if (clusters) {
            .check_clusters(x, clust.col, highlight)
        }
        .check_flag(scale)
        .check_highlight(x, highlight)
        if (clusters) {
            x <- x[!is.na(rowData(x)[[clust.col]]), ]
        }
        if (!is.null(highlight)) {
            features <- .highlight_features(x, highlight, assay.type,
                features, top)
        }
        df <- .feature_table(x, time.col, group, assay.type, features,
            top %||% Inf, level = if (clusters) "group" else "subject",
            hint = "fewer subjects")
        events <- .check_events(events, x, time.col)
        time <- colData(x)[[time.col]]

        if (clusters) {
            cluster <- rowData(x)[[clust.col]][
                match(df$.feature, rownames(x))]
            lv <- .levels_of(cluster)
            df$.cluster <- factor(as.character(cluster), lv)
            n <- lengths(lapply(split(df$.feature, df$.cluster), unique))
            levels(df$.cluster) <- paste0(lv, " (n = ", n, ")")
            df$.line <- df$.feature
        } else {
            df$.panel <- factor(df$.panel, if (is.null(group)) "" else
                .levels_of(colData(x)[[group]]))
            df$.line <- interaction(df$.feature, df$.panel, drop = TRUE)
        }
        if (scale) {
            df$.value <- ave(df$.value, df$.line, FUN = .zscore)
        }

        # Both tables have the same times, so the same gaps.
        visit <- is.factor(time)
        df <- .break_gaps(.order_time(df, ".time", ".line"), ".time",
            ".line", max.gap, visit)
        means <- NULL
        if (clusters) {
            means <- aggregate(.value ~ .cluster + .time, data = df,
                FUN = mean, na.action = na.pass)
            means <- .break_gaps(.order_time(means, ".time", ".cluster"),
                ".time", ".cluster", max.gap, visit)
            means$.time <- .time_restore(means$.time, time)
        }
        df$.time <- .time_restore(df$.time, time)
        ylab <- if (clusters) {
            paste(if (scale) "Scaled mean" else "Mean", assay.type)
        } else if (scale) {
            paste("Scaled", assay.type)
        } else {
            assay.type
        }
        lines <- if (is.null(highlight)) .profile_lines(df, means, ...) else
            .highlight_lines(df, means, unique(highlight), ...)
        panels <- if (clusters) facet_wrap(vars(.data$.cluster)) else
            if (!is.null(group)) facet_wrap(vars(.data$.panel))
        .plot_profiles(df, lines, panels, time.col, ylab, events,
            levels(time))
    }
)

# Error unless clust.col is a column of rowData(x). With highlight, the
# message names the way without clusters.
#' @importFrom SummarizedExperiment rowData
.check_clusters <- function(x, clust.col, highlight) {
    if (!is.null(highlight) && !(.is_one_name(clust.col) &&
            clust.col %in% names(rowData(x)))) {
        stop("'clust.col' must be one column name of rowData(x), or NULL ",
            "for one panel per subject.", call. = FALSE)
    }
    .require_column(x, clust.col, where = "rowData")
}

# Error unless highlight is NULL or names of rows of x, no more than there
# are colours.
.check_highlight <- function(x, highlight) {
    if (is.null(highlight)) {
        return(invisible())
    }
    if (!is.character(highlight) || length(highlight) == 0L) {
        stop("'highlight' must be NULL or row names of 'x'.", call. = FALSE)
    }
    unknown <- setdiff(highlight, rownames(x))
    if (length(unknown) > 0L) {
        stop("'highlight' must be row names of 'x'; not found: ",
            toString(unknown), ".", call. = FALSE)
    }
    n <- length(unique(highlight))
    most <- length(c(.okabe_ito, .more_colours))
    if (n > most) {
        stop("'highlight' has ", n, " features, but there are only ", most,
            " colours for them.", call. = FALSE)
    }
}

# The features to draw: those of features or the top ones, and all of
# highlight. x has no features without a cluster.
#' @importFrom SummarizedExperiment assay
.highlight_features <- function(x, highlight, assay.type, features, top) {
    lost <- setdiff(highlight, rownames(x))
    if (length(lost) > 0L) {
        stop("'highlight' has features without a cluster: ",
            toString(lost), ".", call. = FALSE)
    }
    .check_assay_name(x, assay.type)
    union(.select_features(assay(x, assay.type), features, top %||% Inf),
        highlight)
}

# v minus its mean, divided by its standard deviation; a constant v
# becomes 0.
#' @importFrom stats sd
.zscore <- function(v) {
    s <- sd(v, na.rm = TRUE)
    (v - mean(v, na.rm = TRUE)) / if (isTRUE(s > 0)) s else 1
}

# Feature lines in grey under the bold mean of each cluster.
#' @importFrom utils modifyList
#' @importFrom ggplot2 aes .data geom_line
.profile_lines <- function(df, means, ...) {
    list(do.call(geom_line, c(list(aes(group = interaction(.data$.feature,
        .data$.segment))), modifyList(list(colour = "grey50", alpha = 0.5),
            list(...)))),
        geom_line(aes(group = .data$.segment), data = means,
            colour = .okabe_ito[[1L]], linewidth = 1.2))
}

# Lines of the features of highlight, each in its colour, over the mean of
# each cluster, if any, over thin grey lines of all other features.
#' @importFrom utils modifyList
#' @importFrom ggplot2 aes .data geom_line geom_point labs
#' @importFrom stats setNames
.highlight_lines <- function(df, means, highlight, ...) {
    n <- length(setdiff(unique(as.character(df$.feature)), highlight))
    rest <- paste0("other features (n = ", n, ")")
    middle <- "cluster mean"
    named <- as.character(df$.feature) %in% highlight
    keys <- c(highlight, if (n > 0L) rest, if (!is.null(means)) middle)
    df$.key <- factor(ifelse(named, as.character(df$.feature), rest), keys)
    line <- aes(group = interaction(.data$.line, .data$.segment),
        colour = .data$.key)
    lone <- .lone_values(df)
    points <- function(keep, size) if (any(keep)) geom_point(
        aes(colour = .data$.key), data = df[keep, , drop = FALSE],
        size = size, show.legend = FALSE)
    list(if (n > 0L) do.call(geom_line, c(list(line,
            data = df[!named, , drop = FALSE]),
            modifyList(list(linewidth = 0.3, alpha = 0.7), list(...)))),
        points(lone & !named, 0.4),
        if (!is.null(means)) geom_line(aes(group = .data$.segment,
            colour = .data$.key), linewidth = 0.8,
            data = cbind(means, .key = factor(middle, keys))),
        geom_line(line, data = df[named, , drop = FALSE], linewidth = 0.5),
        points(lone & named, 1),
        .scale_categorical("colour", limits = keys,
            grey = setNames(c("grey65", "black"), c(rest, middle))),
        labs(colour = "feature"))
}

# Values that no line reaches: those whose neighbours in the same line and
# segment are missing. df is sorted by line and time.
.lone_values <- function(df) {
    n <- nrow(df)
    known <- !is.na(df$.value)
    joined <- known[-1L] & known[-n] & df$.line[-1L] == df$.line[-n] &
        df$.segment[-1L] == df$.segment[-n]
    known & !c(FALSE, joined) & !c(joined, FALSE)
}

#' @importFrom ggplot2 ggplot aes .data labs scale_x_continuous
.plot_profiles <- function(df, lines, panels, time.col, ylab, events,
        levels) {
    ggplot(df, aes(x = .data$.time, y = .data$.value)) +
        .events_layer(events, "bands", text = TRUE, x = df$.time) +
        lines +
        list(.events_layer(events, "markers", text = TRUE, x = df$.time),
            .label_room(events),
            panels,
            if (!is.null(levels)) scale_x_continuous(
                breaks = seq_along(levels), labels = levels),
            labs(x = time.col, y = ylab),
            .theme_tempoPlot())
}
