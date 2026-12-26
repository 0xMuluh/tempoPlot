#' Plot features over time as tiles
#'
#' \code{plotTiles()} draws a features by time heatmap of an assay, one
#' panel per subject or per group of subjects.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object, or a \code{data.frame} of results with one row per feature
#'   and time point, such as differential abundance at each visit.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)}, or of a \code{data.frame} \code{x}, that contains
#'   times: numeric, \code{Date}, \code{POSIXct} or a factor of visits.
#'   Time differences, as in \code{max.gap}, are in days for \code{Date}
#'   and hours for \code{POSIXct} times.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)}, or of a \code{data.frame} \code{x}, that identifies
#'   subjects. If \code{NULL}, all samples, or all rows, form one series.
#'   (Default: \code{NULL})
#'
#' @param assay.type \code{Character scalar}. Specifies the assay to plot.
#'   (Default: \code{"counts"})
#'
#' @param features \code{Character vector}. Features to plot. If
#'   \code{NULL}, plots the \code{top} features with the largest mean, or
#'   for a \code{data.frame} the largest mean absolute effect or, for a
#'   categorical effect, the most cells with a value.
#'   (Default: \code{NULL})
#'
#' @param top \code{Integer scalar}. Number of features to plot when
#'   \code{features} is \code{NULL}. (Default: \code{20})
#'
#' @param value \code{Character scalar}. Plots the assay values
#'   (\code{"raw"}), their change from the first sample of each subject
#'   (\code{"change"}), or presence, a value above \code{detection}
#'   (\code{"occupancy"}). Effects from a results table are drawn by the
#'   \code{data.frame} method. (Default: \code{"raw"})
#'
#' @param detection \code{Numeric scalar}. With \code{value =
#'   "occupancy"}, a feature is present in a sample when its value is above
#'   this. (Default: \code{0})
#'
#' @param effect \code{Character scalar}. For a \code{data.frame}, the
#'   column of effects: numbers, such as log fold changes at each time
#'   point, or categories (character, factor or logical), such as the
#'   strain or origin of a feature in each sample.
#'
#' @param p.col \code{Character scalar}. For a \code{data.frame}, the
#'   numeric column of p-values or adjusted p-values; cells below
#'   \code{threshold} are marked with a dot. (Default: \code{NULL})
#'
#' @param threshold \code{Numeric scalar}. Significance level for
#'   \code{p.col}. (Default: \code{0.05})
#'
#' @param feature.col \code{Character scalar}. For a \code{data.frame}, the
#'   column of feature names. (Default: \code{"feature"})
#'
#' @param order.by \code{Character scalar}. Orders features by their mean
#'   plotted value, largest at the top (\code{"mean"}), or by hierarchical
#'   clustering of their profiles (\code{"cluster"}), with the branches of
#'   larger means towards the top. For a categorical
#'   effect, \code{"mean"} puts the features with the most cells with a
#'   value at the top, and clustering counts the cells where two features
#'   differ. \code{"peak"} puts the features that peak first at the top: they
#'   are sorted by the time of their largest plotted value in the first
#'   panel, and all panels keep this order. It needs numeric values.
#'   (Default: \code{"mean"})
#'
#' @param level \code{Character scalar}. Draws one panel per subject
#'   (\code{"subject"}) or averages the subjects of each \code{group.by}
#'   group at each time (\code{"group"}); occupancy then becomes the share
#'   of subjects with the feature. (Default: \code{"subject"})
#'
#' @param group.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that groups subjects when \code{level = "group"}. If
#'   \code{NULL}, all subjects form one group. Not used, with a warning, when
#'   \code{level = "subject"}. (Default: \code{NULL})
#'
#' @param max.gap \code{Numeric scalar}. Leaves blank the gaps between
#'   consecutive times that are further apart than this, in \code{time.col}
#'   units: a tile reaches at most \code{max.gap / 2} from its time.
#'   \code{NULL} never leaves gaps. (Default: \code{NULL})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_tile]{geom_tile}}.
#'
#' @details
#' Each sample covers the time from halfway to its previous sample to
#' halfway to its next one, so the time axis keeps the spacing of the
#' sampling times. Visits are evenly spaced. Missing values are drawn
#' grey, times without a sample blank.
#'
#' With \code{value = "raw"}, values without negative numbers are coloured on
#' a square-root scale, so that rare features can be told from absent ones.
#' Values on both sides of zero, such as standardised or clr values, are
#' blue below zero, light grey at zero and red above it, equally strong at
#' the same distance from zero. The strongest colour is that of the value
#' furthest from zero in all panels, so a single extreme value makes the
#' others pale. Add \code{ggplot2::scale_fill_viridis_c()} for a linear scale
#' without a middle, for example for logarithms, whose zero has no special
#' meaning.
#'
#' With \code{value = "occupancy"}, a sample with more reads shows more of the
#' rare features. Compare presence between samples of similar sequencing
#' depth, for example after \code{mia::rarefyAssay()}.
#'
#' With \code{order.by = "peak"}, a feature that reaches its largest value at
#' several times counts at the first of them. Features that peak at the same
#' time are sorted by their mean plotted value, larger ones higher. Features
#' whose values in the first panel are all equal or missing have no peak and
#' come last.
#'
#' With one panel per subject, also for a \code{data.frame}, the first panel
#' is the first subject in alphabetical order, even if \code{group} is a
#' factor. To choose the panel that sets the order, use \code{level =
#' "group"} with a factor \code{group.by}: its first level is the first
#' panel, and the values are the means of the groups.
#'
#' Sorting by peak gives a diagonal even from noise, because every feature is
#' largest at some time. The panel that sets the order is therefore no
#' evidence that features follow each other; only the other panels can show
#' whether the order holds. To compare the timing of rare and common
#' features, plot an assay in which each feature is standardised, as in the
#' last example. All features then have a mean of zero, so give
#' \code{features}, such as the most abundant ones: \code{top} cannot choose
#' them, and features that peak at the same time are in no meaningful order.
#'
#' Say how the values were standardised. Within each subject, zero is the
#' mean of the feature in that subject: the panels show when a feature is
#' high for that subject, but not in which subject it is more abundant. Over
#' all samples together, zero is the mean of all subjects, and a subject
#' with a high level can be above zero at all times.
#'
#' A categorical effect draws maps such as the strain of each species in
#' the samples of mother-infant pairs (Ferretti et al. 2018, Fig. 4A,
#' \doi{10.1016/j.chom.2018.06.005}).
#'
#' @return
#' A \code{ggplot} object.
#'
#' @name plotTiles
#'
#' @examples
#' # 16 species in three bioreactors
#' data("minimalgut", package = "miaTime")
#' tse <- mia::transformAssay(minimalgut, method = "relabundance")
#' plotTiles(tse, time.col = "Time.hr", group = "StudyIdentifier",
#'     assay.type = "relabundance") +
#'     ggplot2::labs(x = "Time (h)", fill = "Relative abundance")
#'
#' # Change from the start, clustered, averaged over the bioreactors
#' plotTiles(tse, time.col = "Time.hr", group = "StudyIdentifier",
#'     assay.type = "relabundance", value = "change",
#'     order.by = "cluster", level = "group") +
#'     ggplot2::labs(x = "Time (h)", fill = "Change in relative abundance")
#'
#' # Clr difference between men and women at each visit, with Wilcoxon
#' # q-values below 0.05 marked
#' data("hitchip1006", package = "miaTime")
#' tse <- hitchip1006[, !is.na(hitchip1006$sex)]
#' tse$visit <- ave(tse$time, tse$subject, FUN = rank)
#' tse <- mia::transformAssay(tse, method = "clr", pseudocount = 1)
#' mat <- SummarizedExperiment::assay(tse, "clr")
#' res <- do.call(rbind, lapply(1:3, function(v) {
#'     m <- mat[, tse$visit == v]
#'     male <- tse$sex[tse$visit == v] == "male"
#'     data.frame(feature = rownames(m), visit = v,
#'         difference = rowMeans(m[, male]) - rowMeans(m[, !male]),
#'         p = apply(m, 1, function(f) wilcox.test(f[male],
#'             f[!male])$p.value))
#' }))
#' res$q <- p.adjust(res$p, method = "fdr")
#' plotTiles(res, time.col = "visit", effect = "difference", p.col = "q",
#'     top = 15) +
#'     ggplot2::labs(x = "Visit", fill = "Men - women (clr)")
#'
#' # Rate of change of each species in each bioreactor, from miaTime
#' tse <- mia::transformAssay(minimalgut, method = "relabundance")
#' change <- miaTime::getShortTermChange(tse, assay.type = "relabundance",
#'     time.col = "Time.hr", group = "StudyIdentifier")
#' plotTiles(as.data.frame(change), time.col = "Time.hr",
#'     effect = "rate_of_change", feature.col = "FeatureID",
#'     group = "StudyIdentifier", top = 8) +
#'     ggplot2::labs(x = "Time (h)", fill = "Rate of change")
#'
#' # Origin of the strain of each species in two infants (illustrative
#' # values, not data)
#' strains <- data.frame(infant = rep(c("A", "B"), each = 12),
#'     species = rep(rep(c("B. longum", "B. bifidum", "E. coli"),
#'         each = 4), 2),
#'     day = factor(rep(c(1, 3, 7, 30), 6)),
#'     origin = c("mother", "mother", "mother", "mother",
#'         NA, "mother", "mother", "other",
#'         "other", "other", "other", NA,
#'         "other", "mother", "mother", "mother",
#'         NA, NA, "other", "other",
#'         "mother", "mother", "other", "other"))
#' plotTiles(strains, time.col = "day", effect = "origin",
#'     feature.col = "species", group = "infant") +
#'     ggplot2::labs(x = "Day", fill = "Origin of the strain")
#'
#' # The ten most abundant species in the order of their peaks in the first
#' # bioreactor, every second day after the first day. Do the other two
#' # bioreactors keep the order? Each species is standardised within each
#' # bioreactor: 0 is its mean there, and 1 is one standard deviation above.
#' tse <- mia::transformAssay(minimalgut, method = "relabundance")
#' tse$day <- tse$Time.hr / 24
#' tse <- tse[, tse$day %in% seq(1, 19, by = 2)]
#' mat <- SummarizedExperiment::assay(tse, "relabundance")
#' SummarizedExperiment::assay(tse, "z") <- t(apply(mat, 1, function(v)
#'     ave(v, tse$StudyIdentifier, FUN = scale)))
#' plotTiles(tse, time.col = "day", group = "StudyIdentifier",
#'     assay.type = "z", order.by = "peak",
#'     features = mia::getTop(tse, top = 10, assay.type = "relabundance")) +
#'     ggplot2::labs(x = "Time (days)",
#'         fill = "Abundance, standardised within each bioreactor")
NULL

#' @rdname plotTiles
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotTiles", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, group = NULL, assay.type = "counts",
            features = NULL, top = 20,
            value = c("raw", "change", "occupancy"), detection = 0,
            order.by = c("mean", "cluster", "peak"),
            level = c("subject", "group"), group.by = NULL, max.gap = NULL,
            ...) {
        value <- match.arg(value)
        order.by <- match.arg(order.by)
        level <- match.arg(level)
        df <- .feature_table(x, time.col, group, assay.type, features, top,
            value, level, group.by, detection)
        if (level == "subject" && !is.null(group.by)) {
            warning("'group.by' is used only with level = \"group\".",
                call. = FALSE)
        }
        time <- colData(x)[[time.col]]
        df$.feature <- factor(df$.feature,
            levels = .order_features(df, order.by))
        df <- .add_tile_edges(df, time, max.gap)
        panel.col <- if (level == "subject") group else group.by
        .plot_tiles(df, time.col, assay.type, value, level, panel.col,
            levels(time), ...)
    }
)

#' @rdname plotTiles
#' @importFrom methods setMethod
#' @export
setMethod("plotTiles", signature = c(x = "data.frame"),
    function(x, time.col, effect, p.col = NULL, threshold = 0.05,
            features = NULL, top = 20, order.by = c("mean", "cluster", "peak"),
            feature.col = "feature", group = NULL, max.gap = NULL, ...) {
        order.by <- match.arg(order.by)
        .check_effects(x, time.col, effect, p.col, threshold, feature.col,
            group)
        time <- x[[time.col]]
        if (is.factor(time)) {
            time <- droplevels(time)
        }
        # Features with the largest mean absolute effect, or with the most
        # cells with a category.
        v <- x[[effect]]
        size <- if (is.numeric(v)) {
            tapply(abs(v), x[[feature.col]], mean, na.rm = TRUE)
        } else {
            tapply(!is.na(v), x[[feature.col]], sum)
        }
        mat <- matrix(size, dimnames = list(names(size), NULL))
        features <- .select_features(mat, features, top)
        df <- data.frame(.feature = as.character(x[[feature.col]]),
            .panel = if (is.null(group)) "" else as.character(x[[group]]),
            .time = .time_numeric(time),
            .value = v)
        if (!is.null(p.col)) {
            df$.significant <- !is.na(x[[p.col]]) & x[[p.col]] < threshold
        }
        df <- df[df$.feature %in% features, , drop = FALSE]
        if (anyDuplicated(df[c(".panel", ".feature", ".time")])) {
            stop("'x' must have one row per feature and time point",
                if (!is.null(group)) " of each subject", ".", call. = FALSE)
        }
        df$.feature <- factor(df$.feature,
            levels = .order_features(df, order.by))
        df <- .add_tile_edges(df, time, max.gap)
        value <- if (is.numeric(v)) "effect" else "category"
        p <- .plot_tiles(df, time.col, effect, value, "subject", group,
            levels(time), ...)
        if (!is.null(p.col)) {
            p <- p + geom_point(aes(x = .data$.mid, y = .data$.feature),
                data = df[df$.significant, , drop = FALSE], size = 1,
                inherit.aes = FALSE) +
                labs(caption = paste("Dots:", p.col, "<", threshold))
        }
        p
    }
)

# Check the columns, times and threshold of a results table x for
# plotTiles().
.check_effects <- function(x, time.col, effect, p.col, threshold,
        feature.col, group = NULL) {
    .check_table_columns(x, time.col = time.col, effect = effect,
        feature.col = feature.col, null = FALSE)
    .check_table_columns(x, p.col = p.col, group = group)
    v <- x[[effect]]
    if (!(is.numeric(v) || is.character(v) || is.factor(v) ||
            is.logical(v))) {
        stop("'effect' must be a numeric, character, factor or logical ",
            "column.", call. = FALSE)
    }
    if (!is.null(p.col) && !is.numeric(x[[p.col]])) {
        stop("'p.col' must be a numeric column.", call. = FALSE)
    }
    .check_number(threshold, 0, 1, open = TRUE)
    .time_type(x[[time.col]])
}

# Feature levels, bottom to top: by mean value (largest on top) or by the
# order of a hierarchical clustering of the feature profiles, whose branches
# are turned so that larger means come later. Categories count instead:
# cells with a value, or as one indicator column per cell and category, so
# that the distance grows with the cells that differ. By "peak", the first
# to peak is on top, then the larger mean; features without a peak are at
# the bottom.
#' @importFrom stats as.dendrogram dist hclust order.dendrogram reorder
.order_features <- function(df, order.by) {
    num <- is.numeric(df$.value)
    m <- if (num) tapply(df$.value, df$.feature, mean, na.rm = TRUE) else
        tapply(!is.na(df$.value), df$.feature, sum)
    if (order.by == "mean") {
        return(names(sort(m, na.last = FALSE)))
    }
    if (order.by == "peak") {
        if (!num) {
            stop("order.by = \"peak\" needs a numeric 'effect'.",
                call. = FALSE)
        }
        peak <- .peak_times(df)[names(m)]
        return(names(m)[order(-peak, m, na.last = FALSE)])
    }
    key <- paste(df$.panel, df$.time)
    wide <- if (num) tapply(df$.value, list(df$.feature, key), mean) else
        unclass(table(df$.feature, paste(key, df$.value)))
    wide[is.na(wide)] <- 0
    if (nrow(wide) < 2L) {
        return(rownames(wide))
    }
    # A feature without values is a row of zeros.
    weight <- as.numeric(m[rownames(wide)])
    weight[is.na(weight)] <- 0
    tree <- reorder(as.dendrogram(hclust(dist(wide))), weight, mean)
    rownames(wide)[order.dendrogram(tree)]
}

# Time of the largest value of each feature in the first panel, the first
# such time in a tie; NA for features with equal or missing values there.
.peak_times <- function(df) {
    first <- df$.panel %in% .levels_of(df$.panel)[1L] & !is.na(df$.value)
    df <- df[first, , drop = FALSE]
    df <- df[order(df$.time), , drop = FALSE]
    vapply(split(df, as.character(df$.feature)), function(d) {
        if (min(d$.value) == max(d$.value)) NA_real_ else
            as.numeric(d$.time[which.max(d$.value)])
    }, numeric(1))
}

# Tile centre and width of each time within each panel, for the times of
# time.col. A tile reaches at most max.gap / 2 from its time, so longer
# gaps stay blank. Centres are returned in the class of time.
.add_tile_edges <- function(df, time, max.gap = NULL) {
    .check_number(max.gap, 0, open = TRUE, null = TRUE)
    half <- (max.gap %||% Inf) / 2
    edges <- lapply(split(df$.time, df$.panel), function(t) {
        t <- sort(unique(t))
        e <- .tile_edges(t, is.factor(time))
        data.frame(.time = t, .lower = pmax(e$lower, t - half),
            .upper = pmin(e$upper, t + half))
    })
    edges <- do.call(rbind, Map(cbind, .panel = names(edges), edges))
    df <- merge(df, edges, by = c(".panel", ".time"), sort = FALSE)
    df$.mid <- (df$.lower + df$.upper) / 2
    df$.width <- df$.upper - df$.lower
    df$.mid <- .time_restore(df$.mid, time)
    df
}

# Fill scale of assay values v: square root for abundances, a few of which
# are much larger than the others, centred on zero for values on both sides
# of it, else linear.
.scale_raw <- function(v) {
    if (any(v < 0, na.rm = TRUE)) {
        return(if (any(v > 0, na.rm = TRUE)) .scale_diverging("fill") else
            .scale_sequential("fill"))
    }
    .scale_sequential("fill", transform = "sqrt", breaks = function(limits)
        pretty(sqrt(limits), 4)^2)
}

#' @importFrom ggplot2 ggplot aes .data geom_tile geom_point labs facet_wrap
#'   vars scale_x_continuous
.plot_tiles <- function(df, time.col, assay.type, value, level, panel.col,
        levels, ...) {
    lab <- switch(value, change = paste(assay.type, "change"),
        occupancy = if (level == "group") "occupancy" else "present",
        assay.type)
    p <- ggplot(df, aes(x = .data$.mid, y = .data$.feature)) +
        geom_tile(aes(width = .data$.width, fill = .data$.value), ...) +
        switch(value, raw = .scale_raw(df$.value),
            occupancy = .scale_sequential("fill", limits = c(0, 1)),
            category = .scale_categorical("fill"),
            .scale_diverging("fill")) +
        labs(x = time.col, y = NULL, fill = lab) +
        .theme_tempoPlot()
    if (!is.null(levels)) {
        p <- p + scale_x_continuous(breaks = seq_along(levels),
            labels = levels)
    }
    if (!is.null(panel.col)) {
        p <- p + facet_wrap(vars(.data$.panel))
    }
    p
}
