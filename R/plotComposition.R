#' Plot composition over time
#'
#' \code{plotComposition()} stacks the relative abundances of the most
#' abundant features over time, for each subject or averaged over groups of
#' subjects.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects. Each subject gets its own
#'   panel. (Default: \code{NULL})
#'
#' @param assay.type \code{Character scalar}. Specifies the assay of
#'   abundances. To plot taxonomic ranks, agglomerate \code{x} first with
#'   \code{\link[mia:agglomerate-methods]{mia::agglomerateByRank()}}.
#'   (Default: \code{"counts"})
#'
#' @param features \code{Character vector}. Features to plot. If
#'   \code{NULL}, plots the \code{top} features with the largest mean
#'   plotted value: proportion, or assay value with
#'   \code{as.relative = FALSE}. The rest, and a feature already named
#'   "Other", are summed into "Other". (Default: \code{NULL})
#'
#' @param top \code{Integer scalar}. Number of features to plot when
#'   \code{features} is \code{NULL}. (Default: \code{5})
#'
#' @param as.relative \code{Logical scalar}. Turns the assay into
#'   proportions of each sample (\code{TRUE}) or stacks its values as they
#'   are (\code{FALSE}), for absolute abundances such as relative
#'   abundances times a qPCR or flow cytometry load. (Default: \code{TRUE})
#'
#' @param layout \code{Character scalar}. Draws stacked bars (\code{"bar"}),
#'   stacked areas (\code{"area"}) or areas stacked around zero
#'   (\code{"stream"}), which shows changes of the total with
#'   \code{as.relative = FALSE}. (Default: \code{"bar"})
#'
#' @param level \code{Character scalar}. Plots each subject
#'   (\code{"subject"}) or the mean composition of each \code{group.by}
#'   group at each time (\code{"group"}). (Default: \code{"subject"})
#'
#' @param group.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that groups subjects when \code{level = "group"}; it
#'   is not used, with a warning, when \code{level = "subject"}. If
#'   \code{NULL}, all subjects form one group. (Default: \code{NULL})
#'
#' @param max.gap \code{Numeric scalar}. Breaks areas and streams where
#'   consecutive times of a panel are further apart than this, in
#'   \code{time.col} units, and leaves such gaps blank between bars. For
#'   visits, \code{NULL} breaks them at visits without a sample; otherwise
#'   \code{NULL} never breaks them. A time between two breaks draws no
#'   area; bars show it. (Default: \code{NULL})
#'
#' @param parent.col \code{Character scalar}. Specifies the column from
#'   \code{rowData(x)} that contains the parent of each feature, such as
#'   the phylum of a genus. Each parent has its own hue and its features
#'   are shades of it, stacked next to each other. If \code{NULL}, each
#'   feature has its own hue. (Default: \code{NULL})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_bar]{geom_col}} or
#'   \code{\link[ggplot2:geom_ribbon]{geom_ribbon}}.
#'
#' @details
#' At numeric, \code{Date} and \code{POSIXct} times, a bar reaches halfway
#' to the neighbouring samples of its panel, at most \code{max.gap / 2}
#' from its own time, so its width shows the spacing of the samples. With
#' \code{width}, passed to \code{geom_col()}, all bars have that width and
#' are centred on their times.
#'
#' Samples whose total is \code{NA}, or zero with
#' \code{as.relative = TRUE}, have no composition and are left out with a
#' message.
#'
#' With \code{parent.col}, the parents are stacked, and listed in the
#' legend, in the order of their first feature in the selection, so the
#' parent of the most abundant feature is on top. Features without a parent
#' form the group "unknown", below the others. Within a parent, the
#' features keep the order of the selection, from dark to light.
#'
#' "Other" is grey and holds the remaining features of all parents, so the
#' height of a hue is the sum of the features drawn, not the total of the
#' parent. For totals, agglomerate \code{x} to the parents. The colours
#' follow the order and number of the features drawn, so a feature can have
#' another colour in another plot. One hue per phylum with shades for its
#' genera follows Dahl et al. (2022), with other colours.
#'
#' At most five parents of five features each are drawn, because more shades
#' cannot be told apart; "unknown" counts as one of the five. Beyond that, an
#' error asks for fewer features. Readers with red-green colour blindness can
#' tell the first three hues apart (blue, gold and magenta), but to them the
#' fourth (green) can look like the gold or the magenta, and the fifth
#' (violet) like the blue or the magenta. With blue-yellow colour blindness,
#' which is rare, gold and magenta can already look alike. The parents are
#' then told only by their order, which is that of the legend.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Dahl EM, et al. (2022). microshades: an R package for improving color
#' accessibility and organization of microbiome data. \emph{Microbiology
#' Resource Announcements} 11(11):e00795-22. doi:10.1128/mra.00795-22
#'
#' @name plotComposition
#'
#' @examples
#' # A defined community of 16 species in three replicate bioreactors
#' data("minimalgut", package = "miaTime")
#' tse <- minimalgut
#' plotComposition(tse, time.col = "Time_hr_num",
#'     group = "StudyIdentifier", top = 8, layout = "area") +
#'     ggplot2::labs(x = "Time (h)", fill = "Species")
#'
#' # The same species in the colours of their phyla
#' plotComposition(tse, time.col = "Time_hr_num",
#'     group = "StudyIdentifier", top = 8, layout = "area",
#'     parent.col = "Phylum") +
#'     ggplot2::labs(x = "Time (h)", fill = "Species by phylum")
#'
#' # Biomass of each species, relative abundance times optical density,
#' # as a stream
#' tse <- tse[, !is.na(tse$OpticalDensity)]
#' tse <- mia::transformAssay(tse, method = "relabundance")
#' SummarizedExperiment::assay(tse, "biomass") <-
#'     t(t(SummarizedExperiment::assay(tse, "relabundance")) *
#'     tse$OpticalDensity)
#' plotComposition(tse, time.col = "Time_hr_num",
#'     group = "StudyIdentifier", assay.type = "biomass", top = 8,
#'     as.relative = FALSE, layout = "stream") +
#'     ggplot2::labs(x = "Time (h)", y = "Biomass", fill = "Species")
#'
#' # Phyla of five subjects over their visits
#' data("hitchip1006", package = "miaTime")
#' tse <- hitchip1006
#' # Some profiles are stored twice; keep the first copy
#' tse <- tse[, !duplicated(t(SummarizedExperiment::assay(tse, "counts")))]
#' tse <- tse[, tse$subject %in% names(which(table(tse$subject) == 5))]
#' tse$visit <- factor(ave(tse$time, tse$subject, FUN = rank))
#' tse <- mia::agglomerateByRank(tse, rank = "Phylum")
#' plotComposition(tse, time.col = "visit", group = "subject") +
#'     ggplot2::labs(x = "Visit", fill = "Phylum")
#'
#' # Mean phylum composition by sex at each visit
#' plotComposition(tse, time.col = "visit", group = "subject",
#'     level = "group", group.by = "sex") +
#'     ggplot2::labs(x = "Visit", fill = "Phylum")
#'
#' # Bars at the sampling times: with max.gap = 1, each bar covers its own
#' # day, and days without a sample stay blank
#' data("temporalMicrobiome20", package = "miaTime")
#' tse <- temporalMicrobiome20
#' tse <- tse[, tse$person_id %in% c("800", "820")]
#' plotComposition(tse, time.col = "day", group = "person_id",
#'     max.gap = 1) +
#'     ggplot2::labs(x = "Day", fill = "Genus")
NULL

#' @rdname plotComposition
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotComposition", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, group = NULL, assay.type = "counts",
            features = NULL, top = 5, as.relative = TRUE,
            layout = c("bar", "area", "stream"),
            level = c("subject", "group"), group.by = NULL, max.gap = NULL,
            parent.col = NULL, ...) {
        layout <- match.arg(layout)
        level <- match.arg(level)
        .check_longitudinal(x, time.col, group)
        .check_column(x, group.by)
        .check_column(x, parent.col, where = "rowData")
        .check_flag(as.relative)
        .check_composition_level(level, group.by)
        x <- .drop_without_total(x, assay.type, as.relative)
        mat <- .get_assay(x, assay.type)
        if (as.relative) {
            mat <- prop.table(mat, 2L)
        }
        mat <- .sum_other(mat, features, top)
        parents <- NULL
        if (!is.null(parent.col)) {
            parents <- .feature_parents(x, rownames(mat), parent.col)
            mat <- mat[c(names(parents),
                intersect("Other", rownames(mat))), , drop = FALSE]
        }

        cols <- unique(c(time.col, group, group.by))
        cd <- as.data.frame(colData(x)[, cols, drop = FALSE],
            optional = TRUE)
        df <- cd[rep(seq_len(ncol(x)), each = nrow(mat)), , drop = FALSE]
        df$.feature <- factor(rownames(mat), levels = rownames(mat))
        df$.value <- as.vector(mat)
        panel <- group
        if (level == "group") {
            df <- .mean_composition(df, x, time.col, group, group.by)
            panel <- group.by
        }
        if (layout != "bar") {
            df <- .stack_composition(df, time.col, panel, layout, max.gap)
        }
        ylab <- if (as.relative) "Relative abundance" else assay.type
        scale <- if (is.null(parents)) {
            .scale_categorical("fill", grey = .state_greys()["Other"])
        } else {
            .scale_parents(parents, parent.col, "Other" %in% rownames(mat))
        }
        .plot_composition(df, time.col, panel, layout, max.gap, ylab,
            scale = scale, ...)
    }
)

# Warn when group.by is given for single subjects, where it does nothing.
.check_composition_level <- function(level, group.by) {
    if (level == "subject" && !is.null(group.by)) {
        warning("'group.by' is not used with level = \"subject\"; use ",
            "level = \"group\" to draw the mean of each group.",
            call. = FALSE)
    }
}

# x without the samples that have no composition: those with a total of NA
# or, for proportions, of zero. A total of zero is a value of an absolute
# abundance.
.drop_without_total <- function(x, assay.type, as.relative) {
    mat <- .get_assay(x, assay.type)
    .check_row_names(character(), rownames(mat))
    .check_nonnegative(mat, "plotComposition()")
    x <- .drop_empty_samples(if (as.relative) mat else mat * 0 + 1, x)
    if (ncol(x) == 0L) {
        stop("No sample has a known total", if (as.relative) " above zero",
            ".", call. = FALSE)
    }
    x
}

# Mean .value of each feature over the samples of each group.by group at
# each time. df has one row per sample of x and feature. Samples without a
# group are left out.
#' @importFrom SummarizedExperiment colData
#' @importFrom stats aggregate
.mean_composition <- function(df, x, time.col, group, group.by) {
    by <- rep("", ncol(x))
    if (!is.null(group.by)) {
        by <- .group_factor(x, group.by)
        df[[group.by]] <- rep(by, each = nrow(df) / ncol(x))
    }
    if (!is.null(group)) {
        known <- !is.na(by)
        .single_sample_means(colData(x)[[time.col]][known], by[known])
    }
    aggregate(df[".value"], df[c(time.col, group.by, ".feature")], mean)
}

# Rows of the selected features, in selection order, and a last row
# "Other" with the sum of the rest. A row already named "Other" is never
# selected and is summed with the rest.
.sum_other <- function(mat, features, top) {
    keep <- .select_features(mat[rownames(mat) != "Other", , drop = FALSE],
        features, top)
    lab <- rownames(mat)
    lab[!lab %in% keep] <- "Other"
    rowsum(mat, factor(lab, levels = c(keep, "Other")))
}

# Parent of each of features, except "Other", in the column parent.col of
# rowData(x): a factor named by feature, sorted by parent. Parents are in the
# order of their first feature, those of NA or "" are "unknown", the last.
#' @importFrom SummarizedExperiment rowData
#' @importFrom stats setNames
.feature_parents <- function(x, features, parent.col) {
    features <- setdiff(features, "Other")
    parent <- as.character(rowData(x)[[parent.col]])[
        match(features, rownames(x))]
    parent[is.na(parent) | !nzchar(parent)] <- "unknown"
    lv <- unique(parent)
    lv <- c(setdiff(lv, "unknown"), intersect("unknown", lv))
    parent <- setNames(factor(parent, levels = lv), features)
    .check_shades(table(parent), parent.col)
    parent[order(parent)]
}

# Error when n, the number of features of each parent, needs more hues or
# shades than .parent_shades has.
.check_shades <- function(n, parent.col) {
    fewer <- "; draw fewer features with 'features' or 'top', or use a "
    if (length(n) > length(.parent_shades)) {
        stop("The features drawn have ", length(n), " different values of '",
            parent.col, "'", if ("unknown" %in% names(n))
                ", counting \"unknown\" for those without one",
            ", but at most ", length(.parent_shades),
            " hues can be told apart", fewer, "coarser 'parent.col'.",
            call. = FALSE)
    }
    shades <- length(.parent_shades[[1L]])
    if (any(n > shades)) {
        i <- which.max(n)
        stop(n[[i]], " of the features drawn have '", parent.col, "' ",
            names(n)[i], ", but at most ", shades, " shades of a hue can ",
            "be told apart", fewer, "finer 'parent.col'.", call. = FALSE)
    }
}

# Fill scale for parents, from .feature_parents(), and "Other" if other. The
# legend has the name of each parent above its features. These names, and
# the blanks that fill up a column, are levels without data, whose keys
# ggplot2 leaves empty.
#' @importFrom stats setNames
.scale_parents <- function(parents, parent.col, other) {
    blocks <- split(names(parents), parents)
    n <- lengths(blocks)
    colours <- setNames(.palette_shades(n), names(parents))
    heading <- names(blocks)
    heading[heading == "unknown"] <- paste("unknown", parent.col)
    # No name of a feature starts with a line break.
    text <- c(setNames(as.list(names(parents)), names(parents)),
        setNames(lapply(heading, function(h) bquote(bold(.(h)))),
            paste0("\r", names(blocks), recycle0 = TRUE)))
    blocks <- unname(Map(c, paste0("\r", names(blocks), recycle0 = TRUE),
        blocks))
    if (other) {
        colours <- c(colours, .state_greys()["Other"])
        text$Other <- paste("Other, any", parent.col)
        heading <- c(heading, text$Other)
        blocks <- c(blocks, "Other")
    }
    size <- lengths(blocks)
    column <- .block_columns(size,
        max(nchar(c(names(parents), heading), "width")))
    keys <- lapply(split(blocks, column), unlist, use.names = FALSE)
    nrow <- max(lengths(keys))
    blank <- character()
    for (i in seq_len(length(keys) - 1L)) {
        fill <- strrep("\n", length(blank) + seq_len(nrow - length(keys[[i]])))
        blank <- c(blank, fill)
        keys[[i]] <- c(keys[[i]], fill)
    }
    text[blank] <- ""
    limits <- unlist(keys, use.names = FALSE)
    .scale_categorical("fill", grey = colours, limits = limits,
        labels = function(breaks) as.expression(unname(text[breaks])),
        guide = .guide_blocks(nrow, blank))
}

# Stack the features at each time of a panel, the first on top as in
# bars, from zero for areas or centred on zero for streams (columns .ymin,
# .ymax), and number the gap segments of each panel (.segment) so that
# areas do not bridge gaps.
#' @importFrom stats ave
.stack_composition <- function(df, time.col, panel, layout, max.gap) {
    key <- if (is.null(panel)) as.character(df[[time.col]]) else
        paste(df[[panel]], df[[time.col]], sep = "\r")
    times <- df[!duplicated(key), c(time.col, panel), drop = FALSE]
    times$.key <- key[!duplicated(key)]
    times <- .break_gaps(.order_time(times, time.col, panel), time.col,
        panel, max.gap)
    df$.segment <- times$.segment[match(key, times$.key)]
    # Summing up from the last feature puts the first on top.
    up <- order(-as.integer(df$.feature))
    df <- df[up, , drop = FALSE]
    key <- key[up]
    df$.ymax <- ave(df$.value, key, FUN = cumsum)
    if (layout == "stream") {
        df$.ymax <- df$.ymax - ave(df$.value, key, FUN = sum) / 2
    }
    df$.ymin <- df$.ymax - df$.value
    df
}

# Centre (.mid, in the class of time) and width (.width) of the bar of each
# row: halfway to the neighbouring times of its panel, at most max.gap / 2
# from its own time. The bar of a panel with a single time has the median
# width of the bars of the others.
.bar_edges <- function(time, panel = NULL, max.gap = NULL) {
    .check_number(max.gap, 0, open = TRUE, null = TRUE)
    half <- (max.gap %||% Inf) / 2
    t <- .time_numeric(time)
    rows <- split(seq_along(t), if (is.null(panel)) rep("", length(t)) else
        as.character(panel))
    times <- lapply(rows, function(i) sort(unique(t[i])))
    widths <- unlist(lapply(times[lengths(times) > 1L], function(v) {
        e <- .tile_edges(v)
        e$upper - e$lower
    }))
    lower <- upper <- t
    for (p in seq_along(rows)) {
        i <- rows[[p]]
        v <- times[[p]]
        e <- .tile_edges(v, width = widths)
        j <- match(t[i], v)
        lower[i] <- pmax(e$lower, v - half)[j]
        upper[i] <- pmin(e$upper, v + half)[j]
    }
    # Widths of POSIXct times are in seconds.
    unit <- if (inherits(time, "POSIXct")) 3600 else 1
    data.frame(.mid = .time_restore((lower + upper) / 2, time),
        .width = (upper - lower) * unit)
}

# grey gives the colour of the level that is the remainder, and scale all
# colours and the legend.
#' @importFrom ggplot2 ggplot aes .data geom_col geom_ribbon facet_wrap
#'   vars labs scale_x_discrete theme element_blank
.plot_composition <- function(df, time.col, panel, layout, max.gap, ylab,
        grey = .state_greys()["Other"],
        scale = .scale_categorical("fill", grey = grey), ...) {
    if (layout == "bar") {
        p <- ggplot(df, aes(x = .data[[time.col]], y = .data$.value,
            fill = .data$.feature))
        if (is.factor(df[[time.col]]) || "width" %in% ...names()) {
            p <- p + geom_col(...)
        } else {
            edges <- .bar_edges(df[[time.col]],
                if (!is.null(panel)) df[[panel]], max.gap)
            p <- p + geom_col(aes(x = .data$.mid, width = .data$.width),
                data = cbind(df, edges), ...)
        }
    } else {
        p <- ggplot(df, aes(x = .data[[time.col]], ymin = .data$.ymin,
                ymax = .data$.ymax, fill = .data$.feature,
                group = interaction(.data$.feature, .data$.segment))) +
            geom_ribbon(...)
    }
    p <- p + scale +
        labs(x = time.col, y = ylab, fill = "feature") +
        .theme_tempoPlot()
    if (layout == "stream") {
        p <- p + theme(axis.text.y = element_blank(),
            axis.ticks.y = element_blank())
    }
    if (!is.null(panel)) {
        p <- p + facet_wrap(vars(.data[[panel]]))
    }
    if (is.factor(df[[time.col]])) {
        p <- p + scale_x_discrete(drop = FALSE)
    }
    p
}
