#' Plot the share of samples in each state, by subject or over time
#'
#' \code{plotStates()} draws, for each subject, the share of its samples in
#' each state, such as a community state type, as a subject by state
#' heatmap or as stacked bars. With \code{time.col}, it draws the share of
#' the subjects in each state at each time.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param state.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains the state of each sample, such as a
#'   community type or the dominant taxon.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects.
#'
#' @param facet.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)}, constant within subjects, that splits the subjects
#'   into panels. (Default: \code{NULL})
#'
#' @param layout \code{Character scalar}. Draws a subject by state heatmap
#'   (\code{"heatmap"}) or one stacked bar per subject (\code{"bar"}).
#'   (Default: \code{"heatmap"})
#'
#' @param order.by \code{Character scalar}. Orders subjects by their most
#'   common state, then by its share (\code{"dominant"}), or by
#'   hierarchical clustering of their shares (\code{"cluster"}).
#'   (Default: \code{"dominant"})
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains times: numeric, \code{Date},
#'   \code{POSIXct} or, best, a factor of visits. If given, draws one
#'   stacked bar of state shares per time, in time order, instead of one row
#'   per subject; \code{layout} and \code{order.by} are then not used, with
#'   a warning. Each subject has at most one sample per time.
#'   (Default: \code{NULL})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_tile]{geom_tile}} or
#'   \code{\link[ggplot2:geom_col]{geom_col}}.
#'
#' @details
#' Shares are of the samples with a state: samples without one are left
#' out, and states that a subject was never in are blank in the heatmap.
#' The state \code{"Other"} comes last. Each sample counts once, whatever
#' the time to the next sample, so subjects should be sampled at regular
#' times. The heatmap follows the
#' community state type frequencies of Gajer et al. (2012), clustered into
#' community classes, and the bars those of DiGiulio et al. (2015), split
#' by pregnancy outcome.
#'
#' With \code{time.col}, a bar shows the subjects with a state at that time:
#' its share is their number in the state divided by the number written
#' above it, at the time. Numbers that would overlap are left out. With
#' \code{facet.by}, each panel has its own bars and numbers. Subjects with a
#' single sample count at the time of that sample.
#'
#' With a factor of visits, a visit without any state stays blank. Bars at
#' numeric times or dates reach halfway to the neighbouring times of their
#' panel that have a state, so they leave no blanks. The states were seen
#' only at the times themselves, not over the width of a bar. With uneven
#' times, the middle of a bar is not always its time, so ticks above the
#' bars mark the times. The first bar starts before its time, and the last
#' one ends after it, by half of the shortest step between two times of the
#' panel. The only bar of a panel is as wide as a typical bar of the others.
#' With \code{width} in \code{...}, all bars have this width and are centred
#' on their times.
#'
#' The bars do not show who changed state. When subjects drop out or miss
#' visits, the bars describe different subjects, and a share can change
#' although nobody changed state. \code{\link{plotAlluvial}} follows the
#' subjects from visit to visit.
#'
#' @references
#' Gajer P, et al. (2012). Temporal dynamics of the human vaginal
#' microbiota. \emph{Science Translational Medicine} 4(132):132ra52.
#' doi:10.1126/scitranslmed.3003605
#'
#' DiGiulio DB, et al. (2015). Temporal and spatial variation of the human
#' microbiota during pregnancy. \emph{PNAS} 112(35):11060-11065.
#' doi:10.1073/pnas.1502875112
#'
#' @return
#' A \code{ggplot} object.
#'
#' @name plotStates
#'
#' @examples
#' # Share of daily samples of each subject in each enterotype. Samples
#' # without a cell count have the enterotype "NA".
#' data("temporalMicrobiome20", package = "miaTime")
#' tse <- temporalMicrobiome20
#' tse$enterotype[tse$enterotype == "NA"] <- NA
#' plotStates(tse, state.col = "enterotype", group = "person_id") +
#'     ggplot2::labs(x = "Enterotype", y = "Subject",
#'         fill = "Share of samples")
#'
#' # Dominant genus of the subjects with at least five samples, by sex
#' data("hitchip1006", package = "miaTime")
#' tse <- mia::addDominant(hitchip1006, name = "dominant", n = 4)
#' tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 5))]
#' plotStates(tse, state.col = "dominant", group = "subject",
#'     facet.by = "sex", layout = "bar", order.by = "cluster") +
#'     ggplot2::labs(x = "Share of samples", y = "Subject",
#'         fill = "Dominant genus")
#'
#' # Share of the subjects in each enterotype on one day of each week
#' tse <- temporalMicrobiome20
#' tse$enterotype[tse$enterotype == "NA"] <- NA
#' weekly <- tse[, tse$day %in% seq(1, 36, by = 7)]
#' weekly$visit <- factor(weekly$day)
#' plotStates(weekly, state.col = "enterotype", group = "person_id",
#'     time.col = "visit") +
#'     ggplot2::labs(x = "Day", y = "Share of subjects",
#'         fill = "Enterotype")
#'
#' # Uneven days as numbers: each bar reaches halfway to the next days, and
#' # ticks mark the sampled days
#' uneven <- tse[, tse$day %in% c(1, 3, 7, 14, 28)]
#' plotStates(uneven, state.col = "enterotype", group = "person_id",
#'     time.col = "day") +
#'     ggplot2::scale_x_continuous(breaks = c(1, 3, 7, 14, 28)) +
#'     ggplot2::labs(x = "Day", y = "Share of subjects",
#'         fill = "Enterotype")
#'
#' # Dominant genus at the first three samples of each subject, by sex. Most
#' # subjects have only one sample, so the first bars describe many more
#' # subjects than the others.
#' tse <- mia::addDominant(hitchip1006, name = "dominant", n = 4)
#' tse$visit <- ave(tse$time, tse$subject, FUN = rank)
#' tse <- tse[, tse$visit <= 3 & !is.na(tse$sex)]
#' tse$visit <- factor(tse$visit)
#' plotStates(tse, state.col = "dominant", group = "subject",
#'     facet.by = "sex", time.col = "visit") +
#'     ggplot2::labs(x = "Sample", y = "Share of subjects",
#'         fill = "Dominant genus")
NULL

#' @rdname plotStates
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotStates", signature = c(x = "SummarizedExperiment"),
    function(x, state.col, group, facet.by = NULL,
            layout = c("heatmap", "bar"),
            order.by = c("dominant", "cluster"), time.col = NULL, ...) {
        unused <- c(if (!missing(layout) && !identical(layout, "bar"))
            "'layout'", if (!missing(order.by)) "'order.by'")
        layout <- match.arg(layout)
        order.by <- match.arg(order.by)
        # Else it would go to the geom, and the panels would be missing.
        if ("group.by" %in% ...names()) {
            stop("'group.by' is now 'facet.by'.", call. = FALSE)
        }
        .require_column(x, state.col)
        .require_column(x, group)
        if (!is.null(time.col)) {
            .check_state_times(x, time.col, group)
            if (length(unused) > 0L) {
                warning("'time.col' draws one stacked bar per time, without ",
                    paste(unused, collapse = " and "), ".", call. = FALSE)
            }
        }

        state <- colData(x)[[state.col]]
        keep <- !is.na(state)
        by <- NULL
        if (!is.null(facet.by)) {
            by <- .group_factor(x, facet.by, "facet.by")
            keep <- keep & !is.na(by)
        }
        if (!any(keep)) {
            stop("No sample has a state.", call. = FALSE)
        }
        subject <- as.character(colData(x)[[group]])[keep]
        state <- factor(as.character(state[keep]),
            levels = .state_levels(state[keep]))
        by <- by[keep]
        pairs <- .subject_panels(subject, by)
        if (!is.null(time.col)) {
            df <- .states_at_times(state, colData(x)[[time.col]][keep], by)
            return(.plot_states_at_times(df, state.col, time.col, ...))
        }
        share <- prop.table(table(subject, state), 1L)
        df <- as.data.frame(share)
        names(df) <- c(".subject", ".state", ".share")
        # The first subject at the top.
        df$.subject <- factor(df$.subject,
            levels = rev(.order_subjects(share, order.by)))
        if (!is.null(facet.by)) {
            df$.by <- pairs$by[match(df$.subject, pairs$subject)]
        }
        .plot_states(df, state.col, group, facet.by, layout, ...)
    }
)

# .check_longitudinal() without its warning about subjects with a single
# sample: they count in the bar of their time like all others.
.check_state_times <- function(x, time.col, group) {
    withCallingHandlers(.check_longitudinal(x, time.col, group),
        warning = function(w) {
            if (grepl("subjects with a single sample", conditionMessage(w),
                    fixed = TRUE)) {
                invokeRestart("muffleWarning")
            }
        })
}

# One row per subject with its panel by, or NULL without panels.
.subject_panels <- function(subject, by) {
    if (is.null(by)) {
        return(NULL)
    }
    pairs <- unique(data.frame(subject, by))
    if (anyDuplicated(pairs$subject)) {
        stop("'facet.by' must be constant within subjects.", call. = FALSE)
    }
    pairs
}

# Share of the samples in each state (.value) at each time (.time) of each
# panel (.by, if given), and the number of samples (.n) that it is a share
# of. All three arguments have one value per sample, without NA.
.states_at_times <- function(state, time, by = NULL) {
    .single_sample_means(time, by, "the shares")
    key <- paste(by, .time_numeric(time), sep = "\r")
    first <- which(!duplicated(key))
    count <- table(state, factor(key, levels = key[first]))
    i <- rep(first, each = nrow(count))
    df <- data.frame(.time = time[i],
        .feature = factor(rownames(count), levels = rownames(count)),
        .value = as.vector(prop.table(count, 2L)),
        .n = rep(as.vector(colSums(count)), each = nrow(count)))
    if (!is.null(by)) {
        df$.by <- by[i]
    }
    df[df$.value > 0, , drop = FALSE]
}

# Levels of a state column in the order of .levels_of(), with "Other", the
# rest of the taxa, last.
.state_levels <- function(x) {
    lv <- .levels_of(x)
    c(setdiff(lv, "Other"), intersect(lv, "Other"))
}

# The greys of levels that are not a category of their own: a light one for
# the remainder and the grey of missing values.
.state_greys <- function() {
    c(Other = "grey75", missing = .na_colour)
}

# Rows of the subject by state share matrix, in the order of order.by.
#' @importFrom stats dist hclust
.order_subjects <- function(share, order.by) {
    if (order.by == "cluster") {
        if (nrow(share) < 2L) {
            return(rownames(share))
        }
        return(rownames(share)[hclust(dist(share))$order])
    }
    top <- max.col(share, ties.method = "first")
    rownames(share)[order(top, -share[cbind(seq_along(top), top)])]
}

#' @importFrom ggplot2 ggplot aes .data geom_tile geom_col labs facet_grid
#'   vars theme element_text element_blank scale_x_continuous position_stack
#' @importFrom utils modifyList
.plot_states <- function(df, state.col, group, facet.by, layout, ...) {
    if (layout == "heatmap") {
        # Shares of zero stay blank.
        p <- ggplot(df, aes(x = .data$.state, y = .data$.subject)) +
            geom_tile(aes(fill = .data$.share),
                data = df[df$.share > 0, , drop = FALSE], ...) +
            .scale_sequential("fill", limits = c(0, NA)) +
            labs(x = state.col, fill = "share") + .theme_tempoPlot() +
            theme(axis.text.x = element_text(angle = 45, hjust = 1),
                panel.grid.major = element_blank())
    } else {
        # The first state on the left, as in the legend.
        bars <- do.call(geom_col, modifyList(
            list(mapping = aes(fill = .data$.state),
                position = position_stack(reverse = TRUE)), list(...)))
        p <- ggplot(df, aes(x = .data$.share, y = .data$.subject)) + bars +
            .scale_categorical("fill", grey = .state_greys()) +
            scale_x_continuous(expand = c(0, 0)) +
            labs(x = "share of samples", fill = state.col) +
            .theme_tempoPlot()
    }
    p <- p + labs(y = group)
    if (!is.null(facet.by)) {
        p <- p + facet_grid(rows = vars(.data$.by), scales = "free_y",
            space = "free_y")
    }
    p
}

# Centre (.mid, in the class of time) and width (.width) of the bar of each
# row, as in plotComposition(), but the first and last bar of a panel reach
# only half of its shortest step beyond their times. .off is TRUE where the
# time is not the centre.
#' @importFrom stats ave
.state_edges <- function(time, by = NULL) {
    edges <- .bar_edges(time, by)
    # Widths of POSIXct times are in seconds.
    unit <- if (inherits(time, "POSIXct")) 3600 else 1
    t <- .time_numeric(time)
    mid <- .time_numeric(edges$.mid)
    half <- edges$.width / unit / 2
    panel <- if (is.null(by)) rep("", length(t)) else as.character(by)
    # The only time of a panel keeps its bar.
    reach <- ave(t, panel, FUN = function(v) {
        v <- sort(unique(v))
        if (length(v) > 1L) min(diff(v)) / 2 else Inf
    })
    first <- t == ave(t, panel, FUN = min)
    last <- t == ave(t, panel, FUN = max)
    lower <- ifelse(first, pmax(mid - half, t - reach), mid - half)
    upper <- ifelse(last, pmin(mid + half, t + reach), mid + half)
    mid <- (lower + upper) / 2
    data.frame(.mid = .time_restore(mid, time),
        .width = (upper - lower) * unit,
        .off = abs(mid - t) > 1e-6 * (upper - lower))
}

# Stacked bars of the shares of .states_at_times(), the first state on top,
# with the number of subjects above each bar, at its time. Ticks mark the
# times if they are not the centres of the bars.
#' @importFrom ggplot2 ggplot aes .data geom_col geom_segment geom_text labs
#'   facet_wrap vars scale_x_discrete scale_y_continuous expansion theme
#'   element_blank
.plot_states_at_times <- function(df, state.col, time.col, ...) {
    panel <- if (".by" %in% names(df)) ".by"
    visits <- is.factor(df$.time)
    ticks <- FALSE
    if (visits || "width" %in% ...names()) {
        bars <- geom_col(...)
    } else {
        df <- cbind(df, .state_edges(df$.time, df[[".by"]]))
        ticks <- any(df$.off)
        bars <- geom_col(aes(x = .data$.mid, width = .data$.width), ...)
    }
    n <- df[!duplicated(df[c(".time", panel)]), , drop = FALSE]
    top <- if (ticks) 1.02 else 1
    p <- ggplot(df, aes(x = .data$.time, y = .data$.value,
            fill = .data$.feature)) +
        bars +
        geom_text(aes(x = .data$.time, y = top, label = .data$.n), data = n,
            inherit.aes = FALSE, vjust = -0.5, size = .text_size(),
            colour = "grey30", check_overlap = TRUE) +
        .scale_categorical("fill", grey = .state_greys()) +
        # Room for the numbers, without grid lines behind them.
        scale_y_continuous(breaks = seq(0, 1, by = 0.25),
            expand = expansion(mult = c(0.02, 0.12))) +
        labs(x = time.col, y = "share of subjects", fill = state.col,
            subtitle = if (ticks) {
                "Ticks: sampled times, with the number of subjects"
            } else {
                "Above the bars: number of subjects"
            }) +
        .theme_tempoPlot() + theme(panel.grid.major.x = element_blank())
    if (ticks) {
        p <- p + geom_segment(aes(x = .data$.time, xend = .data$.time,
            y = 1, yend = top), data = n, inherit.aes = FALSE,
            linewidth = 0.3)
    }
    if (!is.null(panel)) {
        p <- p + facet_wrap(vars(.data$.by))
    }
    if (visits) {
        p <- p + scale_x_discrete(drop = FALSE)
    }
    p
}
