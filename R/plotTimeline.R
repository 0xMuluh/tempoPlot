#' Plot the timeline of one subject
#'
#' \code{plotTimeline()} stacks tracks of one subject on a shared time
#' axis: the composition of the most abundant features, numeric variables
#' as lines, a strip of states and a strip of events.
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
#'   belong to one subject. (Default: \code{NULL})
#'
#' @param subject \code{Character scalar}. The subject to draw, a value of
#'   the \code{group} column. (Default: \code{NULL})
#'
#' @param assay.type \code{Character scalar}. Specifies the assay of
#'   abundances, also read for \code{y} that are features.
#'   (Default: \code{"counts"})
#'
#' @param y \code{Character vector}. Specifies the variables drawn as
#'   lines, one track each, as in \code{\link{plotTrend}}: columns of
#'   \code{colData(x)}, rows of \code{assay(x, assay.type)} or
#'   \code{"<dimred>:<component>"}. (Default: \code{NULL})
#'
#' @param state.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains the state of each sample, such as a
#'   community type, drawn as a strip of tiles that reach halfway to the
#'   neighbouring samples. States that are features of \code{x}, such as
#'   the dominant taxon, have the colours of the composition, those not
#'   drawn there the grey of "Other". (Default: \code{NULL})
#'
#' @param events \code{data.frame}. Events to draw in a strip at the
#'   bottom, one per row, with columns \code{start}, and optionally
#'   \code{end}, \code{label} and the \code{group} column. \code{start} and
#'   \code{end} have the type of \code{time.col}; for visits, they are
#'   visit levels. Events with an \code{end} are drawn as bands, the others
#'   as vertical lines, with their \code{label} beside them. Events with a
#'   \code{group} column are drawn for their subject only. A column
#'   \code{track}, such as the drug or the type of event, gives each of its
#'   values a row of its own; see Details. (Default: \code{NULL})
#'
#' @param max.gap \code{Numeric scalar}. Breaks lines, and areas of the
#'   composition, where consecutive samples are further apart than this,
#'   in \code{time.col} units, and leaves such gaps blank between bars and
#'   states. For visits, \code{NULL} breaks them at visits without a
#'   sample; otherwise \code{NULL} never breaks them.
#'   (Default: \code{NULL})
#'
#' @param ... additional arguments passed to \code{\link{plotComposition}},
#'   such as \code{features}, \code{top}, \code{as.relative},
#'   \code{layout} or \code{parent.col}, the column of \code{rowData(x)}
#'   with the parent of each feature, such as its phylum. Features of one
#'   parent then have shades of one hue.
#'
#' @details
#' The tracks share the x axis: the same limits, from half the spacing of
#' samples before the first to half after the last, widened to include
#' the events, and the same breaks. Only the bottom track shows the time
#' axis, and the legends of all tracks are collected on the right. The
#' layout follows the subject timelines of Gajer et al. (2012), Figs 3 and
#' 5, Zhou et al. (2019), Fig. 6b, and David et al. (2014), Fig. 1.
#'
#' Without a column \code{track} in \code{events}, bands that overlap in
#' time are drawn over each other. With it, each track is a row with its
#' name on the axis, as the antibiotics above the composition in Morjaria et
#' al. (2019), Fig. 4. The rows are in the order of the factor levels, or
#' sorted, from top to bottom. Events of one track that overlap or touch, or
#' whose labels would meet, are drawn below each other within its row, so
#' the height of a row says nothing about the dose. A \code{label} that
#' repeats the name of its track is not written. Events whose
#' \code{track} is \code{NA} are in a last row, "other". An event without
#' an \code{end} is a line at its \code{start}, also if it is a course whose
#' end is not known.
#'
#' Draws with the \pkg{patchwork} package. A single track is changed with
#' \code{p[[i]] <- p[[i]] + ...}, all of them with \code{p & ...}.
#'
#' @return
#' A \code{patchwork} object, not a single \code{ggplot}: the tracks from
#' top to bottom.
#'
#' @references
#' David LA, et al. (2014). Host lifestyle affects human microbiota on
#' daily timescales. \emph{Genome Biology} 15(7):R89.
#' doi:10.1186/gb-2014-15-7-r89
#'
#' Gajer P, et al. (2012). Temporal dynamics of the human vaginal
#' microbiota. \emph{Science Translational Medicine} 4(132):132ra52.
#' doi:10.1126/scitranslmed.3003605
#'
#' Morjaria S, et al. (2019). Antibiotic-induced shifts in fecal microbiota
#' density and composition during hematopoietic stem cell transplantation.
#' \emph{Infection and Immunity} 87(9):e00206-19. doi:10.1128/IAI.00206-19
#'
#' Zhou W, et al. (2019). Longitudinal multi-omics of host-microbe
#' dynamics in prediabetes. \emph{Nature} 569(7758):663-671.
#' doi:10.1038/s41586-019-1236-x
#'
#' @name plotTimeline
#'
#' @examples
#' # Daily samples of one woman over six weeks: genera, cell count per
#' # gram of stool and enterotype
#' data("temporalMicrobiome20", package = "miaTime")
#' tse <- temporalMicrobiome20
#' # Samples without a profile have the enterotype "NA"
#' tse <- tse[, tse$enterotype != "NA"]
#' p <- plotTimeline(tse, time.col = "day", group = "person_id",
#'     subject = 820, y = "cell_count_per_gram", state.col = "enterotype",
#'     top = 6, max.gap = 1)
#' p[[1]] <- p[[1]] + ggplot2::labs(fill = "Genus")
#' p[[2]] <- p[[2]] + ggplot2::labs(y = "Cells per gram")
#' p[[3]] <- p[[3]] + ggplot2::labs(fill = "Enterotype")
#' p & ggplot2::labs(x = "Day")
#'
#' # A bioreactor of a defined community: species, butyrate, the dominant
#' # species of each sample and the perturbations of its schedule
#' data("minimalgut", package = "miaTime")
#' tse <- mia::addDominant(minimalgut, name = "dominant")
#' events <- data.frame(
#'     start = c(0, 152, 432),
#'     end = c(24, NA, 436),
#'     label = c("batch", "Blautia added", "double dilution rate"))
#' p <- plotTimeline(tse, time.col = "Time.hr", group = "StudyIdentifier",
#'     subject = "Bioreactor A", y = "Butyrate", state.col = "dominant",
#'     events = events, top = 8, layout = "area")
#' p[[1]] <- p[[1]] + ggplot2::labs(fill = "Species")
#' p & ggplot2::labs(x = "Time (h)")
#'
#' # Drugs given at the same time, one row per drug. The patient, the counts
#' # and the courses are invented
#' day <- 0:28
#' counts <- round(1000 * rbind(
#'     Blautia = plogis(10 - day) + 0.1,
#'     Bacteroides = plogis((14 - day) / 2) + 0.2,
#'     Enterococcus = 2 * plogis(day - 14) * plogis(24 - day) + 0.01,
#'     Akkermansia = 0.3 * plogis(day - 20) + 0.05))
#' colnames(counts) <- paste0("day", day)
#' se <- SummarizedExperiment::SummarizedExperiment(
#'     list(counts = counts), colData = S4Vectors::DataFrame(day = day),
#'     rowData = S4Vectors::DataFrame(phylum = c("Bacillota",
#'         "Bacteroidota", "Bacillota", "Verrucomicrobiota")))
#' events <- data.frame(
#'     track = c("ciprofloxacin", "meropenem", "vancomycin", "vancomycin",
#'         "fever", "fever", NA),
#'     start = c(1, 10, 11, 14, 10, 13, 7),
#'     end = c(11, 18, 15, 21, NA, NA, NA),
#'     label = c(NA, NA, "IV", "oral", NA, NA, "infusion"))
#' events$track <- factor(events$track, levels = c("ciprofloxacin",
#'     "meropenem", "vancomycin", "fever"))
#' p <- plotTimeline(se, time.col = "day", events = events,
#'     parent.col = "phylum")
#' p[[1]] <- p[[1]] + ggplot2::labs(fill = "Genus by phylum")
#' p + patchwork::plot_annotation(title = "An invented patient") &
#'     ggplot2::labs(x = "Day")
NULL

#' @rdname plotTimeline
#' @importFrom SummarizedExperiment colData
#' @importFrom ggplot2 theme element_blank coord_cartesian unit
#' @importFrom methods setMethod
#' @export
setMethod("plotTimeline", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, group = NULL, subject = NULL,
            assay.type = "counts", y = NULL, state.col = NULL,
            events = NULL, max.gap = NULL, ...) {
        if (!requireNamespace("patchwork", quietly = TRUE)) {
            stop("plotTimeline() requires the patchwork package.",
                call. = FALSE)
        }
        .check_column(x, group)
        if (!is.null(group)) {
            if (!(length(subject) == 1L &&
                    subject %in% colData(x)[[group]])) {
                stop("'subject' must be one value of the 'group' column.",
                    call. = FALSE)
            }
            x <- x[, colData(x)[[group]] %in% subject]
        }
        .check_longitudinal(x, time.col)
        .check_column(x, state.col)
        # Events of the other subjects are left out without a message.
        events <- .check_events(events, x, time.col)
        if (!is.null(group) && group %in% names(events)) {
            events <- events[events[[group]] %in% subject, , drop = FALSE]
        }
        time <- colData(x)[[time.col]]

        composition <- plotComposition(x, time.col, assay.type = assay.type,
            max.gap = max.gap, ...)
        tracks <- .event_tracks(events, time, group)
        labels <- if (is.null(tracks)) .event_names(events, time)
        strip <- if (!is.null(tracks)) {
            .plot_event_tracks(tracks, time.col)
        } else if (NROW(events)) {
            .plot_event_strip(events, labels, time.col)
        }
        plots <- c(list(composition),
            lapply(y, function(v) plotTrend(x, v, time.col,
                assay.type = assay.type, max.gap = max.gap)),
            if (!is.null(state.col)) list(.plot_state_strip(x, time.col,
                state.col, composition, max.gap) + .scale_time(time)),
            if (!is.null(strip)) list(strip + .scale_time(time)))
        xlim <- coord_cartesian(
            xlim = .time_restore(.timeline_limits(time, events), time),
            expand = c(left = FALSE, right = FALSE))
        n <- length(plots)
        plots <- lapply(seq_len(n), function(i) plots[[i]] + xlim +
            if (i < n) theme(axis.title.x = element_blank(),
                axis.text.x = element_blank()))
        heights <- c(3, rep(1.5, length(y)),
            if (!is.null(state.col)) 0.4,
            if (!is.null(strip)) 0.4 * max(labels$.row, tracks$.row, 1L))
        # Small keys, so that the collected legends fit the height.
        patchwork::wrap_plots(plots, ncol = 1L, heights = heights,
            guides = "collect") & theme(legend.position = "right",
            legend.key.size = unit(1.2 * .base_size(), "pt"))
    }
)

# Range of the x axis of every track, in numbers: the sample times with half
# their spacing at both ends (all visits), widened to the events.
.timeline_limits <- function(time, events) {
    visit <- is.factor(time)
    t <- if (visit) seq_along(levels(time)) else
        sort(unique(.time_numeric(time)))
    edges <- .tile_edges(t, visit)
    range(edges$lower, edges$upper, .time_numeric(events$start),
        .time_numeric(events$end), na.rm = TRUE)
}

# Discrete x scale with all visits for the strips, which may hold no
# samples at some visits (states) or no factor at all (events).
#' @importFrom ggplot2 scale_x_discrete
.scale_time <- function(time) {
    if (is.factor(time)) scale_x_discrete(limits = levels(time))
}

# Strip of states. If they are features of x of which some are drawn in the
# composition (a plot), they take its colours and need no legend; those not
# drawn are part of "Other" there.
#' @importFrom SummarizedExperiment colData
#' @importFrom ggplot2 ggplot aes .data geom_tile labs
#' @importFrom stats setNames
.plot_state_strip <- function(x, time.col, state.col, composition,
        max.gap) {
    features <- levels(composition$data$.feature)
    time <- colData(x)[[time.col]]
    state <- colData(x)[[state.col]]
    lv <- .state_levels(state)
    state <- as.character(state)
    scale <- .scale_categorical("fill", grey = .state_greys())
    if (all(lv %in% c(rownames(x), features)) &&
            any(lv %in% setdiff(features, "Other"))) {
        state[!is.na(state) & !state %in% features] <- "Other"
        lv <- features
        fill <- composition$scales$get_scales("fill")
        scale <- .scale_categorical("fill", grey = setNames(
            fill$map(lv, lv), lv), limits = lv, guide = "none")
    }
    df <- data.frame(.time = time, .state = factor(state, levels = lv))
    tiles <- if (is.factor(time)) geom_tile(aes(x = .data$.time)) else
        geom_tile(aes(x = .data$.mid, width = .data$.width),
            data = cbind(df, .bar_edges(time, max.gap = max.gap)))
    ggplot(df, aes(x = .data$.time, y = state.col, fill = .data$.state)) +
        tiles + scale +
        labs(x = time.col, y = NULL, fill = state.col) +
        .theme_tempoPlot()
}

# Strip of events: grey bands and lines, and the labels of .event_names().
#' @importFrom ggplot2 ggplot aes .data geom_text labs scale_y_continuous
#'   theme element_blank
.plot_event_strip <- function(events, labels, time.col) {
    grey <- events[setdiff(names(events), "label")]
    p <- ggplot() +
        .events_layer(grey, "bands") +
        .events_layer(grey, "markers") +
        if (!is.null(labels)) geom_text(aes(x = .data$.x, y = .data$.y,
            label = .data$label, hjust = .data$.hjust), data = labels,
            size = .text_size())
    p +
        scale_y_continuous(limits = c(0, 1), breaks = 0.5,
            labels = "events") +
        labs(x = time.col, y = NULL) +
        .theme_tempoPlot() +
        theme(panel.grid.major.y = element_blank())
}

# The labelled events with the place of their label: from the start of an
# event in the left half of the axis, up to the end of one in the right
# half, and in the first row from the top (.row) where it meets no other.
# A label too long for its side is moved to the edge of the axis. NULL
# without labels. A letter, with the space between label and event, takes
# about 2.4% of the axis on 89 mm, less on 183 mm.
.event_names <- function(events, time) {
    if (!"label" %in% names(events) || all(is.na(events$label))) {
        return(NULL)
    }
    ev <- .place_labels(events[!is.na(events$label), , drop = FALSE],
        .timeline_limits(time, events), time)
    ev$.row <- .free_rows(ev$.from, ev$.to)
    ev$.y <- 1 - (ev$.row - 0.5) / max(ev$.row)
    ev
}

# The events ev with the place of their label on the axis lim, as in
# .event_names(): its anchor (.x, .hjust) and extent in numbers (.from,
# .to). A letter takes the part letter of the axis.
.place_labels <- function(ev, lim, time, letter = 0.024) {
    end <- ev$start
    if ("end" %in% names(ev)) {
        end[!is.na(ev$end)] <- ev$end[!is.na(ev$end)]
    }
    start <- .time_numeric(ev$start)
    right <- start > mean(lim)
    width <- letter * diff(lim) * nchar(ev$label, "width")
    from <- ifelse(right, .time_numeric(end) - width, start)
    before <- from < lim[1L]
    after <- from + width > lim[2L] & !right
    from[before] <- lim[1L]
    from[after] <- lim[2L] - width[after]
    ev$.x <- .x_position(ev$start)
    ev$.x[right] <- .x_position(end)[right]
    edges <- .time_restore(lim, time)
    ev$.x[before] <- edges[1L]
    ev$.x[after] <- edges[2L]
    ev$.hjust <- ifelse(right & !before | after, 1.05, -0.05)
    ev$.from <- from
    ev$.to <- from + width
    ev
}

# For each interval, the first row from the top where it meets no other.
.free_rows <- function(from, to) {
    # The end of the last interval of each row so far.
    last <- numeric()
    row <- integer(length(from))
    for (i in order(from)) {
        free <- which(last < from[i])
        row[i] <- if (length(free)) free[1L] else length(last) + 1L
        last[row[i]] <- to[i]
    }
    row
}

# The events with their track (.track, a factor; events without one are in
# the last, "other"), their row from the top of the strip (.row) and the
# place of their label. An event and its label meet no other of the track.
# NULL if no event has a track; the column that identifies subjects is none.
.event_tracks <- function(events, time, group = NULL) {
    if (NROW(events) == 0L || !"track" %in% setdiff(names(events), group)) {
        return(NULL)
    }
    track <- as.character(events$track)
    none <- is.na(track) | !nzchar(track)
    if (all(none)) {
        return(NULL)
    }
    lv <- setdiff(.levels_of(events$track), "")
    track[none] <- "other"
    events$.track <- factor(track, levels = union(lv, track[none]))
    if (!"label" %in% names(events)) {
        events$label <- NA_character_
    }
    # Labels that are not written take no space.
    label <- events$label
    events$label <- ifelse(is.na(label) | label == track, "", label)
    # Long names of tracks make the panel narrower, so that a letter takes
    # more of the axis: on 89 mm, names and panel share about 60 letters.
    longest <- max(nchar(levels(events$.track), "width"))
    events <- .place_labels(events, .timeline_limits(time, events), time,
        letter = max(0.024, 1 / max(60 - longest, 20)))
    start <- .time_numeric(events$start)
    end <- .time_numeric(events[["end"]] %||% events$start)
    from <- pmin(start, events$.from)
    to <- pmax(start, end, events$.to, na.rm = TRUE)
    events$.row <- 0
    above <- 0
    for (i in split(seq_along(track), events$.track)) {
        events$.row[i] <- above + .free_rows(from[i], to[i])
        above <- max(events$.row[i])
    }
    events
}

# Strip of the events of .event_tracks(): a row for each track, with grey
# bars and lines, and thin lines between the tracks. Bars have an outline,
# so that those that start and end at the same time are seen.
#' @importFrom ggplot2 ggplot aes .data geom_hline geom_rect geom_segment
#'   geom_text labs scale_y_continuous theme element_blank
.plot_event_tracks <- function(events, time.col) {
    events$.start <- .x_position(events$start)
    band <- rep(FALSE, nrow(events))
    if ("end" %in% names(events)) {
        band <- !is.na(events$end)
        events$.end <- .x_position(events$end)
    }
    # Rows are counted from the top.
    n <- max(events$.row)
    events$.y <- n - events$.row + 0.5
    lowest <- vapply(split(events$.row, events$.track), max, numeric(1))
    highest <- c(1, lowest[-length(lowest)] + 1)
    written <- nzchar(events$label)
    p <- ggplot()
    if (length(lowest) > 1L) {
        p <- p + geom_hline(yintercept = n - unname(highest[-1L]) + 1,
            colour = "grey80", linewidth = 0.25)
    }
    if (any(band)) {
        p <- p + geom_rect(aes(xmin = .data$.start, xmax = .data$.end,
            ymin = .data$.y - 0.38, ymax = .data$.y + 0.38),
            data = events[band, , drop = FALSE], fill = "grey50",
            colour = "grey50", linewidth = 0.25, alpha = 0.3)
    }
    if (!all(band)) {
        p <- p + geom_segment(aes(x = .data$.start, xend = .data$.start,
            y = .data$.y - 0.38, yend = .data$.y + 0.38),
            data = events[!band, , drop = FALSE], colour = "grey30")
    }
    if (any(written)) {
        p <- p + geom_text(aes(x = .data$.x, y = .data$.y,
            label = .data$label, hjust = .data$.hjust),
            data = events[written, , drop = FALSE], size = .text_size())
    }
    p +
        scale_y_continuous(limits = c(0, n), expand = c(0, 0),
            breaks = n - unname(lowest + highest) / 2 + 0.5,
            labels = names(lowest)) +
        labs(x = time.col, y = NULL) +
        .theme_tempoPlot() +
        theme(panel.grid.major.y = element_blank())
}
