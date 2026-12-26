#' Plot sampling timelines of subjects
#'
#' \code{plotSwimmer()} draws one row per subject with time on the x axis
#' and one point per sample. A lane joins the samples of each subject. With
#' \code{layout = "tile"}, the row of each subject is filled instead with one
#' tile per sample, coloured by its state or value.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   or \code{\link[MultiAssayExperiment]{MultiAssayExperiment}} object.
#'   For a \code{MultiAssayExperiment}, \code{time.col} and \code{group}
#'   are columns of its \code{colData}, and each subject row has one band
#'   per experiment that marks the samples it contains.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits. Time differences, as in
#'   \code{max.gap}, are in days for \code{Date} and hours for
#'   \code{POSIXct} times.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects.
#'
#' @param colour.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that colours the points, or fills the tiles with
#'   \code{layout = "tile"}, which requires it. (Default: \code{NULL})
#'
#' @param order.by \code{Character scalar}. Orders subjects by their first
#'   sampling time (\code{"first"}) or by number of samples, most first
#'   (\code{"n"}). Ties are broken by the time from the first to the last
#'   sample, longest first, then keep the order of \code{group}. The first
#'   subject is at the top. (Default: \code{"first"})
#'
#' @param max.gap \code{Numeric scalar}. Breaks a lane where consecutive
#'   samples of a subject are further apart than this, in \code{time.col}
#'   units. For visits, \code{NULL} breaks lanes at visits without a
#'   sample; otherwise \code{NULL} never breaks lanes. (Default: \code{NULL})
#'
#' @param missing \code{Character scalar}. How to draw missing samples:
#'   break the lane (\code{"break"}), join the samples around them with a
#'   dashed line and mark missed visits with open circles (\code{"show"}),
#'   or remove subjects with any missing sample (\code{"drop"}).
#'   (Default: \code{"break"})
#'
#' @param events \code{data.frame}. Events to draw, one per row, with
#'   columns \code{start}, and optionally \code{end}, \code{label} and the
#'   \code{group} column. \code{start} and \code{end} have the type of
#'   \code{time.col}; for visits, they are visit levels. Events with an
#'   \code{end} are drawn as bands, the others as markers. Events with a
#'   subject in the \code{group} column are drawn on the row of that
#'   subject; the others span all subjects. \code{label} sets the fill of
#'   bands and markers on a row and the line type of markers that span all
#'   subjects. With \code{layout = "tile"}, \code{label} sets the line type
#'   of bands and lines and the shape of markers on a row. Events without a
#'   label (\code{NA} or \code{""}) are called \code{"no label"} in the
#'   legend if others have one.
#'   (Default: \code{NULL})
#'
#' @param layout \code{Character scalar}. Draws a lane that joins the
#'   samples of each subject (\code{"lane"}) or fills the row of each
#'   subject with one tile per sample, coloured by \code{colour.by}
#'   (\code{"tile"}). Not available for a \code{MultiAssayExperiment}.
#'   (Default: \code{"lane"})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_point]{geom_point}}, or with
#'   \code{layout = "tile"} to \code{\link[ggplot2:geom_tile]{geom_tile}}.
#'
#' @details
#' Numeric and \code{Date} times are drawn on a continuous axis. Visits are
#' drawn in level order, including levels without samples. Subject labels
#' that would overlap are left out.
#'
#' For visits, a sample is missing when a subject has no sample at a visit
#' after its first one, including visits after its last sample (dropout).
#' For numeric and \code{Date} times, a gap longer than \code{max.gap} is
#' missing; \code{missing = "show"} and \code{"drop"} then require
#' \code{max.gap}.
#'
#' With \code{layout = "tile"}, a tile reaches halfway to the neighbouring
#' samples of its subject, at most \code{max.gap / 2} from its own time, so
#' longer gaps stay blank in the middle. The row of a subject starts at its
#' first sample and ends at its last one. A subject with a single sample
#' gets a tile centred on its time, as wide as the median tile of the other
#' subjects before their rows are cut at the first and last sample, and at
#' most \code{max.gap}. If no subject has samples at two times, tiles are
#' one unit of time wide, such as a day for \code{Date} times. A visit fills
#' its own place on the axis, and a visit without a sample stays blank,
#' whatever \code{max.gap} is; a band of \code{events} then covers its first
#' and last visit completely. A tick below the tile marks the time of its
#' sample. Samples without a value of \code{colour.by} are grey.
#'
#' \code{events} of all subjects are drawn behind the tiles, so that they
#' hide no sample: bands in grey with black edges, and black lines. They are
#' seen above, between and below the rows, and where a row is blank. Their
#' lines are broken at the height of the ticks, so that every black mark
#' there is a sample. Events of single subjects are drawn over the tiles of
#' their row, as boxes and markers.
#'
#' Between two samples, a tile shows the value of the nearest one, not a
#' measurement: the place where the colour changes is not the time of the
#' change. Each row is one subject, so the plot has no summary over subjects.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @name plotSwimmer
#'
#' @examples
#' data("hitchip1006", package = "miaTime")
#' tse <- hitchip1006
#' tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 3))]
#' plotSwimmer(tse, time.col = "time", group = "subject",
#'     colour.by = "bmi_group") +
#'     ggplot2::labs(x = "Time from the first sample (months)", y = "Subject",
#'         colour = "BMI group")
#'
#' # Mark gaps longer than a month
#' plotSwimmer(tse, time.col = "time", group = "subject", max.gap = 1,
#'     missing = "show") +
#'     ggplot2::labs(x = "Time from the first sample (months)", y = "Subject")
#'
#' # Perturbations of three bioreactors run on the same schedule
#' data("minimalgut", package = "miaTime")
#' tse <- minimalgut
#' events <- data.frame(
#'     start = c(0, 152, 432),
#'     end = c(24, NA, 436),
#'     label = c("batch", "Blautia added", "double dilution rate"))
#' plotSwimmer(tse, time.col = "Time.hr", group = "StudyIdentifier",
#'     events = events) +
#'     ggplot2::labs(x = "Time (h)", y = NULL)
#'
#' # Butyrate over the same schedule, each tile coloured by its sample
#' plotSwimmer(tse, time.col = "Time.hr", group = "StudyIdentifier",
#'     colour.by = "Butyrate", events = events, layout = "tile") +
#'     ggplot2::labs(x = "Time (h)", y = NULL)
#'
#' # Which samples have species counts, short-chain fatty acids and
#' # optical density
#' cd <- SummarizedExperiment::colData(tse)
#' od <- !is.na(cd$OpticalDensity)
#' mae <- MultiAssayExperiment::MultiAssayExperiment(
#'     experiments = list(
#'         species = tse,
#'         SCFA = SummarizedExperiment::SummarizedExperiment(
#'             t(as.matrix(cd[, c("Acetate", "Butyrate", "Propionate")]))),
#'         density = SummarizedExperiment::SummarizedExperiment(
#'             t(as.matrix(cd[od, "OpticalDensity", drop = FALSE])))),
#'     colData = cd)
#' plotSwimmer(mae, time.col = "Time.hr", group = "StudyIdentifier") +
#'     ggplot2::labs(x = "Time (h)", y = NULL, colour = "Measured")
#'
#' # Enterotype of 20 women on each day. With max.gap = 1, days without a
#' # profile, whose enterotype is "NA", stay blank
#' data("temporalMicrobiome20", package = "miaTime")
#' tse <- temporalMicrobiome20
#' tse <- tse[, !is.na(tse$day) & tse$enterotype != "NA"]
#' plotSwimmer(tse, time.col = "day", group = "person_id",
#'     colour.by = "enterotype", max.gap = 1, layout = "tile") +
#'     ggplot2::labs(x = "Day", y = "Person", fill = "Enterotype")
#'
#' # Events of single subjects, and gaps of more than five weeks
#' # (illustrative values, not data)
#' infants <- data.frame(infant = rep(c("A", "B", "C"), c(6, 5, 4)),
#'     week = c(0, 2, 4, 8, 12, 16, 0, 3, 6, 9, 20, 2, 5, 10, 14),
#'     type = c("1", "1", "2", "2", "3", "3", "1", "1", "2", "3", "3",
#'         "2", "2", "2", "3"))
#' se <- SummarizedExperiment::SummarizedExperiment(
#'     matrix(0, 1, nrow(infants)), colData = infants)
#' events <- data.frame(infant = c("A", "C", "A", "B", "C"),
#'     start = c(3, 6, 10, 8, 12), end = c(5, 8, NA, NA, NA),
#'     label = rep(c("antibiotics", "weaned"), c(2, 3)))
#' plotSwimmer(se, time.col = "week", group = "infant",
#'     colour.by = "type", max.gap = 5, missing = "show",
#'     events = events, layout = "tile") +
#'     ggplot2::labs(x = "Week", y = "Infant", fill = "Community type")
#'
#' # The same samples by visit. The band covers visits 2 and 3 of all infants
#' se$visit <- factor(paste0("V", c(1:6, 1:4, 6, 1:3, 5)))
#' events <- data.frame(start = c("V2", "V1"), end = c("V3", NA),
#'     label = c("antibiotics", "vaccine"))
#' plotSwimmer(se, time.col = "visit", group = "infant",
#'     colour.by = "type", missing = "show", events = events,
#'     layout = "tile") +
#'     ggplot2::labs(x = "Visit", y = "Infant", fill = "Community type")
#'
#' # Events of all infants in lanes. The one without a label has its own key
#' events <- data.frame(start = c(1, 7, 13),
#'     label = c("vaccine", NA, "vaccine"))
#' plotSwimmer(se, time.col = "week", group = "infant",
#'     colour.by = "type", events = events) +
#'     ggplot2::labs(x = "Week", y = "Infant", colour = "Community type",
#'         linetype = "Event")
#'
#' # Temporary: events behind many rows
#' events <- data.frame(start = c(7, 14, 28, 40), end = c(NA, 21, 29, NA),
#'     label = c("visit", "diet", "travel", NA))
#' plotSwimmer(tse, time.col = "day", group = "person_id",
#'     colour.by = "enterotype", max.gap = 1, events = events,
#'     layout = "tile") +
#'     ggplot2::labs(x = "Day", y = "Person", fill = "Enterotype")
NULL

#' @rdname plotSwimmer
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotSwimmer", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, group, colour.by = NULL,
            order.by = c("first", "n"), max.gap = NULL,
            missing = c("break", "show", "drop"), events = NULL,
            layout = c("lane", "tile"), ...) {
        order.by <- match.arg(order.by)
        missing <- match.arg(missing)
        layout <- match.arg(layout)
        .require_column(x, group)
        visit <- .check_longitudinal(x, time.col, group) == "visit"
        .check_column(x, colour.by)
        if (layout == "tile" && is.null(colour.by)) {
            stop("layout = 'tile' requires 'colour.by'.", call. = FALSE)
        }
        if (!visit && missing != "break" && is.null(max.gap)) {
            stop("missing = '", missing, "' requires 'max.gap' for ",
                "numeric and Date times.", call. = FALSE)
        }
        events <- .check_events(events, x, time.col, group)

        df <- as.data.frame(colData(x), optional = TRUE)
        df <- .order_time(df, time.col, group)
        df <- .break_gaps(df, time.col, group, max.gap)
        missed <- .missed_visits(df, time.col, group)

        if (missing == "drop") {
            # as.character() first: c() turns a factor into its codes.
            gapped <- unique(c(as.character(df[[group]][df$.segment > 1L]),
                missed[[group]]))
            keep <- !as.character(df[[group]]) %in% gapped
            if (!any(keep)) {
                stop("All subjects have missing samples.", call. = FALSE)
            }
            if (length(gapped)) {
                message("Removed ", length(gapped),
                    " subjects with missing samples.")
            }
            df <- df[keep, , drop = FALSE]
        }

        # Rows are grouped by subject, so each run is one subject.
        runs <- rle(as.character(df[[group]]))
        last <- cumsum(runs$lengths)
        first <- last - runs$lengths + 1L
        tnum <- .time_numeric(df[[time.col]])
        rows <- .swimmer_rows(tnum[first], tnum[last], runs$lengths,
            order.by)
        df[[group]] <- factor(df[[group]], levels = rev(runs$values[rows]))
        if (layout == "tile") {
            df <- cbind(df, .swimmer_tiles(df[[time.col]], df[[group]],
                max.gap))
        }
        # Named, so that colour in ... does not match colour.by.
        .plot_swimmer(df, time.col, group, colour.by = colour.by, missing,
            if (missing == "show") missed, events, layout, ...)
    }
)

# Order of subjects from top to bottom, given the time of their first and
# last sample and their number of samples n. Ties go to the longest
# follow-up.
.swimmer_rows <- function(first, last, n, order.by) {
    order(if (order.by == "first") first else -n, first - last)
}

# Visits without a sample after the first visit of each subject: a
# data.frame with the group and time.col columns, NULL for other times.
.missed_visits <- function(df, time.col, group) {
    time <- df[[time.col]]
    if (!is.factor(time)) {
        return(NULL)
    }
    lv <- levels(time)
    codes <- split(as.integer(time), as.character(df[[group]]))
    missed <- lapply(codes, function(cd) {
        setdiff(seq(min(cd), length(lv)), cd)
    })
    res <- data.frame(rep(names(missed), lengths(missed)),
        factor(lv[unlist(missed)], levels = lv))
    names(res) <- c(group, time.col)
    res
}

# Dashed lines across the gaps between lane segments. Segments restart at
# 1 for each subject, so a larger segment than the previous row is a gap
# within the same subject.
.gap_lines <- function(df, time.col, group) {
    i <- which(diff(df$.segment) > 0L) + 1L
    res <- df[i, c(group, time.col), drop = FALSE]
    res$.from <- df[[time.col]][i - 1L]
    res
}

# Centre (.mid, in the class of time) and width (.width) of the tile of each
# sample. Visits fill their place on the axis. Other tiles are the bars of
# plotComposition(), cut at the first and last sample of the subject, so that
# a row is as long as its lane; the only tile of a subject is not cut.
#' @importFrom stats ave
.swimmer_tiles <- function(time, subject, max.gap = NULL) {
    if (is.factor(time)) {
        return(data.frame(.mid = time, .width = rep(1, length(time))))
    }
    edges <- .bar_edges(time, subject, max.gap)
    # Widths of POSIXct times are in seconds.
    unit <- if (inherits(time, "POSIXct")) 3600 else 1
    mid <- .time_numeric(edges$.mid)
    half <- edges$.width / unit / 2
    t <- .time_numeric(time)
    first <- ave(t, as.character(subject), FUN = min)
    last <- ave(t, as.character(subject), FUN = max)
    cut <- first < last
    lower <- ifelse(cut, pmax(mid - half, first), mid - half)
    upper <- ifelse(cut, pmin(mid + half, last), mid + half)
    data.frame(.mid = .time_restore((lower + upper) / 2, time),
        .width = (upper - lower) * unit)
}

#' @importFrom ggplot2 ggplot aes .data geom_line geom_point geom_segment
#'   geom_tile labs scale_x_discrete scale_y_discrete guide_axis theme
#'   geom_blank position_nudge unit expansion waiver
.plot_swimmer <- function(df, time.col, group, colour.by = NULL,
        missing = "break", missed = NULL, events = NULL, layout = "lane",
        ...) {
    rows <- levels(df[[group]])
    tile <- layout == "tile"
    if (group %in% names(events)) {
        # Labels of events that are not drawn are not in the legend.
        events <- events[as.character(events[[group]]) %in% rows, ,
            drop = FALSE]
    }
    events <- .name_unlabelled(events)
    if (tile) {
        events <- .tile_events(events, group, rows)
    }
    p <- ggplot(df, aes(x = .data[[time.col]], y = .data[[group]]))
    # Samples or lanes set the order of the rows. The dashed lines cannot, as
    # not every subject has one.
    p <- p + if (tile) {
        list(geom_blank(), .events_behind_tiles(events, df))
    } else {
        list(.events_layer(events, "bands", group, rows),
            geom_line(aes(group = interaction(.data[[group]],
                .data$.segment))))
    }
    if (missing == "show") {
        gaps <- .gap_lines(df, time.col, group)
        if (nrow(gaps)) {
            p <- p + geom_segment(aes(x = .data$.from,
                xend = .data[[time.col]], yend = .data[[group]]),
                data = gaps, linetype = "dashed")
        }
    }
    p <- p + if (tile) {
        # Tiles cover the dashed lines except in the blank gaps. A nudge
        # keeps y discrete, so that panels may have their own rows.
        geom_tile(aes(x = .data$.mid, width = .data$.width,
            fill = .data[[colour.by]]), height = 0.65,
            position = position_nudge(y = 0.075), ...)
    } else {
        geom_point(aes(colour = if (!is.null(colour.by)) .data[[colour.by]]),
            ...)
    }
    if (!is.null(missed) && nrow(missed)) {
        missed[[group]] <- factor(missed[[group]], levels = rows)
        p <- p + geom_point(data = missed, shape = 1, colour = "grey50")
    }
    p <- p + if (tile) {
        list(.events_on_rows(events), .tile_event_scales(events),
            .tile_ticks(), labs(fill = colour.by))
    } else {
        list(.events_layer(events, "markers", group, rows),
            labs(colour = colour.by))
    }
    p <- p + labs(x = time.col, y = group)
    if (is.factor(df[[time.col]])) {
        p <- p + scale_x_discrete(drop = FALSE)
    }
    # Events behind the tiles are seen in full above the first row.
    behind <- tile && !events$on.rows &&
        !(is.null(events$bands) && is.null(events$markers))
    p <- p + scale_y_discrete(guide = guide_axis(check.overlap = TRUE),
        expand = if (behind) expansion(mult = c(0, 0.06), add = 0.6) else
            waiver()) +
        if (tile) .scale_tiles(df, colour.by) else
            # Event fills are categorical whatever colour.by is.
            list(.scale_by(df, colour.by, "colour"),
                .lane_event_fill(events, group %in% names(events)))
    p + .theme_tempoPlot() + if (tile && length(events$labels)) {
        # Side by side, the two legends are wider than a narrow plot.
        theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
    }
}

# Fill scale of the tiles, whose legend comes before that of the events.
#' @importFrom ggplot2 guide_colourbar
.scale_tiles <- function(df, colour.by) {
    v <- df[[colour.by]]
    bar <- is.numeric(v) || inherits(v, c("Date", "POSIXct", "difftime"))
    .scale_by(df, colour.by, "fill", guide = if (bar)
        guide_colourbar(order = 1) else .guide_names(order = 1))
}

# Fill scale of the events in the lane layout, which is categorical whatever
# colour.by is. With events without a label (.name_unlabelled), those are the
# last key and grey, and the keys are the labels of the bands, or of all
# events on rows of subjects.
.lane_event_fill <- function(events, on.rows) {
    label <- events[["label"]]
    filled <- if (on.rows) !is.na(label) else !is.na(events[["end"]])
    if (!is.factor(label) || !any(filled)) {
        return(.scale_categorical("fill"))
    }
    .scale_categorical("fill", grey = .no_label,
        limits = .levels_of(label[filled]))
}

# Ticks at the sampling times below the tiles: tiles without a width. They
# are thin, as samples may be close together.
#' @importFrom ggplot2 geom_tile position_nudge
.tile_ticks <- function(data = NULL, ..., colour = "black", linewidth = 0.2) {
    geom_tile(..., data = data, width = 0, height = 0.15, linejoin = "bevel",
        position = position_nudge(y = -0.325), colour = colour,
        linewidth = linewidth)
}

# Events for the tile layout: the bands and markers with their positions,
# their labels in legend order, and whether they are on rows of subjects.
.tile_events <- function(events, group, rows) {
    drawn <- lapply(c(bands = "bands", markers = "markers"), function(what) {
        layer <- .events_layer(events, what, group, rows)
        if (length(layer)) layer[[1L]]$data
    })
    # A visit is as wide as its tile.
    if (is.factor(events$start) && !is.null(drawn$bands)) {
        drawn$bands$.start <- drawn$bands$.start - 0.5
        drawn$bands$.end <- drawn$bands$.end + 0.5
    }
    c(drawn, list(labels = .levels_of(events[["label"]]),
        on.rows = group %in% names(events)))
}

# Events that cross all rows, behind the tiles, so that they hide no sample:
# grey bands with black edges, and lines. label sets the line type. The lines
# are covered in white at the height of the ticks, in the rows of df, as a
# tick on a line would not be seen. The grey is drawn over the cover, which
# would else be a gap in the band.
#' @importFrom ggplot2 aes .data geom_rect geom_vline
.events_behind_tiles <- function(events, df) {
    bands <- events$bands
    markers <- events$markers
    if (events$on.rows || is.null(bands) && is.null(markers)) {
        return(list())
    }
    labelled <- length(events$labels) > 0L
    band <- function(...) {
        geom_rect(aes(xmin = .data$.start, xmax = .data$.end,
            ymin = .data$.ymin, ymax = .data$.ymax,
            linetype = if (labelled) .data$label), data = bands,
            inherit.aes = FALSE, linewidth = 0.3, ...)
    }
    # Without NULL, which would drop the class of times in c().
    lines <- unique(do.call(c, Filter(length,
        list(bands$.start, bands$.end, markers$.start))))
    # From the rows of df, so that each panel covers its own subjects.
    n <- nrow(df)
    cover <- df[rep(seq_len(n), length(lines)), , drop = FALSE]
    cover$.line <- rep(lines, each = n)
    list(if (!is.null(bands)) band(fill = NA, colour = "black"),
        if (!is.null(markers)) geom_vline(aes(xintercept = .data$.start,
            linetype = if (labelled) .data$label), data = markers,
            colour = "black", linewidth = 0.3),
        .tile_ticks(cover, aes(x = .data$.line), colour = "white",
            linewidth = 0.9),
        if (!is.null(bands)) band(fill = "grey50", colour = NA, alpha = 0.3))
}

# Events of single subjects over the tiles of their row, in black on a white
# edge, visible on every fill: boxes for bands, which end above the ticks,
# and markers for single times. label sets the line type and the shape.
#' @importFrom ggplot2 aes .data geom_point geom_rect
.events_on_rows <- function(events) {
    if (!events$on.rows) {
        return(list())
    }
    bands <- events$bands
    markers <- events$markers
    labelled <- length(events$labels) > 0L
    res <- list()
    if (!is.null(bands)) {
        box <- function(mapping, ...) {
            geom_rect(mapping, data = bands, inherit.aes = FALSE, fill = NA,
                ...)
        }
        # The white edge is narrow, as it hides the tiles in a short band.
        res <- list(
            box(aes(xmin = .data$.start, xmax = .data$.end,
                ymin = .data$.ymin + 0.15, ymax = .data$.ymax),
                colour = "white", linewidth = 0.5),
            box(aes(xmin = .data$.start, xmax = .data$.end,
                ymin = .data$.ymin + 0.15, ymax = .data$.ymax,
                linetype = if (labelled) .data$label), colour = "black",
                linewidth = 0.3))
    }
    if (!is.null(markers)) {
        mark <- function(...) {
            geom_point(aes(x = .data$.start, y = .data$.y,
                shape = if (labelled) .data$label), data = markers,
                inherit.aes = FALSE, size = 2, ...)
        }
        fixed <- if (!labelled) list(shape = 25)
        res <- c(res, list(
            do.call(mark, c(list(colour = "white", fill = "white",
                stroke = 1.5, show.legend = FALSE), fixed)),
            do.call(mark, c(list(colour = "black", fill = "black",
                stroke = 0.5), fixed))))
    }
    res
}

# Scales of the events in the tile layout. The same limits give the line
# types and the shapes one common legend.
#' @importFrom ggplot2 labs scale_linetype_discrete scale_shape_manual
.tile_event_scales <- function(events) {
    labels <- events$labels
    if (length(labels) == 0L) {
        return(list())
    }
    lines <- !events$on.rows || !is.null(events$bands)
    shapes <- events$on.rows && !is.null(events$markers)
    c(if (lines) list(labs(linetype = "event"),
            scale_linetype_discrete(limits = labels,
                guide = .guide_names())),
        if (shapes) list(labs(shape = "event"),
            scale_shape_manual(limits = labels,
                values = c(25, 23, 22, 24, 8, 4, 3, 7, 9, 10, 12, 13, 14, 11),
                guide = .guide_names())))
}

#' @rdname plotSwimmer
#' @importFrom MultiAssayExperiment sampleMap
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotSwimmer", signature = c(x = "MultiAssayExperiment"),
    function(x, time.col, group, order.by = c("first", "n"), ...) {
        order.by <- match.arg(order.by)
        own <- intersect(names(list(...)),
            c("colour.by", "max.gap", "missing", "events", "layout"))
        if (length(own)) {
            stop("'", own[1L], "' is not available for a ",
                "MultiAssayExperiment.", call. = FALSE)
        }
        .require_column(x, time.col)
        .require_column(x, group)
        cd <- colData(x)
        time <- cd[[time.col]]
        .time_type(time)
        map <- as.data.frame(sampleMap(x))
        exps <- levels(factor(map$assay))
        df <- data.frame(.primary = map$primary,
            .experiment = factor(map$assay, levels = exps))
        df[[time.col]] <- time[match(df$.primary, rownames(cd))]
        df[[group]] <- as.character(cd[[group]])[match(df$.primary,
            rownames(cd))]
        df <- df[!is.na(df[[group]]) & !is.na(df[[time.col]]), ,
            drop = FALSE]

        # Order subjects as the SummarizedExperiment method does.
        tnum <- .time_numeric(time)
        subject <- as.character(cd[[group]])
        first <- tapply(tnum, subject, min)
        rows <- rev(names(first)[.swimmer_rows(first,
            tapply(tnum, subject, max), tapply(tnum, subject, length),
            order.by)])
        df$.row <- match(df[[group]], rows)
        k <- length(exps)
        offset <- if (k == 1L) 0 else seq(0.3, -0.3, length.out = k)
        df$.y <- df$.row + offset[as.integer(df$.experiment)]
        .plot_swimmer_mae(df, time.col, group, rows, ...)
    }
)

#' @importFrom ggplot2 ggplot aes .data geom_line geom_point labs
#'   scale_y_continuous scale_x_discrete guide_axis
.plot_swimmer_mae <- function(df, time.col, group, rows, ...) {
    p <- ggplot(df, aes(x = .data[[time.col]], y = .data$.y,
            colour = .data$.experiment)) +
        geom_line(aes(group = interaction(.data$.row,
            .data$.experiment)), alpha = 0.4) +
        geom_point(...) +
        scale_y_continuous(breaks = seq_along(rows), labels = rows,
            guide = guide_axis(check.overlap = TRUE)) +
        labs(x = time.col, y = group, colour = "experiment") +
        .scale_categorical("colour") + .theme_tempoPlot()
    if (is.factor(df[[time.col]])) {
        p <- p + scale_x_discrete(drop = FALSE)
    }
    p
}
