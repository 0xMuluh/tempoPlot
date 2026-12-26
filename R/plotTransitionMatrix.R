#' Plot transitions between states, pooled or visit by visit
#'
#' \code{plotTransitionMatrix()} counts the transitions between the states
#' of consecutive samples of each subject and draws them as a state by
#' state matrix, as a graph of states joined by arrows, or as the states at
#' each visit joined by lines to those at the next visit.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param state.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains the state of each sample, such as a
#'   community type or the dominant taxon.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits. Time differences, as in
#'   \code{max.gap}, are in days for \code{Date} and hours for
#'   \code{POSIXct} times. \code{layout = "visits"} needs a factor of
#'   visits, with one sample per subject and visit.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects.
#'
#' @param as.relative \code{Logical scalar}. Shows the share of transitions
#'   from each state (\code{TRUE}) or the counts (\code{FALSE}). With
#'   \code{layout = "visits"}, the width of a line is always the count, and
#'   \code{TRUE} adds the share as its grey.
#'   (Default: \code{TRUE})
#'
#' @param layout \code{Character scalar}. Draws a state by state matrix
#'   (\code{"matrix"}), the states on a circle joined by arrows
#'   (\code{"graph"}), or the states at each visit joined by lines
#'   (\code{"visits"}). (Default: \code{"matrix"})
#'
#' @param facet.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that splits the transitions into panels. Each
#'   transition takes the value of its later sample; a transition to a
#'   sample without a value is left out. With \code{layout = "visits"}, it
#'   must be the same for all samples of a subject, and samples without a
#'   value are left out.
#'   (Default: \code{NULL})
#'
#' @param max.gap \code{Numeric scalar}. Skips the transitions between
#'   consecutive samples of a subject that are further apart than this, in
#'   \code{time.col} units. For visits, \code{NULL} skips transitions
#'   across visits without a sample; otherwise \code{NULL} counts all of
#'   them. \code{layout = "visits"} joins neighbouring visits only and takes
#'   no value above 1. (Default: \code{NULL})
#'
#' @param min.flow \code{Integer scalar}. Hides the lines of
#'   \code{layout = "visits"} followed by fewer subjects than this. Circles
#'   and shares still count all subjects. (Default: \code{1})
#'
#' @param expected \code{Logical scalar}. Colours the cells of
#'   \code{layout = "matrix"} by the number of observed transitions divided
#'   by the number expected from the row and column totals, instead of the
#'   share or count. The ratio is the same for shares and counts, so
#'   \code{as.relative} has no effect. (Default: \code{FALSE})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_tile]{geom_tile}}, or to
#'   \code{\link[ggplot2:geom_segment]{geom_curve}} for the arrows of
#'   \code{layout = "graph"}, or to
#'   \code{\link[ggplot2:geom_segment]{geom_segment}} for the lines of
#'   \code{layout = "visits"}.
#'
#' @details
#' Rows are the state before a transition and columns the state after it;
#' the diagonal holds the samples that stayed in their state. Samples with a
#' missing state break the chain: no transition is counted to or from them.
#' In the matrix of shares, the names of the rows give the number of
#' transitions from each state (n), in the order of the panels with
#' \code{facet.by}.
#'
#' With \code{expected = TRUE}, the colour of a cell is the number of
#' observed transitions divided by the expected number, on a log scale
#' centred on 1. Expected is the number if the state after did not depend on
#' the state before: the total of the row times the total of the column,
#' divided by all transitions in the panel. Each cell gives the observed
#' number and, in brackets, the expected one. If none was observed although
#' some were expected, the ratio is 0, which has no place on a log scale;
#' the cell is white with a blue edge. White is not the middle of the scale
#' here: these ratios are the lowest of all, below the darkest blue. Where
#' less than one transition was expected, a single one makes the ratio large
#' and a 0 means little, so these cells are pale, their numbers are grey, and
#' the colour scale does not stretch to their ratios. If the row or the column
#' has no transitions at all, there is no ratio, and the cell is dark grey
#' without a number. With \code{facet.by}, the title of a panel gives its
#' number of transitions (n). Hou et al. (2022,
#' doi:10.1128/spectrum.00129-22, Fig. 4A) also give observed and expected
#' frequencies of staying in a state, but expect the square of the share of
#' the state before.
#'
#' The numbers in the cells do not shrink. In a plot 89 mm wide with text of
#' 7 points, there is room for about ten columns, counted over the panels
#' side by side, and for about eight if an expected number is below 0.1.
#' With more states or panels the numbers overlap; make the plot larger.
#'
#' This ratio describes the table; it is not a test. The totals know nothing
#' of the subjects, and the transitions of one subject are not independent.
#' A subject who stays in one state adds to the diagonal with every sample.
#' The diagonal is therefore above 1 as soon as subjects differ from each
#' other for good, although nothing else is going on, and a few subjects
#' with many samples can make up most of it. Read each ratio with its
#' numbers: one transition where 0.1 was expected is a ratio of 10. A ratio
#' cannot be larger than all transitions divided by the total of its row, or
#' of its column. For a state that holds half of them the limit is 2, so do
#' not compare the ratios of common and rare states.
#'
#' In the graph, as in the state diagrams of Gajer et al. (2012,
#' doi:10.1126/scitranslmed.3003605, Fig. 5), the width of an arrow is the
#' share (or count) of transitions from one state to another. An arrow
#' starts and ends at the edge of the states it joins, and the two arrows
#' between a pair of states bend to opposite sides. The size of a
#' state is the number of transitions from it, and its fill the share that
#' stayed in it.
#'
#' With \code{layout = "visits"}, as in Stewart et al. (2018,
#' doi:10.1038/s41586-018-0617-x, Fig. 1c), a circle is a state at a visit
#' and its area the number of subjects in it. The row n gives the subjects
#' with a state at each visit. When subjects leave the study, circles
#' shrink although no state fades, so compare them with n. The width of a
#' line is the number of subjects who go from one state to another, or stay,
#' between two visits. Lines too thin to be seen are drawn a little wider,
#' so lines of very few subjects can look alike. The grey of a line is the
#' share of these subjects in all transitions from the same state at the
#' same visit, in the same panel. Subjects without a state at the next visit
#' are not in this denominator. Some papers divide by all transitions
#' between the two visits instead. The caption gives the number of lines and
#' transitions hidden by \code{min.flow}. Circles and lines are smaller with
#' more states, visits or panels.
#'
#' Lines that meet at a circle are not the path of any one subject; for
#' paths, use \code{\link{plotAlluvial}}. The order of the states, which is
#' that of the factor levels with \code{"Other"} last, decides which lines
#' cross. Visits are evenly spaced, whatever the time between them. States
#' depend on sequencing depth and on the method that assigned them, so some
#' transitions may be errors of assignment.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @name plotTransitionMatrix
#'
#' @examples
#' # Dominant genus of each sample: the four most common and "Other"
#' data("hitchip1006", package = "miaTime")
#' tse <- mia::addDominant(hitchip1006, name = "dominant", n = 4)
#' plotTransitionMatrix(tse, state.col = "dominant", time.col = "time",
#'     group = "subject") +
#'     ggplot2::labs(x = "dominant genus after", y = "dominant genus before")
#'
#' # Counts by sex
#' plotTransitionMatrix(tse, state.col = "dominant", time.col = "time",
#'     group = "subject", as.relative = FALSE, facet.by = "sex") +
#'     ggplot2::labs(x = "dominant genus after", y = "dominant genus before")
#'
#' # The same transitions as a graph
#' plotTransitionMatrix(tse, state.col = "dominant", time.col = "time",
#'     group = "subject", layout = "graph") +
#'     ggplot2::labs(title = "Dominant genus")
#'
#' # Visit by visit, in the order in which each subject was sampled
#' data("Kumaraswamy2024", package = "miaTime")
#' tse <- mia::addDominant(Kumaraswamy2024, assay.type = "signal",
#'     name = "dominant", n = 4)
#' tse$visit <- factor(tse$timepoint)
#' plotTransitionMatrix(tse, state.col = "dominant", time.col = "visit",
#'     group = "subject", layout = "visits") +
#'     ggplot2::labs(x = "sampling round", y = "dominant genus")
#'
#' # Lines followed by one subject are hidden
#' plotTransitionMatrix(tse, state.col = "dominant", time.col = "visit",
#'     group = "subject", layout = "visits", min.flow = 2) +
#'     ggplot2::labs(x = "sampling round", y = "dominant genus")
#'
#' # Community types by diet group
#' plotTransitionMatrix(tse, state.col = "cluster", time.col = "visit",
#'     group = "subject", layout = "visits", facet.by = "group") +
#'     ggplot2::labs(x = "sampling round", y = "community type")
#'
#' # Observed transitions against those expected from the totals
#' tse <- mia::addDominant(hitchip1006, name = "dominant", n = 4)
#' plotTransitionMatrix(tse, state.col = "dominant", time.col = "time",
#'     group = "subject", expected = TRUE) +
#'     ggplot2::labs(x = "dominant genus after", y = "dominant genus before")
#'
#' # The same by sex, with expected numbers from the totals of each panel
#' plotTransitionMatrix(tse, state.col = "dominant", time.col = "time",
#'     group = "subject", expected = TRUE, facet.by = "sex") +
#'     ggplot2::labs(x = "dominant genus after", y = "dominant genus before")
NULL

#' @rdname plotTransitionMatrix
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotTransitionMatrix", signature = c(x = "SummarizedExperiment"),
    function(x, state.col, time.col, group, as.relative = TRUE,
            layout = c("matrix", "graph", "visits"), facet.by = NULL,
            max.gap = NULL, min.flow = 1, expected = FALSE, ...) {
        layout <- match.arg(layout)
        .require_column(x, group)
        .check_longitudinal(x, time.col, group)
        .require_column(x, state.col)
        .check_column(x, facet.by)
        .check_flag(as.relative)
        .check_flag(expected)
        if (expected && layout != "matrix") {
            stop("'expected' needs layout = \"matrix\"; arrows and lines ",
                "cannot show transitions that were never observed.",
                call. = FALSE)
        }
        state <- colData(x)[[state.col]]
        if (!(is.factor(state) || is.character(state) ||
                is.logical(state))) {
            stop("'state.col' must be a factor, character or logical ",
                "column.", call. = FALSE)
        }
        .check_number(min.flow, 1)
        visits <- layout == "visits"
        if (visits) {
            .check_visit_layout(colData(x)[[time.col]], max.gap)
        } else if (min.flow > 1) {
            warning("'min.flow' is used only with layout = \"visits\".",
                call. = FALSE)
        }

        cols <- unique(c(time.col, group, state.col, facet.by))
        df <- as.data.frame(colData(x)[, cols, drop = FALSE],
            optional = TRUE)
        df$.by <- if (is.null(facet.by)) "" else
            .group_factor(x, facet.by, "facet.by")
        if (visits && !is.null(facet.by)) {
            df <- df[!is.na(df$.by), , drop = FALSE]
            .check_one_panel(df, group, facet.by)
        }
        df <- .order_time(df, time.col, group)
        df <- .break_gaps(df, time.col, group, max.gap)
        tab <- .count_transitions(df, state.col, group, facet.by,
            as.relative, if (visits) time.col)
        if (visits) {
            .plot_transition_visits(df, tab, state.col, time.col, facet.by,
                as.relative, min.flow, ...)
        } else if (layout == "graph") {
            .plot_transition_graph(tab, state.col, facet.by, as.relative,
                ...)
        } else if (expected) {
            .plot_transition_expected(tab, state.col, facet.by, ...)
        } else {
            .plot_transition_matrix(tab, state.col, facet.by, as.relative,
                ...)
        }
    }
)

# Error unless time is a factor of visits and no line would skip a visit.
.check_visit_layout <- function(time, max.gap) {
    if (!is.factor(time)) {
        stop("layout = \"visits\" needs 'time.col' to be a factor of ",
            "visits; use factor(x, levels = c(...)).", call. = FALSE)
    }
    if (isTRUE(max.gap > 1)) {
        stop("'max.gap' must not be above 1 with layout = \"visits\", ",
            "where lines join neighbouring visits only.", call. = FALSE)
    }
}

# Error if the panel .by changes between the samples of a subject.
.check_one_panel <- function(df, group, facet.by) {
    changes <- sum(rowSums(table(df[[group]], df$.by) > 0) > 1)
    if (changes > 0L) {
        stop("'facet.by' must be the same for all samples of a subject with ",
            "layout = \"visits\"; '", facet.by, "' changes within ", changes,
            " subjects.", call. = FALSE)
    }
}

# Count transitions between consecutive samples of each subject, within a
# gap segment from .break_gaps(). Column .by of df is the panel. Returns one
# row per from-to pair (and panel), with columns from, to, n and value
# (count or share of the from row). With time.col, a factor, transitions
# are counted for each visit they start from, in column .visit. Attribute
# "subjects" is the number of subjects with a transition.
.count_transitions <- function(df, state.col, group, facet.by,
        as.relative, time.col = NULL) {
    state <- df[[state.col]]
    lv <- if (is.factor(state)) levels(state) else .levels_of(state)
    i <- .next_in_subject(df[[group]], segment = df$.segment)
    i <- i[!is.na(state[i]) & !is.na(state[i + 1L]) & !is.na(df$.by[i + 1L])]
    if (length(i) == 0L) {
        stop("No subject has two consecutive samples with a state",
            if (!is.null(facet.by)) paste0(" and a value of '", facet.by,
                "'"), ".", call. = FALSE)
    }
    tr <- data.frame(
        from = factor(as.character(state[i]), levels = lv),
        to = factor(as.character(state[i + 1L]), levels = lv),
        by = factor(df$.by[i + 1L]))
    if (!is.null(time.col)) {
        tr$.visit <- factor(df[[time.col]][i])
    }
    tab <- as.data.frame(table(tr), responseName = "n")
    tab$value <- tab$n
    if (as.relative) {
        total <- ave(tab$n, tab[setdiff(names(tr), "to")], FUN = sum)
        tab$value <- ifelse(total > 0, tab$n / total, NA_real_)
    }
    if (!is.null(facet.by)) {
        names(tab)[names(tab) == "by"] <- facet.by
    }
    attr(tab, "subjects") <- length(unique(df[[group]][i]))
    tab
}

#' @importFrom ggplot2 ggplot aes .data geom_tile geom_text labs
#'   facet_wrap vars scale_y_discrete theme element_text waiver
.plot_transition_matrix <- function(df, state.col, facet.by, as.relative,
        ...) {
    label <- if (as.relative) sprintf("%.2f", df$value) else df$n
    df$.label <- ifelse(df$n > 0, label, "")
    # White labels on the dark lower half of the sequential scale.
    light <- df$value >= mean(range(df$value, na.rm = TRUE))
    df$.text <- ifelse(light %in% TRUE, "black", "white")
    before <- paste(state.col, "before")
    rows <- waiver()
    if (as.relative) {
        # The transitions each row of shares is based on, panel by panel.
        by <- if (is.null(facet.by)) rep("", nrow(df)) else df[[facet.by]]
        n <- tapply(df$n, list(df$from, by), sum)
        rows <- paste0(rownames(n), " (n = ",
            apply(n, 1L, paste, collapse = ", "), ")")
        names(rows) <- rownames(n)
        if (!is.null(facet.by)) {
            before <- paste0(before, " (n: ",
                paste(colnames(n), collapse = ", "), ")")
        }
    }
    p <- ggplot(df, aes(x = .data$to, y = .data$from)) +
        geom_tile(aes(fill = .data$value), ...) +
        geom_text(aes(label = .data$.label, colour = I(.data$.text)),
            size = .text_size()) +
        scale_y_discrete(limits = rev, labels = rows) +
        .scale_sequential("fill",
            breaks = if (as.relative) waiver() else .whole_breaks) +
        labs(x = paste(state.col, "after"), y = before,
            fill = if (as.relative) "share" else "count") +
        .theme_tempoPlot() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
    if (!is.null(facet.by)) {
        p <- p + facet_wrap(vars(.data[[facet.by]]))
    }
    p
}

# The transition table df with fill the observed over the expected number of
# transitions, on a log2 scale centred on a ratio of 1. A ratio of 0, often
# of a small expected number, gets no colour of the scale but an edge; a
# missing ratio has the colour of missing values. Cells with less than one
# expected transition are pale, with grey numbers, and end at the colours of
# the others. The legend stands at the right, which leaves the height to the
# two lines of text in each cell, and long names are broken, those of the
# columns only if there is room.
#' @importFrom ggplot2 ggplot aes .data geom_tile geom_text labs
#'   facet_wrap vars scale_x_discrete scale_y_discrete theme element_text
#'   element_blank waiver as_labeller
#' @importFrom grDevices n2mfrow
#' @importFrom stats setNames
.plot_transition_expected <- function(df, state.col, facet.by, ...) {
    subjects <- attr(df, "subjects")
    by <- if (is.null(facet.by)) rep("", nrow(df)) else df[[facet.by]]
    n <- as.numeric(df$n)
    from <- ave(n, df$from, by, FUN = sum)
    to <- ave(n, df$to, by, FUN = sum)
    df$.expected <- from * to / ave(n, by, FUN = sum)
    some <- df$.expected > 0
    zero <- some & df$n == 0
    # As written in the cell, so that none with "1.0" is pale.
    weak <- some & as.numeric(sprintf("%.1f", df$.expected)) < 1
    df$value <- ifelse(some, n / df$.expected, NA_real_)
    .warn_fixed_ratios(df, by, facet.by)

    # At least from 1/2 to 2, so that small differences stay pale.
    seen <- df$n > 0
    ends <- if (any(seen & !weak)) seen & !weak else seen
    end <- max(1, abs(log2(df$value[ends])))
    df$.log <- ifelse(zero, NA_real_, pmax(-end, pmin(end, log2(df$value))))
    df$.label <- ifelse(some, paste0(df$n, "\n(",
        .expected_label(df$.expected), ")"), "")
    dark <- abs(df$.log) > 0.8 * end
    df$.text <- ifelse(weak, "grey40", ifelse(dark %in% TRUE, "white",
        "black"))
    df$.alpha <- ifelse(weak, 0.35, 1)
    # The same paleness on white, as alpha does not change edges.
    df$.edge <- ifelse(weak, "#A6CEE4", .okabe_ito[[1L]])
    panels <- !is.null(facet.by)
    columns <- nlevels(df$to) * max(n2mfrow(length(unique(by))))
    notes <- c(if (any(zero))
        "White with a blue edge: 0 observed, a ratio below the scale.",
        if (!all(some)) "Dark grey: 0 expected.")
    caption <- c("Cells: observed transitions (expected in brackets).",
        paste0("Expected: row total x column total / all transitions",
            if (panels) " in the panel (n)", "."),
        paste0(sum(df$n), ngettext(sum(df$n), " transition",
                " transitions"),
            " of ", subjects, ngettext(subjects, " subject", " subjects"),
            if (panels) " in all panels", "."),
        if (length(notes) > 0L) paste(notes, collapse = " "),
        if (any(weak)) paste("Pale with grey numbers: less than 1 expected;",
            "colours not to scale."))
    p <- ggplot(df, aes(x = .data$to, y = .data$from)) +
        geom_tile(aes(fill = .data$.log, alpha = I(.data$.alpha)),
            data = df[!zero, , drop = FALSE], ...) +
        geom_tile(aes(colour = I(.data$.edge)),
            data = df[zero, , drop = FALSE], fill = "white",
            linewidth = 0.045 * .base_size(), width = 0.97, height = 0.96) +
        geom_text(aes(label = .data$.label, colour = I(.data$.text)),
            size = .text_size(), lineheight = 0.9) +
        scale_x_discrete(labels = if (columns <= 6) .wrap_even else
            waiver()) +
        scale_y_discrete(limits = rev, labels = .wrap_even) +
        .scale_diverging("fill", limits = c(-end, end),
            breaks = .log2_breaks(end), labels = .log2_labels) +
        labs(x = paste(state.col, "after"), y = paste(state.col, "before"),
            fill = "observed /\nexpected",
            caption = paste(caption, collapse = "\n")) +
        .theme_tempoPlot() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
            panel.grid = element_blank(), legend.position = "right",
            plot.caption = element_text(hjust = 0),
            plot.caption.position = "plot")
    if (panels) {
        # The transitions behind the ratios of each panel.
        n <- tapply(df$n, by, sum)
        strips <- setNames(paste0(names(n), " (n = ", n, ")"), names(n))
        p <- p + facet_wrap(vars(.data[[facet.by]]),
            labeller = as_labeller(strips))
    }
    p
}

# If all transitions of a panel start in one state, or all end in one, the
# observed numbers are the expected ones, whatever the subjects do.
.warn_fixed_ratios <- function(df, by, facet.by) {
    states <- function(x) {
        tapply(as.character(x)[df$n > 0], by[df$n > 0], function(s)
            length(unique(s)))
    }
    fixed <- pmin(states(df$from), states(df$to)) == 1
    if (any(fixed)) {
        warning("All transitions start in one state, or all end in one",
            if (!is.null(facet.by)) paste0(", where '", facet.by, "' is ",
                paste(names(fixed)[fixed], collapse = ", ")),
            "; the ratios there are 1 whatever the subjects do.",
            call. = FALSE)
    }
}

# Expected numbers with one decimal below 10, and never 0.
.expected_label <- function(x) {
    ifelse(x < 0.05, "<0.1", sprintf(ifelse(x < 9.95, "%.1f", "%.0f"), x))
}

# Up to five breaks of a log2 scale from -end to end, evenly spaced from 0,
# and their labels as ratios: 1/4, 1/2, 1, 2, 4.
.log2_breaks <- function(end) {
    step <- max(1, ceiling(floor(end) / 2))
    step * seq(-(end %/% step), end %/% step)
}

.log2_labels <- function(x) {
    ifelse(x < 0, paste0("1/", 2^-x), 2^x)
}

# The states of the transition table df on a circle, clockwise from the
# top: an arrow for each transition between two states, its width the
# value; each state sized by the transitions from it and filled by the
# share that stayed. The legends stand at the right, which leaves the
# height to the circle; the scales leave room for the names around it.
# Lines and states grow with the text.
#' @importFrom ggplot2 ggplot aes .data geom_point labs facet_wrap vars theme
#'   element_blank arrow unit coord_equal scale_linewidth_continuous
#'   scale_size_area scale_x_continuous scale_y_continuous expansion
#'   expand_limits waiver
#' @importFrom utils modifyList
.plot_transition_graph <- function(df, state.col, facet.by, as.relative,
        ...) {
    lv <- levels(df$from)
    k <- .base_size() / 11
    angle <- pi / 2 - 2 * pi * (seq_along(lv) - 1L) / length(lv)
    by <- if (is.null(facet.by)) "" else df[[facet.by]]
    df$.out <- ave(df$n, df$from, by, FUN = sum)
    # Radius (mm) of each state, by the area scale of the points below; a
    # state without transitions from it has no point.
    size <- 10 * k * sqrt(df$.out / max(df$.out))
    df$.gap <- ifelse(df$.out > 0, .node_radius(size, 0.5), 0)
    i <- as.integer(df$from)
    j <- as.integer(df$to)
    df$.x <- cos(angle[i])
    df$.y <- sin(angle[i])
    df$.xend <- cos(angle[j])
    df$.yend <- sin(angle[j])
    df$.gap_end <- df$.gap[match(paste(j, by), paste(i, by))]
    nodes <- df[i == j & df$.out > 0, , drop = FALSE]
    nodes$.stay <- nodes$n / nodes$.out
    edges <- df[i != j & df$n > 0, , drop = FALSE]
    p <- ggplot() +
        do.call(.geom_arrow, modifyList(list(mapping = aes(x = .data$.x,
                y = .data$.y, xend = .data$.xend, yend = .data$.yend,
                linewidth = .data$value, gap = .data$.gap,
                gap_end = .data$.gap_end), data = edges,
            curvature = .circle_curvature(length(lv)), outline = 0.8 * k,
            colour = "grey40",
            arrow = arrow(length = unit(0.2 * k, "cm"), type = "closed")),
            list(...))) +
        geom_point(aes(x = .data$.x, y = .data$.y, size = .data$.out,
            fill = .data$.stay), data = nodes, shape = 21, stroke = 0.5,
            colour = "grey20") +
        .state_names(lv, angle, vapply(split(df$.gap, df$from), max, 1)) +
        expand_limits(x = c(1.2 * cos(angle), -1, 1),
            y = c(1.2 * sin(angle), -1, 1)) +
        scale_linewidth_continuous(range = c(0.3, 2) * k,
            breaks = if (as.relative) waiver() else .whole_breaks) +
        scale_size_area(max_size = 10 * k, breaks = .few_breaks) +
        .scale_sequential("fill", limits = c(0, 1)) +
        scale_x_continuous(expand = expansion(mult = 0.7)) +
        scale_y_continuous(expand = expansion(mult = 0.25)) +
        coord_equal(clip = "off") +
        labs(linewidth = if (as.relative) "share" else "count",
            size = "transitions from", fill = "stayed",
            title = state.col) +
        .theme_tempoPlot() +
        theme(axis.title = element_blank(), axis.text = element_blank(),
            axis.ticks = element_blank(), panel.grid = element_blank(),
            legend.position = "right", legend.box = "vertical",
            legend.spacing.y = unit(0, "pt"))
    if (!is.null(facet.by)) {
        p <- p + facet_wrap(vars(.data[[facet.by]]))
    }
    p
}

# The states of the samples df at each visit as circles, sized by their
# subjects, joined by a line for each row of the transition table tab with
# at least min.flow subjects. Below the states stands the number of subjects
# at each visit: panels share their axes, so that the labels of the visits
# cannot hold it. Circles are smaller with more rows, visits and panels, so
# that they leave room for the lines between them. The thickest line is such
# that no line is wider than half of the circles it joins, except for the
# smallest width, at which a line of one subject can still be seen.
#' @importFrom ggplot2 ggplot aes .data geom_segment geom_point geom_text
#'   labs facet_wrap vars theme element_blank element_text guide_legend
#'   scale_colour_gradient continuous_scale scale_size_area
#'   scale_x_discrete scale_y_discrete
#' @importFrom grDevices n2mfrow
#' @importFrom stats setNames
#' @importFrom utils modifyList
.plot_transition_visits <- function(df, tab, state.col, time.col, facet.by,
        as.relative, min.flow, ...) {
    df <- df[!is.na(df[[state.col]]), , drop = FALSE]
    states <- .state_levels(df[[state.col]])
    visits <- levels(df[[time.col]])
    panels <- if (is.null(facet.by)) "" else levels(factor(df$.by))
    # Rows from bottom to top
    rows <- c(".n", rev(states))
    seen <- data.frame(.visit = df[[time.col]],
        .state = factor(as.character(df[[state.col]]), levels = states),
        .by = factor(df$.by, levels = panels))
    nodes <- as.data.frame(table(seen), responseName = ".n")
    nodes <- nodes[nodes$.n > 0, , drop = FALSE]
    nodes$.y <- factor(as.character(nodes$.state), levels = rows)
    total <- as.data.frame(table(seen[c(".visit", ".by")]),
        responseName = ".n")
    total$.y <- factor(".n", levels = rows)

    lines <- tab[tab$n > 0, , drop = FALSE]
    lines$.next <- factor(visits[match(lines$.visit, visits) + 1L],
        levels = visits)
    lines$.visit <- factor(as.character(lines$.visit), levels = visits)
    lines$.y <- factor(as.character(lines$from), levels = rows)
    lines$.yend <- factor(as.character(lines$to), levels = rows)
    hide <- lines$n < min.flow
    if (all(hide)) {
        stop("'min.flow' hides every line; the largest line has ",
            max(lines$n), " subjects.", call. = FALSE)
    }
    hidden <- paste0(sum(hide), " of ", length(hide), " lines, followed by ",
        "fewer than ", min.flow, " subjects (", sum(lines$n[hide]), " of ",
        sum(lines$n), " transitions).")
    if (any(hide)) {
        message("Hid ", hidden)
    }
    lines <- lines[!hide, , drop = FALSE]
    # Thin lines are drawn on thick ones.
    lines <- lines[order(-lines$n), , drop = FALSE]
    if (!is.null(facet.by)) {
        nodes[[facet.by]] <- nodes$.by
        total[[facet.by]] <- total$.by
        lines[[facet.by]] <- factor(as.character(lines[[facet.by]]),
            levels = panels)
    }

    k <- .base_size() / 11
    # Panels are in more columns than rows, as in facet_wrap().
    wrap <- n2mfrow(length(panels))
    size <- k * min(10, 50 / length(rows) / min(wrap),
        60 / length(visits) / max(wrap))
    most <- c(max(lines$n), max(nodes$.n))
    widest <- size / 2 * sqrt(most[1L] / most[2L])
    p <- ggplot() +
        do.call(geom_segment, modifyList(c(list(mapping = aes(
                x = .data$.visit, y = .data$.y, xend = .data$.next,
                yend = .data$.yend, linewidth = .data$n,
                colour = if (as.relative) .data$value), data = lines),
            if (!as.relative) list(colour = "grey50")), list(...))) +
        geom_point(aes(x = .data$.visit, y = .data$.y, size = .data$.n,
            fill = .data$.state), data = nodes, shape = 21, stroke = 0.5,
            colour = "white") +
        geom_text(aes(x = .data$.visit, y = .data$.y, label = .data$.n),
            data = total, size = .text_size()) +
        scale_x_discrete(drop = FALSE) +
        scale_y_discrete(drop = FALSE,
            labels = setNames(c("n", .wrap_even(rev(states))), rows)) +
        continuous_scale("linewidth", limits = c(0, most[1L]),
            palette = function(x) pmax(0.25 * k, widest * x),
            breaks = .breaks_from_one,
            guide = guide_legend(order = 2,
                override.aes = list(colour = "grey50"))) +
        scale_size_area(max_size = size, limits = c(1, most[2L]),
            breaks = .breaks_from_one,
            guide = guide_legend(order = 1,
                override.aes = list(fill = "grey50"))) +
        .scale_categorical("fill", grey = .state_greys(), guide = "none") +
        labs(x = time.col, y = state.col, size = "subjects in state",
            linewidth = "subjects on line", caption = paste(c(
                paste("n: subjects with a state. Lines join those with a",
                    "state at both visits."),
                if (as.relative) paste0("Share: of all transitions from the ",
                    "same state at the same visit",
                    if (!is.null(facet.by)) " in the panel", "."),
                if (min.flow > 1) paste("Hidden:", hidden)),
                collapse = "\n")) +
        .theme_tempoPlot() +
        theme(panel.grid = element_blank(),
            plot.caption = element_text(hjust = 0),
            plot.caption.position = "plot")
    if (as.relative) {
        p <- p + scale_colour_gradient(low = "grey70", high = "grey10",
            limits = c(0, 1), breaks = c(0, 0.5, 1)) +
            labs(colour = "share")
    }
    if (!is.null(facet.by)) {
        p <- p + facet_wrap(vars(.data[[facet.by]]))
    }
    p
}

# Names broken into lines of fewer than 24 characters where possible, each
# into lines as even as the number of its lines allows.
.wrap_even <- function(x) {
    vapply(x, function(name) {
        lines <- lapply(seq_len(24L), function(w) strwrap(name, w))
        fit <- lengths(lines) == length(lines[[24L]])
        paste(lines[[which(fit)[1L]]], collapse = "\n")
    }, character(1L), USE.NAMES = FALSE)
}

# Curvature of the arrows between n states on a circle at which the ends of
# the arrows at a state are as far apart as possible, 90 / n degrees. Seen
# from a state, the others are 180 / n degrees apart, and an arrow leaves or
# arrives turned by twice the arc tangent of its curvature. Of the turns
# that do so, one close to a curvature of 0.2.
.circle_curvature <- function(n) {
    turn <- 180 / n * (2 * seq_len(n) - 1) / 4
    tan(turn[which.min(abs(turn - 24))] / 2 * pi / 180)
}

# Names of the states lv at angle on the circle, outside their points of
# the given radius (mm) and aligned away from the circle.
#' @importFrom ggplot2 aes .data layer
.state_names <- function(lv, angle, radius) {
    side <- sign(round(cos(angle), 1L))
    up <- sin(angle)
    labels <- data.frame(.label = vapply(strwrap(lv, 18L, simplify = FALSE),
            paste, character(1L), collapse = "\n"),
        .x = cos(angle), .y = sin(angle), .h = (1 - side) / 2,
        .v = ifelse(side == 0, (1 - sign(up)) / 2, 0.5),
        .dx = side * (radius + 1), .dy = up * (radius + 1))
    layer(geom = .GeomNodeName, stat = "identity", position = "identity",
        data = labels, mapping = aes(x = .data$.x, y = .data$.y,
            label = .data$.label, hjust = .data$.h, vjust = .data$.v,
            dx = .data$.dx, dy = .data$.dy),
        params = list(size = .text_size()))
}

# Up to four whole-number breaks, for the legend of the largest marks.
.few_breaks <- function(limits) {
    breaks <- .whole_breaks(limits)
    if (length(breaks) > 3L) breaks[c(TRUE, FALSE)] else breaks
}

# The same for counts of subjects, which start at one.
.breaks_from_one <- function(limits) .few_breaks(c(1, max(limits)))

# Radius (mm) of a point of the size and stroke of geom_point(), with its
# outline: R draws the circles 1, 19 and 21 with a radius of 0.375 times
# the font size.
#' @importFrom ggplot2 .pt .stroke
.node_radius <- function(size, stroke) {
    lwd <- stroke * .stroke / 2
    0.375 * (size + lwd / .pt) + lwd / .stroke / 2
}

# Stroke of a point whose outline is as wide as a line of this linewidth.
#' @importFrom ggplot2 .pt .stroke
.line_stroke <- function(linewidth) {
    linewidth * .pt * 2 / .stroke
}

# Curved arrows between the centres of nodes that start and end at the edge
# of the nodes, at any size of the figure: gap and gap_end are the radii of
# the two nodes in mm. The ends are turned towards the side to which the
# curve bends, so that it points at the centre of the node and the two
# arrows of a pair stay apart. The axes must have equal scales. At the tip
# the line reaches half its width further. Thin arrows lie on thick ones,
# each with a white outline of the linewidth outline, and the heads are
# drawn once more on top, so that each is seen with its own arrow.
#' @importFrom ggplot2 ggproto ggproto_parent GeomCurve unit .pt .stroke
#' @importFrom stats complete.cases
.GeomArrow <- ggproto("GeomArrow", GeomCurve,
    optional_aes = c("gap", "gap_end"),
    draw_panel = function(self, data, panel_params, coord,
            curvature = 0.2, angle = 90, ncp = 5, arrow = NULL,
            arrow.fill = NULL, lineend = "butt", outline = 0.8,
            na.rm = FALSE) {
        data <- data[complete.cases(data[c("x", "y", "xend", "yend",
            "linetype", "linewidth")]), , drop = FALSE]
        # The rows that are drawn: outlines and arrows in turn, then heads
        i <- order(-data$linewidth)
        part <- rep(c("outline", "arrow"), length(i))
        if (!is.null(arrow) && all(arrow$ends == 2L)) {
            part <- c(part, rep("head", length(i)))
        }
        data <- data[c(rep(i, each = 2L), i)[seq_along(part)], ,
            drop = FALSE]
        along <- atan2(data$yend - data$y, data$xend - data$x)
        turn <- 2 * atan(curvature)
        start <- data$gap + 0.4
        end <- data$gap_end + 0.4 + data$linewidth * .pt / .stroke / 2
        dx <- start * cos(along - turn)
        dy <- start * sin(along - turn)
        # A head is that of an arrow of 0.8 mm with the same tip.
        head <- part == "head"
        data[head, c("x", "y")] <- data[head, c("xend", "yend")]
        dx[head] <- (-end * cos(along + turn) - 0.8 * cos(along))[head]
        dy[head] <- (-end * sin(along + turn) - 0.8 * sin(along))[head]
        white <- part == "outline"
        data$colour[white] <- "white"
        data$linewidth[white] <- data$linewidth[white] + outline
        if (!is.null(arrow.fill)) {
            arrow.fill <- ifelse(white, "white", arrow.fill)
        }
        grob <- ggproto_parent(GeomCurve, self)$draw_panel(data,
            panel_params, coord, curvature = curvature, angle = angle,
            ncp = ncp, arrow = arrow, arrow.fill = arrow.fill,
            lineend = lineend, na.rm = na.rm)
        grob$x1 <- grob$x1 + unit(dx, "mm")
        grob$y1 <- grob$y1 + unit(dy, "mm")
        grob$x2 <- grob$x2 - unit(end * cos(along + turn), "mm")
        grob$y2 <- grob$y2 - unit(end * sin(along + turn), "mm")
        grob
    }
)

#' @importFrom ggplot2 layer
.geom_arrow <- function(mapping, data, ..., show.legend = NA) {
    layer(geom = .GeomArrow, stat = "identity", position = "identity",
        data = data, mapping = mapping, show.legend = show.legend,
        params = list(...))
}

# Text moved by dx and dy mm.
#' @importFrom ggplot2 ggproto ggproto_parent GeomText unit
.GeomNodeName <- ggproto("GeomNodeName", GeomText,
    optional_aes = c("dx", "dy"),
    draw_panel = function(self, data, panel_params, coord, parse = FALSE,
            na.rm = FALSE, check_overlap = FALSE, size.unit = "mm") {
        grob <- ggproto_parent(GeomText, self)$draw_panel(data,
            panel_params, coord, parse = parse, na.rm = na.rm,
            check_overlap = check_overlap, size.unit = size.unit)
        grob$x <- grob$x + unit(data$dx, "mm")
        grob$y <- grob$y + unit(data$dy, "mm")
        grob
    }
)
