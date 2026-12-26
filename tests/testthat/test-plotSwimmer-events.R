library(SummarizedExperiment)
library(ggplot2)

# Three subjects with uneven times. a and b start at 0 and b has the longer
# follow-up, so the rows are c, a, b from bottom to top.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1:7, 1L, dimnames = list("f", NULL))),
    colData = DataFrame(
        id = c("b", "a", "c", "a", "b", "a", "c"),
        t = c(10, 6, 4, 0, 0, 2, 8),
        state = c("B", "A", "A", "A", "A", "B", "B")),
    rowData = DataFrame(cluster = "x"))

geoms <- function(p) {
    unname(vapply(p$layers, function(l) class(l$geom)[1L], character(1)))
}

# What the only layer of a geom draws: its data and the number of lines,
# after ggplot2 has left out those with missing values.
drawn_lines <- function(p) {
    i <- which(geoms(p) == "GeomVline")
    list(data = layer_data(p, i), n = length(layer_grob(p, i)[[1L]]$x0))
}

# Keys of the legend of an aesthetic, from first to last.
keys <- function(p, aesthetic) {
    scale <- ggplot_build(p)$plot$scales$get_scales(aesthetic)
    as.character(scale$get_labels())
}

test_that("lanes draw the lines of events without a label", {
    events <- data.frame(start = c(1, 3, 5), label = c("visit", NA, "drug"))
    for (none in c(NA, "")) {
        events$label[2L] <- none
        p <- plotSwimmer(toy, "t", "id", events = events)
        expect_no_warning(line <- drawn_lines(p))
        expect_identical(line$n, 3L)
        expect_equal(line$data$xintercept, c(1, 3, 5))
        # Three line types, none of them invisible.
        expect_false(anyNA(line$data$linetype))
        expect_false("blank" %in% line$data$linetype)
        expect_length(unique(line$data$linetype), 3L)
        # The last key of the legend names it.
        expect_identical(keys(p, "linetype"),
            c("drug", "visit", "no label"))
    }
})

test_that("lanes draw events when no event has a label", {
    for (none in c(NA_character_, "")) {
        p <- plotSwimmer(toy, "t", "id",
            events = data.frame(start = c(1, 3), label = none))
        expect_no_warning(line <- drawn_lines(p))
        expect_identical(line$n, 2L)
        expect_identical(unique(line$data$linetype), "dashed")
        expect_null(p$scales$get_scales("linetype"))
    }
})

test_that("events without a label give no warning where labels are text", {
    events <- data.frame(start = c(1, 3), label = c("visit", NA))
    p <- plotTrend(toy, "t", "t", "id", events = events)
    expect_no_warning(ggplotGrob(p))
    expect_identical(drawn_lines(p)$n, 2L)
    text <- layer_data(p, which(geoms(p) == "GeomText"))
    expect_identical(as.character(text$label), "visit")

    p <- suppressWarnings(plotProfiles(toy, "t", "id", clust.col = "cluster",
        events = events))
    expect_no_warning(ggplotGrob(p))
    text <- layer_data(p, which(geoms(p) == "GeomText"))
    expect_identical(unique(as.character(text$label)), "visit")

    # Without any label there is no text.
    events$label <- NA
    p <- plotTrend(toy, "t", "t", "id", events = events)
    expect_false("GeomText" %in% geoms(p))
    expect_identical(drawn_lines(p)$n, 2L)
})

test_that("labelled events in lanes keep their marks", {
    # Line types follow the alphabetical order of the labels.
    events <- data.frame(start = c(1, 3), label = c("visit", "drug"))
    p <- plotSwimmer(toy, "t", "id", events = events)
    expect_null(p$scales$get_scales("linetype"))
    styles <- drawn_lines(p)$data$linetype
    expect_identical(styles, c("22", "solid"))
    # An event without a label does not change them.
    events <- rbind(events, list(5, NA))
    p <- plotSwimmer(toy, "t", "id", events = events)
    expect_identical(drawn_lines(p)$data$linetype[1:2], styles)
    # A label may be "no label" itself.
    events$label <- c("visit", "no label", "")
    p <- plotSwimmer(toy, "t", "id", events = events)
    expect_identical(keys(p, "linetype"), c("visit", "no label"))
    expect_identical(drawn_lines(p)$n, 3L)
})

test_that("bands and markers on rows without a label are grey in lanes", {
    # Bands of all subjects.
    events <- data.frame(start = c(1, 3), end = c(2, 4),
        label = c("visit", NA))
    p <- plotSwimmer(toy, "t", "id", events = events)
    expect_identical(layer_data(p, 1L)$fill, c(.okabe_ito[[1L]], "grey50"))
    expect_identical(keys(p, "fill"), c("visit", "no label"))

    # A band with a label beside a line without one: a legend each.
    events$end[2L] <- NA
    p <- plotSwimmer(toy, "t", "id", events = events)
    expect_identical(keys(p, "fill"), "visit")
    expect_identical(keys(p, "linetype"), "no label")
    expect_identical(drawn_lines(p)$n, 1L)

    # A band without a label beside a line with one.
    p <- plotSwimmer(toy, "t", "id", events = data.frame(start = c(1, 3),
        end = c(2, NA), label = c(NA, "visit")))
    expect_identical(layer_data(p, 1L)$fill, "grey50")
    expect_identical(keys(p, "fill"), "no label")
    expect_identical(keys(p, "linetype"), "visit")
    expect_identical(drawn_lines(p)$n, 1L)

    # On rows, bands and markers share the fill.
    events$id <- c("a", "b")
    p <- plotSwimmer(toy, "t", "id", events = events)
    expect_identical(keys(p, "fill"), c("visit", "no label"))
    marker <- layer_data(p, which(geoms(p) == "GeomPoint")[2L])
    expect_identical(marker$fill, "grey50")
    p <- plotSwimmer(toy, "t", "id", events = data.frame(
        id = c("a", "b"), start = 1, label = c("visit", "")))
    marker <- layer_data(p, which(geoms(p) == "GeomPoint")[2L])
    expect_identical(marker$fill, c(.okabe_ito[[1L]], "grey50"))
})

test_that("visits and dates draw events without a label", {
    toy$visit <- factor(paste0("v", c(3, 3, 1, 1, 1, 2, 2)))
    p <- plotSwimmer(toy, "visit", "id", events = data.frame(
        start = c("v1", "v3"), label = c(NA, "test")))
    expect_identical(drawn_lines(p)$n, 2L)
    expect_equal(as.numeric(drawn_lines(p)$data$xintercept), c(1, 3))
    toy$day <- as.Date("2024-01-01") + toy$t
    p <- plotSwimmer(toy, "day", "id", events = data.frame(
        start = as.Date("2024-01-01") + c(1, 3), label = c("", "test")))
    expect_identical(drawn_lines(p)$n, 2L)
})

test_that(".name_unlabelled names events only where others have a label", {
    events <- data.frame(start = 1:4, label = c("b", NA, "", "a"))
    expect_identical(.name_unlabelled(events)$label,
        factor(c("b", "no label", "no label", "a"),
            levels = c("a", "b", "no label")))
    expect_identical(.name_unlabelled(events[c(1L, 4L), ]),
        events[c(1L, 4L), ])
    expect_named(.name_unlabelled(events[2:3, ]), "start")
    expect_identical(.name_unlabelled(events["start"]), events["start"])
    expect_null(.name_unlabelled(NULL))
})

# With layout = "tile".
tile <- function(x = toy, time.col = "t", ...) {
    plotSwimmer(x, time.col, "id", colour.by = "state", layout = "tile", ...)
}

test_that("events of all subjects are behind the tiles", {
    events <- data.frame(start = c(0, 2), end = c(6, NA),
        label = c("diet", "visit"))
    p <- tile(events = events)
    g <- geoms(p)
    # The cover, the tiles and the ticks.
    tiles <- which(g == "GeomTile")[2L]
    expect_lt(max(which(g %in% c("GeomRect", "GeomVline"))), tiles)
    # The key of a band shows its edge and its grey.
    rect <- lapply(which(g == "GeomRect"), function(i) layer_data(p, i))
    expect_identical(rect[[1L]]$linetype, rect[[2L]]$linetype)
    expect_identical(keys(p, "linetype"), c("diet", "visit"))
    # Room above the first row, where the events are seen in full: 0.6 rows
    # and 6% of the axis from 1 to 3.
    top <- function(p) {
        ggplot_build(p)$layout$panel_params[[1L]]$y.range
    }
    expect_equal(top(p), c(0.4, 3.6 + 0.06 * 2))
    expect_equal(top(tile()), c(0.4, 3.6))
    events$id <- "a"
    expect_equal(top(tile(events = events)), c(0.4, 3.6))
})

test_that("events of a subject that is left out are not in the legend", {
    # b has a gap of 10. Its events go, and with them the only label.
    events <- data.frame(id = c("a", "b"), start = c(1, 5),
        label = c(NA, "drug"))
    expect_message(p <- tile(events = events, max.gap = 5,
        missing = "drop"), "Removed 1 subjects")
    expect_null(p$scales$get_scales("shape"))
    events$label <- c("visit", NA)
    expect_message(p <- tile(events = events, max.gap = 5,
        missing = "drop"), "Removed 1 subjects")
    expect_identical(keys(p, "shape"), "visit")
    # No event is left.
    expect_message(p <- tile(events = events[2L, ], max.gap = 5,
        missing = "drop"), "Removed 1 subjects")
    expect_identical(geoms(p), c("GeomBlank", "GeomTile", "GeomTile"))
})
