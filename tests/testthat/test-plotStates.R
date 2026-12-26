library(SummarizedExperiment)
library(ggplot2)

# s1: A, A, B and a missing state; s2: B, B, A; s3: A, A, A, B.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(0, 1L, 11L)),
    colData = DataFrame(
        id = rep(c("s1", "s2", "s3"), c(4, 3, 4)),
        state = c("A", "A", "B", NA, "B", "B", "A", "A", "A", "A", "B"),
        arm = rep(c("x", "y", "x"), c(4, 3, 4)),
        day = seq_len(11)))
share <- function(p, s, st) {
    p$data$.share[p$data$.subject == s & p$data$.state == st]
}

test_that("plotStates checks its arguments", {
    expect_error(plotStates(toy, "none", "id"), "'state.col'")
    expect_error(plotStates(toy, "state", NULL), "'group'")
    expect_error(plotStates(toy, "state", "id", facet.by = "day"),
        "constant within subjects")
    expect_error(plotStates(toy, "state", "id", group.by = "arm"),
        "'group.by' is now 'facet.by'")
    expect_error(plotStates(toy, "state", "id", layout = "pie"))
    toy$state <- NA
    expect_error(plotStates(toy, "state", "id"), "No sample has a state")
})

test_that("plotStates shares the samples with a state", {
    p <- plotStates(toy, "state", "id")
    expect_equal(share(p, "s1", "A"), 2 / 3)
    expect_equal(share(p, "s2", "B"), 2 / 3)
    expect_equal(share(p, "s3", "A"), 3 / 4)
    expect_equal(p$labels$fill, "share")
})

test_that("plotStates orders subjects by dominant state or clustering", {
    # A first (s3 0.75, s1 0.67), then B (s2); the first at the top.
    p <- plotStates(toy, "state", "id")
    expect_identical(levels(p$data$.subject), c("s2", "s1", "s3"))
    # s1 and s3 have close shares and end up next to each other.
    p <- plotStates(toy, "state", "id", order.by = "cluster")
    expect_equal(abs(diff(match(c("s1", "s3"), levels(p$data$.subject)))),
        1L)
})

test_that("plotStates stacks bars and splits subjects by group", {
    p <- plotStates(toy, "state", "id", layout = "bar", facet.by = "arm")
    ld <- layer_data(p)
    # One full bar per subject.
    expect_equal(tapply(ld$xmax, paste(ld$PANEL, ld$y), max), c(1, 1, 1),
        ignore_attr = TRUE)
    expect_equal(p$labels$fill, "state")
    expect_identical(as.character(p$data$.by[p$data$.subject == "s2"]),
        c("y", "y"))
    expect_s3_class(p$facet, "FacetGrid")
})

test_that("plotStates stacks bars in legend order, Other last and grey", {
    toy$state[c(4L, 7L)] <- "Other"
    toy$state[1L] <- "Z"
    p <- plotStates(toy, "state", "id", layout = "bar")
    key <- get_guide_data(p, "fill")
    expect_identical(key$.label, c("A", "B", "Z", "Other"))
    expect_identical(key$fill, c(.okabe_ito[1:3], "grey75"))
    # s1 has one sample in each state, drawn from left to right.
    ld <- layer_data(p)
    s1 <- ld[ld$y == match("s1", levels(p$data$.subject)), ]
    s1 <- s1[order(s1$xmin), ]
    expect_identical(as.vector(s1$fill), c(.okabe_ito[1:3], "grey75"))
    expect_equal(s1$xmin, c(0, 0.25, 0.5, 0.75))
})

test_that("plotStates leaves shares of zero blank", {
    toy$state[toy$id == "s2"] <- "B"
    p <- plotStates(toy, "state", "id")
    # Five of the six subject and state pairs occur.
    expect_identical(nrow(layer_data(p)), 5L)
    expect_identical(ggplot_build(p)$plot$scales$get_scales(
        "fill")$get_limits(), c(0, 1))
})

test_that("plotStates keeps the order of facet.by and reports NA", {
    toy$arm <- factor(toy$arm, levels = c("y", "x"))
    toy$arm[toy$id == "s1"] <- NA
    expect_message(p <- plotStates(toy, "state", "id", facet.by = "arm"),
        "Removed 4 samples with a missing 'arm'")
    expect_identical(levels(p$data$.by), c("y", "x"))
    expect_false("s1" %in% p$data$.subject)
})

# Five subjects at visits 1, 2 and 4 of four. v1: A, A, B, B and a missing
# state; v2: A, B, B (s4 and s5 have no sample); v4: s1 A.
visits <- SummarizedExperiment(
    assays = list(counts = matrix(0, 1L, 9L)),
    colData = DataFrame(
        id = c("s1", "s2", "s3", "s4", "s5", "s1", "s2", "s3", "s1"),
        state = c("A", "A", "B", "B", NA, "A", "B", "B", "A"),
        arm = c("x", "x", "y", "y", "y", "x", "x", "y", "x"),
        month = c(0, 0, 0, 0, 0, 1, 1, 1, 6)))
visits$visit <- factor(c("v1", "v2", "v4")[match(visits$month, c(0, 1, 6))],
    levels = c("v1", "v2", "v3", "v4"))
at_visits <- function(x, ...) plotStates(x, "state", "id", ...)
# Upper edges, colours and x positions of the bars, and the numbers above.
bars <- function(p) {
    ld <- layer_data(p, 1L)
    ld[order(ld$PANEL, ld$x, -ld$ymax), ]
}

test_that("plotStates shares the subjects at each time", {
    p <- at_visits(visits, time.col = "visit")
    ld <- bars(p)
    # 2 of 4 in A at v1, 1 of 3 at v2, 1 of 1 at v4; A is on top.
    expect_equal(as.numeric(ld$x), c(1, 1, 2, 2, 4))
    expect_equal(ld$ymax - ld$ymin, c(2 / 4, 2 / 4, 1 / 3, 2 / 3, 1))
    expect_identical(as.vector(ld$fill), .okabe_ito[c(1, 2, 1, 2, 1)])
    expect_equal(ld$ymax, c(1, 0.5, 1, 2 / 3, 1))
    # The subject without a state at v1 is not counted.
    n <- layer_data(p, 2L)
    expect_equal(n$label[order(n$x)], c(4, 3, 1))
    expect_equal(unique(n$y), 1)
    # The visit without samples keeps its place.
    expect_identical(ggplot_build(p)$layout$panel_params[[1L]]$x$get_labels(),
        c("v1", "v2", "v3", "v4"))
    expect_identical(p$labels$y, "share of subjects")
    expect_identical(p$labels$x, "visit")
    expect_identical(p$labels$fill, "state")
    expect_match(p$labels$subtitle, "number of subjects")
    y <- ggplot_build(p)$layout$panel_params[[1L]]$y
    expect_equal(y$get_breaks(), c(0, 0.25, 0.5, 0.75, 1))
})

test_that("plotStates counts the subjects at each time by panel", {
    visits$arm <- factor(visits$arm, levels = c("y", "x"))
    p <- at_visits(visits, facet.by = "arm", time.col = "visit")
    expect_s3_class(p$facet, "FacetWrap")
    n <- layer_data(p, 2L)
    n <- n[order(n$PANEL, n$x), ]
    # y: two at v1 (s5 has no state) and one at v2; x: two, two and one.
    expect_equal(n$label, c(2, 1, 2, 2, 1))
    expect_equal(as.integer(n$PANEL), c(1, 1, 2, 2, 2))
    ld <- bars(p)
    expect_equal(ld$ymax - ld$ymin, c(1, 1, 1, 0.5, 0.5, 1))
    visits$arm[1L] <- NA
    expect_message(p <- at_visits(visits, facet.by = "arm",
        time.col = "visit"), "Removed 1 samples with a missing 'arm'")
    expect_equal(sum(layer_data(p, 2L)$label), 7)
    visits$arm[1L] <- "y"
    expect_error(at_visits(visits, facet.by = "arm", time.col = "visit"),
        "constant within subjects")
})

test_that("plotStates counts subjects with one sample without a warning", {
    # s4 and s5 have a sample at v1 only; s4 is one of the four counted.
    expect_no_warning(p <- at_visits(visits, time.col = "visit"))
    n <- layer_data(p, 2L)
    expect_equal(n$label[as.numeric(n$x) == 1], 4)
    expect_no_warning(at_visits(visits, facet.by = "arm",
        time.col = "month"))
})

test_that("plotStates places bars by the times of their panel", {
    p <- at_visits(visits, facet.by = "arm", time.col = "month")
    n <- layer_data(p, 2L)
    n <- n[order(n$PANEL, n$x), ]
    # x has the times 0, 1 and 6, y only 0 and 1.
    expect_equal(as.integer(n$PANEL), c(1, 1, 1, 2, 2))
    expect_equal(n$x, c(0, 1, 6, 0, 1))
    expect_equal(n$label, c(2, 2, 1, 2, 1))
    # The shortest step of both is 1, so the outer bars reach 0.5 further.
    ld <- unique(bars(p)[c("PANEL", "xmin", "xmax")])
    expect_equal(ld$xmin, c(-0.5, 0.5, 3.5, -0.5, 0.5))
    expect_equal(ld$xmax, c(0.5, 3.5, 6.5, 0.5, 1.5))
    # Ticks in both panels, although only x has uneven times.
    ticks <- layer_data(p, 3L)
    expect_equal(sort(paste(ticks$PANEL, ticks$x)),
        c("1 0", "1 1", "1 6", "2 0", "2 1"))
})

test_that("plotStates places shares at numbers, dates and times", {
    # Bars reach halfway to the times 0, 1 and 6 next to them.
    p <- at_visits(visits, time.col = "month")
    ld <- unique(bars(p)[c("xmin", "xmax")])
    expect_equal(ld$xmin, c(-0.5, 0.5, 3.5))
    expect_equal(ld$xmax, c(0.5, 3.5, 6.5))
    # The number is above the time, not above the middle of the bar.
    expect_equal(sort(layer_data(p, 2L)$x), c(0, 1, 6))
    p <- at_visits(visits, time.col = "month", width = 0.8)
    expect_equal(sort(layer_data(p, 2L)$x), c(0, 1, 6))
    expect_equal(unique(bars(p)$xmin), c(-0.4, 0.6, 5.6))
    visits$date <- as.Date("2020-01-01") + visits$month
    p <- at_visits(visits, time.col = "date")
    expect_s3_class(p$data$.time, "Date")
    first <- as.numeric(as.Date("2020-01-01"))
    expect_equal(unique(bars(p)$xmin), first + c(-0.5, 0.5, 3.5))
    expect_equal(unique(bars(p)$xmax), first + c(0.5, 3.5, 6.5))
    expect_equal(sort(as.numeric(layer_data(p, 3L)$x)), first + c(0, 1, 6))
    visits$hour <- as.POSIXct("2020-01-01", tz = "UTC") +
        3600 * visits$month
    p <- at_visits(visits, time.col = "hour")
    first <- as.numeric(as.POSIXct("2020-01-01", tz = "UTC"))
    expect_equal(unique(bars(p)$xmin), first + 3600 * c(-0.5, 0.5, 3.5))
    expect_equal(unique(bars(p)$xmax), first + 3600 * c(0.5, 3.5, 6.5))
    expect_equal(sort(layer_data(p, 3L)$x), first + 3600 * c(0, 1, 6))
})

# Two subjects, both in state A, at each of the times.
at_times <- function(times) {
    n <- length(times)
    x <- SummarizedExperiment(
        assays = list(counts = matrix(0, 1L, 2L * n)),
        colData = DataFrame(id = rep(c("s1", "s2"), each = n),
            state = "A"))
    x$time <- rep(times, 2L)
    x
}

test_that("plotStates marks uneven times and cuts the outer bars", {
    p <- at_visits(at_times(c(1, 3, 7, 14, 28)), time.col = "time")
    # Steps of 2, 4, 7 and 14: the outer bars reach 1 beyond 1 and 28.
    ld <- bars(p)
    expect_equal(ld$xmin, c(0, 2, 5, 10.5, 21))
    expect_equal(ld$xmax, c(2, 5, 10.5, 21, 29))
    ticks <- layer_data(p, 3L)
    expect_equal(sort(ticks$x), c(1, 3, 7, 14, 28))
    expect_equal(ticks$x, ticks$xend)
    # Ticks stand on the bars, and the numbers above the ticks.
    expect_equal(unique(ticks$y), 1)
    expect_equal(unique(ticks$yend), 1.02)
    n <- layer_data(p, 2L)
    expect_equal(sort(n$x), c(1, 3, 7, 14, 28))
    expect_equal(n$label, rep(2, 5))
    expect_equal(unique(n$y), 1.02)
    expect_match(p$labels$subtitle, "Ticks: sampled times")
    expect_match(p$labels$subtitle, "number of subjects")
    # A long step at the start is cut in the same way.
    ld <- bars(at_visits(at_times(c(0, 20, 22)), time.col = "time"))
    expect_equal(ld$xmin, c(-1, 10, 21))
    expect_equal(ld$xmax, c(10, 21, 23))
})

test_that("plotStates leaves bars in the middle of their times alone", {
    unmarked <- function(p) {
        expect_length(p$layers, 2L)
        expect_identical(p$labels$subtitle,
            "Above the bars: number of subjects")
        expect_equal(unique(layer_data(p, 2L)$y), 1)
    }
    # Even steps, also with rounding errors.
    p <- at_visits(at_times(c(1, 8, 15, 22)), time.col = "time")
    unmarked(p)
    expect_equal(bars(p)$xmin, c(-2.5, 4.5, 11.5, 18.5))
    expect_equal(bars(p)$xmax, c(4.5, 11.5, 18.5, 25.5))
    unmarked(at_visits(at_times(seq(0, 1, by = 0.1)), time.col = "time"))
    # One time, visits, and bars of a given width.
    p <- at_visits(at_times(5), time.col = "time")
    unmarked(p)
    expect_equal(c(bars(p)$xmin, bars(p)$xmax), c(4.5, 5.5))
    unmarked(at_visits(at_times(factor(c(1, 3, 28))), time.col = "time"))
    unmarked(at_visits(at_times(c(1, 3, 28)), time.col = "time",
        width = 1))
})

test_that("plotStates keeps the bar of a panel with a single time", {
    x <- at_times(c(0, 2, 8))
    x$arm <- c("x", "x", "x", "y", "y", "y")
    x <- x[, c(1:3, 5)]
    expect_warning(p <- at_visits(x, facet.by = "arm", time.col = "time"),
        "Most times have a single sample")
    ld <- bars(p)
    # x: steps of 2 and 6. y: the median of the widths 2, 4 and 6 around 2.
    expect_equal(ld$xmin, c(-1, 1, 5, 0))
    expect_equal(ld$xmax, c(1, 5, 9, 4))
    expect_equal(sort(layer_data(p, 3L)$x), c(0, 2, 2, 8))
})

test_that("plotStates draws one visit and one subject over time", {
    p <- at_visits(visits[, visits$month == 0], time.col = "month")
    ld <- bars(p)
    expect_equal(ld$ymax - ld$ymin, c(0.5, 0.5))
    expect_equal(layer_data(p, 2L)$label, 4)
    expect_warning(p <- plotStates(visits[, visits$id == "s1"], "state",
        "id", time.col = "month"), "Most times have a single sample")
    expect_equal(layer_data(p, 2L)$label, c(1, 1, 1))
    # A visit where nobody has a state stays blank.
    visits$state[visits$visit == "v2"] <- NA
    p <- at_visits(visits, time.col = "visit")
    expect_equal(sort(as.numeric(layer_data(p, 2L)$x)), c(1, 4))
})

test_that("plotStates keeps state levels and greys over time", {
    visits$state[c(1L, 6L)] <- "Other"
    visits$state <- factor(visits$state, levels = c("Other", "B", "A"))
    p <- at_visits(visits, time.col = "visit")
    key <- get_guide_data(p, "fill")
    expect_identical(key$.label, c("B", "A", "Other"))
    expect_identical(key$fill, c(.okabe_ito[1:2], "grey75"))
    # Other is at the bottom of the bar.
    ld <- bars(p)
    expect_identical(as.vector(ld$fill[ld$x == 1 & ld$ymin == 0]), "grey75")
})

test_that("plotStates checks time.col", {
    expect_error(plotStates(visits, "state", "id", time.col = "none"),
        "'time.col' must be one column name")
    twice <- visits[, c(1L, 1L, 2L)]
    expect_error(plotStates(twice, "state", "id", time.col = "visit"),
        "duplicated subject-time pairs")
    late <- visits
    late$month[2L] <- NA
    expect_error(plotStates(late, "state", "id", time.col = "month"),
        "must not contain NA")
    late$visit <- as.character(late$visit)
    expect_error(plotStates(late, "state", "id", time.col = "visit"),
        "convert it to a factor")
    expect_no_warning(plotStates(visits, "state", "id", time.col = "visit",
        layout = "bar"))
    expect_warning(plotStates(visits, "state", "id", time.col = "visit",
        order.by = "cluster"), "without 'order.by'")
    expect_warning(plotStates(visits, "state", "id", time.col = "visit",
        layout = "heatmap", order.by = "dominant"),
        "without 'layout' and 'order.by'")
})
