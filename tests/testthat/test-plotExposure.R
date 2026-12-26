library(SummarizedExperiment)
library(ggplot2)

# Under observation: a and b 0-5, c 0-2, d 1-5, each sampled at both ends.
toy <- SummarizedExperiment(colData = DataFrame(
    id = rep(c("a", "b", "c", "d"), each = 2L),
    t = c(0, 5, 0, 5, 0, 2, 1, 5),
    from = rep(c(0, 0, 0, 1), each = 2L),
    to = rep(c(5, 5, 2, 5), each = 2L),
    arm = rep(c("x", "x", "y", "y"), each = 2L)))
days <- c("from", "to")
# X: a 1-3, b 2-2 and 2-4, c 1-4, which is cut at 2. Y: d from 5, no end.
courses <- data.frame(id = c("a", "b", "b", "c", "d"),
    start = c(1, 2, 2, 1, 5), end = c(3, 2, 4, 4, NA),
    label = c("X", "X", "X", "X", "Y"))
# Worked out by hand for the times 0 to 5.
n <- c(3, 4, 4, 3, 3, 3)
x <- c(0, 1 / 2, 3 / 4, 2 / 3, 1 / 3, 0)
y <- c(0, 0, 0, 0, 0, 1 / 3)

plot_toy <- function(se = toy, events = courses, time.col = "t",
        observed = days, min.n = 1, ...) {
    suppressMessages(plotExposure(se, time.col, "id", events,
        observed = observed, min.n = min.n, ...))
}
share <- function(p, label = "X", by = "") {
    p$data$.share[p$data$.label == label & p$data$.by == by]
}
# Layer data of the numbers below the curves.
table_layer <- function(p) {
    i <- which(vapply(p$layers, function(l)
        inherits(l$geom, "GeomText"), logical(1L)))
    layer_data(p, i[1L])
}

test_that("plotExposure divides by the subjects under observation", {
    p <- plot_toy()
    expect_equal(share(p, "X"), x)
    expect_equal(share(p, "Y"), y)
    expect_equal(p$data$.n, rep(n, 2))
    expect_equal(p$data$.exposed, c(0, 2, 3, 2, 1, 0, 0, 0, 0, 0, 0, 1))
    expect_equal(p$data$.time, rep(0:5, 2))
    # Without 'observed', from the first to the last sample: the same here.
    expect_message(
        q <- plotExposure(toy, "t", "id", courses, min.n = 1),
        "'observed' is NULL")
    expect_equal(q$data, p$data)
})

test_that("plotExposure draws a step around each time", {
    p <- plot_toy()
    d <- layer_data(p, 1L)
    first <- d[d$PANEL == 1L, ]
    expect_equal(first$x, seq(-0.5, 5.5))
    expect_equal(first$y, c(x, 0))
    expect_identical(unique(d$colour), .okabe_ito[[1L]])
    expect_identical(unique(layer_data(plot_toy(color = "red"), 1L)$colour),
        "red")
    # One scale for all panels: the largest share is 3/4.
    limits <- lapply(ggplot_build(p)$layout$panel_params,
        function(v) v$y$get_limits())
    expect_equal(limits[1:2], list(c(0, 1), c(0, 1)))
    labels <- ggplot_build(p)$layout$panel_params[[1L]]$y$get_labels()
    expect_identical(as.character(labels), c("0%", "50%", "100%"))
    # The row of numbers has no name without groups.
    table <- ggplot_build(p)$layout$panel_params[[3L]]$y
    expect_length(table$get_labels(), 0L)
})

test_that("plotExposure writes the numbers under observation", {
    p <- plot_toy()
    d <- table_layer(p)
    expect_equal(d$x, 0:5)
    expect_equal(as.numeric(d$label), n)
    expect_equal(as.integer(d$PANEL), rep(3L, 6))
    expect_identical(levels(p$data$.part),
        c("X", "Y", "number under observation"))
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    expect_s3_class(ggplotGrob(p), "gtable")
})

test_that("plotExposure writes the number each share is divided by", {
    # Six subjects from 0 to 20 and five from 0 to 8, at the times 0, 7, 14.
    se <- SummarizedExperiment(colData = DataFrame(
        id = rep(paste0("s", 1:11), each = 2L),
        t = c(rep(c(0, 20), 6), rep(c(0, 8), 5))))
    ev <- data.frame(id = "s1", start = 0, end = 20)
    p <- plot_toy(se, ev, observed = NULL, step = 7)
    expect_equal(p$data$.time, c(0, 7, 14))
    expect_equal(p$data$.n, c(11, 11, 6))
    expect_equal(p$data$.share, 1 / c(11, 11, 6))
    # The step of 7 runs from 3.5 to 10.5: 11 at 10, where only 6 are left.
    d <- table_layer(p)
    expect_equal(d$x, seq(0, 14, 2))
    expect_equal(as.numeric(d$label), c(11, 11, 11, 11, 11, 11, 6, 6))

    origin <- as.Date("2024-02-27")
    se$t <- origin + se$t
    ev$start <- origin + ev$start
    ev$end <- origin + ev$end
    d <- table_layer(plot_toy(se, ev, observed = NULL, step = 7))
    expect_gt(nrow(d), 1L)
    expect_equal(as.numeric(d$label),
        ifelse(d$x - as.numeric(origin) < 10.5, 11, 6))
})

test_that("plotExposure has a number about every five days", {
    se <- SummarizedExperiment(colData = DataFrame(id = "e",
        t = c(-9, 29)))
    ev <- data.frame(id = "e", start = 0, end = 1)
    p <- plot_toy(se, ev, observed = NULL)
    expect_equal(table_layer(p)$x, seq(-5, 25, 5))
    # A first time of 1 has a number too.
    se$t <- c(1, 33)
    p <- plot_toy(se, ev, observed = NULL)
    expect_equal(table_layer(p)$x, c(1, seq(5, 30, 5)))
})

test_that("plotExposure draws one subject and one visit", {
    # Only a, on X from 1 to 3.
    p <- plot_toy(toy[, toy$id == "a"], courses[1L, ])
    expect_equal(p$data$.n, rep(1, 6))
    expect_equal(p$data$.share, c(0, 1, 1, 1, 0, 0))
    expect_equal(as.numeric(table_layer(p)$label), rep(1, 6))

    # Four subjects at one visit, one of them exposed.
    se <- SummarizedExperiment(colData = DataFrame(id = letters[1:4],
        t = factor(rep("V1", 4))))
    ev <- data.frame(id = "a", start = "V1", end = "V1", label = "X")
    p <- suppressWarnings(plot_toy(se, ev, observed = NULL))
    expect_equal(p$data$.share, 1 / 4)
    expect_equal(as.numeric(table_layer(p)$label), 4)
    # The same as a number.
    se$t <- 3
    ev$start <- ev$end <- 3
    p <- suppressWarnings(plot_toy(se, ev, observed = NULL))
    expect_equal(p$data$.share, 1 / 4)
    expect_equal(table_layer(p)$x, 3)
    expect_equal(layer_data(p, 1L)$x, c(2.5, 3.5))
})

test_that("plotExposure takes a MultiAssayExperiment", {
    # The second experiment has no sample of d, so nobody is on Y.
    cd <- colData(toy)
    rownames(cd) <- paste0("p", 1:8)
    se <- SummarizedExperiment(matrix(1, 1L, 8L,
        dimnames = list("f", rownames(cd))))
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        list(all = se, few = se[, 1:6]), colData = cd)
    expect_equal(plot_toy(mae)$data, plot_toy()$data)
    p <- plot_toy(mae, experiment = "few")
    expect_equal(p$data$.n, c(3, 3, 3, 2, 2, 2))
    expect_equal(p$data$.share, c(0, 2 / 3, 1, 1, 1 / 2, 0))
})

test_that("plotExposure leaves out times with few subjects", {
    p <- plot_toy(min.n = 4)
    expect_equal(p$data$.time[p$data$.label == "X"], c(1, 2))
    expect_equal(share(p), x[2:3])
    expect_match(p$labels$caption, "fewer than 4 subjects")
    expect_null(plot_toy(min.n = 3)$labels$caption)
    expect_error(plot_toy(min.n = 5), "No time has at least 'min.n' = 5")
    expect_error(plot_toy(min.n = 3, group.by = "arm"), "in one group")

    # e and f, at 0-1 and 4-5, leave a gap that no line crosses.
    se <- SummarizedExperiment(colData = DataFrame(id = c("e", "e", "f",
        "f"), t = c(0, 1, 4, 5)))
    p <- plot_toy(se, data.frame(id = c("e", "f"), start = c(0, 4),
        end = c(1, 5)), observed = NULL)
    expect_equal(p$data$.time, c(0, 1, 4, 5))
    expect_equal(p$data$.share, rep(1, 4))
    d <- layer_data(p, 1L)
    expect_equal(split(d$x, d$group), list(`1` = c(-0.5, 0.5, 1.5),
        `2` = c(3.5, 4.5, 5.5)))
    expect_equal(as.numeric(table_layer(p)$label), c(1, 1, 0, 0, 1, 1))
})

test_that("plotExposure counts a time drawn alone", {
    # Only at 2 are both under observation.
    se <- SummarizedExperiment(colData = DataFrame(id = c("e", "e", "f",
        "f"), t = c(0, 2, 2, 5)))
    p <- plot_toy(se, data.frame(id = "e", start = 1, end = 2),
        observed = NULL, min.n = 2)
    d <- layer_data(p, 1L)
    expect_equal(d$x, c(1.5, 2.5))
    expect_equal(d$y, c(0.5, 0.5))
    expect_equal(as.numeric(table_layer(p)$label), 2)
})

test_that("plotExposure does not depend on samples or row order", {
    p <- plot_toy()
    # Ten more samples of a, one of them after its last day.
    more <- DataFrame(id = "a", t = c(seq(0.5, 4.5, 0.5), 7), from = 0,
        to = 5, arm = "x")
    se <- SummarizedExperiment(colData = rbind(colData(toy), more))
    expect_equal(plot_toy(se)$data, p$data)
    expect_equal(plot_toy(events = courses[5:1, ])$data, p$data)
    expect_equal(plot_toy(toy[, 8:1])$data, p$data)
})

test_that("plotExposure moves samples, courses and limits to the event", {
    toy$op <- 2
    p <- plot_toy(toy, align.to = "op")
    expect_equal(p$data$.time[p$data$.label == "X"], -2:3)
    expect_equal(share(p), x)
    expect_equal(layer_data(p, 1L)$xintercept, c(0, 0))
    expect_identical(p$labels$x, "t since op")
    # b is 100 days later in all its times.
    b <- toy$id == "b"
    for (col in c("t", "from", "to", "op")) {
        toy[[col]][b] <- toy[[col]][b] + 100
    }
    late <- courses
    late[2:3, c("start", "end")] <- late[2:3, c("start", "end")] + 100
    expect_equal(plot_toy(toy, late, align.to = "op")$data, p$data)
    # Times are counted from the event, also with a larger step.
    p <- plot_toy(toy, late, align.to = "op", step = 2)
    expect_equal(unique(p$data$.time), c(-2, 0, 2))
    expect_equal(share(p), x[c(1, 3, 5)])
})

test_that("plotExposure gives the same shares for dates and hours", {
    p <- plot_toy()
    origin <- as.Date("2024-02-27")
    dated <- toy
    for (col in c("t", days)) {
        dated[[col]] <- origin + dated[[col]]
    }
    ev <- courses
    ev$start <- origin + ev$start
    ev$end <- origin + ev$end
    d <- plot_toy(dated, ev)
    expect_equal(d$data$.share, p$data$.share)
    expect_equal(d$data$.n, p$data$.n)
    expect_equal(d$data$.time, origin + p$data$.time)
    expect_no_warning(b <- ggplot_build(d))
    expect_equal(as.numeric(table_layer(d)$label),
        n[table_layer(d)$x - as.numeric(origin) + 1])

    origin <- as.POSIXct("2024-02-27 22:00:00", tz = "Europe/Helsinki")
    hours <- toy
    for (col in c("t", days)) {
        hours[[col]] <- origin + 3600 * hours[[col]]
    }
    ev$start <- origin + 3600 * courses$start
    ev$end <- origin + 3600 * courses$end
    h <- plot_toy(hours, ev)
    expect_equal(h$data$.share, p$data$.share)
    expect_equal(h$data$.n, p$data$.n)
    expect_equal(as.numeric(h$data$.time), as.numeric(origin) +
        3600 * p$data$.time)
    expect_no_warning(ggplot_build(h))
})

test_that("plotExposure takes both ends in spite of rounding", {
    # Steps of 0.1 do not hit 0.3 exactly.
    se <- SummarizedExperiment(colData = DataFrame(id = c("e", "e", "f",
        "f"), t = c(0, 0.3, 0, 0.6)))
    p <- plot_toy(se, data.frame(id = "f", start = 0.3, end = 0.3),
        observed = NULL, step = 0.1)
    expect_equal(p$data$.time, seq(0, 0.6, 0.1))
    expect_equal(p$data$.n, c(2, 2, 2, 2, 1, 1, 1))
    expect_equal(p$data$.share, c(0, 0, 0, 1 / 2, 0, 0, 0))
})

test_that("plotExposure draws visits as lines and points", {
    visits <- toy
    for (col in c("t", days)) {
        visits[[col]] <- factor(paste("V", visits[[col]]),
            levels = paste("V", 0:6))
    }
    ev <- courses
    ev$start <- paste("V", ev$start)
    ev$end <- ifelse(is.na(ev$end), NA, paste("V", ev$end))
    p <- plot_toy(visits, ev)
    expect_equal(share(p, "X"), x)
    expect_equal(share(p, "Y"), y)
    expect_equal(as.numeric(layer_data(p, 1L)$x), rep(1:6, 2))
    expect_s3_class(p$layers[[2L]]$geom, "GeomPoint")
    # V 6 has nobody under observation, but it is on the axis.
    expect_equal(as.numeric(table_layer(p)$label), c(n, 0))
    expect_identical(ggplot_build(p)$layout$panel_params[[1L]]$x$get_limits(),
        paste("V", 0:6))
    range <- ggplot_build(p)$layout$panel_params[[1L]]$x.range
    expect_equal(range, c(0.4, 7.6))
    expect_warning(plot_toy(visits, ev, step = 2), "'step' is not used")
    expect_error(plot_toy(visits, ev, align.to = "from"), "'align.to'")
})

test_that("plotExposure splits the subjects into groups", {
    # x: a and b; y: c until 2, and d from 1 on.
    p <- plot_toy(group.by = "arm")
    expect_equal(share(p, "X", "x"), c(0, 1 / 2, 1, 1, 1 / 2, 0))
    expect_equal(share(p, "X", "y"), c(0, 1 / 2, 1 / 2, 0, 0, 0))
    d <- table_layer(p)
    expect_equal(as.numeric(d$label), c(2, 2, 2, 2, 2, 2, 1, 2, 2, 1, 1, 1))
    expect_equal(d$y, rep(c(-1, -2), each = 6))
    expect_identical(unique(d$colour), .okabe_ito[1:2])
    labels <- ggplot_build(p)$layout$panel_params[[3L]]$y$get_labels()
    expect_identical(as.character(labels), c("x", "y"))
    expect_identical(p$labels$colour, "arm")

    toy$arm <- factor(toy$arm, levels = c("y", "x"))
    expect_identical(levels(plot_toy(toy, group.by = "arm")$data$.by),
        c("y", "x"))
    toy$arm[toy$id == "b"] <- NA
    expect_message(p <- plotExposure(toy, "t", "id", courses, days,
        group.by = "arm", min.n = 1),
        "Removed 1 subjects with a missing 'arm'")
    expect_equal(share(p, "X", "x"), c(0, 1, 1, 1, 0, 0))
})

test_that("plotExposure draws all labels in one panel", {
    p <- plot_toy(layout = "overlay")
    d <- layer_data(p, 1L)
    expect_equal(unique(as.integer(d$PANEL)), 1L)
    expect_identical(unique(d$colour), .okabe_ito[1:2])
    expect_equal(as.integer(table_layer(p)$PANEL), rep(2L, 6))
    expect_error(plot_toy(layout = "overlay", group.by = "arm"),
        "cannot be combined with 'group.by'")
})

test_that("plotExposure keeps the order of labels", {
    ev <- courses
    ev$label <- factor(ev$label, levels = c("Y", "Z", "X"))
    expect_identical(levels(plot_toy(events = ev)$data$.label), c("Y", "X"))
    # Courses without a label are a curve of their own, or the only one.
    ev$label[1] <- NA
    p <- plot_toy(events = ev)
    expect_identical(levels(p$data$.label), c("Y", "X", "no label"))
    expect_equal(share(p, "no label"), c(0, 1 / 4, 1 / 4, 1 / 3, 0, 0))
    p <- plot_toy(events = courses[, c("id", "start", "end")])
    expect_equal(share(p, ""), x + y)
})

test_that("plotExposure tells how it counts courses and subjects", {
    draw <- function(ev, ...) {
        plotExposure(toy, "t", "id", ev, observed = days, min.n = 1, ...)
    }
    said <- function(ev, ...) capture_messages(draw(ev, ...))
    m <- said(courses)
    expect_match(m, "without an 'end', counted at their start only: 1",
        all = FALSE)
    expect_match(m, "Courses cut at .* observation: 1", all = FALSE)
    expect_length(m, 2L)
    m <- said(data.frame(id = c("a", "c"), start = c(1, 3), end = c(2, 4)))
    expect_match(m, "not exposed: 2 of 4", all = FALSE)
    expect_match(m, "Courses outside .*, not counted: 1", all = FALSE)
    m <- said(data.frame(id = c("a", "none"), start = 1, end = 2))
    expect_match(m, "Removed 1 rows of 'events'", all = FALSE)
    # From 1 to 1 with times at 0, 2 and 4.
    m <- said(data.frame(id = letters[1:4], start = 1, end = 1), step = 2)
    expect_match(m, "between two times of the curve, not counted: 4",
        all = FALSE)
    # A drug whose courses are all outside has a share of 0.
    p <- suppressMessages(draw(data.frame(id = "c", start = 4, end = 5)))
    expect_equal(p$data$.share, rep(0, 6))
    expect_no_error(ggplot_build(p))
})

test_that("plotExposure checks its arguments", {
    expect_error(plotExposure(toy, "t", NULL, courses), "'group'")
    expect_error(plot_toy(events = NULL), "'events' must be a data.frame")
    expect_error(plot_toy(events = data.frame(start = 1, end = 2)),
        "'events' must have the column 'id'")
    expect_error(plot_toy(events = data.frame(id = "a", end = 2)),
        "'events' must be a data.frame")
    expect_error(plot_toy(events = data.frame(id = "none", start = 1)),
        "no course of a subject")
    expect_error(plot_toy(events = data.frame(id = "a",
        start = as.Date("2024-01-01"))), "type of 'time.col'")
    expect_error(plot_toy(step = 0), "'step'")
    expect_error(plot_toy(step = 1e-6), "larger 'step'")
    expect_error(plot_toy(min.n = 0), "'min.n'")
    expect_error(plot_toy(group.by = "none"), "'group.by'")
    expect_error(plot_toy(observed = "from"), "'observed' must be NULL")
    expect_error(plot_toy(observed = c("from", "none")),
        "'observed' must be NULL")
    expect_error(plot_toy(observed = c("from", "arm")),
        "'observed' column 'arm' must have the type")
    expect_error(plot_toy(observed = c("to", "from")),
        "last time under observation of 'a' is before its first")
    expect_error(plot_toy(observed = c("from", "t")),
        "constant within each subject; 'a'")
    toy$to[1:2] <- NA
    expect_error(plot_toy(toy), "'observed' column 'to' .* NA values")
})
