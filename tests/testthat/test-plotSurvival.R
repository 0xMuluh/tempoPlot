library(SummarizedExperiment)
library(ggplot2)

# s1 at 0, 2, 5; s2 at 1, 3; s3 at 0, 4, 5.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(c(
        0, 1, 1, 0, 0, 2, 0, 0), 1L,
        dimnames = list("f", paste0("c", 1:8)))),
    colData = DataFrame(
        id = c("s1", "s1", "s1", "s2", "s2", "s3", "s3", "s3"),
        t = c(0, 2, 5, 1, 3, 0, 4, 5),
        state = c("A", "A", "B", "A", "A", "B", "A", "B"),
        sick = c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE),
        arm = c("x", "x", "x", "y", "y", "x", "x", "x")))
fits <- function(...) {
    df <- plotSurvival(toy, "t", "id", ...)$data
    df[df$.time > 0 | df$.censored > 0, ]
}

test_that("plotSurvival checks its arguments", {
    expect_error(plotSurvival(toy, "t", NULL), "'group'")
    expect_error(plotSurvival(toy, "t", "id", event = "arrival"),
        "'feature'")
    expect_error(plotSurvival(toy, "t", "id", event = "state.exit"),
        "'state.col'")
    expect_error(plotSurvival(toy, "t", "id", event = "outcome",
        event.col = "state"), "logical")
    expect_error(plotSurvival(toy, "t", "id", event = "censored"))
})

test_that("plotSurvival defines dropout from the last sampling time", {
    # Only s2 ends before time 5, after 2 units of follow-up.
    df <- fits()
    expect_equal(df$.time, c(2, 5))
    expect_equal(df$.surv, c(2 / 3, 2 / 3))
    expect_equal(df$.censored, c(0L, 2L))
})

test_that("plotSurvival times arrival and loss of a feature", {
    # Absent at first sample: s1 (arrives at 2), s2 (never, censored at 2).
    df <- fits(event = "arrival", feature = "f")
    expect_equal(df$.time, c(2))
    expect_equal(df$.surv, 0.5)
    # Present at first sample: s3, lost at 4.
    df <- fits(event = "loss", feature = "f")
    expect_equal(df$.time, 4)
    expect_equal(df$.surv, 0)
    # Above detection = 1, only s3's 2 is present: s1 never arrives.
    df <- fits(event = "arrival", feature = "f", detection = 1)
    expect_true(all(df$.surv == 1))
    expect_error(fits(event = "arrival", feature = "f", assay.type = "clr"),
        "'assay.type' must be one of assayNames")
    expect_error(fits(event = "arrival", feature = "f", detection = NA),
        "'detection'")
})

test_that("plotSurvival times state exits and outcomes by group", {
    # s1 leaves A at 5, s2 never, s3 leaves B at 4.
    p <- plotSurvival(toy, "t", "id", event = "state.exit",
        state.col = "state", group.by = "arm")
    x <- p$data[p$data$.by == "x", ]
    expect_equal(x$.time, c(0, 4, 5))
    expect_equal(x$.surv, c(1, 0.5, 0))
    expect_identical(p$labels$colour, "arm")
    expect_setequal(layer_data(p, 2L)$colour, .okabe_ito[1:2])
    expect_setequal(layer_data(p, 1L)$fill, .okabe_ito[1:2])
    expect_identical(p$theme$legend.position, "bottom")
    df <- fits(event = "outcome", event.col = "sick")
    expect_equal(df$.time[df$.surv < 1], 5)
})

test_that("plotSurvival draws the confidence band behind the curve", {
    # s1 leaves A at 5, s2 is censored at 2, s3 leaves B at 4.
    p <- plotSurvival(toy, "t", "id", event = "state.exit",
        state.col = "state")
    fit <- survival::survfit(survival::Surv(c(5, 2, 4), c(1, 0, 1)) ~ 1)
    expect_equal(p$data$.lower, c(1, fit$lower))
    expect_equal(p$data$.upper, c(1, fit$upper))
    expect_equal(p$data$.next, c(2, 4, 5, 5))
    expect_identical(class(p$layers[[1L]]$geom)[1L], "GeomRect")
})

test_that("plotSurvival counts dropouts from the planned end", {
    drop <- function(se, time.col = "t", ...) {
        df <- plotSurvival(se, time.col, "id", ...)$data
        df$.surv[nrow(df)]
    }
    # Only s2 has no sample at time 5; its last one is at 3.
    expect_message(drop(toy), "1 of 3 subjects counted as dropouts")
    expect_no_message(expect_equal(drop(toy, end = 3), 1))
    expect_equal(drop(toy, end = 4), 2 / 3)
    expect_equal(drop(toy, end = 5, tolerance = 1), 2 / 3)
    expect_equal(drop(toy, end = 5, tolerance = 2), 1)
    # A planned end per subject: s2 completes, s3 stops one unit early.
    toy$stop <- c(5, 5, 5, 3, 3, 6, 6, 6)
    df <- plotSurvival(toy, "t", "id", end = "stop")$data
    expect_equal(df$.time, c(0, 2, 5))
    expect_equal(df$.surv, c(1, 1, 0.5))
    # Dates and visits.
    toy$date <- as.Date("2020-01-01") + toy$t
    expect_equal(drop(toy, "date", end = as.Date("2020-01-04")), 1)
    toy$visit <- factor(toy$t, levels = 0:5)
    expect_no_message(expect_equal(drop(toy, "visit"), 2 / 3))
    expect_equal(drop(toy, "visit", end = "3"), 1)

    expect_error(drop(toy, "date", end = 4), "'end' must be one time")
    expect_error(drop(toy, "visit", end = "9"), "'end' must be one time")
    expect_error(drop(toy, end = "none"), "'end' must be one time")
    expect_error(drop(toy, end = c(3, 5)), "'end' must be one time")
    expect_error(drop(toy, end = "t"), "'s1' has several")
    toy$stop[4:5] <- NA
    expect_error(drop(toy, end = "stop"), "no NA values")
    expect_error(drop(toy, tolerance = -1), "'tolerance'")
})

test_that("plotSurvival reads outcomes of 0 and 1", {
    toy$sick01 <- c(0, NA, 1, 0, 0, 0, 0, 0)
    expect_equal(
        plotSurvival(toy, "t", "id", event = "outcome",
            event.col = "sick01")$data,
        plotSurvival(toy, "t", "id", event = "outcome",
            event.col = "sick")$data)
    toy$sick01 <- c(1, 1, 2, 1, 1, 1, 1, 1)
    expect_error(plotSurvival(toy, "t", "id", event = "outcome",
        event.col = "sick01"), "0 and 1")
})

test_that("plotSurvival needs follow-up", {
    expect_error(suppressWarnings(plotSurvival(toy[, c(1, 4, 6)], "t",
        "id")), "survival::survfit")
})

test_that("plotSurvival keeps the order of groups and names missing ones", {
    toy$arm <- factor(toy$arm, levels = c("y", "x"))
    exits <- function() plotSurvival(toy, "t", "id", event = "state.exit",
        state.col = "state", group.by = "arm")
    p <- exits()
    expect_identical(levels(p$data$.by), c("y", "x"))
    d <- layer_data(p, 2L)
    expect_identical(unique(d$colour[d$group == 2L]), .okabe_ito[[2L]])
    toy$arm[toy$id == "s1"] <- NA
    expect_message(p <- exits(), "Removed 1 subjects with a missing 'arm'")
    expect_equal(p$data$.risk[p$data$.by == "x"], c(1, 1))
})

test_that("plotSurvival writes the numbers at risk below the curves", {
    # x: s1 leaves A at 5 and s3 leaves B at 4; y: s2 is censored at 2.
    p <- plotSurvival(toy, "t", "id", event = "state.exit",
        state.col = "state", group.by = "arm", risk.table = TRUE)
    d <- layer_data(p, 5L)
    expect_equal(d$x, rep(0:5, 2))
    expect_equal(d$y, rep(c(-2, -3), each = 6))
    fit <- survival::survfit(survival::Surv(c(5, 4), c(1, 1)) ~ 1)
    expect_equal(as.numeric(d$label),
        c(summary(fit, times = 0:5, extend = TRUE)$n.risk, 1, 1, 1, 0, 0, 0))
    expect_identical(unique(d$colour), .okabe_ito[1:2])
    # Shares in the upper panel, the names of the groups in the lower.
    y <- lapply(ggplot_build(p)$layout$panel_params, function(v) v$y)
    expect_equal(y[[1L]]$get_limits(), c(0, 1))
    expect_equal(as.numeric(y[[1L]]$get_breaks()), seq(0, 1, 0.25))
    expect_equal(as.numeric(y[[2L]]$get_breaks()), c(-2, -3))
    expect_identical(as.character(y[[2L]]$get_labels()), c("x", "y"))
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    expect_s3_class(ggplotGrob(p), "gtable")
    # Titles and theme settings added by the user keep both panels.
    q <- p + labs(x = "Days", y = "Share") +
        theme(legend.position = "right")
    expect_equal(q$theme$panel.heights, p$theme$panel.heights)
    y <- lapply(ggplot_build(q)$layout$panel_params, function(v) v$y)
    expect_equal(y[[1L]]$get_limits(), c(0, 1))
    expect_identical(as.character(y[[2L]]$get_labels()), c("x", "y"))
    expect_s3_class(ggplotGrob(q), "gtable")

    p <- plotSurvival(toy, "t", "id", event = "state.exit",
        state.col = "state", risk.table = TRUE)
    expect_equal(as.numeric(layer_data(p, 5L)$label), c(3, 3, 3, 2, 2, 1))
    y <- ggplot_build(p)$layout$panel_params[[2L]]$y
    expect_identical(as.character(y$get_labels()), "at risk")
    # Visits: s1 and s2 are followed for two steps, with no break between.
    toy$visit <- factor(toy$t, levels = 0:5)
    p <- plotSurvival(toy[, c(1, 2, 4, 5)], "visit", "id",
        risk.table = TRUE)
    expect_equal(layer_data(p, 5L)$x, 0:2)
    expect_equal(as.numeric(layer_data(p, 5L)$label), c(2, 2, 2))
    expect_equal(as.numeric(layer_scales(p)$x$get_breaks()), 0:2)
    expect_error(plotSurvival(toy, "t", "id", risk.table = NA),
        "'risk.table'")
})
