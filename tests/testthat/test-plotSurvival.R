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

# Times from the first sample: sick at 2 (a, b) and 5 (f), dead at 2 (c),
# 4 (e) and 6 (h), nothing until 3 (d) and 5 (g). a starts at time 10.
ill <- data.frame(
    id = rep(letters[1:8], c(2, 2, 2, 2, 2, 3, 2, 2)),
    t = c(10, 12, 0, 2, 0, 1, 0, 3, 0, 3, 0, 3, 5, 0, 5, 0, 5),
    sick = seq_len(17) %in% c(2, 4, 13))
who <- match(ill$id, letters)
ill$dead <- c(NA, NA, 2, NA, 4, NA, NA, 6)[who]
ill$followed <- c(12, 2, 2, 3, 4, 5, 5, 6)[who]
ill$arm <- ifelse(ill$id %in% c("d", "g"), "y", "x")
ill <- SummarizedExperiment(colData = DataFrame(ill))
incidence <- function(x, ..., end = "followed") {
    expect_no_warning(p <- plotSurvival(x, "t", "id", event = "outcome",
        event.col = "sick", competing = "dead", end = end, ...))
    p
}
# Shares of one event at each time.
shares <- function(p, event) p$data$.surv[p$data$.event == event]

test_that("plotSurvival draws the cumulative incidence of two events", {
    p <- incidence(ill)
    df <- p$data[p$data$.event == "sick", ]
    expect_equal(df$.time, c(0, 2, 3, 4, 5, 6))
    expect_equal(df$.risk, c(8, 8, 5, 4, 3, 1))
    expect_equal(df$.censored, c(0, 0, 1, 0, 1, 0))
    # Without either event: 5/8 after time 2, 5/8 * 3/4 = 15/32 after 4,
    # 15/32 * 2/3 = 10/32 after 5. Each step is the share without an event
    # before it times the events over the number at risk.
    sick <- c(0, 2 / 8, 2 / 8, 2 / 8, 2 / 8 + 15 / 32 / 3,
        2 / 8 + 15 / 32 / 3)
    dead <- c(0, 1 / 8, 1 / 8, 1 / 8 + 5 / 8 / 4, 1 / 8 + 5 / 8 / 4,
        1 / 8 + 5 / 8 / 4 + 10 / 32)
    expect_equal(df$.surv, sick)
    expect_equal(shares(p, "dead"), dead)
    expect_equal(sick[6L] + dead[6L], 1)
    # One minus Kaplan-Meier, with death as censoring, is higher: 1/2.
    km <- survival::survfit(survival::Surv(c(2, 2, 2, 3, 4, 5, 5, 6),
        c(1, 1, 0, 0, 0, 1, 0, 0)) ~ 1)
    expect_equal(1 - km$surv[5L], 1 / 2)
    expect_gt(1 - km$surv[5L], df$.surv[6L])
    expect_identical(p$labels$y, "cumulative incidence")
})

test_that("the band of the incidence is that of a share without censoring", {
    p <- incidence(ill)
    df <- p$data[p$data$.event == "sick", ]
    # At time 2, nobody is censored yet: a share of 2 in 8, on the log-log
    # scale.
    s <- 2 / 8
    se <- sqrt(s * (1 - s) / 8)
    limits <- s^exp(c(1, -1) * qnorm(0.975) * se / (s * -log(s)))
    expect_equal(c(df$.lower[2L], df$.upper[2L]), limits)
    expect_true(all(df$.lower <= df$.surv & df$.surv <= df$.upper))
    expect_true(all(is.na(p$data$.lower[p$data$.event == "dead"])))
})

test_that("the competing event is a dashed line and can be left out", {
    p <- incidence(ill)
    expect_identical(levels(p$data$.event), c("sick", "dead"))
    expect_no_warning(d <- layer_data(p, 2L))
    expect_identical(unique(d$linetype), c("solid", "22"))
    expect_equal(max(d$y[d$linetype == "22"]), 19 / 32)
    expect_identical(p$labels$linetype, "event")
    # Censoring marks are on the curve of the event only.
    expect_equal(layer_data(p, 3L)$y, c(2 / 8, 13 / 32))
    p <- incidence(ill, show.competing = FALSE)
    expect_equal(p$data$.surv, c(0, 8, 8, 8, 13, 13) / 32)
    expect_length(unique(layer_data(p, 2L)$linetype), 1L)
    expect_null(p$labels$linetype)
    expect_error(incidence(ill, show.competing = NA), "'show.competing'")
})

test_that("cumulative incidence by group has the numbers at risk", {
    p <- incidence(ill, group.by = "arm", risk.table = TRUE)
    expect_equal(layer_data(p, 5L)$x, rep(0:6, 2))
    # x: two sick and one dead at 2, one dead at 4, sick at 5, dead at 6;
    # y: censored at 3 and 5.
    expect_equal(as.numeric(layer_data(p, 5L)$label),
        c(6, 6, 6, 3, 3, 2, 1, 2, 2, 2, 2, 1, 1, 0))
    x <- p$data[p$data$.by == "x" & p$data$.event == "sick", ]
    # 2/6, then 1/2 * 2/3 without an event before 5, with 2 at risk.
    expect_equal(x$.surv, c(0, 1 / 3, 1 / 3, 1 / 3 + 1 / 6, 1 / 3 + 1 / 6))
    # A group without any event stays at zero.
    y <- p$data[p$data$.by == "y", ]
    expect_equal(y$.time, rep(c(0, 3, 5), 2))
    expect_true(all(y$.surv == 0))
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    expect_no_warning(expect_s3_class(ggplotGrob(p), "gtable"))
    # A single subject.
    p <- incidence(ill[, ill$id == "a"])
    expect_equal(shares(p, "sick"), c(0, 1))
    expect_equal(shares(p, "dead"), c(0, 0))
})

test_that("subjects who are left out do not shift the competing events", {
    # c, in the middle, is sick at its first sample. Of the other seven, two
    # are sick at 2 and d is censored at 3; one of four is dead at 4, one of
    # three sick at 5 and the last dead at 6.
    late <- ill
    late$sick[late$id == "c"] <- TRUE
    p <- incidence(late)
    df <- p$data[p$data$.event == "sick", ]
    expect_equal(df$.time, c(0, 2, 3, 4, 5, 6))
    expect_equal(df$.risk, c(7, 7, 5, 4, 3, 1))
    expect_equal(df$.censored, c(0, 0, 1, 0, 1, 0))
    expect_equal(df$.surv, c(0, 8, 8, 8, 13, 13) / 28)
    expect_equal(shares(p, "dead"), c(0, 0, 0, 5, 5, 15) / 28)
    # c has no group: five subjects in x, d and g without an event in y.
    ill$arm[ill$id == "c"] <- NA
    expect_message(p <- incidence(ill, group.by = "arm"),
        "Removed 1 subjects with a missing 'arm'")
    x <- p$data[p$data$.by == "x", ]
    expect_equal(x$.time, rep(c(0, 2, 4, 5, 6), 2))
    expect_equal(x$.risk, rep(c(5, 5, 3, 2, 1), 2))
    expect_equal(x$.surv, c(0, 2, 2, 3, 3, 0, 0, 1, 1, 2) / 5)
    y <- p$data[p$data$.by == "y", ]
    expect_equal(y$.time, rep(c(0, 3, 5), 2))
    expect_true(all(y$.surv == 0))
})

test_that("competing works with state exits, arrivals and losses", {
    # s2 is dead 3 after its first sample, the others are followed for 5.
    toy$dead <- c(NA, NA, NA, 4, 4, NA, NA, NA)
    toy$followed <- c(5, 5, 5, 4, 4, 5, 5, 5)
    curves <- function(...) plotSurvival(toy, "t", "id", competing = "dead",
        end = "followed", ...)
    # s3 leaves B at 4 and s1 leaves A at 5.
    p <- curves(event = "state.exit", state.col = "state")
    expect_equal(p$data$.time, rep(c(0, 3, 4, 5), 2))
    expect_equal(shares(p, "state exit"), c(0, 0, 1, 2) / 3)
    expect_equal(shares(p, "dead"), c(0, 1, 1, 1) / 3)
    # s1 gets the feature at 2; s3 has it from the start.
    p <- curves(event = "arrival", feature = "f")
    expect_equal(p$data$.time, rep(c(0, 2, 3), 2))
    expect_equal(shares(p, "arrival"), c(0, 1, 1) / 2)
    expect_equal(shares(p, "dead"), c(0, 0, 1) / 2)
    # Only s3 can lose it, at 4.
    p <- curves(event = "loss", feature = "f")
    expect_equal(p$data$.time, rep(c(0, 4), 2))
    expect_equal(shares(p, "loss"), c(0, 1))
    expect_equal(shares(p, "dead"), c(0, 0))
})

test_that("the first of the two events counts", {
    # a is sick at 12: dead at the same time counts as sick, at 11 as dead.
    ill$dead[ill$id == "a"] <- 12
    expect_equal(shares(incidence(ill), "sick")[2L], 2 / 8)
    ill$dead[ill$id == "a"] <- 11
    p <- incidence(ill)
    expect_equal(p$data$.time[2L], 1)
    expect_equal(shares(p, "dead")[2:3], c(1 / 8, 2 / 8))
    expect_equal(shares(p, "sick")[2:3], c(0, 1 / 8))
    # Not at risk from the start.
    ill$dead[ill$id == "a"] <- 10
    expect_message(p <- incidence(ill),
        "Removed 1 subjects whose competing event")
    expect_equal(p$data$.risk[1L], 7)
    ill$dead <- ifelse(ill$id == "a", 10, 0)
    expect_error(suppressMessages(incidence(ill)), "at risk of the event")
})

test_that("competing events after the last sample need 'end'", {
    # c, e and h die after their last sample.
    expect_error(incidence(ill, end = NULL),
        "event of 3 of 8 subjects is after")
    # In time with the samples, no end is needed: d has its event at 1, and
    # the others are censored at their last sample.
    ill$dead <- ifelse(ill$id == "d", 1, NA)
    p <- incidence(ill, end = NULL)
    expect_equal(shares(p, "dead")[2L], 1 / 8)
    # All are followed for 4: d and g are censored there, f and h have their
    # events later.
    ill$dead <- c(NA, NA, 2, NA, 4, NA, NA, 6)[who]
    ill$followed <- ifelse(ill$id == "a", 14, 4)
    expect_message(p <- incidence(ill), "Events after 'end', not counted: 2")
    df <- p$data[p$data$.event == "sick", ]
    expect_equal(df$.time, c(0, 2, 4))
    expect_equal(df$.risk, c(8, 8, 5))
    expect_equal(df$.censored, c(0, 0, 4))
    expect_equal(shares(p, "sick"), c(0, 2 / 8, 2 / 8))
    expect_equal(shares(p, "dead"), c(0, 1 / 8, 1 / 8 + 5 / 8 / 5))
    expect_error(incidence(ill, end = 6),
        "before the first sample of 1 subjects")
})

test_that("competing events have the type of the time", {
    p <- incidence(ill)
    expect_same <- function(q) {
        expect_equal(q$data$.time, p$data$.time)
        expect_equal(q$data$.surv, p$data$.surv)
    }
    times <- c("t", "dead", "followed")
    dates <- visits <- ill
    for (col in times) {
        dates[[col]] <- as.Date("2024-01-01") + ill[[col]]
        visits[[col]] <- factor(ill[[col]], levels = 0:12)
    }
    expect_same(incidence(dates))
    expect_same(incidence(visits))
    dates$dead <- ill$dead
    expect_error(incidence(dates), "'competing' must have the type")
    visits$dead <- ifelse(is.na(ill$dead), NA, "late")
    expect_error(incidence(visits), "contain its levels")
    ill$dead <- "2"
    expect_error(incidence(ill), "'competing' must have the type")
    ill$dead <- seq_len(ncol(ill)) + 0
    expect_error(incidence(ill), "'a' has several")
    # Nobody has it: one minus Kaplan-Meier.
    ill$dead <- NA
    p <- incidence(ill)
    expect_equal(shares(p, "sick")[2L], 2 / 8)
    expect_true(all(shares(p, "dead") == 0))
    expect_error(plotSurvival(ill, "t", "id", competing = "dead"),
        "cannot be combined with event = \"dropout\"")
    expect_error(plotSurvival(ill, "t", "id", event = "outcome",
        event.col = "sick", competing = "none"), "'competing' must be NULL")
})
