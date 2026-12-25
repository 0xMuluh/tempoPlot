library(SummarizedExperiment)
library(ggplot2)

# 2024-01-01 is a Monday.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 5L)),
    colData = DataFrame(d = as.Date(c("2024-01-01", "2024-01-01",
        "2024-01-03", "2024-01-08", "2024-12-30")), n = 1:5))

test_that("plotCalendar checks its arguments", {
    expect_error(plotCalendar(toy, "n"), "Date or POSIXct")
    expect_error(plotCalendar(toy, "none"), "'time.col'")
    expect_error(plotCalendar(toy, "d", unit = "month"))
})

test_that("plotCalendar counts samples per day", {
    df <- plotCalendar(toy, "d")$data
    expect_identical(nrow(df), 4L)
    jan1 <- df[df$.x == as.Date("2024-01-01") & df$.y == "Mon", ]
    expect_identical(jan1$n, 2L)
    expect_identical(as.character(df$.y[df$n == 1L & df$.x ==
        as.Date("2024-01-01")]), "Wed")
    # POSIXct times count on their date in their time zone: 00:30 on
    # Monday in Helsinki is still Sunday in UTC.
    toy$at <- as.POSIXct("2024-01-08 00:30", tz = "Europe/Helsinki") +
        c(0, 1, 2, 3, 4) * 60
    df <- plotCalendar(toy, "at")$data
    expect_identical(as.character(df$.y), "Mon")
    expect_identical(df$n, 5L)
})

test_that("plotCalendar counts samples per ISO week", {
    df <- plotCalendar(toy, "d", unit = "week")$data
    # Week 1 of 2024 has three samples, week 2 one; 2024-12-30 is in
    # ISO week 1 of 2025.
    expect_identical(df$n[df$.y == "2024" & df$.x == 1L], 3L)
    expect_identical(df$n[df$.y == "2024" & df$.x == 2L], 1L)
    expect_identical(df$n[df$.y == "2025" & df$.x == 1L], 1L)
})

test_that("plotCalendar fills tiles on the sequential scale", {
    p <- plotCalendar(toy, "d")
    ld <- layer_data(p)
    # Most samples darkest, fewest brightest (viridis).
    expect_identical(unique(ld$fill[p$data$n == 1L]), "#FDE725")
    expect_identical(unique(ld$fill[p$data$n == 2L]), "#440154")
    expect_identical(p$theme$legend.position, "bottom")
})

test_that("plotCalendar passes ... to geom_tile", {
    p <- plotCalendar(toy, "d", colour = "black")
    expect_true(all(layer_data(p)$colour == "black"))
})

test_that("plotCalendar draws whole weeks and all weekdays", {
    # Visits four weeks apart, all on Mondays.
    toy$d <- as.Date("2024-01-01") + 28 * 0:4
    p <- plotCalendar(toy, "d")
    ld <- layer_data(p)
    expect_equal(ld$xmax - ld$xmin, rep(7, 5))
    panel <- ggplot_build(p)$layout$panel_params[[1L]]
    expect_identical(panel$y$get_labels(),
        c("Sun", "Sat", "Fri", "Thu", "Wed", "Tue", "Mon"))
    breaks <- panel$x$get_breaks()
    breaks <- breaks[!is.na(breaks)]
    expect_gt(length(breaks), 1L)
    expect_identical(unique(format(.Date(as.numeric(breaks)), "%u")), "1")
    # Weeks of the year have whole numbers.
    toy$d <- as.Date("2024-01-01") + 7 * 0:4
    p <- plotCalendar(toy, "d", unit = "week")
    breaks <- ggplot_build(p)$layout$panel_params[[1L]]$x$get_breaks()
    breaks <- breaks[!is.na(breaks)]
    expect_equal(breaks, round(breaks))
    ld <- layer_data(p)
    expect_equal(ld$xmax - ld$xmin, rep(1, 5))
})

test_that(".day_labels gives the year when there are several", {
    expect_identical(.day_labels(as.Date(c("2024-12-30", NA, "2025-01-06"))),
        c("2024-12-30", NA, "2025-01-06"))
    expect_identical(.day_labels(as.Date(c("2024-01-01", "2024-01-08"))),
        format(as.Date(c("2024-01-01", "2024-01-08")), "%b %d"))
})
