library(SummarizedExperiment)
library(ggplot2)

# Intraclass correlations 0.8, 0.5, 0.2 and 0.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1:16, 4L,
        dimnames = list(c("a", "b", "c", "d"), NULL))),
    colData = DataFrame(arm = c("u", "u", "v", "v"), t = c(1, 2, 1, 2)),
    rowData = DataFrame(between = c(4, 2, 1, 0), within = c(1, 2, 4, 3),
        negative = c(-1, 1, 1, 1), label = letters[1:4]))
scatter <- function(..., x = toy, x.stat = "between", y.stat = "within") {
    plotFeatureScatter(x, x.stat = x.stat, y.stat = y.stat, ...)
}
# Without the feature whose variance is zero.
positive <- toy[1:3, ]
log_axes <- list(scale_x_log10(), scale_y_log10())

test_that("icc lines are y = x (1 - icc) / icc from zero", {
    p <- scatter(icc = c(0.75, 0.2, 0.5))
    d <- layer_data(p, 1L)
    lines <- split(d, d$group)
    expect_length(lines, 3L)
    # In increasing order: slopes 4, 1 and 1 / 3.
    slope <- c(4, 1, 1 / 3)
    for (i in 1:3) {
        expect_equal(lines[[i]]$y, slope[i] * lines[[i]]$x)
        expect_equal(unlist(lines[[i]][1L, c("x", "y")]), c(x = 0, y = 0))
    }
    # Each ends at the largest value of the axis it meets, which is 4 for
    # both, so the lines do not stretch the axes.
    last <- do.call(rbind, lapply(lines, function(d) d[nrow(d), ]))
    expect_equal(last$x, c(1, 4, 4))
    expect_equal(last$y, c(4, 4, 4 / 3))
    expect_equal(layer_scales(p)$x$dimension(), c(0, 4))
    expect_equal(layer_scales(p)$y$dimension(), c(0, 4))
    # The points are drawn over the lines and their labels.
    expect_s3_class(p$layers[[3L]]$geom, "GeomPoint")
    expect_equal(layer_data(p, 3L)$x, c(4, 2, 1, 0))
})

test_that("a feature with the ICC of a line is on it", {
    d <- layer_data(scatter(icc = 0.8), 1L)
    # Feature a: 4 / (4 + 1).
    expect_equal(approx(d$x, d$y, 4, ties = mean)$y, 1)
})

test_that("icc lines are parallel on log axes", {
    expect_no_warning(p <- scatter(x = positive, icc = c(0.6, 0.4, 0.5)) +
        log_axes)
    d <- layer_data(p, 1L)
    lines <- split(d, d$group)
    expect_length(lines, 3L)
    for (i in 1:3) {
        # In log10 units: slope 1, and the odds of the ICC as the height.
        expect_equal(lines[[i]]$y - lines[[i]]$x,
            rep(log10(c(1.5, 1, 2 / 3)[i]), nrow(lines[[i]])))
    }
    # The axes keep the range of the points.
    expect_equal(layer_scales(p)$x$dimension(), log10(c(1, 4)))
    expect_equal(layer_scales(p)$y$dimension(), log10(c(1, 4)))
    # On one log axis, the line is a curve through the same values.
    d <- layer_data(scatter(x = positive, icc = 0.75) + scale_x_log10(), 1L)
    expect_equal(d$y, 10^d$x / 3)
})

test_that("icc lines keep to limits and leave out lines off the plot", {
    p <- scatter(x = positive, icc = 0.5) + xlim(1, 4) + ylim(1, 4)
    expect_equal(range(layer_data(p, 1L)$x), c(1, 4))
    # Slope 999 does not cross the range on log axes.
    expect_no_warning(p <- scatter(x = positive, icc = c(0.001, 0.5)) +
        log_axes)
    expect_identical(unique(layer_data(p, 2L)$label), "ICC 0.5")
    expect_no_warning(p <- scatter(x = positive, icc = 0.001) + log_axes)
    expect_no_error(ggplotGrob(p))
    expect_identical(nrow(layer_data(p, 3L)), 3L)
})

test_that("each icc line has one label on it, inside the plot", {
    p <- scatter(icc = c(0.75, 0.25, 0.5, 0.5))
    lab <- layer_data(p, 2L)
    expect_identical(lab$label, c("ICC 0.25", "ICC 0.5", "ICC 0.75"))
    expect_equal(lab$y / lab$x, c(3, 1, 1 / 3))
    expect_true(all(lab$x > 0 & lab$x <= 4 & lab$y > 0 & lab$y <= 4))
    # Centred on the line, except at the left and right edge.
    share <- lab$x / 4
    middle <- share >= 0.05 & share <= 0.95
    expect_true(any(middle))
    expect_equal(lab$hjust[middle], rep(0.5, sum(middle)))
    expect_true(all(lab$hjust[share < 0.05] < 0.5))
    expect_true(all(lab$hjust[share > 0.95] > 0.5))
    expect_identical(layer_data(scatter(icc = 1 / 3), 2L)$label, "ICC 0.333")
})

test_that("labels of icc lines keep clear of points", {
    label_x <- function(between, within) {
        x <- toy
        rowData(x)$between <- between
        rowData(x)$within <- within
        layer_data(scatter(x = x, icc = 0.5), 2L)$x
    }
    # The corner of the plot is free, or holds a point.
    expect_equal(label_x(c(4, 0, 0, 0), c(0, 0, 0, 4)), 4)
    expect_lt(label_x(c(4, 0, 0, 0), c(4, 0, 0, 0)), 4)
})

test_that("missing and zero variances do not break the lines", {
    x <- toy
    rowData(x)$between[2L] <- NA
    p <- scatter(x = x, icc = 0.5)
    d <- suppressWarnings(layer_data(p, 1L))
    expect_equal(d$y, d$x)
    # One warning for the point, none for the lines.
    w <- capture_warnings(ggplotGrob(p))
    expect_length(w, 1L)
    # Zero has no place on a log axis; the line stays right.
    d <- suppressWarnings(layer_data(scatter(icc = 0.5) + log_axes, 1L))
    expect_equal(d$y, d$x)
    expect_true(all(is.finite(d$x)))
    # A single feature.
    d <- layer_data(scatter(x = toy[2L, ], icc = 0.5), 1L)
    expect_equal(range(d$x), c(0, 2))
    d <- layer_data(scatter(x = toy[2L, ], icc = 0.5) + log_axes, 1L)
    expect_equal(range(d$x), log10(2) + c(-0.5, 0.5))
})

test_that("icc is checked", {
    for (icc in list(0, 1, -0.5, 1.2, NA_real_, "0.5", numeric())) {
        expect_error(scatter(icc = icc), "'icc' must be numbers above 0")
    }
    expect_error(scatter(icc = 0.5, fit = "power"), "'fit' must be")
    expect_error(scatter(icc = 0.5, group.by = "arm"),
        "'group.by' must be NULL")
    expect_error(plotFeatureScatter(toy, "mean", icc = 0.5,
        time.point = 1:2, time.col = "t"), "cannot be used with 'time.point'")
})

test_that("icc needs two variances", {
    expect_error(scatter(icc = 0.5, x.stat = "mean", y.stat = "variance"),
        "'icc' needs two columns of rowData")
    expect_error(scatter(icc = 0.5, y.stat = "variance"),
        "'icc' needs two columns of rowData")
    expect_error(scatter(icc = 0.5, y.stat = "between"),
        "'x.stat' and 'y.stat' must be two different columns")
    expect_error(scatter(icc = 0.5, x.stat = "negative"),
        "'x.stat' must be a variance, but 'negative' has negative values")
    expect_warning(scatter(icc = 0.5, x.stat = "within",
        y.stat = "between"), "look swapped")
    expect_no_warning(scatter(icc = 0.5))
})

test_that("without icc nothing is added", {
    p <- scatter()
    expect_length(p$layers, 1L)
    expect_equal(layer_scales(p)$y$dimension(), c(1, 4))
    # Features can still be named.
    p <- scatter(icc = 0.5, label = "a")
    expect_identical(p$layers[[4L]]$data$.label, c("a", "", "", ""))
})
