library(SummarizedExperiment)
library(ggplot2)

# s1 and s2 are sampled at both times, s3 only at the first.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(c(
        1, 10, 3, 30, 100,
        0, 4, 0, 0, 5,
        8, 0, 0, 0, 0,
        0, 0, 0, 0, 7), 4L, byrow = TRUE,
        dimnames = list(c("a", "b", "c", "d"), paste0("c", 1:5)))),
    colData = DataFrame(id = c("s1", "s1", "s2", "s2", "s3"),
        t = c(1, 2, 1, 2, 1), arm = c("u", "u", "v", "v", "v")))

scatter <- function(x = toy, x.stat = "mean", ..., time.point = c(1, 2),
        time.col = "t") {
    suppressWarnings(suppressMessages(plotFeatureScatter(x, x.stat, ...,
        time.point = time.point, time.col = time.col)))
}
# Points in the units of the panel (log10 on log axes).
points_of <- function(p) {
    is.point <- vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"),
        logical(1L))
    layer_data(p, which(is.point))
}
axis_of <- function(p, axis = "x") {
    ggplot_build(p)$layout$panel_params[[1L]][[axis]]
}

test_that("two times: arguments are checked", {
    expect_error(scatter(x.stat = "median"), "'x.stat' must be one of mean")
    scored <- toy
    rowData(scored)$score <- 1:4
    expect_error(scatter(scored, x.stat = "score"),
        "'x.stat' must be one of mean")
    expect_error(scatter(y.stat = "variance"), "leave out 'y.stat'")
    expect_error(scatter(fit = "power"), "'fit' must be \"none\"")
    expect_error(scatter(time.col = NULL), "'time.col'")
    expect_error(scatter(time.point = 1), "'time.point' must be two")
    expect_error(scatter(time.point = c(1, 1)), "two different values")
    expect_error(scatter(time.point = c(1, 9)), "'time.point' must be two")
    expect_error(scatter(group = "nope"), "'group'")
    expect_error(scatter(label = "z"), "'label'")
    # Both arguments do nothing without time.point.
    expect_error(plotFeatureScatter(toy, "mean", "cv", time.col = "t"),
        "'time.col' needs 'time.point'\\.$")
    expect_error(plotFeatureScatter(toy, "mean", "cv", group = "arm"),
        "'group' needs 'time.point'.*'group.by'")
    x <- toy
    x$t[1L] <- NA
    expect_error(scatter(x), "NA values; 1 of 5")
    expect_error(scatter(x, group = "id"), "NA values; 1 of 5")
    x$t <- c("1", "2", "1", "2", "1")
    expect_error(scatter(x), "convert it to a factor")
})

test_that("two times: group keeps the subjects sampled at both", {
    p <- scatter(group = "id")
    # Means of s1 and s2; d is zero in both at both times.
    expect_identical(p$data$.feature, c("a", "b", "c"))
    expect_equal(p$data$.x, c(2, 0, 4))
    expect_equal(p$data$.y, c(20, 2, 0))
    expect_identical(p$labels$x, "mean at t 1 (n = 2)")
    expect_identical(p$labels$y, "mean at t 2 (n = 2)")
    expect_message(suppressWarnings(plotFeatureScatter(toy, "mean",
        time.point = c(1, 2), time.col = "t", group = "id")),
        "Left out 1 of 3 subjects")
    expect_message(suppressWarnings(plotFeatureScatter(toy, "mean",
        time.point = c(1, 2), time.col = "t", group = "id")),
        "Left out 1 features whose mean is zero at both times.")
    # The order of time.point decides the axes, not the time.
    q <- scatter(group = "id", time.point = c(2, 1))
    expect_equal(q$data$.x, p$data$.y)
    expect_equal(q$data$.y, p$data$.x)
    # Samples at other times change nothing.
    more <- toy[, c(1:5, 1:2)]
    colnames(more) <- paste0("c", 1:7)
    more$t[6:7] <- 3:4
    expect_equal(scatter(more, group = "id")$data, p$data)
    expect_error(scatter(toy[, c(1, 4)], group = "id"), "No subject")
})

test_that("two times: without group all samples are used", {
    expect_no_message(expect_no_warning(
        p <- plotFeatureScatter(toy, "mean", time.point = c(1, 2),
            time.col = "t")))
    expect_equal(p$data$.x, c(104, 5, 8, 7) / 3)
    expect_equal(p$data$.y, c(20, 2, 0, 0))
    expect_identical(p$labels$x, "mean at t 1 (n = 3)")
    expect_identical(p$labels$y, "mean at t 2 (n = 2)")
    # y.stat may repeat x.stat.
    expect_equal(scatter(y.stat = "mean")$data, p$data)
})

test_that("two times: zeros are in the margin of log axes", {
    p <- scatter(group = "id")
    ld <- points_of(p)
    # Values above zero go from 2 to 20, one unit of log10.
    zero <- log10(2) - 0.12
    expect_equal(ld$x, c(log10(2), zero, log10(4)))
    expect_equal(ld$y, c(log10(20), log10(2), zero))
    lim <- c(log10(2) - 0.18, log10(20) + 0.04)
    for (axis in c("x", "y")) {
        view <- axis_of(p, axis)
        expect_equal(view$continuous_range, lim)
        expect_equal(view$get_breaks(), c(zero, log10(c(2, 5, 10, 20))),
            ignore_attr = TRUE)
        expect_identical(as.character(view$get_labels()),
            c("0", "2", "5", "10", "20"))
    }
    # The margin ends between the zeros and the smallest value.
    band <- layer_data(p, 1L)
    edge <- log10(2) - 0.06
    expect_equal(band$xmin, lim[c(1, 1)])
    expect_equal(band$xmax, c(edge, lim[2]))
    expect_equal(band$ymax, c(lim[2], edge))
    # The line of no change.
    line <- layer_data(p, 2L)
    expect_equal(c(line$slope, line$intercept), c(1, 0))
    expect_equal(p$coordinates$ratio, 1)
})

test_that("two times: no margin without zeros", {
    p <- scatter(toy["a", ], group = "id")
    expect_false(any(vapply(p$layers, function(l)
        inherits(l$geom, "GeomRect"), logical(1L))))
    expect_equal(axis_of(p)$continuous_range,
        c(log10(2) - 0.04, log10(20) + 0.04))
    expect_false("0" %in% axis_of(p)$get_labels())
})

test_that("two times: breaks of log axes", {
    expect_equal(.log_breaks(0, 1), c(1, 2, 5, 10))
    expect_equal(.log_breaks(-2, 0), c(0.01, 0.03, 0.1, 0.3, 1))
    expect_equal(.log_breaks(-6.5, -0.5), 10^(-6:-1))
    expect_equal(.log_breaks(-7, -1), 10^c(-7, -5, -3, -1))
    # A single value still gets an axis of a factor of ten.
    axis <- .log_axis(c(1, 1))
    expect_equal(axis$limits, 10^c(-0.54, 0.54))
    expect_equal(axis$breaks, c(0.5, 1, 2))
    expect_null(axis$zero)
})

test_that("two times: occupancy, variance and cv", {
    p <- scatter(x.stat = "occupancy", group = "id")
    # Shares of two subjects; d is absent at both times.
    expect_identical(p$data$.feature, c("a", "b", "c"))
    expect_equal(p$data$.x, c(1, 0, 0.5))
    expect_equal(p$data$.y, c(1, 0.5, 0))
    expect_setequal(points_of(p)$x, p$data$.x)
    expect_equal(axis_of(p)$continuous_range, c(-0.05, 1.05))
    p <- scatter(x.stat = "variance", group = "id")
    expect_equal(p$data$.x, c(2, 0, 32))
    expect_equal(p$data$.y, c(200, 8, 0))
    expect_identical(as.character(axis_of(p)$get_labels())[1L], "0")
    # The cv of a feature with a mean of zero does not exist.
    expect_message(p <- suppressWarnings(plotFeatureScatter(toy, "cv",
        time.point = c(1, 2), time.col = "t", group = "id")),
        "Left out 3 features whose cv cannot be computed at one or both times.")
    expect_equal(p$data$.x, sqrt(2) / 2)
    expect_equal(p$data$.y, sqrt(200) / 20)
    # One subject has a mean but no variance.
    one <- toy[, 1:2]
    p <- scatter(one, group = "id")
    expect_equal(p$data$.x, c(1, 0, 8))
    expect_equal(p$data$.y, c(10, 4, 0))
    expect_error(scatter(one, x.stat = "variance", group = "id"),
        "No feature has a variance")
})

test_that("two times: equal occupancies are one point sized by number", {
    tie <- toy[c("a", "a", "a", "b"), ]
    rownames(tie) <- letters[1:4]
    p <- scatter(tie, x.stat = "occupancy", group = "id")
    ld <- points_of(p)
    ld <- ld[order(ld$x), ]
    expect_equal(ld$x, c(0, 1))
    expect_equal(unname(ld$n), c(1, 3))
    expect_true(ld$size[1L] < ld$size[2L])
    expect_identical(p$labels$size, "features")
    p <- scatter(tie, x.stat = "occupancy", group = "id", size = 2)
    expect_identical(unique(points_of(p)$size), 2)
})

test_that("two times: occupancies are counted within groups", {
    tie <- toy[c("a", "a", "a", "b", "b"), ]
    rownames(tie) <- letters[1:5]
    p <- scatter(tie, x.stat = "occupancy", group = "id", group.by = "arm")
    ld <- points_of(p)
    # u: three copies of a at (1, 1), two of b at (0, 1). v: three of a at
    # (1, 1); b is absent at both times.
    ld <- ld[order(ld$colour, ld$x), ]
    expect_identical(ld$colour, c("#0072B2", "#0072B2", "#E69F00"))
    expect_equal(ld$x, c(0, 1, 1))
    expect_equal(ld$y, c(1, 1, 1))
    expect_equal(unname(ld$n), c(2, 3, 3))
    expect_equal(ld$size[2L], ld$size[3L])
    expect_true(ld$size[1L] < ld$size[2L])
    # Both legends: the groups, and whole numbers of features.
    expect_identical(get_guide_data(p, "colour")$.label,
        c("u (n = 1)", "v (n = 1)"))
    expect_equal(as.numeric(get_guide_data(p, "size")$.label), c(2, 3))
    q <- scatter(tie[1:4, ], x.stat = "occupancy", group = "id")
    expect_equal(as.numeric(get_guide_data(q, "size")$.label), 1:3)
})

test_that("two times: missing values and log ratios", {
    na <- toy
    assay(na)["a", 1L] <- NA
    assay(na)["b", c(2L, 4L)] <- NA
    expect_message(p <- suppressWarnings(plotFeatureScatter(na, "mean",
        time.point = c(1, 2), time.col = "t", group = "id")),
        "Left out 1 features whose mean cannot be computed")
    expect_identical(p$data$.feature, c("a", "c"))
    expect_equal(p$data$.x, c(3, 4))
    # Negative values have linear axes, on which zero is a value.
    ratio <- toy
    assay(ratio)["a", ] <- c(-1, 2, -3, 4, 0)
    p <- scatter(ratio, group = "id")
    expect_equal(p$data$.x, c(-2, 0, 4, 0))
    expect_equal(points_of(p)$x, p$data$.x)
    expect_false("GeomRect" %in% class(p$layers[[1L]]$geom))
    expect_error(scatter(ratio, x.stat = "occupancy"), "non-negative")
})

test_that("two times: statistics are within groups", {
    p <- scatter(group = "id", group.by = "arm")
    u <- p$data[p$data$.by == "u", ]
    v <- p$data[p$data$.by == "v", ]
    # s1 in u, s2 in v; s3 has no second sample.
    expect_identical(u$.feature, c("a", "b", "c"))
    expect_equal(u$.x, c(1, 0, 8))
    expect_equal(u$.y, c(10, 4, 0))
    expect_identical(v$.feature, "a")
    expect_equal(c(v$.x, v$.y), c(3, 30))
    expect_identical(get_guide_data(p, "colour")$.label,
        c("u (n = 1)", "v (n = 1)"))
    expect_identical(unique(points_of(p)$colour), c("#0072B2", "#E69F00"))
    expect_identical(p$labels$x, "mean at t 1 (n = 2)")
    # Without subjects, s3 counts at the first time.
    q <- scatter(group.by = "arm")
    expect_identical(get_guide_data(q, "colour")$.label,
        c("u (n = 1)", "v (n = 2, 1)"))
    # The order of the levels is kept, also in panels.
    x <- toy
    x$arm <- factor(x$arm, levels = c("v", "u"))
    q <- scatter(x, group = "id", group.by = "arm")
    expect_identical(get_guide_data(q, "colour")$.label,
        c("v (n = 1)", "u (n = 1)"))
    q <- q + facet_wrap(".by")
    expect_identical(as.integer(table(points_of(q)$PANEL)), c(1L, 3L))
    # A subject keeps the group of its first time.
    x$arm <- c("u", "v", "v", "u", "v")
    q <- scatter(x, group = "id", group.by = "arm")
    expect_equal(q$data$.y, p$data$.y)
})

test_that("two times: features left out in every group or in some", {
    left_out <- function(x, x.stat = "mean", group.by = "arm") {
        text <- character()
        withCallingHandlers(
            suppressWarnings(plotFeatureScatter(x, x.stat,
                time.point = c(1, 2), time.col = "t", group = "id",
                group.by = group.by)),
            message = function(m) {
                text <<- c(text, sub("\n$", "", conditionMessage(m)))
                invokeRestart("muffleMessage")
            })
        grep("features", text, value = TRUE)
    }
    # d is zero in u and v, b and c only in v.
    expect_identical(left_out(toy), paste("Left out 1 features whose mean",
        "is zero at both times in every group, and 2 in some groups."))
    expect_identical(left_out(toy[c("a", "b"), ]), paste("Left out 1",
        "features whose mean is zero at both times in some groups."))
    expect_identical(left_out(toy[c("a", "d"), ]), paste("Left out 1",
        "features whose mean is zero at both times in every group."))
    # Without groups, b and c are drawn.
    expect_identical(left_out(toy, group.by = NULL),
        "Left out 1 features whose mean is zero at both times.")
    # a has no value in u, but is drawn in v.
    na <- toy[c("a", "b"), ]
    assay(na)["a", 1L] <- NA
    expect_identical(left_out(na), c(
        paste("Left out 1 features whose mean cannot be computed at one or",
            "both times in some groups."),
        "Left out 1 features whose mean is zero at both times in some groups."
    ))
})

test_that("two times: samples and groups that cannot be used", {
    toy$arm <- c("u", "u", NA, "v", "v")
    call <- function(x, ...) {
        suppressWarnings(plotFeatureScatter(x, "mean", time.point = c(1, 2),
            time.col = "t", group.by = "arm", ...))
    }
    expect_message(p <- call(toy, group = "id"),
        "Left out 1 subjects with a missing 'arm' at the first value")
    expect_identical(p$labels$x, "mean at t 1 (n = 1)")
    expect_identical(p$labels$y, "mean at t 2 (n = 1)")
    # Without subjects, only the sample without a group is left out.
    expect_message(p <- call(toy), "Removed 1 samples with a missing 'arm'")
    expect_identical(get_guide_data(p, "colour")$.label,
        c("u (n = 1)", "v (n = 1)"))
    # A group missing at the second time only is taken from the first.
    toy$arm <- c("u", NA, "v", "v", "v")
    p <- scatter(group = "id", group.by = "arm", x = toy)
    expect_identical(get_guide_data(p, "colour")$.label,
        c("u (n = 1)", "v (n = 1)"))
    toy$arm <- c(NA, "u", NA, "v", "v")
    expect_error(suppressMessages(call(toy, group = "id")),
        "No group of 'arm'")
    toy$arm <- c("u", "u", "v", "v", "w")
    expect_message(p <- call(toy), "Left out groups .*: w\\.")
    expect_identical(levels(p$data$.by), c("u", "v"))
    toy$arm <- c("u", "v", "u", "v", "u")
    expect_error(suppressMessages(call(toy)), "No group of 'arm'")
})

test_that("two times: dates and visits give the same points", {
    p <- scatter(group = "id")
    x <- toy
    x$day <- as.Date("2024-01-01") + x$t
    x$visit <- factor(paste("week", x$t))
    q <- scatter(x, group = "id", time.col = "day",
        time.point = as.Date(c("2024-01-02", "2024-01-03")))
    expect_equal(q$data, p$data)
    expect_identical(q$labels$x, "mean at day 2024-01-02 (n = 2)")
    q <- scatter(x, group = "id", time.col = "visit",
        time.point = c("week 1", "week 2"))
    expect_equal(q$data, p$data)
    x$when <- as.POSIXct("2024-01-01 08:00:00", tz = "UTC") + 3600 * x$t
    q <- scatter(x, group = "id", time.col = "when",
        time.point = x$when[1:2])
    expect_equal(q$data, p$data)
    expect_identical(q$labels$y, "mean at when 2024-01-01 10:00:00 (n = 2)")
})

test_that("two times: two samples of a subject at one time", {
    # c1 and c5 are both of s1 at the first time.
    x <- toy
    x$id[5L] <- "s1"
    expect_error(scatter(x, group = "id"), "1 found, the first for 's1' at 1")
    # Without group, each sample counts.
    p <- scatter(x)
    expect_equal(p$data$.x[1L], (1 + 3 + 100) / 3)
    expect_identical(p$labels$x, "mean at t 1 (n = 3)")
})

test_that("two times: ties, names and point arguments", {
    tie <- toy[c("a", "a", "b"), ]
    rownames(tie) <- c("a", "a2", "b")
    p <- scatter(tie, group = "id", label = c("a2", "b"), alpha = 1)
    ld <- points_of(p)
    expect_identical(nrow(ld), 3L)
    expect_equal(ld$x[1L], ld$x[2L])
    expect_identical(unique(ld$alpha), 1)
    expect_identical(unique(points_of(scatter())$alpha), 0.5)
    # A name is at the place of its point, also in the margin.
    text <- layer_data(p, length(p$layers))
    expect_identical(text$label, c("", "a2", "b"))
    expect_equal(text$x, ld$x)
})

test_that("two times: one experiment of a MultiAssayExperiment", {
    mae <- MultiAssayExperiment::MultiAssayExperiment(list(first = toy),
        colData = colData(toy))
    expect_equal(scatter(mae, group = "id")$data,
        scatter(group = "id")$data)
})
