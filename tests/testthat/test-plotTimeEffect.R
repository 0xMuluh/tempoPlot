library(SummarizedExperiment)
library(ggplot2)

effect <- data.frame(t = c(0, 1, 2, 0, 1, 2), estimate = c(0, 1, 2, 0, -1, -2),
    lower = c(-1, 0, 1, -1, -2, -3), upper = c(1, 2, 3, 1, 0, -1),
    contrast = rep(c("a", "b"), each = 3L))
# Two permutations of the effect of contrast a.
null <- data.frame(permutation = rep(1:2, each = 3L), t = c(0, 1, 2, 0, 1, 2),
    estimate = c(0.5, -0.5, 0, -0.5, 0.5, 0))

test_that("plotTimeEffect checks its arguments", {
    expect_error(plotTimeEffect(effect, "time"), "'time.col'")
    expect_error(plotTimeEffect(effect, "t", group.by = "arm"), "'group.by'")
    expect_error(plotTimeEffect(effect, "contrast"), "numeric, Date")
    hour <- transform(effect, t = as.POSIXct("2020-01-01", tz = "UTC") +
        t * 3600)
    expect_s3_class(layer_scales(plotTimeEffect(hour, "t"))$x,
        "ScaleContinuousDatetime")
    expect_error(plotTimeEffect(effect[, -2L], "t"), "estimate")
    expect_error(plotTimeEffect(effect[, -3L], "t"), "together")
    tse <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 1L)))
    expect_error(plotTimeEffect(tse, "effect", "t"), "'name'")
    expect_error(plotTimeEffect(effect, "t", p.col = "p"), "'p.col'")
    expect_error(plotTimeEffect(effect, "t", size.by = "n"), "'size.by'")
    expect_error(plotTimeEffect(effect, "t", null = effect), "'null'")
    expect_error(plotTimeEffect(effect, "t",
        null = transform(null, t = factor(t))), "type of 'x'")
    expect_error(plotTimeEffect(effect, "t", p.col = "estimate",
        threshold = 0), "'threshold'")
    expect_error(plotTimeEffect(effect, "t", p.col = "estimate",
        null = null), "'p.col'")
})

test_that("plotTimeEffect draws estimates and intervals against zero", {
    p <- plotTimeEffect(effect, "t", group.by = "contrast")
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    expect_identical(unname(geoms), c("GeomHline", "GeomRibbon", "GeomLine"))
    expect_equal(layer_data(p, 1L)$yintercept, 0)
    expect_equal(sort(layer_data(p, 2L)$ymin), sort(effect$lower))
    line <- layer_data(p, 3L)
    expect_equal(sort(line$y), sort(effect$estimate))
    expect_identical(unique(line$colour), .okabe_ito[1:2])
    expect_identical(unique(layer_data(p, 2L)$fill), .okabe_ito[1:2])
    expect_identical(p$theme$legend.position, "bottom")
    expect_identical(p$labels$colour, "contrast")

    # Without an interval or groups: one line; ... goes to the line.
    p <- plotTimeEffect(effect[effect$contrast == "a", 1:2], "t",
        linewidth = 3)
    expect_length(p$layers, 2L)
    expect_true(all(layer_data(p, 2L)$linewidth == 3))
})

test_that("plotTimeEffect reads results from metadata(x)", {
    tse <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 1L)))
    S4Vectors::metadata(tse)$effect <- effect
    p <- plotTimeEffect(tse, "effect", "t", group.by = "contrast")
    expect_equal(sort(layer_data(p, 3L)$y), sort(effect$estimate))
})

test_that("plotTimeEffect draws permutations behind the effect", {
    a <- effect[effect$contrast == "a", ]
    p <- plotTimeEffect(a, "t", null = null)
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    expect_identical(unname(geoms),
        c("GeomHline", "GeomLine", "GeomRibbon", "GeomLine"))
    curves <- layer_data(p, 2L)
    expect_length(unique(curves$group), 2L)
    expect_equal(curves$y, null$estimate)
    expect_true(all(curves$colour == "grey50" & curves$alpha == 0.2))

    # With the group.by column, each null takes the colour of its group.
    grouped <- rbind(transform(null, contrast = "a"),
        transform(null, contrast = "b"))
    p <- plotTimeEffect(effect, "t", group.by = "contrast", null = grouped)
    curves <- layer_data(p, 2L)
    expect_length(unique(curves$group), 4L)
    expect_setequal(curves$colour, .okabe_ito[1:2])
})

test_that("plotTimeEffect draws p-values on a log scale", {
    effect$p <- c(0.01, 0.1, 0.001, 0.5, 0.05, 1)
    effect$n <- c(10, 20, 30, 10, 20, 30)
    p <- plotTimeEffect(effect, "t", group.by = "contrast", p.col = "p",
        threshold = 0.01, size.by = "n")
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    # No interval: lower and upper belong to the estimate.
    expect_identical(unname(geoms), c("GeomHline", "GeomLine", "GeomPoint"))
    expect_equal(layer_data(p, 1L)$yintercept, -2)
    expect_identical(layer_data(p, 1L)$linetype, "dashed")
    expect_equal(sort(layer_data(p, 2L)$y), sort(log10(effect$p)))
    points <- layer_data(p, 3L)
    expect_identical(order(points$size), order(effect$n))
    expect_identical(p$labels$y, "p")
})

test_that("plotTimeEffect draws the line at null.value", {
    expect_identical(layer_data(plotTimeEffect(effect, "t"), 1L)$yintercept,
        0)
    p <- plotTimeEffect(effect, "t", null.value = 1)
    expect_identical(layer_data(p, 1L)$yintercept, 1)
    expect_error(plotTimeEffect(effect, "t", null.value = "1"),
        "'null.value'")
})

test_that("plotTimeEffect draws points with intervals at visits", {
    effect$visit <- factor(effect$t, levels = c(9, 0, 1, 2))
    p <- plotTimeEffect(effect, "visit", group.by = "contrast")
    geoms <- unname(vapply(p$layers, function(l) class(l$geom)[1L],
        character(1)))
    expect_identical(geoms,
        c("GeomHline", "GeomLine", "GeomLinerange", "GeomPoint",
            "GeomBlank"))
    # Visits without an effect are left out; a and b are side by side.
    expect_identical(as.vector(layer_scales(p)$x$get_limits()),
        c("0", "1", "2"))
    points <- layer_data(p, 4L)
    expect_equal(as.numeric(points$x), c(0.9, 1.9, 2.9, 1.1, 2.1, 3.1))
    expect_equal(points$y, effect$estimate)
    expect_identical(points$colour, rep(.okabe_ito[1:2], each = 3L))
    range <- layer_data(p, 3L)
    expect_equal(as.numeric(range$x), as.numeric(points$x))
    expect_equal(range$ymin, effect$lower)
    expect_equal(range$ymax, effect$upper)
    line <- layer_data(p, 2L)
    expect_equal(sort(as.numeric(line$x)), sort(as.numeric(points$x)))
    expect_length(unique(line$group), 2L)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    expect_no_warning(ggplotGrob(p))

    # One group stays at the visits; ... goes to the line.
    a <- effect[effect$contrast == "a", ]
    p <- plotTimeEffect(a, "visit", linewidth = 3)
    expect_equal(as.numeric(layer_data(p, 4L)$x), 1:3)
    expect_true(all(layer_data(p, 2L)$linewidth == 3))
    # One line joins the visits.
    expect_length(unique(layer_data(p, 2L)$group), 1L)
    # An estimate without an interval keeps its point.
    a$lower[3L] <- a$upper[3L] <- NA
    expect_identical(nrow(layer_data(plotTimeEffect(a, "visit"), 4L)), 3L)
    # Without intervals, points and their line.
    p <- plotTimeEffect(a[c("visit", "estimate")], "visit")
    expect_length(p$layers, 3L)
})

test_that("visits of an effect can be renamed", {
    effect$visit <- factor(effect$t, levels = c(9, 0, 1, 2))
    for (by in list(NULL, "contrast")) {
        d <- if (is.null(by)) effect[1:3, ] else effect
        p <- suppressMessages(plotTimeEffect(d, "visit", group.by = by) +
            scale_x_discrete(labels = function(v) paste0("V", v)))
        expect_identical(as.vector(layer_scales(p)$x$get_limits()),
            c("0", "1", "2"))
        expect_identical(as.character(get_guide_data(p, "x")$.label),
            c("V0", "V1", "V2"))
    }
})

test_that("permutations and p-values follow the visits", {
    a <- transform(effect[effect$contrast == "a", ], t = factor(t),
        p = c(0.01, 0.1, 1), n = 1:3)
    p <- plotTimeEffect(a, "t", null = transform(null, t = factor(t)))
    curves <- layer_data(p, 2L)
    expect_equal(as.numeric(curves$x), rep(1:3, 2L))
    expect_equal(curves$y, null$estimate)
    # With group.by, they are drawn at the place of their group.
    grouped <- rbind(transform(null, contrast = "a"),
        transform(null, contrast = "b"))
    curves <- layer_data(plotTimeEffect(transform(effect, t = factor(t)),
        "t", group.by = "contrast",
        null = transform(grouped, t = factor(t))), 2L)
    x_of <- function(i) {
        at <- curves$colour == .okabe_ito[[i]]
        sort(unique(round(as.numeric(curves$x[at]), 6)))
    }
    expect_equal(x_of(1L), c(0.9, 1.9, 2.9))
    expect_equal(x_of(2L), c(1.1, 2.1, 3.1))
    # size.by sizes the points, which are drawn once.
    p <- plotTimeEffect(a, "t", p.col = "p", size.by = "n")
    geoms <- unname(vapply(p$layers, function(l) class(l$geom)[1L],
        character(1)))
    expect_identical(geoms, c("GeomHline", "GeomLine", "GeomPoint"))
    expect_equal(layer_data(p, 3L)$y, c(-2, -1, 0))
    expect_identical(order(layer_data(p, 3L)$size), 1:3)
})
