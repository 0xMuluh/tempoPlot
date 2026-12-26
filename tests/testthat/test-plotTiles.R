library(SummarizedExperiment)
library(ggplot2)

# Two features, two subjects; s1 at times 0, 1, 3 and s2 at 0, 1.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(c(
        1, 2, 4, 0, 3,
        5, 0, 0, 1, 1), 2L, byrow = TRUE,
        dimnames = list(c("a", "b"), paste0("c", 1:5)))),
    colData = DataFrame(id = c("s1", "s1", "s1", "s2", "s2"),
        t = c(0, 1, 3, 0, 1), arm = c("x", "x", "x", "y", "y")))
cells <- function(p) p$data[order(p$data$.panel, p$data$.feature,
    p$data$.time), ]

test_that("plotTiles checks its arguments", {
    expect_error(plotTiles(toy, "t", "id", assay.type = "none"),
        "'assay.type'")
    expect_error(plotTiles(toy, "t", "id", features = "z"), "'features'")
    expect_error(plotTiles(toy, "t", "id", top = 0), "'top'")
    expect_error(plotTiles(toy, "t", "id", value = "effect"))
    expect_error(plotTiles(toy, "t", "id", group.by = "none"), "'group.by'")
})

test_that("plotTiles draws a tile per feature and sample", {
    p <- plotTiles(toy, "t", "id")
    df <- cells(p)
    expect_identical(nrow(df), 10L)
    expect_equal(df$.value[df$.panel == "s1" & df$.feature == "a"],
        c(1, 2, 4))
    # Edges of s1 at 0, 1, 3: -0.5, 0.5, 2, 4.
    s1 <- df[df$.panel == "s1" & df$.feature == "a", ]
    expect_equal(s1$.width, c(1, 1.5, 2))
    expect_equal(s1$.mid, c(0, 1.25, 3))
    expect_s3_class(p$facet, "FacetWrap")
    # Feature a has the larger mean, so it is on top.
    expect_identical(levels(df$.feature), c("b", "a"))
})

test_that("plotTiles selects features", {
    expect_identical(levels(plotTiles(toy, "t", "id", top = 1)$data$.feature),
        "a")
    p <- plotTiles(toy, "t", "id", features = "b")
    expect_identical(unique(as.character(p$data$.feature)), "b")
})

test_that("plotTiles computes change and occupancy", {
    df <- cells(plotTiles(toy, "t", "id", value = "change"))
    expect_equal(df$.value[df$.panel == "s1" & df$.feature == "a"],
        c(0, 1, 3))
    expect_equal(df$.value[df$.panel == "s2" & df$.feature == "b"],
        c(0, 0))
    df <- cells(plotTiles(toy, "t", "id", value = "occupancy"))
    expect_equal(df$.value[df$.panel == "s1" & df$.feature == "b"],
        c(1, 0, 0))
    # a in s1 is 1, 2, 4: present above 1 at the last two times.
    df <- cells(plotTiles(toy, "t", "id", value = "occupancy",
        detection = 1))
    expect_equal(df$.value[df$.panel == "s1" & df$.feature == "a"],
        c(0, 1, 1))
    expect_error(plotTiles(toy, "t", "id", value = "occupancy",
        detection = "a"), "'detection'")
})

test_that("plotTiles averages subjects with level = 'group'", {
    p <- plotTiles(toy, "t", "id", value = "occupancy", level = "group")
    df <- cells(p)
    # At time 0, a is present in s1 only; b in both.
    expect_equal(df$.value[df$.feature == "a" & df$.time == 0], 0.5)
    expect_equal(df$.value[df$.feature == "b" & df$.time == 0], 1)
    expect_identical(p$labels$fill, "occupancy")
    p <- plotTiles(toy, "t", "id", level = "group", group.by = "arm")
    expect_setequal(p$data$.panel, c("x", "y"))
})

test_that("plotTiles orders by clustering and handles visits and Dates", {
    p <- plotTiles(toy, "t", "id", order.by = "cluster")
    expect_setequal(levels(p$data$.feature), c("a", "b"))
    toy$v <- factor(toy$t, levels = c(0, 1, 2, 3))
    df <- plotTiles(toy, "v", "id")$data
    expect_true(all(df$.width == 1))
    toy$date <- as.Date("2020-01-01") + toy$t
    expect_s3_class(plotTiles(toy, "date", "id")$data$.mid, "Date")
    toy$hour <- as.POSIXct("2020-01-01", tz = "UTC") + toy$t * 3600
    expect_s3_class(plotTiles(toy, "hour", "id")$data$.mid, "POSIXct")
    # A tile reaches at most max.gap / 2, so the gap from 1 to 3 is blank.
    s1 <- cells(plotTiles(toy, "t", "id", max.gap = 1.5))
    s1 <- s1[s1$.panel == "s1" & s1$.feature == "a", ]
    expect_equal(s1$.lower, c(-0.5, 0.5, 2.25))
    expect_equal(s1$.upper, c(0.5, 1.75, 3.75))
    expect_error(plotTiles(toy, "t", "id", max.gap = 0), "'max.gap'")
    one <- toy[, toy$id == "s1"]
    p <- plotTiles(one, "t")
    expect_identical(nrow(p$data), 6L)
})

test_that("plotTiles draws effects from a results table", {
    res <- data.frame(
        feature = rep(c("a", "b", "c"), each = 2),
        visit = factor(rep(c("v1", "v2"), 3)),
        lfc = c(1, -2, 0.1, 0.2, 3, 4),
        q = c(0.01, 0.2, 0.5, 0.5, 0.04, 0.001))
    p <- plotTiles(res, "visit", effect = "lfc", p.col = "q")
    df <- p$data
    expect_identical(nrow(df), 6L)
    expect_equal(df$.value[df$.feature == "a"], c(1, -2))
    # Visits are evenly spaced.
    expect_true(all(df$.width == 1))
    dots <- p$layers[[2L]]$data
    expect_setequal(paste(dots$.feature, dots$.time),
        c("a 1", "c 1", "c 2"))
    expect_identical(p$labels$fill, "lfc")
    # The largest mean absolute effects: c, then a.
    p <- plotTiles(res, "visit", effect = "lfc", top = 2)
    expect_setequal(as.character(p$data$.feature), c("a", "c"))
    expect_length(p$layers, 1L)
})

test_that("plotTiles checks results tables", {
    res <- data.frame(feature = c("a", "a"), t = c(1, 1), lfc = 1:2)
    expect_error(plotTiles(res, "t", effect = "none"), "'effect'")
    expect_error(plotTiles(res, "t", effect = "lfc"), "one row per")
    res$t <- c(1, 2)
    expect_error(plotTiles(res, "t", effect = "lfc", threshold = 2),
        "'threshold'")
    expect_s3_class(plotTiles(res, "t", effect = "lfc"), "ggplot")
    res$t <- c("week2", "week10")
    expect_error(plotTiles(res, "t", effect = "lfc"), "factor")
})

test_that("plotTiles keeps the time type of results tables", {
    res <- data.frame(feature = "a", lfc = 1:3,
        day = as.Date("2020-01-01") + c(0, 1, 30))
    df <- plotTiles(res, "day", effect = "lfc", max.gap = 2)$data
    df <- df[order(df$.time), ]
    expect_s3_class(df$.mid, "Date")
    # Dates keep their spacing; the 29-day gap stays blank.
    expect_equal(df$.width, c(1, 1.5, 2))
    # POSIXct times are in hours.
    res$hour <- as.POSIXct("2020-01-01", tz = "UTC") + c(0, 1, 30) * 3600
    df <- plotTiles(res, "hour", effect = "lfc", max.gap = 2)$data
    df <- df[order(df$.time), ]
    expect_s3_class(df$.mid, "POSIXct")
    expect_equal(df$.width, c(1, 1.5, 2))
    res$visit <- factor(c("w2", "w10", "w20"), levels = c("w2", "w10", "w20"))
    df <- plotTiles(res, "visit", effect = "lfc")$data
    expect_equal(df$.time[order(df$.value)], 1:3)
})

test_that("plotTiles fills changes blue below zero, red above, NA grey", {
    # Change of b in s1 is 0, -5, -5 (the lowest); of a in s1 0, 1, 3.
    p <- plotTiles(toy, "t", "id", value = "change")
    fill <- ggplot_build(p)$plot$scales$get_scales("fill")
    expect_identical(col2rgb(fill$map(c(-5, 0))),
        col2rgb(c("#2166AC", "grey90")))
    rgb <- col2rgb(fill$map(3))
    expect_gt(rgb["red", 1L], rgb["blue", 1L])
    assay(toy)[1L, 2L] <- NA
    p <- plotTiles(toy, "t", "id")
    ld <- layer_data(p, 1L)
    expect_identical(ld$fill[is.na(p$data$.value)], "grey50")
    expect_identical(ld$fill[which.max(p$data$.value)], "#FDE725")
    expect_identical(p$theme$legend.position, "bottom")
})

test_that("plotTiles draws one panel per subject of a results table", {
    res <- data.frame(feature = rep(c("a", "b"), each = 4),
        id = rep(rep(c("s1", "s2"), each = 2), 2), t = rep(c(1, 2), 4),
        lfc = 1:8)
    p <- plotTiles(res, "t", effect = "lfc", group = "id")
    expect_setequal(p$data$.panel, c("s1", "s2"))
    expect_s3_class(p$facet, "FacetWrap")
    d <- p$data[p$data$.panel == "s2" & p$data$.feature == "b", ]
    expect_equal(d$.value[order(d$.time)], 7:8)
    expect_error(plotTiles(res, "t", effect = "lfc"), "one row per")
    expect_error(plotTiles(res, "t", effect = "lfc", group = "none"),
        "'group'")
})

test_that("plotTiles draws categorical effects", {
    # c has three cells with a strain, a two, b one.
    res <- data.frame(feature = rep(c("a", "b", "c"), each = 3),
        t = rep(1:3, 3),
        strain = c("s1", "s1", NA, NA, "s2", NA, "s1", "s2", "s2"),
        q = c(0.01, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.01))
    p <- plotTiles(res, "t", effect = "strain", p.col = "q")
    expect_identical(levels(p$data$.feature), c("b", "a", "c"))
    ld <- layer_data(p, 1L)
    expect_identical(unique(ld$fill[p$data$.value %in% "s1"]), "#0072B2")
    expect_identical(unique(ld$fill[p$data$.value %in% "s2"]), "#E69F00")
    expect_true(all(ld$fill[is.na(p$data$.value)] == "grey50"))
    expect_setequal(paste(p$layers[[2L]]$data$.feature,
        p$layers[[2L]]$data$.time), c("a 1", "c 3"))
    expect_identical(p$labels$fill, "strain")
    p <- plotTiles(res, "t", effect = "strain", top = 2)
    expect_setequal(as.character(p$data$.feature), c("a", "c"))
    # Factors keep their levels; logicals are categories too.
    res$strain <- factor(res$strain, levels = c("s2", "s1"))
    p <- plotTiles(res, "t", effect = "strain")
    expect_identical(unique(layer_data(p, 1L)$fill[p$data$.value %in%
        "s2"]), "#0072B2")
    res$shared <- res$strain == "s1"
    expect_s3_class(plotTiles(res, "t", effect = "shared"), "ggplot")
    res$day <- as.Date("2020-01-01") + res$t
    expect_error(plotTiles(res, "t", effect = "day"), "'effect'")
    res$q <- as.character(res$q)
    expect_error(plotTiles(res, "t", effect = "shared", p.col = "q"),
        "'p.col'")
})

test_that("plotTiles clusters categorical profiles by matching cells", {
    # a and c share their strains at every time; b differs everywhere.
    res <- data.frame(feature = rep(c("a", "b", "c"), each = 3),
        t = rep(1:3, 3),
        strain = c("x", "x", "y", "y", "y", "x", "x", "x", "y"))
    lv <- levels(plotTiles(res, "t", effect = "strain",
        order.by = "cluster")$data$.feature)
    expect_identical(abs(diff(match(c("a", "c"), lv))), 1L)
    expect_false(lv[2L] == "b")
})

test_that("plotTiles clusters with the larger means on top", {
    # Clusters {a, b} and {c, d}; the mean of c is the largest.
    res <- data.frame(feature = rep(c("a", "b", "c", "d"), each = 2),
        t = rep(1:2, 4), lfc = c(1, 1, 1.1, 1.1, 9, 9, 8, 8))
    lv <- function(res) levels(plotTiles(res, "t", effect = "lfc",
        order.by = "cluster")$data$.feature)
    expect_identical(lv(res), c("a", "b", "d", "c"))
    res$lfc <- -res$lfc
    expect_identical(lv(res), c("c", "d", "b", "a"))
    # A feature without values has no mean.
    res$lfc[1:2] <- NA
    expect_setequal(lv(res), c("a", "b", "c", "d"))
})

test_that("plotTiles has a square-root scale for abundances only", {
    fill <- function(p) p$scales$get_scales("fill")$get_transformation()$name
    p <- plotTiles(toy, "t", "id")
    expect_identical(fill(p), "sqrt")
    # Values 0, 1 and 4 are evenly spaced on the scale.
    ld <- layer_data(p)
    even <- layer_data(ggplot(data.frame(v = c(0, 1, 2, sqrt(5))),
        aes(v, v, fill = v)) + geom_tile() + .scale_sequential("fill"))
    expect_identical(unique(ld$fill[p$data$.value == 1]), even$fill[2L])
    expect_identical(unique(ld$fill[p$data$.value == 4]), even$fill[3L])
    neg <- toy
    assay(neg) <- assay(neg) - 2
    expect_identical(fill(plotTiles(neg, "t", "id")), "identity")
    expect_identical(fill(plotTiles(toy, "t", "id", value = "occupancy")),
        "identity")
})

test_that("plotTiles centres values on both sides of zero on zero", {
    rgb_of <- function(x) unname(col2rgb(x))
    z <- toy
    assay(z)[] <- c(-2, 0, 4, 1, -1, 2, NA, 3, 0, -4)
    p <- plotTiles(z, "t", "id")
    ld <- layer_data(p)
    v <- p$data$.value
    # Every value has its tile and no value is outside the colours.
    expect_equal(sort(v), c(-4, -2, -1, 0, 0, 1, 2, 3, 4))
    expect_identical(unique(ld$fill[is.na(v)]), "grey50")
    expect_false("grey50" %in% ld$fill[!is.na(v)])
    fill <- function(x) rgb_of(unique(ld$fill[v %in% x]))
    expect_equal(fill(0), rgb_of("grey90"))
    expect_equal(fill(-4), rgb_of("#2166AC"))
    expect_equal(fill(4), rgb_of("#B2182B"))
    # The key covers all values.
    scale <- ggplot_build(p)$plot$scales$get_scales("fill")
    expect_equal(scale$get_limits(), c(-4, 4))
    colour_at <- function(p, x) rgb_of(ggplot_build(p)$plot$scales$
        get_scales("fill")$map(x))
    # s1 has values from -2 to 4: the blue of -2 is no stronger than before.
    s1 <- plotTiles(z[, z$id == "s1"], "t", "id")
    expect_equal(colour_at(s1, -2), fill(-2))
    # The order by peak and the means of groups have the same middle.
    for (p in list(plotTiles(z, "t", "id", order.by = "peak"),
            plotTiles(z, "t", "id", level = "group"))) {
        expect_equal(colour_at(p, 0), rgb_of("grey90"))
    }
})

test_that("plotTiles keeps viridis for values on one side of zero", {
    ends <- function(p) {
        ld <- layer_data(p)
        ld$fill[c(which.min(p$data$.value), which.max(p$data$.value))]
    }
    viridis <- c("#440154", "#FDE725")
    expect_identical(ends(plotTiles(toy, "t", "id")), viridis)
    # Logarithms of shares are never positive.
    logs <- toy
    assay(logs) <- assay(logs) - 5
    p <- plotTiles(logs, "t", "id")
    expect_equal(max(p$data$.value), 0)
    expect_identical(ends(p), viridis)
})

test_that("plotTiles warns that group.by needs level = 'group'", {
    expect_warning(plotTiles(toy, "t", "id", group.by = "arm"),
        "only with level = \"group\"")
    expect_no_warning(plotTiles(toy, "t", "id"))
})

# Peaks in s1: late at 3, early at 1, big and small at 2, flat never.
peaks <- SummarizedExperiment(
    assays = list(counts = matrix(c(
        1, 2, 9,   9, 1, 1,
        5, 1, 1,   0, 0, 7,
        2, 8, 3,   0, 0, 0,
        1, 3, 1,   1, 1, 3,
        4, 4, 4,   1, 9, 1), 5L, byrow = TRUE,
        dimnames = list(c("late", "early", "big", "small", "flat"), NULL))),
    colData = DataFrame(id = rep(c("s1", "s2"), each = 3L),
        t = rep(1:3, 2L), arm = rep(c("x", "y"), each = 3L)))
top_down <- function(p) rev(levels(p$data$.feature))

test_that("plotTiles orders features by their peak in the first panel", {
    p <- plotTiles(peaks, "t", "id", order.by = "peak")
    # big and small peak together; the mean of big is larger. flat has no
    # peak in s1, whatever it does in s2.
    expect_identical(top_down(p), c("early", "big", "small", "late",
        "flat"))
    # The y positions of both panels follow this order.
    ld <- layer_data(p)
    y <- tapply(as.numeric(ld$y), list(p$data$.feature, ld$PANEL), unique)
    expect_equal(y[c("flat", "late", "small", "big", "early"), ],
        cbind(1:5, 1:5), ignore_attr = TRUE)
    # s2 alone: late at 1, flat at 2, early (mean 7 / 3) and small (5 / 3)
    # at 3, big never.
    p <- plotTiles(peaks[, peaks$id == "s2"], "t", order.by = "peak")
    expect_identical(top_down(p), c("late", "flat", "early", "small",
        "big"))
    # The first subject by name sets the order, not the first level.
    peaks$id <- factor(peaks$id, levels = c("s2", "s1"))
    p <- plotTiles(peaks, "t", "id", order.by = "peak")
    expect_identical(top_down(p)[1L], "early")
    # The default order stays.
    expect_identical(levels(plotTiles(peaks, "t", "id")$data$.feature),
        levels(plotTiles(peaks, "t", "id", order.by = "mean")$data$.feature))
})

test_that("plotTiles takes the first of tied peaks and skips NA", {
    # early is also 5 at time 3, and still peaks at time 1.
    assay(peaks)["early", 3L] <- 5
    # Without its value at 3, late peaks at 2, with a mean below small.
    assay(peaks)["late", 3:6] <- c(NA, 0, 0, 0)
    # small has no value in s1.
    assay(peaks)["small", 1:3] <- NA
    p <- plotTiles(peaks, "t", "id", order.by = "peak")
    expect_identical(top_down(p)[1:3], c("early", "big", "late"))
    expect_setequal(top_down(p)[4:5], c("small", "flat"))
})

test_that("plotTiles orders by peak in the first level of group.by", {
    peaks$visit <- factor(peaks$t)
    p <- plotTiles(peaks, "visit", "id", level = "group", group.by = "arm",
        order.by = "peak")
    expect_identical(top_down(p)[1L], "early")
    peaks$arm <- factor(peaks$arm, levels = c("none", "y", "x"))
    p <- plotTiles(peaks, "visit", "id", level = "group", group.by = "arm",
        order.by = "peak")
    expect_identical(top_down(p), c("late", "flat", "early", "small",
        "big"))
    # The means of both subjects: late 5, 1.5, 5; early 2.5, 0.5, 4;
    # big 1, 4, 1.5; small 1, 2, 2; flat 2.5, 6.5, 2.5.
    p <- plotTiles(peaks, "visit", "id", level = "group", order.by = "peak")
    expect_identical(top_down(p), c("late", "flat", "big", "small",
        "early"))
})

test_that("plotTiles orders by peak with visits, dates and one time", {
    peaks$visit <- factor(c("w1", "w2", "w10")[peaks$t],
        levels = c("w1", "w2", "w10"))
    peaks$day <- as.Date("2020-01-01") + peaks$t
    order <- c("early", "big", "small", "late", "flat")
    for (time in c("visit", "day")) {
        p <- plotTiles(peaks, time, "id", order.by = "peak")
        expect_identical(top_down(p), order)
    }
    # One time has no peaks, which leaves the order of the means.
    one <- peaks[, 1L]
    expect_identical(plotTiles(one, "t", order.by = "peak")$data$.feature,
        plotTiles(one, "t")$data$.feature)
})

test_that("plotTiles orders the effects of a results table by peak", {
    res <- data.frame(feature = rep(c("a", "b", "c"), each = 3),
        t = rep(1:3, 3), lfc = c(-3, -2, -1, 0, 2, 1, 4, 0, 0))
    p <- plotTiles(res, "t", effect = "lfc", order.by = "peak")
    # The largest value, not the largest absolute one: a peaks at 3.
    expect_identical(top_down(p), c("c", "b", "a"))
    # A feature that is not in the first panel comes last.
    two <- rbind(cbind(res, id = "s1"),
        data.frame(feature = "d", t = 1:3, lfc = c(9, 0, 0), id = "s2"))
    p <- plotTiles(two, "t", effect = "lfc", group = "id",
        order.by = "peak")
    expect_identical(top_down(p), c("c", "b", "a", "d"))
    res$strain <- "x"
    expect_error(plotTiles(res, "t", effect = "strain", order.by = "peak"),
        "needs a numeric 'effect'")
})
