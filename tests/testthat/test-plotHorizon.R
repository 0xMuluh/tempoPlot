library(SummarizedExperiment)
library(ggplot2)

# Feature a in s1 deviates 0, +3, -6 from its median 0 at times 0-2.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(c(
        0, 3, -6, 1, 1,
        2, 2, 2, 5, 9), 2L, byrow = TRUE,
        dimnames = list(c("a", "b"), paste0("c", 1:5)))),
    colData = DataFrame(id = c("s1", "s1", "s1", "s2", "s2"),
        t = c(0, 1, 2, 0, 1)))
# Part of band b at the samples, without the points between them.
band <- function(df, f, s, b) {
    df <- df[df$.feature == f & df$.panel == s & df$.band == b &
        df$.time %in% 0:2, ]
    df$.y[order(df$.time)]
}

test_that("plotHorizon checks its arguments", {
    expect_error(plotHorizon(toy, "t", "id", bands = 0), "'bands'")
    expect_error(plotHorizon(toy, "t", "id", centre = "max"))
    expect_error(plotHorizon(toy, "t", "id", assay.type = "none"),
        "'assay.type'")
})

test_that("plotHorizon folds deviations into bands", {
    df <- plotHorizon(toy, "t", "id", bands = 3)$data
    # The deviations of a that are not 0 are 3 and -6: the 95% quantile is
    # 5.85, so a band is 1.95 high and the last sample is cut off.
    expect_equal(band(df, "a", "s1", "1"), c(0, 1, 0))
    expect_equal(band(df, "a", "s1", "2"), c(0, 3 / 1.95 - 1, 0))
    expect_equal(band(df, "a", "s1", "-3"), c(0, 0, 1))
    # A constant series has no deviation.
    expect_true(all(band(df, "b", "s1", "1") == 0))
})

test_that("plotHorizon draws bands red above and blue below the centre", {
    p <- plotHorizon(toy, "t", "id", bands = 3)
    # Legend from the highest band to the lowest.
    expect_identical(get_guide_data(p, "fill")$.label,
        c("3", "2", "1", "-1", "-2", "-3"))
    fill <- ggplot_build(p)$plot$scales$get_scales("fill")
    expect_identical(fill$map(c(3, -3)), c("#B2182B", "#2166AC"))
    expect_identical(p$theme$legend.position, "bottom")
    expect_identical(p$labels$fill,
        "deviation from median\n(bands of 1/3 of the 95% quantile)")
    p <- plotHorizon(toy, "t", "id", bands = 1, centre = "baseline")
    expect_identical(p$labels$fill,
        "deviation from baseline\n(one band of the 95% quantile)")
})

test_that("plotHorizon has a legend in one row that fits 89 mm", {
    grDevices::pdf(NULL, width = 89 / 25.4, height = 70 / 25.4)
    on.exit(grDevices::dev.off())
    g <- ggplotGrob(plotHorizon(toy, "t", "id", bands = 3))
    box <- g$grobs[[which(g$layout$name == "guide-box-bottom")]]
    width <- grid::convertWidth(sum(box$grobs[[1L]]$widths), "mm",
        valueOnly = TRUE)
    expect_lt(width, 89)
    keys <- box$grobs[[1L]]$layout
    keys <- keys[grepl("^label", keys$name), ]
    expect_equal(nrow(keys), 6L)
    expect_length(unique(keys$t), 1L)
})

test_that("plotHorizon draws darker bands over paler ones", {
    p <- plotHorizon(toy, "t", "id", bands = 3)
    fill <- ggplot_build(p)$plot$scales$get_scales("fill")
    d <- layer_data(p)
    d <- d[d$PANEL == 1, ]
    groups <- function(b) d$group[d$fill == fill$map(b)]
    for (side in c(-1, 1)) {
        expect_gt(min(groups(3 * side)), max(groups(2 * side)))
        expect_gt(min(groups(2 * side)), max(groups(side)))
    }
})

test_that("plotHorizon cuts the bands from the line between samples", {
    df <- plotHorizon(toy, "t", "id", bands = 3)$data
    df <- df[df$.feature == "a" & df$.panel == "s1", ]
    t <- seq(0, 2, by = 0.01)
    drawn <- function(b) {
        d <- df[df$.band == b, ]
        approx(d$.time, d$.y, t)$y
    }
    up <- drawn(1) + drawn(2) + drawn(3)
    down <- drawn(-1) + drawn(-2) + drawn(-3)
    # Red and blue never share a time.
    expect_lt(max(pmin(up, down)), 1e-8)
    # The bands add up to the deviation, cut off at three bands.
    z <- approx(0:2, c(0, 3, -6) / 1.95, t)$y
    expect_equal(up - down, pmax(z, -3))
    # A band starts where the one before it is full.
    expect_lt(max(drawn(2)[drawn(1) < 1 - 1e-8]), 1e-8)
    expect_lt(max(drawn(-3)[drawn(-2) < 1 - 1e-8]), 1e-8)
})

test_that("plotHorizon draws no line to a missing value", {
    assay(toy)["a", 2] <- NA
    df <- plotHorizon(toy, "t", "id")$data
    a <- df[df$.feature == "a" & df$.panel == "s1" & df$.band == 1, ]
    expect_equal(a$.time, 0:2)
    expect_equal(is.na(a$.y), c(FALSE, TRUE, FALSE))
})

# One series of feature a at times 1, 2, ...
series <- function(values) {
    SummarizedExperiment(
        assays = list(counts = matrix(values, 1L,
            dimnames = list("a", NULL))),
        colData = DataFrame(t = seq_along(values)))
}
# Bands 1 to 3 above the centre at one time.
above <- function(df, time) {
    df <- df[df$.time == time & df$.band > 0, ]
    df$.y[order(df$.band)]
}

test_that("plotHorizon grades the few samples of a rare feature", {
    # 5 of 100 samples deviate. The 95% quantile of 10, 20, ..., 50 is 48,
    # so a band is 16 high.
    values <- rep(0, 100)
    values[seq(10, 90, by = 20)] <- seq(10, 50, by = 10)
    df <- plotHorizon(series(values), "t", bands = 3)$data
    expect_equal(above(df, 10), c(10 / 16, 0, 0))
    expect_equal(above(df, 30), c(1, 0.25, 0))
    expect_equal(above(df, 90), c(1, 1, 1))
    expect_equal(above(df, 50), c(1, 14 / 16, 0))
    # A single deviation fills the bands.
    values <- replace(rep(0, 40), 21, 6)
    df <- plotHorizon(series(values), "t", bands = 3)$data
    expect_equal(above(df, 21), c(1, 1, 1))
})

test_that("plotHorizon is not flattened by one extreme sample", {
    # 28 deviations of 1 and one of 100: the 95% quantile is 1.
    df <- plotHorizon(series(c(0, rep(1, 28), 100)), "t", bands = 3,
        centre = "baseline")$data
    expect_equal(above(df, 2), c(1, 1, 1))
})

test_that("plotHorizon warns when group.by is not used", {
    toy$arm <- c("x", "x", "x", "y", "y")
    expect_warning(plotHorizon(toy, "t", "id", group.by = "arm"),
        "level = \"group\"")
    expect_no_warning(plotHorizon(toy, "t", "id"))
})

test_that("plotHorizon breaks strips at skipped visits and at max.gap", {
    toy$v <- factor(c(0, 1, 3, 0, 1), levels = 0:3)
    df <- plotHorizon(toy, "v", "id")$data
    s1 <- df[df$.feature == "a" & df$.panel == "s1" & df$.band == 1, ]
    expect_equal(s1$.segment[s1$.time %in% 1:4], c(1, 1, 2))
    # Nothing is drawn between the visits 2 and 4.
    expect_false(any(s1$.time > 2 & s1$.time < 4))
    p <- plotHorizon(toy, "t", "id", max.gap = 0.5)
    s1 <- p$data[p$data$.feature == "a" & p$data$.panel == "s1" &
        p$data$.band == 1, ]
    expect_equal(s1$.segment, 1:3)
    expect_true(all(plotHorizon(toy, "t", "id")$data$.segment == 1))
})

test_that("plotHorizon centres on baseline and mean", {
    df <- plotHorizon(toy, "t", "id", bands = 1, centre = "baseline")$data
    # b in s2: 5, 9 from baseline 5 gives 0, +4 (the largest, one band).
    expect_equal(band(df, "b", "s2", "1"), c(0, 1))
    df <- plotHorizon(toy, "t", "id", bands = 1, centre = "mean")$data
    expect_equal(band(df, "b", "s2", "1"), c(0, 1))
    expect_equal(band(df, "b", "s2", "-1"), c(1, 0))
})

test_that("plotHorizon draws a strip per feature and panel", {
    p <- plotHorizon(toy, "t", "id")
    expect_s3_class(p$facet, "FacetGrid")
    # b has the larger mean, so it comes first (top).
    expect_identical(levels(p$data$.feature), c("b", "a"))
    expect_identical(class(p$layers[[1L]]$geom)[1L], "GeomRibbon")
    # Averaged subjects keep the order by abundance and get no empty strip.
    p <- plotHorizon(toy, "t", "id", level = "group")
    expect_identical(levels(p$data$.feature), c("b", "a"))
    expect_length(p$facet$params$cols, 0L)
    toy$arm <- c("x", "x", "x", "y", "y")
    p <- plotHorizon(toy, "t", "id", level = "group", group.by = "arm")
    expect_length(p$facet$params$cols, 1L)
    toy$date <- as.Date("2020-01-01") + toy$t
    expect_s3_class(plotHorizon(toy, "date", "id")$data$.time, "Date")
    toy$hour <- as.POSIXct("2020-01-01", tz = "UTC") + toy$t * 3600
    expect_s3_class(plotHorizon(toy, "hour", "id")$data$.time, "POSIXct")
})
