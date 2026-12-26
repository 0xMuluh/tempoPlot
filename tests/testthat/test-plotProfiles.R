library(SummarizedExperiment)
library(ggplot2)

# Subject s1 at times 0-2, s2 at times 0-1. Means over the samples at each
# time: a 2, 3, 3; b 5, 5, 5 (constant); c 1, 2, 4. a and c form cluster
# x, b cluster y.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(c(
        1, 2, 3, 3, 4,
        5, 5, 5, 5, 5,
        0, 2, 4, 2, 2), 3L, byrow = TRUE,
        dimnames = list(c("a", "b", "c"), paste0("c", 1:5)))),
    colData = DataFrame(id = c("s1", "s1", "s1", "s2", "s2"),
        t = c(0, 1, 2, 0, 1)),
    rowData = DataFrame(cluster = c("x", "y", "x")))
values <- function(p, f) {
    df <- p$data[p$data$.feature == f, ]
    df$.value[order(df$.time)]
}
cluster_mean <- function(p, k) {
    df <- p$layers[[2L]]$data
    df <- df[startsWith(as.character(df$.cluster), k), ]
    df$.value[order(df$.time)]
}

test_that("plotProfiles checks its arguments", {
    expect_error(plotProfiles(toy, "t", "id", clust.col = "none"),
        "'clust.col' must be one column name of rowData")
    expect_error(plotProfiles(toy, "t", "id", clust.col = NULL),
        "'clust.col'")
    expect_error(plotProfiles(toy, "t", "id", scale = "yes"), "'scale'")
    expect_error(plotProfiles(toy, "none", "id"), "'time.col'")
    expect_error(plotProfiles(toy, "t", "id", events = data.frame(x = 1)),
        "'events'")
})

test_that("plotProfiles draws mean values over samples at each time", {
    p <- plotProfiles(toy, "t", "id", scale = FALSE)
    expect_equal(values(p, "a"), c(2, 3, 3))
    expect_equal(values(p, "c"), c(1, 2, 4))
    # The bold line of x is the mean of a and c.
    expect_equal(cluster_mean(p, "x"), c(1.5, 2.5, 3.5))
    expect_identical(p$labels$y, "Mean counts")
})

test_that("plotProfiles scales each feature's mean trajectory", {
    p <- plotProfiles(toy, "t", "id")
    expect_equal(values(p, "a"), as.vector(scale(c(2, 3, 3))))
    # A constant trajectory is drawn at 0.
    expect_equal(values(p, "b"), c(0, 0, 0))
    expect_equal(cluster_mean(p, "x"), (as.vector(scale(c(2, 3, 3))) +
        as.vector(scale(c(1, 2, 4)))) / 2)
    expect_identical(p$labels$y, "Scaled mean counts")
})

test_that("plotProfiles draws a panel per cluster with its size", {
    p <- plotProfiles(toy, "t", "id")
    expect_s3_class(p$facet, "FacetWrap")
    expect_identical(levels(p$data$.cluster), c("x (n = 2)", "y (n = 1)"))
    expect_identical(class(p$layers[[1L]]$geom)[1L], "GeomLine")
    expect_identical(p$layers[[2L]]$aes_params$colour, .okabe_ito[[1L]])
    # Features without a cluster are left out; top keeps the largest.
    rowData(toy)$cluster[2L] <- NA
    expect_identical(levels(plotProfiles(toy, "t", "id")$data$.cluster),
        "x (n = 2)")
    p <- plotProfiles(toy, "t", "id", top = 1)
    expect_identical(unique(as.character(p$data$.feature)), "a")
})

test_that("plotProfiles orders panels by factor levels or sorted values", {
    rowData(toy)$cluster <- factor(c("x", "y", "x"), levels = c("y", "x"))
    p <- plotProfiles(toy, "t", "id")
    expect_identical(levels(p$data$.cluster), c("y (n = 1)", "x (n = 2)"))
    rowData(toy)$cluster <- c(10, 2, 10)
    p <- plotProfiles(toy, "t", "id")
    expect_identical(levels(p$data$.cluster), c("2 (n = 1)", "10 (n = 2)"))
})

test_that("plotProfiles breaks lines at gaps and keeps the time class", {
    toy$v <- factor(c(0, 1, 3, 0, 1), levels = 0:3)
    p <- plotProfiles(toy, "v", "id")
    expect_equal(p$data$.segment[p$data$.feature == "a"], c(1, 1, 2))
    expect_equal(p$layers[[2L]]$data$.segment[
        startsWith(as.character(p$layers[[2L]]$data$.cluster), "x")],
        c(1, 1, 2))
    p <- plotProfiles(toy, "t", "id", max.gap = 0.5)
    expect_equal(p$data$.segment[p$data$.feature == "a"], 1:3)
    toy$date <- as.Date("2020-01-01") + toy$t
    expect_s3_class(plotProfiles(toy, "date", "id")$data$.time, "Date")
})

test_that("plotProfiles marks events in every panel", {
    events <- data.frame(start = c(0, 1), end = c(0.5, NA),
        label = c("batch", "added"))
    p <- plotProfiles(toy, "t", "id", events = events)
    geoms <- unname(vapply(p$layers, function(l) class(l$geom)[1L],
        character(1)))
    expect_identical(geoms,
        c("GeomRect", "GeomText", "GeomLine", "GeomLine", "GeomVline",
            "GeomText"))
    expect_equal(p$layers[[5L]]$data$.start, 1)
    # Both events are named in every panel, without a legend.
    expect_setequal(layer_data(p, 2L)$label, "batch")
    expect_setequal(layer_data(p, 6L)$label, "added")
    expect_identical(nrow(layer_data(p, 6L)), 2L)
    expect_null(p$labels$linetype)
    # The labels have room above the lines.
    top <- function(p) {
        range <- ggplot_build(p)$layout$panel_params[[1L]]$y.range
        v <- range(p$data$.value, na.rm = TRUE)
        (range[2L] - v[2L]) / diff(v)
    }
    expect_equal(top(p), 0.15)
    expect_equal(top(plotProfiles(toy, "t", "id",
        events = events[c("start", "end")])), 0.05)
})

geoms_of <- function(p) {
    vapply(p$layers, function(l) class(l$geom)[1L], character(1L),
        USE.NAMES = FALSE)
}

test_that("highlight: arguments are checked", {
    draw <- function(highlight, ..., clust.col = NULL) {
        plotProfiles(toy, "t", "id", highlight = highlight,
            clust.col = clust.col, ...)
    }
    expect_error(draw(1), "'highlight' must be NULL or row names")
    expect_error(draw(character()), "'highlight' must be NULL or row names")
    expect_error(draw(c("a", "zz")), "not found: zz")
    expect_error(draw("a", assay.type = "none"), "'assay.type'")
    expect_error(draw("a", clust.col = "none"),
        "or NULL for one panel per subject")
    rowData(toy)$cluster[2L] <- NA
    expect_error(draw("b", clust.col = "cluster"),
        "features without a cluster: b")
    # Twelve colours, so twelve features.
    many <- SummarizedExperiment(
        assays = list(counts = matrix(1:26, 13L,
            dimnames = list(letters[1:13], NULL))),
        colData = DataFrame(t = 1:2))
    expect_error(plotProfiles(many, "t", clust.col = NULL,
        highlight = letters[1:13]), "13 features, but there are only 12")
    p <- plotProfiles(many, "t", clust.col = NULL,
        highlight = letters[1:12])
    expect_identical(get_guide_data(p, "colour")$.label,
        c(letters[1:12], "other features (n = 1)"))
})

test_that("highlight: one panel per subject with the values of its samples", {
    p <- plotProfiles(toy, "t", "id", clust.col = NULL, scale = FALSE,
        highlight = "c")
    expect_identical(geoms_of(p), c("GeomLine", "GeomLine"))
    # Grey lines of a and b behind, then c in the first colour.
    ld <- layer_data(p, 1L)
    expect_identical(unique(ld$colour), "grey65")
    s1 <- ld[ld$PANEL == 1, ]
    expect_equal(sort(s1$y), c(1, 2, 3, 5, 5, 5))
    expect_length(unique(ld$group), 4L)
    ld <- layer_data(p, 2L)
    expect_identical(unique(ld$colour), .okabe_ito[[1L]])
    expect_equal(ld$y, c(0, 2, 4, 2, 2))
    expect_equal(ld$x, c(0, 1, 2, 0, 1))
    expect_identical(as.integer(ld$PANEL), c(1L, 1L, 1L, 2L, 2L))
    expect_identical(get_guide_data(p, "colour")$.label,
        c("c", "other features (n = 2)"))
    expect_identical(p$labels$y, "counts")

    # Panels in level order; one series has no panel title.
    toy$id <- factor(toy$id, levels = c("s2", "s1"))
    p <- plotProfiles(toy, "t", "id", clust.col = NULL, highlight = "c")
    expect_identical(levels(p$data$.panel), c("s2", "s1"))
    expect_equal(layer_data(p, 2L)$x, c(0, 1, 0, 1, 2))
    p <- plotProfiles(toy[, 1:3], "t", clust.col = NULL, highlight = "c")
    expect_s3_class(p$facet, "FacetNull")
})

test_that("highlight: lines are scaled within their panel", {
    p <- plotProfiles(toy, "t", "id", clust.col = NULL, highlight = "a")
    ld <- layer_data(p, 2L)
    # a is 1, 2, 3 in s1 and 3, 4 in s2.
    expect_equal(ld$y, c(-1, 0, 1, -sqrt(0.5), sqrt(0.5)))
    expect_identical(p$labels$y, "Scaled counts")
})

test_that("highlight: colours follow its order and all of it is drawn", {
    p <- plotProfiles(toy, "t", "id", clust.col = NULL, scale = FALSE,
        highlight = c("c", "a", "c"))
    key <- get_guide_data(p, "colour")
    expect_identical(key$.label, c("c", "a", "other features (n = 1)"))
    expect_identical(key$colour, c(.okabe_ito[1:2], "grey65"))
    ld <- layer_data(p, 2L)
    expect_equal(sort(ld$y[ld$colour == .okabe_ito[[1L]]]),
        c(0, 2, 2, 2, 4))
    # b has the largest mean; c is drawn although top leaves it out.
    p <- plotProfiles(toy, "t", "id", clust.col = NULL, top = 1,
        highlight = "c")
    expect_setequal(p$data$.feature, c("b", "c"))
    p <- plotProfiles(toy, "t", "id", clust.col = NULL, features = "a",
        highlight = "c")
    expect_setequal(p$data$.feature, c("a", "c"))
    # Without other features there is no grey key.
    p <- plotProfiles(toy, "t", "id", clust.col = NULL,
        features = "c", highlight = "c")
    expect_identical(geoms_of(p), "GeomLine")
    expect_identical(get_guide_data(p, "colour")$.label, "c")
})

test_that("highlight: clusters keep their panels, with a black mean", {
    p <- plotProfiles(toy, "t", "id", scale = FALSE, highlight = "c")
    expect_identical(levels(p$data$.cluster), c("x (n = 2)", "y (n = 1)"))
    expect_identical(geoms_of(p), rep("GeomLine", 3L))
    ld <- layer_data(p, 2L)
    expect_identical(unique(ld$colour), "black")
    expect_equal(ld$y[ld$PANEL == 1], c(1.5, 2.5, 3.5))
    key <- get_guide_data(p, "colour")
    expect_identical(key$.label,
        c("c", "other features (n = 2)", "cluster mean"))
    expect_identical(key$colour, c(.okabe_ito[[1L]], "grey65", "black"))
    # The mean of c over the subjects at each time.
    ld <- layer_data(p, 3L)
    expect_equal(ld$y, c(1, 2, 4))
    expect_identical(unique(ld$colour), .okabe_ito[[1L]])
    # Other arguments are for the grey lines.
    p <- plotProfiles(toy, "t", "id", highlight = "c", linewidth = 2)
    expect_true(all(layer_data(p, 1L)$linewidth == 2))
    expect_true(all(layer_data(p, 3L)$linewidth == 0.5))
})

test_that("highlight: values without a neighbour are points", {
    assay(toy, "counts")["a", c(1L, 3L)] <- NA
    p <- plotProfiles(toy, "t", "id", clust.col = NULL, scale = FALSE,
        highlight = "a")
    expect_identical(geoms_of(p), c("GeomLine", "GeomLine", "GeomPoint"))
    ld <- suppressWarnings(layer_data(p, 3L))
    expect_equal(c(ld$x, ld$y), c(1, 2))
    # s1 has no sample at visit 2: its value at visit 3 stands alone.
    toy$v <- factor(c(0, 1, 3, 0, 1), levels = 0:3)
    p <- plotProfiles(toy, "v", "id", clust.col = NULL, scale = FALSE,
        highlight = "c")
    ld <- layer_data(p, 4L)
    expect_equal(c(ld$x, ld$y), c(4, 4))
    expect_identical(unique(ld$colour), .okabe_ito[[1L]])
})

test_that("highlight: dates, events and many subjects", {
    toy$date <- as.Date("2020-01-01") + toy$t
    events <- data.frame(start = as.Date("2020-01-02"), label = "added")
    p <- plotProfiles(toy, "date", "id", clust.col = NULL,
        highlight = "a", events = events)
    expect_s3_class(p$data$.time, "Date")
    expect_identical(geoms_of(p),
        c("GeomLine", "GeomLine", "GeomVline", "GeomText"))
    many <- SummarizedExperiment(
        assays = list(counts = matrix(1:204, 2L,
            dimnames = list(c("a", "b"), NULL))),
        colData = DataFrame(id = rep(1:51, each = 2L), t = rep(1:2, 51)))
    expect_warning(plotProfiles(many, "t", "id", clust.col = NULL,
        highlight = "a"), "51 panels are too small to read; use fewer")
})
