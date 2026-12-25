library(SummarizedExperiment)
library(ggplot2)

set.seed(1)
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 60L)),
    colData = DataFrame(v = c(rnorm(30, -2, 0.3), rnorm(30, 2, 0.3)),
        arm = rep(c("a", "b"), 30)))

test_that("plotLandscape checks its arguments", {
    expect_error(plotLandscape(toy, "none"))
    expect_error(plotLandscape(toy, "v", scale = "log"))
    expect_error(plotLandscape(toy, "v", group.by = "none"), "'group.by'")
    expect_error(plotLandscape(toy[, 1], "v"), "two different values")
    expect_error(plotLandscape(toy[, c(1, 1)], "v"), "two different values")
    se <- toy
    rownames(se) <- "f"
    expect_error(plotLandscape(se, "f", assay.type = "clr"),
        "'assay.type' must be one of assayNames")
})

test_that("plotLandscape draws the density and the potential", {
    p <- plotLandscape(toy, "v", bw = 0.3)
    d <- density(toy$v, bw = 0.3, from = min(toy$v), to = max(toy$v))
    expect_equal(p$data$.y, d$y)
    # Two states: the density peaks near -2 and 2 and dips at 0.
    mid <- p$data$.y[which.min(abs(p$data$.x))]
    expect_lt(mid, max(p$data$.y) / 10)
    q <- plotLandscape(toy, "v", scale = "potential", bw = 0.3)
    expect_equal(q$data$.y, -log(d$y[d$y > 0]))
    expect_identical(q$labels$y, "potential (-log density)")
})

test_that("plotLandscape passes bw and adjust to density, ... to the line", {
    p <- plotLandscape(toy, "v", bw = 0.3, adjust = 2, linetype = "dashed",
        linewidth = 2)
    expect_equal(p$data$.y, density(toy$v, bw = 0.3, adjust = 2,
        from = min(toy$v), to = max(toy$v))$y)
    ld <- layer_data(p, 1L)
    expect_true(all(ld$linetype == "dashed" & ld$linewidth == 2))
})

test_that("plotLandscape ends each curve where its data end", {
    for (scale in c("density", "potential")) {
        p <- plotLandscape(toy, "v", scale = scale)
        expect_equal(range(p$data$.x), range(toy$v))
        p <- plotLandscape(toy, "v", scale = scale, group.by = "arm")
        for (arm in c("a", "b")) {
            expect_equal(range(p$data$.x[p$data$.by == arm]),
                range(toy$v[toy$arm == arm]))
        }
    }
})

test_that("plotLandscape keeps the level order and drops missing groups", {
    se <- toy
    se$arm <- factor(se$arm, levels = c("b", "a"))
    p <- plotLandscape(se, "v", group.by = "arm")
    expect_identical(get_guide_data(p, "colour")$.label, c("b", "a"))
    se$arm[1:2] <- NA
    expect_message(p <- plotLandscape(se, "v", group.by = "arm"),
        "Removed 2 samples")
    expect_identical(nrow(layer_data(p, 2L)), 58L)
})

test_that("plotLandscape draws one curve per group", {
    p <- plotLandscape(toy, "v", group.by = "arm")
    expect_identical(levels(p$data$.by), c("a", "b"))
    expect_identical(p$labels$colour, "arm")
    expect_identical(unique(layer_data(p, 1L)$colour), .okabe_ito[1:2])
    expect_identical(p$theme$legend.position, "bottom")
})

test_that("plotLandscape names the groups without a curve", {
    se <- toy
    se$v[se$arm == "b"] <- 0
    expect_message(p <- plotLandscape(se, "v", group.by = "arm"),
        "two different values of 'v': b")
    expect_identical(unique(as.character(p$data$.by)), "a")
    # The samples keep their ticks, and the other group its colour.
    expect_identical(nrow(layer_data(p, 2L)), 60L)
    expect_identical(unique(layer_data(p, 1L)$colour), .okabe_ito[1L])
    expect_no_message(plotLandscape(toy, "v", group.by = "arm"))
})

test_that("plotLandscape reads features from counts by default", {
    se <- SummarizedExperiment(
        assays = list(other = matrix(0, 1L, 60L, dimnames = list("f")),
            counts = matrix(toy$v, 1L, dimnames = list("f"))))
    p <- plotLandscape(se, "f", bw = 0.3)
    expect_equal(p$data$.y, density(toy$v, bw = 0.3, from = min(toy$v),
        to = max(toy$v))$y)
    # The axis title names the assay of a feature, not of a column.
    expect_identical(p$labels$x, "f (counts)")
    expect_identical(plotLandscape(toy, "v")$labels$x, "v")
})
