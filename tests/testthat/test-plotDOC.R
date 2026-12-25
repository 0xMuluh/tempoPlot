library(SummarizedExperiment)
library(ggplot2)

toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 4L)),
    colData = DataFrame(id = c("s1", "s1", "s2", "s2")))
colnames(toy) <- paste0("c", 1:4)
o <- matrix(c(0, .9, .5, .4, .9, 0, .6, .3, .5, .6, 0, .8, .4, .3, .8, 0),
    4L, dimnames = list(colnames(toy), colnames(toy)))
S4Vectors::metadata(toy)$o <- o
S4Vectors::metadata(toy)$d <- 1 - o

test_that("plotDOC checks its arguments", {
    expect_error(plotDOC(toy, "none", "d"), "'overlap'")
    expect_error(plotDOC(toy, "o", "none"), "'dissimilarity'")
    expect_error(plotDOC(toy, "o", "d", pairs = "within"), "'group'")
    expect_error(plotDOC(toy, "o", "d", span = 0), "'span'")
    expect_error(plotDOC(toy, "o", "d", span = 1.5), "'span'")
})

test_that("plotDOC fades points above 1000 pairs and draws the LOWESS", {
    set.seed(1)
    many <- data.frame(.overlap = runif(1500), .dissimilarity = runif(1500))
    p <- .plot_doc(many, "o", "d")
    expect_equal(unique(layer_data(p, 1L)$alpha), 2 / 3)
    # The span of Bashan et al. (2016) by default.
    curve <- lowess(many$.overlap, many$.dissimilarity, f = 0.2,
        delta = 0.001 * diff(range(many$.overlap)))
    expect_equal(layer_data(p, 2L)$y, curve$y[order(curve$x)])
    expect_identical(unique(layer_data(p, 2L)$colour), .okabe_ito[1L])
    expect_identical(p$theme$legend.position, "bottom")
    some <- many[1:100, ]
    p <- .plot_doc(some, "o", "d", span = 0.5, alpha = 0.5)
    expect_equal(unique(layer_data(p, 1L)$alpha), 0.5)
    expect_equal(layer_data(p, 2L)$y,
        lowess(some$.overlap, some$.dissimilarity, f = 0.5,
            delta = 0.001 * diff(range(some$.overlap)))$y)
})

test_that("plotDOC counts pairs in tiles above 20,000 pairs", {
    set.seed(1)
    x <- runif(20001)
    many <- data.frame(.overlap = x, .dissimilarity = 1 - x^2 +
        rnorm(20001, sd = 0.1))
    p <- .plot_doc(many, "o", "d")
    tiles <- layer_data(p, 1L)
    expect_equal(sum(tiles$count), 20001)
    expect_lt(nrow(tiles), 61 * 61)
    # Dark tiles hold many pairs.
    light <- colSums(grDevices::col2rgb(tiles$fill))
    expect_lt(light[which.max(tiles$count)], light[which.min(tiles$count)])
    expect_identical(p$labels$fill, "pairs")
    # The line is the LOWESS at 1000 overlaps.
    curve <- layer_data(p, 2L)
    expect_identical(nrow(curve), 1000L)
    full <- lowess(many$.overlap, many$.dissimilarity, f = 0.2,
        delta = 0.001 * diff(range(x)))
    expect_equal(curve$y, approx(full, xout = curve$x,
        ties = "ordered")$y)
    # One pair fewer is drawn as points.
    q <- .plot_doc(many[-1L, ], "o", "d")
    expect_identical(nrow(layer_data(q, 1L)), 20000L)
})

test_that("plotDOC draws each pair once", {
    df <- plotDOC(toy, "o", "d")$data
    expect_identical(nrow(df), 6L)
    expect_equal(df$.dissimilarity, 1 - df$.overlap)
    w <- plotDOC(toy, "o", "d", group = "id", pairs = "within")$data
    expect_setequal(w$.overlap, c(0.9, 0.8))
    b <- plotDOC(toy, "o", "d", group = "id", pairs = "between")$data
    expect_setequal(b$.overlap, c(0.5, 0.4, 0.6, 0.3))
})
