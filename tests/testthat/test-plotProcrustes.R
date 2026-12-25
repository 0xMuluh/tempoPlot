library(SummarizedExperiment)
library(SingleCellExperiment)
library(ggplot2)

set.seed(1)
a <- matrix(rnorm(40), 20L)
theta <- pi / 5
rot <- matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), 2L)
toy <- SingleCellExperiment(assays = list(counts = matrix(1, 1L, 20L)),
    colData = DataFrame(g = rep(c("x", "y"), 10)))
reducedDim(toy, "A") <- a
reducedDim(toy, "B") <- 3 * a %*% rot + 5
reducedDim(toy, "C") <- matrix(rnorm(60), 20L)

# The subtitle is an expression, with m2 as a superscript.
subtitle <- function(p) {
    deparse(p$labels$subtitle, width.cutoff = 500L)
}

test_that("plotProcrustes checks its arguments", {
    expect_error(plotProcrustes(toy, "none"), "'dimred'")
    expect_error(plotProcrustes(toy, "A", "C", ncomponents = 3),
        "'ncomponents'")
    expect_error(plotProcrustes(toy, "A", "C", ncomponents = 1),
        "at least two")
    expect_error(plotProcrustes(toy, "A", "C", arrow.alpha = 2),
        "'arrow.alpha'")
    expect_error(plotProcrustes(toy, "A", "C", arrow.linewidth = -1),
        "'arrow.linewidth'")
})

test_that("plotProcrustes selects components as scater does", {
    reducedDim(toy, "Cr") <- reducedDim(toy, "C")[, c(1, 3, 2)]
    # Both rotate components 1 and 2 of C onto its components 1 and 3.
    p1 <- plotProcrustes(toy, "C", "Cr", ncomponents = c(1, 3))
    p2 <- plotProcrustes(toy, "Cr", "C", ncomponents = 2)
    expect_equal(p1$data, p2$data)
    expect_identical(p1$coordinates$ratio, 1)
})

test_that("plotProcrustes undoes rotation, scaling and shift", {
    p <- plotProcrustes(toy, "A", "B", colour.by = "g")
    expect_equal(p$data$.x2, p$data$.x, tolerance = 1e-8)
    expect_identical(subtitle(p), paste0("\"A (points) to B (arrows); \" ",
        "* italic(m)^2 == \"0.000\""))
    expect_identical(p$labels$colour, "g")
    expect_setequal(layer_data(p, 2L)$colour, c("#0072B2", "#E69F00"))
    expect_identical(p$theme$legend.position, "bottom")
})

test_that("plotProcrustes agrees with vegan", {
    skip_if_not_installed("vegan")
    p <- plotProcrustes(toy, "A", "C")
    v <- vegan::procrustes(a, reducedDim(toy, "C")[, 1:2],
        symmetric = TRUE)
    expect_match(subtitle(p), sprintf("italic(m)^2 == \"%.3f\"", v$ss),
        fixed = TRUE)
    # Both drawn configurations are those of vegan, so the drawn squared
    # distances add up to m2.
    df <- p$data
    expect_equal(cbind(df$.x, df$.y), v$X, ignore_attr = TRUE)
    expect_equal(cbind(df$.x2, df$.y2), v$Yrot, ignore_attr = TRUE)
    expect_equal(sum((df$.x2 - df$.x)^2 + (df$.y2 - df$.y)^2), v$ss)
})

test_that("plotProcrustes passes width and opacity to the arrows", {
    p <- plotProcrustes(toy, "A", "C")
    arrows <- layer_data(p, 1L)
    expect_true(all(arrows$linewidth == 0.5 & arrows$alpha == 0.6))
    p <- plotProcrustes(toy, "A", "C", arrow.linewidth = 0.2,
        arrow.alpha = 0.3, size = 3)
    arrows <- layer_data(p, 1L)
    expect_true(all(arrows$linewidth == 0.2 & arrows$alpha == 0.3))
    expect_true(all(layer_data(p, 2L)$size == 3))
})

test_that("plotProcrustes matches samples across experiments", {
    e1 <- toy[, 1:15]
    e2 <- toy[, 20:6]
    colnames(e1) <- paste0("s", 1:15)
    colnames(e2) <- paste0("s", 20:6)
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        list(one = e1, two = e2))
    p <- plotProcrustes(mae, "one", "two", dimred = "A")
    expect_identical(nrow(p$data), 10L)
    expect_equal(p$data$.x2, p$data$.x, tolerance = 1e-8)
    expect_error(plotProcrustes(mae, "one", "none", dimred = "A"),
        "'experiment2'")
})
