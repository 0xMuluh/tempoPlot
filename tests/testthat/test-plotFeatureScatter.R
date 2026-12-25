library(SummarizedExperiment)
library(ggplot2)

toy <- SummarizedExperiment(
    assays = list(counts = matrix(c(
        1, 3, 0, 4,
        10, 30, 20, 40,
        100, 300, 200, 400), 3L, byrow = TRUE,
        dimnames = list(c("a", "b", "c"), paste0("c", 1:4)))),
    colData = DataFrame(arm = c("x", "x", "y", "y")),
    rowData = DataFrame(score = c(1, 2, 3), label = c("p", "q", "r")))

test_that("plotFeatureScatter checks its arguments", {
    expect_error(plotFeatureScatter(toy, "median", "variance"), "'x.stat'")
    expect_error(plotFeatureScatter(toy, "mean", "label"), "'y.stat'")
    expect_error(plotFeatureScatter(toy, "mean", "variance",
        fit = "neutral"), "occupancy")
    # Relative abundances would give a flat curve at zero.
    assay(toy, "rel") <- t(t(assay(toy)) / colSums(assay(toy)))
    expect_error(plotFeatureScatter(toy, "mean", "occupancy",
        assay.type = "rel", fit = "neutral"), "counts")
    expect_error(plotFeatureScatter(toy, "mean", "cv", label = "d"),
        "'label'")
    expect_error(plotFeatureScatter(toy, "mean", "cv", label = 1),
        "'label'")
})

test_that("plotFeatureScatter computes statistics per group", {
    df <- plotFeatureScatter(toy, "mean", "occupancy")$data
    expect_equal(df$.x, c(2, 25, 250))
    expect_equal(df$.y, c(0.75, 1, 1))
    df <- plotFeatureScatter(toy, "score", "cv", group.by = "arm")$data
    x <- df[df$.by == "x", ]
    expect_equal(x$.x, c(1, 2, 3))
    expect_equal(x$.y, rep(sd(c(1, 3)) / 2, 3))
})

test_that("plotFeatureScatter fits Taylor's law", {
    se <- SummarizedExperiment(
        assays = list(counts = outer(c(1, 10, 100), c(1, 3, 2, 4))))
    p <- plotFeatureScatter(se, "mean", "variance", fit = "power")
    curve <- p$layers[[2L]]$data
    # Variance grows with the square of the mean: slope 2.
    expect_match(unique(curve$.label), "slope 2.00")
    expect_identical(p$labels$subtitle, "slope 2.00")
})

test_that("plotFeatureScatter fits each group in its colour", {
    se <- SummarizedExperiment(
        assays = list(counts = rbind(a = c(1, 3, 0, 0),
            b = c(10, 30, 20, 40), c = c(100, 300, 200, 400),
            d = c(5, 6, 7, 9))),
        colData = DataFrame(arm = c("x", "x", "y", "y")))
    p <- plotFeatureScatter(se, "mean", "variance", fit = "power",
        group.by = "arm")
    # Feature a is zero in arm y, so it is not drawn there.
    expect_false(any(p$data$.by == "y" & p$data$.feature == "a"))
    expect_true(any(p$data$.by == "x" & p$data$.feature == "a"))
    ld <- layer_data(p, 2L)
    expect_identical(nrow(ld), 200L)
    expect_identical(sort(unique(ld$colour)), c("#0072B2", "#E69F00"))
    expect_identical(sort(unique(layer_data(p, 1L)$colour)),
        c("#0072B2", "#E69F00"))
    # Each estimate is in the legend, next to its group.
    slopes <- vapply(split(p$layers[[2L]]$data$.label,
        p$layers[[2L]]$data$.by), unique, "")
    expect_identical(get_guide_data(p, "colour")$.label,
        sprintf("%s (%s)", c("x", "y"), unname(slopes)))
    expect_null(p$labels$subtitle)
    # The order of the levels is kept.
    se$arm <- factor(se$arm, levels = c("y", "x"))
    p <- plotFeatureScatter(se, "mean", "variance", fit = "power",
        group.by = "arm")
    expect_match(get_guide_data(p, "colour")$.label[1L], "^y \\(slope ")
})

test_that("plotFeatureScatter names features", {
    text <- function(...) {
        p <- plotFeatureScatter(toy, "mean", "variance", ...)
        if (length(p$layers) == 1L) return(NULL)
        lab <- p$layers[[length(p$layers)]]$data$.label
        lab[nzchar(lab)]
    }
    expect_null(text())
    expect_identical(text(label = "b"), "b")
    expect_identical(text(label = TRUE), c("a", "b", "c"))
    expect_identical(text(label = c("c", "a"), group.by = "arm"),
        c("a", "c", "a", "c"))
})

test_that("plotFeatureScatter fades points under a fit", {
    alpha <- function(...) {
        unique(layer_data(plotFeatureScatter(toy, "mean", "variance", ...),
            1L)$alpha)
    }
    expect_equal(alpha(fit = "power"), 0.4)
    expect_equal(alpha(fit = "power", alpha = 1), 1)
    expect_true(is.na(alpha()))
})

test_that("plotFeatureScatter fits the neutral model", {
    set.seed(1)
    p <- c(0.3, 0.1, 0.03, 0.01, 0.003, 0.001)
    # Local communities of 2000 with migration rate 0.05: Dirichlet
    # proportions with parameters N * m * p.
    g <- matrix(rgamma(6 * 50, shape = 2000 * 0.05 * p), 6L)
    counts <- apply(g, 2L, function(v) rmultinom(1L, 2000, v))
    rownames(counts) <- letters[1:6]
    se <- SummarizedExperiment(assays = list(counts = counts))
    expect_no_warning(q <- plotFeatureScatter(se, "mean", "occupancy",
        fit = "neutral"))
    curve <- q$layers[[2L]]$data
    expect_true(all(diff(curve$.y) >= 0))
    expect_match(q$labels$subtitle, "^m = ")
    m <- as.numeric(sub("m = ", "", q$labels$subtitle))
    expect_true(m > 0.01 && m < 0.3)
    # Samples without reads change neither the statistics nor the fit.
    empty <- SummarizedExperiment(
        assays = list(counts = cbind(counts, 0, 0)))
    expect_message(e <- plotFeatureScatter(empty, "mean", "occupancy",
        fit = "neutral"), "Removed 2 samples")
    expect_equal(e$data, q$data)
    expect_identical(e$labels$subtitle, q$labels$subtitle)
})

test_that("the neutral model finds m and stops at 1", {
    p <- c(0.3, 0.1, 0.03, 0.01, 0.003, 0.001)
    exact <- function(m) {
        data.frame(.x = p, .y = 1 - pbeta(1 / 2000, 2000 * m * p,
            2000 * m * (1 - p)))
    }
    expect_no_warning(fit <- .fit_neutral(exact(0.05), 2000))
    expect_identical(unique(fit$.label), "m = 0.05")
    # More migration than a rate can give.
    expect_warning(fit <- .fit_neutral(exact(100), 2000), "bound")
    expect_identical(unique(fit$.label), "m = 1")
})
