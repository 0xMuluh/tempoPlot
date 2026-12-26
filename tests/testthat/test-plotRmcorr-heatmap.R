library(SummarizedExperiment)
library(ggplot2)

# Subjects 1 and 2 with three samples each; sample s7 has no subject.
# Centred on the subject means, u is (-1, 0, 1) in both, v is its negative
# and f is (-1, 1, 0) and (-1, -1, 2), so r(u, f) = 4 / sqrt(4 * 8) =
# 1 / sqrt(2) and r(v, f) is its negative, both with df = 6 - 2 - 1 = 3.
# g is (1, -2, 1) in subject 1 and zero in 2: r(u, g) = 0 and p = 1. age is
# constant within subjects. h is f without s1 and s2: subject 1 then has a
# single sample, which leaves df = 4 - 2 - 1 = 1 and the values (-1, 0, 1)
# of u and (-1, -1, 2) of h, so r(u, h) = 3 / sqrt(2 * 6) = sqrt(3) / 2.
toy <- SummarizedExperiment(
    assays = list(counts = rbind(
        f = c(1, 3, 2, 10, 10, 13, 5),
        g = c(4, 1, 4, 2, 2, 2, 9),
        h = c(NA, NA, 2, 10, 10, 13, 5))),
    colData = DataFrame(id = c(1, 1, 1, 2, 2, 2, NA),
        u = c(1, 2, 3, 1, 2, 3, 4), v = c(3, 2, 1, 3, 2, 1, 7),
        age = c(30, 30, 30, 40, 40, 40, 50),
        sex = c("a", "a", "a", "b", "b", "b", "b")))
colnames(toy) <- paste0("s", 1:7)
r <- 1 / sqrt(2)
p3 <- 2 * pt(-r * sqrt(3 / (1 - r^2)), 3)
p1 <- 2 * pt(-(sqrt(3) / 2) * sqrt(1 / (1 - 3 / 4)), 1)

# Column col of the data of p for the variables x and y.
value <- function(p, x, y, col = ".r") {
    p$data[p$data$.x == x & p$data$.y == y, col]
}

test_that("plotRmcorr draws several variables as a heatmap", {
    p <- plotRmcorr(toy, c("u", "v"), c("f", "g", "h", "age"), group = "id")
    expect_equal(value(p, "u", "f"), r)
    expect_equal(value(p, "v", "f"), -r)
    expect_equal(value(p, "u", "g"), 0)
    expect_equal(value(p, "u", "h"), sqrt(3) / 2)
    expect_equal(value(p, "u", "f", ".p"), p3)
    expect_equal(value(p, "u", "g", ".p"), 1)
    expect_equal(value(p, "u", "h", ".p"), p1)
    # The degrees of freedom are not the number of samples less two.
    expect_equal(value(p, "u", "f", ".df"), 3)
    expect_equal(value(p, "u", "h", ".df"), 1)
    expect_equal(value(p, "u", "f", ".subjects"), 2)
    expect_equal(value(p, "u", "h", ".subjects"), 1)
    # The first variable of y.var is at the top.
    tiles <- layer_data(p, 1L)
    expect_identical(nrow(tiles), 8L)
    expect_identical(levels(p$data$.x), c("u", "v"))
    expect_identical(levels(p$data$.y), c("age", "h", "g", "f"))
    scale <- get_panel_scales(p)$y
    expect_identical(scale$get_limits(), c("age", "h", "g", "f"))
})

test_that("each tile is the correlation of the figure of one pair", {
    p <- plotRmcorr(toy, c("u", "v"), c("f", "h"), group = "id")
    for (x in c("u", "v")) {
        for (y in c("f", "h")) {
            one <- get_labs(plotRmcorr(toy, x, y, group = "id"))$subtitle
            expect_match(one, sprintf("r_rm = %.2f", value(p, x, y)),
                fixed = TRUE)
            expect_match(one, sprintf("p = %.2g\n", value(p, x, y, ".p")),
                fixed = TRUE)
        }
    }
})

test_that("the heatmap has fixed colours centred on zero", {
    p <- plotRmcorr(toy, c("u", "v"), c("f", "g", "age"), group = "id")
    scale <- ggplot_build(p)$plot$scales$get_scales("fill")
    expect_equal(scale$get_limits(), c(-1, 1))
    tiles <- layer_data(p, 1L)
    fill <- tiles$fill[match(paste(c("u", "u"), c("g", "age")),
        paste(p$data$.x, p$data$.y))]
    expect_identical(fill[2L], .na_colour)
    expect_equal(col2rgb(fill[1L]), col2rgb("grey90"), tolerance = 0.01)
    expect_identical(get_labs(p)$fill,
        "repeated-measures correlation (r_rm)")
})

test_that("p-values are adjusted over the pairs that are computed", {
    # u and v with f, g and age: p3, p3, 1, 1 and two that are missing, so
    # there are four tests, not six.
    draw <- function(...) plotRmcorr(toy, c("u", "v"), c("f", "g", "age"),
        group = "id", ...)
    p <- draw()
    # Benjamini-Hochberg: the two smallest are at rank 2, p * 4 / 2.
    expect_equal(value(p, "u", "f", ".q"), 2 * p3)
    expect_equal(value(p, "v", "g", ".q"), 1)
    expect_identical(value(p, "u", "age", ".q"), NA_real_)
    expect_identical(get_labs(p)$caption, paste0(
        "No pair with adjusted p < 0.05 (Benjamini-Hochberg, 4 tests)\n",
        "Per pair: 2 subjects, 3 error degrees of freedom\n",
        "Dark grey: not computable (2 pairs)"))
    expect_identical(nrow(layer_data(p, 2L)), 0L)
    p <- draw(p.adj.method = "bonferroni", threshold = 0.8)
    # 4 * 0.18 is below 0.8; with six tests it would be above.
    expect_equal(value(p, "u", "f", ".q"), 4 * p3)
    dots <- layer_data(p, 2L)
    expect_equal(as.numeric(dots$x), c(1, 2))
    expect_equal(as.numeric(dots$y), c(3, 3))
    expect_match(get_labs(p)$caption,
        "^Dots: adjusted p < 0.8 \\(Bonferroni, 4 tests\\)\n")
    p <- draw(p.adj.method = "none", threshold = 0.2)
    expect_equal(value(p, "u", "f", ".q"), p3)
    expect_match(get_labs(p)$caption,
        "^Dots: unadjusted p < 0.2 \\(4 tests\\)\n")
})

test_that("a pair in both directions is one test", {
    vars <- c("u", "f", "g")
    p <- plotRmcorr(toy, vars, vars, group = "id",
        p.adj.method = "bonferroni")
    # A variable with itself is left blank.
    expect_identical(nrow(p$data), 6L)
    expect_equal(value(p, "u", "f"), value(p, "f", "u"))
    expect_equal(value(p, "u", "f", ".q"), 3 * p3)
    expect_equal(value(p, "f", "u", ".q"), 3 * p3)
    expect_match(get_labs(p)$caption, "3 tests", fixed = TRUE)
    # Nor is a pair that cannot be computed counted twice: u-age and f-age are
    # four tiles but two pairs, and u-f is the only test.
    vars <- c("u", "f", "age")
    p <- plotRmcorr(toy, vars, vars, group = "id")
    expect_identical(sum(is.na(layer_data(p, 1L)$fill) |
        layer_data(p, 1L)$fill == .na_colour), 4L)
    expect_match(get_labs(p)$caption, "1 test)", fixed = TRUE)
    expect_match(get_labs(p)$caption, "not computable (2 pairs)",
        fixed = TRUE)
    # Repeated names are drawn once.
    p <- plotRmcorr(toy, c("u", "u", "v"), "f", group = "id")
    expect_identical(nrow(p$data), 2L)
    expect_match(get_labs(p)$caption, "2 tests", fixed = TRUE)
})

test_that("pairs that cannot be computed are missing", {
    x <- toy
    x$logs <- c(-Inf, 2, 3, 1, 2, 3, 4)
    # Two samples of subject 1 and one of subject 2: no degree of freedom.
    x$few <- c(1, 2, NA, 4, NA, NA, NA)
    x$none <- rep(NA_real_, 7)
    p <- plotRmcorr(x, c("u", "logs", "few", "none", "age"), "f",
        group = "id")
    # Subject 1 has one sample of h, which leaves one subject.
    one <- plotRmcorr(toy, c("u", "v"), "h", group = "id")
    expect_match(get_labs(one)$caption,
        "Per pair: 1 subject, 1 error degree of freedom", fixed = TRUE)
    expect_identical(as.character(p$data$.x[is.na(p$data$.r)]),
        c("logs", "few", "none", "age"))
    expect_match(get_labs(p)$caption, "1 test)", fixed = TRUE)
    expect_match(get_labs(p)$caption, "(4 pairs)", fixed = TRUE)
    # The same as an error when nothing is left, or for one pair.
    expect_error(plotRmcorr(x, c("few", "age"), "f", group = "id"),
        "No pair of 'x.var' and 'y.var'")
    expect_error(plotRmcorr(x, c("f", "f"), "f", group = "id"),
        "No pair of 'x.var' and 'y.var'")
    expect_error(plotRmcorr(x, "logs", "f", group = "id"),
        "finite values that vary within subjects")
})

test_that("the heatmap checks its arguments", {
    expect_error(plotRmcorr(toy, c("u", "none"), "f", group = "id"),
        "'x.var' = 'none' was not found")
    expect_error(plotRmcorr(toy, "u", c("f", "sex"), group = "id"),
        "'y.var' = 'sex' must be a numeric column")
    expect_error(plotRmcorr(toy, c("u", NA), "f", group = "id"),
        "'x.var' must be column, feature or dimred names")
    expect_error(plotRmcorr(toy, 1:2, "f", group = "id"),
        "'x.var' must be column, feature or dimred names")
    expect_error(plotRmcorr(toy, c("u", "v"), "f", group = "id",
        threshold = 2), "'threshold'")
    expect_error(plotRmcorr(toy, c("u", "v"), "f", group = "id",
        p.adj.method = "some"), "'p.adj.method' must be one of")
    expect_error(plotRmcorr(toy, c("u", "v"), "f", group = "id",
        assay.type = "none"), "'assay.type'")
})

test_that("long names of the columns are vertical", {
    angle <- function(p) p$theme$axis.text.x$angle
    p <- plotRmcorr(toy, c("u", "v"), "f", group = "id")
    expect_null(angle(p))
    x <- toy
    x[[strrep("a", 40)]] <- x$u
    x[[strrep("b", 40)]] <- x$v
    p <- plotRmcorr(x, strrep(c("a", "b"), 40), "f", group = "id",
        colour = "white")
    expect_equal(angle(p), 90)
    # Arguments in ... go to the tiles.
    expect_identical(unique(layer_data(p, 1L)$colour), "white")
})

test_that("the heatmap takes one experiment of a MultiAssayExperiment", {
    x <- toy[, 1:6]
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        list(taxa = SummarizedExperiment(assays(x))), colData = colData(x))
    p <- plotRmcorr(mae, c("u", "v"), c("f", "g"), group = "id",
        experiment = "taxa")
    expect_equal(value(p, "u", "f"), r)
    expect_identical(nrow(p$data), 4L)
})
