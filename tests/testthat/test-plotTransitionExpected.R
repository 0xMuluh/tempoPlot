library(SummarizedExperiment)
library(ggplot2)

# One subject with two samples for each transition, given as "AB" for a
# transition from A to B.
pairs <- function(x, levels = c("A", "B", "C", "D"), ...) {
    SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 2L * length(x))),
        colData = DataFrame(id = rep(seq_along(x), each = 2L),
            t = rep(1:2, length(x)),
            state = factor(unlist(strsplit(x, "")), levels = levels), ...))
}
expected <- function(x, ...) {
    plotTransitionMatrix(x, "state", "t", "id", expected = TRUE, ...)
}
cell <- function(df, from, to, col = "value") {
    df[[col]][df$from == from & df$to == to]
}
strips <- function(p, panels) {
    unlist(p$facet$params$labeller(list(arm = panels)), use.names = FALSE)
}
rgb <- function(colour) unname(col2rgb(colour)[, 1L])

# From A: 6 to A, 2 to B. From B: 1 to A, 3 to B, 4 to C. None from C, and
# D is never seen. Rows A 8, B 8; columns A 7, B 5, C 4; 16 in all.
some <- pairs(rep(c("AA", "AB", "BA", "BB", "BC"), c(6L, 2L, 1L, 3L, 4L)))

test_that("expected is checked and only for the matrix", {
    expect_error(plotTransitionMatrix(some, "state", "t", "id",
        expected = "yes"), "'expected' must be TRUE or FALSE")
    expect_error(expected(some, layout = "graph"),
        "'expected' needs layout = \"matrix\"")
    some$t <- factor(some$t)
    expect_error(expected(some, layout = "visits"),
        "'expected' needs layout = \"matrix\"")
    # The default is the matrix of shares.
    p <- plotTransitionMatrix(some, "state", "t", "id")
    expect_equal(cell(p$data, "A", "A"), 6 / 8)
    expect_null(p$labels$caption)
})

test_that("ratios are observed over expected from the totals", {
    p <- expected(some)
    df <- p$data
    expect_equal(cell(df, "A", "A", ".expected"), 8 * 7 / 16)
    expect_equal(cell(df, "B", "C", ".expected"), 8 * 4 / 16)
    expect_equal(cell(df, "A", "A"), 6 / 3.5)
    expect_equal(cell(df, "A", "B"), 2 / 2.5)
    expect_equal(cell(df, "B", "A"), 1 / 3.5)
    expect_equal(cell(df, "B", "B"), 3 / 2.5)
    expect_equal(cell(df, "B", "C"), 4 / 2)
    expect_identical(cell(df, "A", "C"), 0)
    # Observed and expected numbers are in the cells.
    expect_identical(cell(df, "A", "A", ".label"), "6\n(3.5)")
    expect_identical(cell(df, "A", "C", ".label"), "0\n(2.0)")
    expect_setequal(layer_data(p, 3L)$label, df$.label)
    # Shares and counts have the same ratios.
    expect_equal(expected(some, as.relative = FALSE)$data$value, df$value)
    expect_identical(p$labels$caption, paste(sep = "\n",
        "Cells: observed transitions (expected in brackets).",
        "Expected: row total x column total / all transitions.",
        "16 transitions of 16 subjects.",
        paste("White with a blue edge: 0 observed, a ratio below the scale.",
            "Dark grey: 0 expected.")))
})

test_that("a ratio of 0, of 1 and no ratio look different", {
    p <- expected(some)
    df <- p$data
    tiles <- p$layers[[1L]]$data
    fill <- layer_data(p, 1L)$fill
    # The scale ends at 3.5 times less and more, the ratio from B to A.
    scale <- ggplot_build(p)$plot$scales$get_scales("fill")
    expect_equal(scale$limits, log2(c(1 / 3.5, 3.5)))
    # A to C, expected but never observed, is white with a blue edge.
    zero <- p$layers[[2L]]$data
    expect_identical(nrow(zero), 1L)
    expect_identical(cell(zero, "A", "C"), 0)
    expect_identical(layer_data(p, 2L)$fill, "white")
    expect_identical(unclass(layer_data(p, 2L)$colour), "#0072B2")
    expect_identical(nrow(tiles), 15L)
    # No transition starts in C, and none starts or ends in D.
    none <- tiles$from %in% c("C", "D") | tiles$to == "D"
    expect_true(all(is.na(tiles$value[none])))
    expect_false(anyNA(tiles$.log[!none]))
    expect_true(all(fill[none] == "grey50"))
    expect_true(all(tiles$.label[none] == ""))
    # Every state keeps its row and column, in the order of the levels.
    expect_identical(layer_scales(p)$x$get_limits(), LETTERS[1:4])
    expect_identical(layer_scales(p)$y$get_limits(), LETTERS[4:1])
    # A ratio of 1 has the light grey of the middle.
    even <- expected(pairs(c("AA", "AA", "AB", "AB", "BA", "BB"),
        c("A", "B")))
    expect_equal(even$data$value, rep(1, 4L))
    expect_equal(rgb(layer_data(even, 1L)$fill[1L]), rgb("grey90"),
        tolerance = 0.02)
    # Nothing is missing or 0, so the caption does not name them.
    expect_false(grepl("White|grey", even$labels$caption))
})

test_that("subjects who stay raise the diagonal", {
    # One subject always in A and one always in B, five samples each: four
    # transitions A to A and four B to B, where 4 * 4 / 8 are expected.
    stay <- SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 10L)),
        colData = DataFrame(id = rep(c("s1", "s2"), each = 5L),
            t = rep(1:5, 2L), state = rep(c("A", "B"), each = 5L)))
    p <- expected(stay)
    expect_equal(cell(p$data, "A", "A"), 2)
    expect_equal(cell(p$data, "B", "B"), 2)
    expect_identical(cell(p$data, "A", "B"), 0)
    expect_match(p$labels$caption, "8 transitions of 2 subjects.",
        fixed = TRUE)
    # A missing state breaks the chain: A to A twice, B to B four times.
    stay$state[3L] <- NA
    df <- expected(stay)$data
    expect_equal(cell(df, "A", "A"), 2 / (2 * 2 / 6))
    # The order of the samples in the object does not matter.
    expect_identical(expected(stay[, 10:1])$data$value, df$value)
})

test_that("each panel has its own totals", {
    # x is the table above; y has A to A, A to B and twice B to B.
    x <- c(rep(c("AA", "AB", "BA", "BB", "BC"), c(6L, 2L, 1L, 3L, 4L)),
        "AA", "AB", "BB", "BB")
    both <- pairs(x, arm = rep(c("x", "y"), c(32L, 8L)))
    p <- expected(both, facet.by = "arm")
    expect_s3_class(p$facet, "FacetWrap")
    df <- p$data
    expect_equal(cell(df[df$arm == "x", ], "A", "A"), 6 / 3.5)
    # Rows A 2, B 2; columns A 1, B 3; 4 in all.
    y <- df[df$arm == "y", ]
    expect_equal(cell(y, "A", "A"), 1 / (2 * 1 / 4))
    expect_equal(cell(y, "A", "B"), 1 / (2 * 3 / 4))
    expect_identical(cell(y, "B", "A"), 0)
    # C is seen in x only.
    expect_true(is.na(cell(y, "B", "C")))
    # The title of a panel gives the transitions its ratios are based on.
    expect_identical(strips(p, c("x", "y")), c("x (n = 16)", "y (n = 4)"))
    expect_match(p$labels$caption, "all transitions in the panel (n).",
        fixed = TRUE)
    expect_match(p$labels$caption, "20 transitions of 20 subjects in all",
        fixed = TRUE)
})

test_that("cells with less than one expected transition are pale", {
    # Rows A 8, B 2; columns A 7, B 3; 10 in all. Expected: A to A 5.6, A to
    # B 2.4, B to A 1.4, B to B 0.6.
    x <- pairs(rep(c("AA", "AB", "BB"), c(7L, 1L, 2L)), c("A", "B"))
    p <- expected(x)
    expect_no_warning(tiles <- layer_data(p, 1L))
    # A to A, A to B and B to B; states are at 1 and 2 from the left, and
    # from the bottom B is at 1.
    alpha <- function(from, to) as.numeric(tiles$alpha[
        tiles$x == to & tiles$y == from])
    expect_equal(alpha(2, 1), 1)
    expect_equal(alpha(2, 2), 1)
    expect_equal(alpha(1, 2), 0.35)
    # Its ratio is the largest, but the numbers are not white.
    expect_equal(cell(p$data, "B", "B"), 2 / 0.6)
    expect_identical(cell(p$data, "B", "B", ".text"), "grey40")
    # The scale ends at the ratio from A to B, 1 / 2.4, and so does B to B.
    ends <- function(p) ggplot_build(p)$plot$scales$get_scales("fill")$limits
    expect_equal(ends(p), log2(c(1 / 2.4, 2.4)))
    expect_equal(cell(p$data, "B", "B", ".log"), log2(2.4))
    # The 0 from B to A, with 1.4 expected, keeps the blue edge.
    expect_identical(unclass(layer_data(p, 2L)$colour), "#0072B2")
    expect_match(p$labels$caption, "Pale with grey numbers: less than 1",
        fixed = TRUE)
    # One expected is not less than one: A to A, A to B, B to A, B to B.
    even <- expected(pairs(c("AA", "AB", "BA", "BB"), c("A", "B")))
    expect_equal(even$data$.expected, rep(1, 4L))
    expect_true(all(layer_data(even, 1L)$alpha == 1))
    expect_no_match(even$labels$caption, "Pale")
    # A 0 with less than one expected has a pale edge: B to B, 1 / 3.
    expect_no_warning(p <- expected(pairs(c("AA", "AB", "BA"),
        c("A", "B"))))
    expect_no_warning(zero <- layer_data(p, 2L))
    expect_identical(unclass(zero$colour), "#A6CEE4")
    # B to A: 1 x 24 / 25 expected, written as 1.0, so it is not pale.
    df <- expected(pairs(c(rep("AA", 23L), "AB", "BA"), c("A", "B")))$data
    expect_identical(cell(df, "B", "A", ".label"), "1\n(1.0)")
    expect_equal(cell(df, "B", "A", ".alpha"), 1)
    # If all are pale, with 1 / 3 expected, the scale ends at their ratios.
    p <- expected(pairs(c("AB", "BC", "CA"), c("A", "B", "C")))
    expect_equal(ends(p), log2(c(1 / 3, 3)))
})

test_that("one panel and samples without a panel are handled", {
    some$arm <- "x"
    p <- expected(some, facet.by = "arm")
    expect_equal(cell(p$data, "A", "A"), 6 / 3.5)
    expect_identical(strips(p, "x"), "x (n = 16)")
    # Without the first subject, one A to A less: rows A 7, columns A 6.
    some$arm[1:2] <- NA
    expect_message(p <- expected(some, facet.by = "arm"),
        "Removed 2 samples")
    expect_equal(cell(p$data, "A", "A"), 5 / (7 * 6 / 15))
    expect_identical(strips(p, "x"), "x (n = 15)")
    expect_match(p$labels$caption, "15 transitions of 15 subjects in all",
        fixed = TRUE)
})

test_that("ratios that cannot differ from 1 give a warning", {
    # All transitions start in A.
    from <- pairs(c("AA", "AA", "AB"), c("A", "B"))
    expect_warning(p <- expected(from), "All transitions start in one state")
    expect_equal(p$data$value, c(1, NA, 1, NA))
    both <- pairs(c("AA", "AB", "BB", "AA", "BA"), c("A", "B"),
        arm = rep(c("x", "y"), c(6L, 4L)))
    # In y, all transitions end in A.
    expect_warning(expected(both, facet.by = "arm"),
        "where 'arm' is y; the ratios there are 1")
    # Without states there is nothing to count.
    from$state <- factor(NA, levels = c("A", "B"))
    expect_error(expected(from), "consecutive")
})

test_that("transitions across gaps are left out of the totals", {
    some$t[2L] <- 9
    df <- expected(some, max.gap = 1)$data
    # One A to A less: rows A 7, B 8; columns A 6; 15 in all.
    expect_identical(cell(df, "A", "A", "n"), 5L)
    expect_equal(cell(df, "A", "A"), 5 / (7 * 6 / 15))
    # The same with dates, and with a factor whose second visit is skipped.
    days <- some
    days$t <- as.Date("2020-01-01") + some$t
    expect_equal(expected(days, max.gap = 1)$data$value, df$value)
    visits <- some
    visits$t <- factor(c("v1", "v3", rep(c("v1", "v2"), 15L)),
        levels = c("v1", "v2", "v3"))
    expect_equal(expected(visits)$data$value, df$value)
})

test_that("legend, names and numbers can be read", {
    expect_equal(.log2_breaks(1), -1:1)
    expect_equal(.log2_breaks(2.5), -2:2)
    expect_equal(.log2_breaks(3.9), c(-2, 0, 2))
    expect_equal(.log2_breaks(6), c(-6, -3, 0, 3, 6))
    expect_identical(.log2_labels(c(-3, -1, 0, 2)), c("1/8", "1/2", "1", "4"))
    expect_identical(.expected_label(c(0.01, 0.3, 9.94, 9.96, 23.8)),
        c("<0.1", "0.3", "9.9", "10", "24"))
    # B to B: 1 x 1 / 42 expected, which is not written as 0.
    rare <- pairs(c(rep("AA", 40L), "AB", "BA"), c("A", "B"))
    expect_identical(cell(expected(rare)$data, "B", "B", ".label"),
        "0\n(<0.1)")
    p <- expected(some)
    scale <- ggplot_build(p)$plot$scales$get_scales("fill")
    expect_equal(as.numeric(scale$get_breaks()), -1:1)
    expect_identical(as.character(scale$get_labels()), c("1/2", "1", "2"))
    # Text is white on the darkest colours only.
    expect_identical(cell(p$data, "B", "A", ".text"), "white")
    expect_identical(cell(p$data, "A", "A", ".text"), "black")
    # Long names are broken, those of the columns only if there is room.
    long <- "Prevotella melaninogenica et rel."
    x <- pairs(rep(c("AA", "AB", "BA", "BB"), 2L), c("A", "B"),
        arm = rep(c("x", "y"), each = 8L))
    levels(x$state)[2L] <- long
    names <- function(p, axis) layer_scales(p)[[axis]]$get_labels()
    broken <- "Prevotella\nmelaninogenica et rel."
    expect_true(broken %in% names(expected(x), "x"))
    expect_true(broken %in% names(expected(x), "y"))
    x$state <- factor(x$state, levels = c(levels(x$state), "C", "D"))
    p2 <- expected(x, facet.by = "arm")
    expect_true(long %in% names(p2, "x"))
    expect_true(broken %in% names(p2, "y"))
    # Arguments of geom_tile() still apply.
    expect_true(all(layer_data(expected(some, colour = "red"),
        1L)$colour == "red"))
})
