library(SummarizedExperiment)
library(ggplot2)

# s1 sampled at 0, 1, 3; s2 at 0 and 2.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 5L)),
    colData = DataFrame(id = c("s1", "s2", "s1", "s1", "s2"),
        t = c(3, 0, 0, 1, 2)))
colnames(toy) <- paste0("c", 1:5)
d <- as.matrix(dist(c(10, 20, 11, 15, 21)))
dimnames(d) <- list(colnames(toy), colnames(toy))
S4Vectors::metadata(toy)$d <- d

test_that("plotRecurrence checks its arguments", {
    expect_error(plotRecurrence(toy, "none", "t", "id"), "'dissimilarity'")
    expect_error(plotRecurrence(toy, "d", "t", NULL), "'group'")
    expect_error(plotRecurrence(toy, "d", "t", "id", subjects = "s9"),
        "'subjects'")
    expect_error(plotRecurrence(toy, "d", "t", "id", threshold = "a"),
        "'threshold'")
})

test_that("plotRecurrence draws all pairs of each subject", {
    df <- plotRecurrence(toy, "d", "t", "id")$data
    expect_identical(as.vector(table(df$id)), c(9L, 4L))
    s1 <- df[df$id == "s1", ]
    # Edges of s1 at 0, 1, 3: -0.5, 0.5, 2, 4.
    expect_setequal(s1$xmin, c(-0.5, 0.5, 2))
    expect_setequal(s1$xmax, c(0.5, 2, 4))
    # Pair (t = 0, t = 3) is samples c3 and c1: |11 - 10| = 1.
    expect_equal(s1$dissimilarity[s1$xmin == -0.5 & s1$ymin == 2], 1)
    # A sample has no dissimilarity to itself.
    expect_identical(is.na(s1$dissimilarity), s1$xmin == s1$ymin)
    expect_identical(plotRecurrence(toy, "d", "t", "id")$theme$aspect.ratio,
        1)
})

test_that("plotRecurrence selects subjects and marks recurrences", {
    p <- plotRecurrence(toy, "d", "t", "id", subjects = "s2",
        threshold = 1)
    expect_identical(levels(p$data$id), "s2")
    expect_identical(nrow(p$data), 4L)
    ld <- layer_data(p)
    # Only the 20-21 pair, on both sides of the grey diagonal, is within 1.
    expect_identical(sum(ld$fill == "#0072B2"), 2L)
    expect_identical(sum(ld$fill == "grey50"), 2L)
    # Without any recurrence, the legend still has both keys.
    p <- plotRecurrence(toy, "d", "t", "id", threshold = 0.5)
    expect_setequal(layer_data(p)$fill, c("grey50", "grey80"))
    expect_true(p$layers[[1L]]$show.legend)
    p <- plotRecurrence(toy, "d", "t", "id", threshold = 0.5, alpha = 0.5,
        show.legend = FALSE)
    expect_false(p$layers[[1L]]$show.legend)
    expect_true(all(layer_data(p)$alpha == 0.5))
})

test_that("plotRecurrence handles a single sample, visits and Dates", {
    toy$v <- factor(toy$t, levels = c(0, 1, 2, 3))
    p <- plotRecurrence(toy, "d", "v", "id")
    # Visits 1 and 3 of s2 leave visit 2 empty.
    expect_setequal(p$data$xmin[p$data$id == "s2"], c(0.5, 2.5))
    toy$date <- as.Date("2020-01-01") + toy$t
    p <- plotRecurrence(toy, "d", "date", "id")
    expect_s3_class(p$data$xmin, "Date")
    toy$hour <- as.POSIXct("2020-01-01", tz = "UTC") + toy$t * 3600
    expect_s3_class(plotRecurrence(toy, "d", "hour", "id")$data$xmin,
        "POSIXct")
    one <- toy[, 1:4]
    S4Vectors::metadata(one)$d <- d[1:4, 1:4]
    # one has s1 at 3, 0 and 1, and s2 at 0.
    expect_warning(p <- plotRecurrence(one, "d", "t", "id",
        subjects = "s2"), "'group' has 1 subjects with a single sample.",
        fixed = TRUE)
    expect_identical(nrow(p$data), 1L)
    # Its only pair is with itself.
    expect_identical(layer_data(p)$fill, "grey50")
})

test_that("plotRecurrence colours dissimilarities on viridis", {
    p <- plotRecurrence(toy, "d", "t", "id")
    ld <- layer_data(p)
    # The scale starts at the closest pair, not at the grey diagonal.
    v <- p$data$dissimilarity
    expect_true(all(ld$fill[is.na(v)] == "grey50"))
    expect_true(all(ld$fill[which(v == min(v, na.rm = TRUE))] ==
        "#440154"))
    expect_identical(p$theme$legend.position, "bottom")
})

# Subjects a, b and c at visits 1 to 3; c misses visit 3. The samples are
# points on a line, so their dissimilarities are differences.
cohort <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 8L)),
    colData = DataFrame(id = c("a", "a", "a", "b", "b", "b", "c", "c"),
        v = factor(c("V1", "V2", "V3", "V3", "V2", "V1", "V1", "V2"))))
colnames(cohort) <- paste0("c", 1:8)
at <- c(0, 1, 5, 30, 23, 20, 50, 58)
S4Vectors::metadata(cohort)$d <- dist(setNames(at, colnames(cohort)))
# V1 to V2: 1, 3, 8. V1 to V3: 5, 10. V2 to V3: 4, 7.
mean_plot <- function(x = cohort, time.col = "v", min.n = 2, ...) {
    plotRecurrence(x, "d", time.col, "id", level = "group", min.n = min.n,
        ...)
}
tile <- function(p, x, y) p$data[p$data$x == x & p$data$y == y, ]

test_that("plotRecurrence averages subjects for each pair of visits", {
    p <- mean_plot()
    expect_identical(nrow(p$data), 9L)
    expect_equal(tile(p, 1, 2)$dissimilarity, 4)
    expect_equal(tile(p, 2, 1)$dissimilarity, 4)
    expect_equal(tile(p, 1, 3)$dissimilarity, 7.5)
    expect_equal(tile(p, 2, 3)$dissimilarity, 5.5)
    expect_equal(tile(p, 1, 2)$n, 3)
    expect_equal(tile(p, 1, 3)$n, 2)
    # A visit with itself has no value and is grey.
    same <- p$data$x == p$data$y
    expect_identical(is.na(p$data$dissimilarity), same)
    ld <- layer_data(p, 1L)
    expect_true(all(ld$fill[same] == "grey50"))
    expect_false(any(ld$fill[!same] == "grey50"))
    # The colours start at 0, not at the smallest mean, which is 4.
    limits <- function(p) {
        ggplot_build(p)$plot$scales$get_scales("fill")$get_limits()
    }
    expect_equal(limits(p), c(0, 7.5))
    # Those of single subjects are as before.
    expect_no_warning(one <- limits(plotRecurrence(cohort, "d", "v", "id")))
    expect_equal(one, c(1, 10))
    # Arguments of geom_rect() do not reach the scale.
    expect_warning(mean_plot(limits = c(0, 9)), "limits")
    # Numbers of subjects, white on the dark half of the colours.
    text <- layer_data(p, 2L)
    expect_identical(nrow(text), 6L)
    expect_equal(text$label[text$x == 1 & text$y == 2], 3)
    expect_true(all(text$colour == "black"))
    # Without c, the mean of V1 and V2 is 2, below half of 7.5.
    expect_no_warning(text <- layer_data(mean_plot(subjects = c("a", "b")),
        2L))
    expect_equal(text$colour[text$x == 1 & text$y == 2], "white")
    expect_equal(text$colour[text$x == 1 & text$y == 3], "black")
    expect_s3_class(p$facet, "FacetNull")
    expect_identical(p$labels$fill, "mean d")
    expect_match(p$labels$caption, "subjects with both visits")
    expect_no_match(p$labels$caption, "Not drawn")
    expect_match(p$labels$caption, " Grey: the same visit", fixed = TRUE)
    # The bar is wider than that of one matrix per subject.
    width <- function(p) as.numeric(calc_element("legend.key.width",
        p$theme))
    expect_equal(width(p) / width(plotRecurrence(cohort, "d", "v", "id")),
        2)
})

test_that("plotRecurrence draws no mean of too few subjects", {
    p <- mean_plot(min.n = 3)
    # Only V1 and V2 have three subjects.
    expect_setequal(paste(p$data$x, p$data$y), c("1 1", "1 2", "2 1", "2 2"))
    expect_match(p$labels$caption, "fewer than 3 subjects")
    expect_error(mean_plot(min.n = 4), "'min.n' = 4")
    expect_error(mean_plot(min.n = 0), "'min.n'")
    expect_error(plotRecurrence(cohort, "d", "v", "id", level = "all"))
    # An unknown dissimilarity is left out of the mean and of its number.
    m <- as.matrix(S4Vectors::metadata(cohort)$d)
    m["c7", "c8"] <- m["c8", "c7"] <- NA
    S4Vectors::metadata(cohort)$d <- m
    p <- mean_plot(cohort)
    expect_equal(tile(p, 1, 2)$dissimilarity, 2)
    expect_equal(tile(p, 1, 2)$n, 2)
})

test_that("plotRecurrence averages the chosen subjects", {
    p <- mean_plot(subjects = c("b", "a", "a"))
    expect_equal(tile(p, 1, 2)$dissimilarity, 2)
    expect_true(all(p$data$n == 2))
    p <- mean_plot(min.n = 1, subjects = "c")
    expect_equal(tile(p, 1, 2)$dissimilarity, 8)
    expect_identical(nrow(p$data), 4L)
    # Subjects with one visit are in no pair.
    expect_warning(p <- mean_plot(min.n = 1, subjects = c("a", "s"),
        x = local({
            cohort$id[7:8] <- c("s", "r")
            cohort
        })), "single sample")
    expect_equal(tile(p, 1, 2)$n, 1)
})

test_that("plotRecurrence compares means with the threshold", {
    p <- mean_plot(threshold = 5.5)
    ld <- layer_data(p, 1L)
    v <- p$data$dissimilarity
    # V1 and V2 (4), V2 and V3 (5.5), on both sides.
    expect_identical(sum(ld$fill == "#0072B2"), 4L)
    expect_true(all(ld$fill[which(v > 5.5)] == "grey80"))
    expect_identical(p$labels$fill, "mean d <= 5.5")
    expect_match(p$labels$caption, " Dark grey: the same visit", fixed = TRUE)
    text <- layer_data(p, 2L)
    expect_identical(sum(text$colour == "white"), 4L)
})

test_that("plotRecurrence keeps uneven times and pools none", {
    cohort$t <- c(0, 1, 5)[as.integer(cohort$v)]
    p <- mean_plot(cohort, "t")
    # Edges of 0, 1 and 5: -0.5, 0.5, 3, 7.
    expect_equal(tile(p, 1, 5)$xmin, 0.5)
    expect_equal(tile(p, 1, 5)$ymax, 7)
    # The numbers are in the caption only.
    expect_length(p$layers, 1L)
    expect_match(p$labels$caption, "Means of 2 to 3 subjects", fixed = TRUE)
    cohort$date <- as.Date("2020-01-01") + cohort$t
    p <- mean_plot(cohort, "date")
    expect_s3_class(p$data$xmin, "Date")
    expect_equal(tile(p, as.Date("2020-01-01"),
        as.Date("2020-01-02"))$dissimilarity, 4)
    # One day later for b: its samples meet those of a at no pair of times.
    b <- cohort$id == "b"
    cohort$t[b] <- cohort$t[b] + 100
    expect_error(mean_plot(cohort, "t", min.n = 3), "factor of visits")
    p <- mean_plot(cohort, "t", min.n = 2)
    expect_equal(tile(p, 0, 1)$dissimilarity, mean(c(1, 8)))
    expect_identical(nrow(p$data), 4L)
})

test_that("plotRecurrence writes numbers for up to ten visits", {
    n <- function(k) {
        x <- SummarizedExperiment(matrix(1, 1L, 2 * k),
            colData = DataFrame(id = rep(c("a", "b"), each = k),
                v = factor(rep(seq_len(k), 2))))
        colnames(x) <- paste0("c", seq_len(2 * k))
        S4Vectors::metadata(x)$d <- dist(setNames(seq_len(2 * k)^2,
            colnames(x)))
        length(mean_plot(x)$layers)
    }
    expect_identical(n(10), 2L)
    expect_identical(n(11), 1L)
})
