library(SummarizedExperiment)
library(ggplot2)

# Four samples of two subjects; arm splits s1 from s2.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 4L)),
    colData = DataFrame(id = c("s1", "s1", "s2", "s2"),
        arm = c("x", "x", "y", "x")))
colnames(toy) <- paste0("c", 1:4)
d <- matrix(c(
    0, 1, 5, 6,
    1, 0, 7, 8,
    5, 7, 0, 2,
    6, 8, 2, 0), 4L, dimnames = list(colnames(toy), colnames(toy)))
S4Vectors::metadata(toy)$d <- as.dist(d)

test_that("plotIndividuality checks its arguments", {
    expect_error(plotIndividuality(toy, "none", "id"), "'dissimilarity'")
    expect_error(plotIndividuality(toy, "d", NULL), "'group'")
    expect_error(plotIndividuality(toy, "d", "id", layout = "hist"))
    S4Vectors::metadata(toy)$bad <- matrix(0, 2L, 2L)
    expect_error(plotIndividuality(toy, "bad", "id"), "sample by sample")
    one <- toy
    one$id <- paste0("s", 1:4)
    expect_error(plotIndividuality(one, "d", "id"), "more than one sample")
})

test_that("plotIndividuality splits pairs into within and between", {
    df <- plotIndividuality(toy, "d", "id")$data
    expect_identical(nrow(df), 6L)
    expect_setequal(df$dissimilarity[df$pair == "within"], c(1, 2))
    expect_setequal(df$dissimilarity[df$pair == "between"], c(5, 6, 7, 8))
    expect_setequal(layer_data(plotIndividuality(toy, "d", "id"))$colour,
        c("#0072B2", "#E69F00"))
})

test_that("plotIndividuality matches samples by name", {
    S4Vectors::metadata(toy)$d <- as.dist(d[4:1, 4:1])
    df <- plotIndividuality(toy, "d", "id")$data
    expect_setequal(df$dissimilarity[df$pair == "within"], c(1, 2))
})

test_that("plotIndividuality keeps pairs within facet.by", {
    p <- plotIndividuality(toy, "d", "id", layout = "box", facet.by = "arm")
    # Pairs in arm x: c1-c2 (within), c1-c4, c2-c4 (between).
    expect_setequal(p$data$dissimilarity, c(1, 6, 8))
    expect_true(all(p$data$arm == "x"))
    expect_s3_class(p$facet, "FacetWrap")
    expect_identical(class(p$layers[[1L]]$geom)[1L], "GeomBoxplot")
    p <- plotIndividuality(toy, "d", "id", layout = "violin")
    expect_identical(class(p$layers[[1L]]$geom)[1L], "GeomViolin")
})

test_that("plotIndividuality splits between pairs by group.by", {
    p <- plotIndividuality(toy, "d", "id", layout = "box", group.by = "arm")
    # c1-c4 and c2-c4 share arm x; c1-c3 and c2-c3 do not.
    df <- p$data
    expect_identical(levels(df$pair),
        c("within", "between, same arm", "between, different arm"))
    expect_setequal(df$dissimilarity[df$pair == "between, same arm"], c(6, 8))
    expect_setequal(df$dissimilarity[df$pair == "between, different arm"],
        c(5, 7))
})

test_that("plotIndividuality layout time summarises pairs per window", {
    toy$w <- c(1, 1, 1, 2)
    expect_error(plotIndividuality(toy, "d", "id", layout = "time"),
        "'time.col'")
    toy$chr <- c("a", "a", "a", "b")
    expect_error(plotIndividuality(toy, "d", "id", layout = "time",
        time.col = "chr"), "numeric, Date")
    p <- plotIndividuality(toy, "d", "id", layout = "time", time.col = "w")
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    expect_identical(unname(geoms), c("GeomRibbon", "GeomLine"))
    # Window 1 holds c1-c2 (within, 1), c1-c3 (5) and c2-c3 (7); the
    # single sample of window 2 gives no pair.
    band <- layer_data(p, 1L)
    expect_equal(band$x, c(1, 1))
    expect_equal(band$ymin[order(band$group)], c(1, 5.5))
    expect_equal(band$ymax[order(band$group)], c(1, 6.5))
    line <- layer_data(p, 2L)
    expect_equal(line$y[order(line$group)], c(1, 6))
    expect_identical(line$colour[order(line$group)], .okabe_ito[1:2])
    expect_identical(p$labels$y, "d")
})

test_that("plotIndividuality has lines as keys of density curves", {
    glyph <- function(p) get("draw_key", envir = p$layers[[1L]]$geom)
    expect_identical(glyph(plotIndividuality(toy, "d", "id")),
        draw_key_path)
    expect_identical(glyph(plotIndividuality(toy, "d", "id",
        key_glyph = "point")), draw_key_point)
})

# Subjects a (four samples), b (two), c (two) and d (one) on a line, so
# that dissimilarities are differences. The samples of a are not in order.
states <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 9L)),
    colData = DataFrame(id = rep(c("a", "b", "c", "d"), c(4, 2, 2, 1)),
        t = c(4, 1, 2, 3, 1, 2, 1, 2, 1),
        s = c("well", "well", "flare", "flare", "well", "flare", "well",
            "well", "flare"),
        arm = rep(c("x", "y"), c(6, 3))))
colnames(states) <- paste0("c", 1:9)
# a: 0 (well), 1 (flare), 3 (flare), 7 (well) at 1 to 4. b: 100 (well),
# 120 (flare). c: 200, 205 (well). d: 300.
at <- c(7, 0, 1, 3, 100, 120, 200, 205, 300)
S4Vectors::metadata(states)$d <- dist(setNames(at, colnames(states)))
row_plot <- function(x = states, ...) plotIndividuality(x, "d", "id", ...)
values <- function(p, row) sort(p$data$dissimilarity[p$data$.row == row])
kinds <- c("within, both flare", "within, both well",
    "within, flare and well", "between")
layer_of <- function(p, geom) {
    is <- vapply(p$layers, function(l) inherits(l$geom, geom), logical(1))
    if (any(is)) layer_data(p, which(is))
}

test_that("plotIndividuality splits within pairs by the states", {
    p <- row_plot(state.col = "s")
    expect_identical(rev(levels(p$data$.row)), kinds)
    expect_equal(values(p, kinds[1L]), 2)
    expect_equal(values(p, kinds[2L]), c(5, 7))
    # Both orders in time are one kind: a 0-1, 0-3, 7-1 and 7-3; b.
    expect_equal(values(p, kinds[3L]), c(1, 3, 4, 6, 20))
    # 36 pairs of 9 samples, of which 8 are within subjects.
    expect_length(values(p, "between"), 28L)
    text <- layer_of(p, "GeomText")
    expect_identical(text$label, c("1 pair, 1 subject",
        "2 pairs, 2 subjects", "5 pairs, 2 subjects",
        "28 pairs, 4 subjects"))
    # From the top, as the rows are.
    expect_equal(order(-text$y), 1:4)
    # Boxes from five pairs, points below.
    box <- layer_of(p, "GeomBoxplot")
    expect_equal(sort(box$xmiddle), c(4, median(values(p, "between"))))
    points <- layer_of(p, "GeomPoint")
    expect_equal(sort(points$x), c(2, 5, 7))
    expect_true(all(points$alpha == 0.5))
    expect_null(p$labels$caption)
    p <- row_plot(state.col = "s", layout = "violin", group.by = "arm")
    expect_identical(rev(levels(p$data$.row))[4:5],
        c("between, same arm", "between, different arm"))
    expect_false(is.null(layer_of(p, "GeomViolin")))
})

test_that("plotIndividuality keeps consecutive samples with time.col", {
    p <- row_plot(state.col = "s", time.col = "t")
    # a in time: well 0, flare 1, flare 3, well 7.
    expect_equal(values(p, kinds[1L]), 2)
    expect_equal(values(p, kinds[2L]), 5)
    expect_equal(values(p, kinds[3L]), c(1, 4, 20))
    expect_length(values(p, "between"), 28L)
    expect_match(p$labels$caption, "consecutive")
    states$visit <- factor(states$t)
    states$date <- as.Date("2020-01-01") + states$t
    for (col in c("visit", "date")) {
        q <- row_plot(states, state.col = "s", time.col = col)
        expect_equal(values(q, kinds[3L]), c(1, 4, 20))
    }
    # A missing visit leaves the samples around it consecutive.
    states$t[states$t == 4] <- 9
    p <- row_plot(states, state.col = "s", time.col = "t")
    expect_equal(values(p, kinds[3L]), c(1, 4, 20))
    states$t[1:2] <- 1
    expect_error(row_plot(states, state.col = "s", time.col = "t"),
        "duplicated")
})

test_that("plotIndividuality leaves out samples without a state", {
    # The flare of a at time 2: the samples around it are not joined.
    states$s[3L] <- NA
    expect_message(p <- row_plot(states, state.col = "s", time.col = "t"),
        "Removed 1 samples with a missing 's'")
    expect_length(values(p, kinds[1L]), 0L)
    expect_equal(values(p, kinds[3L]), c(4, 20))
    # The 8 other samples have 28 pairs, 5 of them within subjects.
    expect_length(values(p, "between"), 23L)
    # A kind without a pair keeps its row and says so.
    text <- layer_of(p, "GeomText")
    expect_identical(text$label[1L], "0 pairs, 0 subjects")
    states$s <- ifelse(states$id == "d", "well", NA)
    expect_error(suppressMessages(row_plot(states, state.col = "s")),
        "more than one sample with a 's'")
})

test_that("plotIndividuality has same and different of many states", {
    states$s[c(1L, 8L)] <- c("mild", "severe")
    p <- row_plot(states, state.col = "s")
    expect_identical(rev(levels(p$data$.row)),
        c("within, same s", "within, different s", "between"))
    expect_equal(values(p, "within, same s"), 2)
    expect_equal(values(p, "within, different s"), c(1, 3, 4, 5, 6, 7, 20))
    # Three states have six kinds, in the order of the levels.
    states$s <- factor(c("w", "w", "f", "f", "w", "f", "w", "m", "f"),
        levels = c("w", "m", "f", "unused"))
    p <- row_plot(states, state.col = "s")
    expect_identical(rev(levels(p$data$.row)), c("within, both w",
        "within, both m", "within, both f", "within, w and m",
        "within, w and f", "within, m and f", "between"))
    expect_equal(values(p, "within, w and m"), 5)
})

test_that("plotIndividuality counts the state pairs of each panel", {
    p <- row_plot(state.col = "s", facet.by = "arm")
    text <- layer_of(p, "GeomText")
    expect_identical(text$label[text$PANEL == 1], c("1 pair, 1 subject",
        "1 pair, 1 subject", "5 pairs, 2 subjects", "8 pairs, 2 subjects"))
    expect_identical(text$label[text$PANEL == 2], c("0 pairs, 0 subjects",
        "1 pair, 1 subject", "0 pairs, 0 subjects", "2 pairs, 2 subjects"))
    # Five pairs are a box in x, but one pair in y is a point.
    expect_true(all(layer_of(p, "GeomPoint")$x %in% c(2, 5, 7, 95, 100)))
})

test_that("plotIndividuality has one row per subject", {
    expect_message(p <- row_plot(level = "subject"),
        "Removed 1 subjects without two samples")
    # Medians: a 3.5 (1, 2, 3, 4, 6, 7), c 5, b 20.
    labels <- ggplot_build(p)$layout$panel_params[[1L]]$y$get_labels()
    expect_identical(rev(as.character(labels)), c("a (4)", "c (2)", "b (2)"))
    expect_equal(layer_of(p, "GeomBoxplot")$xmiddle, 3.5)
    expect_equal(sort(layer_of(p, "GeomPoint")$x), c(5, 20))
    expect_identical(p$labels$y, "id (samples)")
    # The figure tells of the subject that is not in it.
    left <- "Not shown: 1 subject without two samples to compare"
    expect_identical(p$labels$caption, left)
    three <- states[, 1:8]
    S4Vectors::metadata(three)$d <- dist(setNames(at[1:8], colnames(three)))
    expect_null(row_plot(three, level = "subject")$labels$caption)
    expect_equal(nrow(p$data), 8L)
    p <- suppressMessages(row_plot(level = "subject", time.col = "t"))
    # Only 1, 2 and 4 are left of a.
    expect_equal(sort(p$data$dissimilarity), c(1, 2, 4, 5, 20))
    expect_identical(p$labels$caption, paste0(
        "Pairs within subjects: consecutive samples only\n", left))
    expect_null(layer_of(p, "GeomBoxplot"))
})

test_that("plotIndividuality sorts the subjects in each panel", {
    # The first two samples of a in time are in phase 1, the others in 2.
    states$phase <- c(2, 1, 1, 2, 1, 1, 2, 2, 1)
    p <- suppressMessages(row_plot(states, level = "subject",
        facet.by = "phase"))
    labels <- lapply(ggplot_build(p)$layout$panel_params, function(v)
        rev(as.character(v$y$get_labels())))
    # Phase 1: a 1, b 20. Phase 2: a 4, c 5.
    expect_identical(labels, list(c("a (2)", "b (2)"), c("a (2)", "c (2)")))
    # A box (a) and a point (b) in one panel.
    p <- suppressMessages(row_plot(level = "subject", facet.by = "arm"))
    labels <- lapply(ggplot_build(p)$layout$panel_params, function(v)
        rev(as.character(v$y$get_labels())))
    expect_identical(labels, list(c("a (4)", "b (2)"), "c (2)"))
})

test_that("plotIndividuality checks the arguments of its rows", {
    expect_error(row_plot(state.col = "none"), "'state.col'")
    expect_error(row_plot(level = "cohort"))
    expect_error(row_plot(state.col = "s", layout = "density"),
        "layout = \"box\" or \"violin\"")
    expect_error(row_plot(level = "subject", layout = "time",
        time.col = "t"), "layout = \"box\" or \"violin\"")
    expect_warning(suppressMessages(row_plot(level = "subject",
        state.col = "s", group.by = "arm")), "'group.by', 'state.col'")
    expect_error(row_plot(state.col = "s",
        time.col = "s"), "'time.col'")
    # Defaults are as before.
    expect_s3_class(row_plot()$layers[[1L]]$geom, "GeomDensity")
    expect_s3_class(row_plot(layout = "box", time.col = "t")$layers[[1L]]$
        geom, "GeomBoxplot")
})
