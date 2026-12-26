library(SummarizedExperiment)
library(ggplot2)

# One subject with two samples per window. The counts before | during | after
# and the fates at detection 0, worked out by hand:
#   a 5 5 | 5 5 | 5 5  kept        e 0 0 | 0 0 | 4 4  new
#   b 2 0 | 0 0 | 0 3  regained    f 0 0 | 2 2 | 0 0  transient
#   c 3 3 | 0 0 | 0 0  lost        g 0 0 | 0 1 | 1 0  new
#   d 1 1 | 1 0 | 0 0  lost        h 0 0 | 0 0 | 0 0  never seen, no row
# The two samples before have 11 and 9 reads.
levels <- c("kept", "regained", "lost", "new", "transient")
one <- data.frame(FeatureID = letters[1:7],
    id = "s1",
    fate = factor(c("kept", "regained", "lost", "lost", "new", "transient",
        "new"), levels = levels),
    mean_before = c(5 / 11 + 5 / 9, 2 / 11, 3 / 11 + 3 / 9, 1 / 11 + 1 / 9,
        0, 0, 0) / 2,
    mean_after = 1, n_before = 2L, n_during = 2L, n_after = 2L)

# n rows with each fate for a subject.
rows <- function(id, kept = 0, regained = 0, lost = 0, new = 0,
        transient = 0, ...) {
    n <- c(kept, regained, lost, new, transient)
    data.frame(FeatureID = paste0("f", seq_len(sum(n))), id = id,
        fate = factor(rep(levels, n), levels = levels), ...)
}
# Kept 1/4, 3/4 and 1/2 of the features before, in arm x, y and x.
three <- rbind(rows("s1", 1, 1, 2, 2, arm = "x"),
    rows("s2", 6, 0, 2, 1, 3, arm = "y"),
    rows("s3", 1, 0, 1, 0, arm = "x"))

draw <- function(..., group = "id") {
    suppressMessages(plotFate(..., group = group))
}
heights <- function(p, x = levels(p$data$.x)[1L]) {
    d <- p$data[p$data$.x == x, ]
    setNames(d$.value, as.character(d$.fate))
}
# Height of the black line of each bar.
lines <- function(p) layer_data(p, 2L)$ymin

test_that("plotFate counts the fates of one subject", {
    p <- draw(one)
    expect_equal(heights(p), c(kept = 1, regained = 1, lost = 2, new = 2))
    expect_equal(lines(p), 4)
    # The layers of the stack, from the bottom up.
    d <- layer_data(p, 1L)
    d <- d[order(d$ymin), ]
    expect_equal(d$ymin, c(0, 1, 2, 4))
    expect_equal(d$ymax, c(1, 2, 4, 6))
    expect_identical(d$fill, c(.okabe_ito[c(1, 2, 6)], "grey75"))
    # A table without a subject column is of one subject.
    q <- draw(one[names(one) != "id"], group = NULL)
    expect_equal(q$data$.value, p$data$.value)
    expect_null(q$labels$x)
})

test_that("plotFate draws the fates at other limits and sample numbers", {
    # Detection 1: d and g are never above it.
    p <- draw(data.frame(FeatureID = c("a", "b", "c", "e", "f"), id = "s1",
        fate = factor(c("kept", "regained", "lost", "new", "transient"),
            levels = levels)))
    expect_equal(heights(p), c(kept = 1, regained = 1, lost = 1, new = 1))
    expect_equal(lines(p), 3)
    # The last sample of each window: b is new, and g is transient.
    p <- draw(data.frame(FeatureID = letters[1:7], id = "s1",
        fate = factor(c("kept", "new", "lost", "lost", "new", "transient",
            "transient"), levels = levels)))
    expect_equal(heights(p), c(kept = 1, regained = 0, lost = 2, new = 2))
    expect_equal(lines(p), 3)
})

test_that("plotFate divides by the features before", {
    p <- draw(one, value = "share")
    expect_equal(heights(p),
        c(kept = 0.25, regained = 0.25, lost = 0.5, new = 0.5))
    expect_equal(lines(p), 1)
    expect_match(p$labels$y, "features before")
})

test_that("plotFate divides by the abundance before", {
    p <- draw(one, value = "abundance")
    expect_equal(heights(p), c(kept = 0.505, regained = 0.091, lost = 0.404),
        tolerance = 0.001)
    expect_equal(sum(p$data$.value), 1)
    expect_match(p$labels$y, "abundance before")
    # No new features, so no line and no key for them.
    expect_length(p$layers, 1L)
    expect_null(p$labels$caption)
    expect_identical(get_guide_data(p, "fill")$.label,
        c("kept", "regained", "lost"))
    # Mean counts, in the units of the assay: 5, 1, 3 + 1 of 10.
    counts <- one
    counts$mean_before <- c(5, 1, 3, 1, 0, 0, 0)
    p <- draw(counts, value = "abundance")
    expect_equal(heights(p), c(kept = 0.5, regained = 0.1, lost = 0.4))
    # The abundance of a new feature below the detection limit is not used.
    counts$mean_before[5L] <- 0.4
    counts$mean_before[7L] <- NA
    expect_equal(draw(counts, value = "abundance")$data, p$data)
})

test_that("plotFate has kept, regained and lost up to the number before", {
    for (value in c("count", "share")) {
        p <- draw(three, value = value)
        old <- p$data[p$data$.fate != "new", ]
        expect_equal(as.vector(tapply(old$.value, old$.x, sum)), lines(p))
    }
    expect_equal(lines(draw(three)), c(8, 2, 4))
})

test_that("plotFate orders the subjects by the share kept", {
    for (value in c("count", "share")) {
        p <- draw(three, value = value)
        expect_identical(levels(p$data$.x), c("s2", "s3", "s1"))
    }
    # Ties keep the order of the subjects: numbers as numbers, else levels.
    ties <- rbind(rows(10, 1), rows(9, 1), rows(2, 1, 0, 1))
    expect_identical(levels(draw(ties)$data$.x), c("9", "10", "2"))
    ties$id <- factor(ties$id, levels = c(2, 10, 9))
    expect_identical(levels(draw(ties)$data$.x), c("10", "9", "2"))
    # The order of the rows and of the features does not matter.
    expect_equal(draw(three[rev(seq_len(nrow(three))), ])$data,
        draw(three)$data)
})

test_that("plotFate draws subjects in panels", {
    p <- draw(three, facet.by = "arm")
    expect_identical(levels(p$data$.facet), c("x\n(n = 2)", "y\n(n = 1)"))
    expect_identical(levels(p$data$.x), c("s3", "s1", "s2"))
    d <- layer_data(p, 1L)
    expect_equal(as.vector(tapply(d$ymax, d$PANEL, max)), c(6, 9))
    d <- layer_data(p, 2L)
    expect_equal(d$ymin, c(2, 4, 8))
    expect_equal(as.integer(d$PANEL), c(1L, 1L, 2L))
    # Levels of a factor set the order of the panels.
    three$arm <- factor(three$arm, levels = c("y", "none", "x"))
    p <- draw(three, facet.by = "arm")
    expect_identical(levels(p$data$.facet), c("y\n(n = 1)", "x\n(n = 2)"))
})

test_that("plotFate draws the mean of each group", {
    p <- draw(three, level = "group", group.by = "arm")
    expect_identical(levels(p$data$.x), c("x\n(n = 2)", "y\n(n = 1)"))
    # s1 has 1, 1, 2, 2 and s3 has 1, 0, 1, 0.
    expect_equal(heights(p),
        c(kept = 1, regained = 0.5, lost = 1.5, new = 1))
    expect_equal(lines(p), c(3, 8))
    expect_identical(p$labels$y, "mean features per subject")
    expect_identical(p$labels$caption,
        "Black line: mean number of features before")
    p <- draw(three)
    expect_identical(p$labels$y, "features")
    expect_identical(p$labels$caption, "Black line: features present before")
    p <- draw(one, value = "abundance", level = "group")
    expect_identical(p$labels$y, "mean share of the abundance before")
    # Each subject counts the same: the mean of 1/4 and 1/2 is not 2/6.
    p <- draw(three, value = "share", level = "group", group.by = "arm")
    expect_equal(heights(p),
        c(kept = 3 / 8, regained = 1 / 8, lost = 1 / 2, new = 1 / 4))
    expect_equal(lines(p), c(1, 1))
    expect_identical(p$labels$x, "arm")
    expect_identical(p$labels$y, "mean share of the features before")
    expect_identical(p$labels$caption, "Black line: features present before")
    # Without group.by, all subjects are one group.
    p <- draw(three, value = "share", level = "group")
    expect_identical(levels(p$data$.x), "n = 3")
    expect_equal(heights(p)[["kept"]], mean(c(1 / 4, 3 / 4, 1 / 2)))
})

test_that("plotFate draws groups in panels", {
    df <- rbind(rows("s1", 1, arm = "x", sex = "f"),
        rows("s2", 3, arm = "x", sex = "f"),
        rows("s3", 5, arm = "y", sex = "f"),
        rows("s4", 7, arm = "x", sex = "m"),
        rows("s5", 9, arm = "y", sex = "m"))
    p <- draw(df, level = "group", group.by = "arm", facet.by = "sex")
    d <- p$data[p$data$.fate == "kept", ]
    expect_identical(as.character(d$.x), c("x\n(n = 2)", "y\n(n = 1)",
        "x\n(n = 1)", "y\n(n = 1)"))
    expect_identical(as.character(d$.facet),
        rep(c("f\n(n = 3)", "m\n(n = 2)"), each = 2L))
    expect_equal(d$.value, c(2, 5, 7, 9))
    # x is left of y in both panels.
    expect_equal(as.numeric(layer_data(p, 2L)$x), c(1, 2, 1, 2))
    expect_warning(q <- plotFate(df, "id", group.by = "arm"),
        "'group.by' is not used with level = \"subject\"")
    expect_equal(q$data, draw(df)$data)
})

test_that("plotFate has no regained features with two windows", {
    two <- data.frame(FeatureID = letters[1:4],
        fate = factor(c("kept", "lost", "lost", "new"),
            levels = c("kept", "lost", "new")),
        mean_before = c(3, 1, 1, 0), n_before = 1L, n_after = 1L)
    p <- draw(two, group = NULL)
    expect_equal(heights(p), c(kept = 1, lost = 2, new = 1))
    expect_equal(lines(p), 3)
    # The fates keep their colours, and the legend has only these three.
    key <- get_guide_data(p, "fill")
    expect_identical(key$.label, c("kept", "lost", "new"))
    expect_identical(key$fill, c(.okabe_ito[c(1, 6)], "grey75"))
    p <- draw(two, group = NULL, value = "abundance")
    expect_equal(heights(p), c(kept = 0.6, lost = 0.4))
    # With three windows, regained is in the legend although nobody has it.
    two$n_during <- 1L
    p <- draw(two, group = NULL)
    expect_identical(get_guide_data(p, "fill")$.label,
        c("kept", "regained", "lost", "new"))
    expect_equal(heights(p)[["regained"]], 0)
    # Text without a factor works too.
    two$fate <- as.character(two$fate)
    expect_equal(draw(two, group = NULL)$data, p$data)
})

test_that("plotFate gives the same plot data for tables and objects", {
    p <- draw(three, facet.by = "arm")
    expect_equal(draw(DataFrame(three), facet.by = "arm")$data, p$data)
    # The arm from colData, in another order and with two samples each. s4
    # has no fates, as for a subject without samples during.
    cd <- DataFrame(id = rep(c("s3", "s4", "s1", "s2"), 2L),
        arm = rep(c("x", "y", "x", "y"), 2L), day = 1:8,
        row.names = paste0("p", 1:8))
    se <- SummarizedExperiment(matrix(1, 1L, 8L,
        dimnames = list("f", rownames(cd))), colData = cd)
    metadata(se)$fate <- three[names(three) != "arm"]
    expect_equal(draw(se, facet.by = "arm")$data, p$data)
    expect_equal(
        draw(se, value = "share", level = "group", group.by = "arm")$data,
        draw(three, value = "share", level = "group", group.by = "arm")$data)
    # A DataFrame under another name.
    metadata(se)$other <- DataFrame(three)
    expect_equal(draw(se, name = "other", facet.by = "arm")$data, p$data)

    metadata(se)$other <- NULL
    colData(se) <- colData(se)[, 0L]
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        list(none = se[, 1:2], some = se), colData = cd)
    expect_equal(draw(mae, facet.by = "arm", experiment = "some")$data,
        p$data)

    # A missing value is filled from the other samples; two are an error.
    colData(se) <- cd
    se$arm[1L] <- NA
    expect_equal(draw(se, facet.by = "arm")$data, p$data)
    expect_error(draw(se, facet.by = "day"),
        "'facet.by' must be constant within each subject; 's3'")
    expect_error(draw(se, level = "group", group.by = "day"),
        "'group.by' must be constant within each subject; 's3'")
    for (level in c("subject", "group")) {
        expect_error(draw(se, level = level, group.by = "none"),
            "'group.by' must be NULL or one column name of colData")
    }
    expect_error(draw(se, facet.by = "arm", group = NULL),
        "'facet.by' needs the subject column")
    expect_error(draw(se, group = "none"), "'group' must be .* the table")
    # A group.by that is not drawn gives one warning, whatever its values.
    unused <- "'group.by' is not used with level = \"subject\""
    expect_warning(q <- draw(se, group.by = "day"), unused)
    expect_equal(q$data, draw(se)$data)
    metadata(se)$one <- one
    expect_warning(q <- draw(se, name = "one", group = NULL,
        group.by = "arm"), unused)
    expect_equal(q$data, draw(one, group = NULL)$data)
    metadata(se)$arms <- three
    expect_warning(draw(se, name = "arms", group.by = "arm"), unused)
    for (name in list("none", NULL, 1)) {
        expect_error(draw(se, name = name), "'name' must name a table")
    }
})

test_that("plotFate tells what it leaves out", {
    said <- function(...) capture_messages(plotFate(...))
    expect_match(said(three, "id"), "Transient features.*: 3 in 1 subjects")
    # s4 has no feature before: a bar of new ones, but no share.
    df <- rbind(three, rows("s4", new = 2, arm = "x"))
    p <- draw(df)
    expect_identical(levels(p$data$.x), c("s2", "s3", "s1", "s4"))
    expect_equal(heights(p, "s4"),
        c(kept = 0, regained = 0, lost = 0, new = 2))
    expect_equal(lines(p), c(8, 2, 4, 0))
    expect_match(said(df, "id", value = "share"),
        "Removed 1 subjects without any feature before", all = FALSE)
    expect_equal(draw(df, value = "share")$data,
        draw(three, value = "share")$data)
    expect_equal(
        draw(df, value = "share", level = "group", group.by = "arm")$data,
        draw(three, value = "share", level = "group", group.by = "arm")$data)
    expect_error(draw(rows("s4", new = 2), value = "share"),
        "No subject has a feature before")

    df <- three
    df$fate[1L] <- NA
    expect_match(said(df, "id"), "Removed 1 rows with a missing fate",
        all = FALSE)
    expect_equal(heights(draw(df), "s1")[["kept"]], 0)
    df <- three
    df$arm[df$id == "s2"] <- NA
    expect_match(said(df, "id", facet.by = "arm"),
        "Removed 1 subjects with a missing 'arm'", all = FALSE)
    expect_identical(levels(draw(df, facet.by = "arm")$data$.x),
        c("s3", "s1"))
    df$arm <- NA
    expect_error(draw(df, facet.by = "arm"), "No subject has a value of")
})

test_that("plotFate warns about unequal numbers of samples", {
    expect_no_warning(draw(one))
    one$n_during <- 1L
    expect_warning(draw(one), "have 1 to 2 samples")
})

test_that("plotFate checks its table", {
    expect_error(draw(three, group = "none"), "'group' must be NULL or one")
    expect_error(draw(three, facet.by = "none"), "'facet.by'")
    expect_error(draw(three[c("id", "fate")]), "no column FeatureID")
    expect_error(draw(three, value = "abundance"), "no column mean_before")
    expect_error(draw(rbind(three, three[2L, ])),
        "several rows for the feature 'f2' of 's1'")
    expect_error(draw(three, group = NULL),
        "several rows for the feature 'f1'; if they are from several")
    bad <- three
    bad$fate <- as.character(bad$fate)
    bad$fate[3L] <- "gone"
    expect_error(draw(bad), "must contain kept, .* not gone")
    expect_error(draw(rows("s1", transient = 2)), "has no feature that is")
    expect_error(draw(three[0L, ]), "has no feature that is")
    bad <- three
    bad$id[1L] <- NA
    expect_error(draw(bad), "'group' must not contain NA")
    bad <- three
    bad$arm[1L] <- "y"
    expect_error(draw(bad, facet.by = "arm"),
        "'facet.by' must be constant within each subject; 's1'")
    # Log ratios have no shares.
    bad <- one
    bad$mean_before[1L] <- -1
    expect_error(draw(bad, value = "abundance"), "non-negative")
    bad$mean_before[1L] <- NA
    expect_error(draw(bad, value = "abundance"), "without NA values")
})

test_that("plotFate has whole numbers on the axis of counts", {
    breaks <- function(p) {
        b <- ggplot_build(p)$layout$panel_params[[1L]]$y$breaks
        as.numeric(b[!is.na(b)])
    }
    expect_equal(breaks(draw(rows("s1", 1, 0, 1))), c(0, 1, 2))
    # The bars start on the axis.
    range <- ggplot_build(draw(one))$layout$panel_params[[1L]]$y.range
    expect_equal(range, c(0, 6.3))
})

test_that("plotFate turns names that do not fit and passes arguments on", {
    angle <- function(p) p$scales$get_scales("x")$guide$params$angle
    expect_null(angle(draw(three)))
    many <- do.call(rbind, lapply(sprintf("subject_%02d", 1:8), rows, 1))
    expect_equal(angle(draw(many)), 90)
    d <- layer_data(draw(three, width = 0.5, colour = "black"), 1L)
    expect_equal(as.numeric(unique(d$xmax - d$xmin)), 0.5)
    expect_identical(unique(d$colour), "black")
})
