library(SummarizedExperiment)
library(ggplot2)

# s1 and s2: A -> B; s3: A -> A; s4: B and no second visit.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 7L)),
    colData = DataFrame(
        id = c("s1", "s1", "s2", "s2", "s3", "s3", "s4"),
        v = factor(c("v1", "v2", "v1", "v2", "v1", "v2", "v1")),
        state = c("A", "B", "A", "B", "A", "A", "B")))
flows <- function(df) {
    w <- tapply(as.character(df$.state), list(df$.flow, df$.time), c)
    setNames(df$.n[df$.time == "v1"], apply(w, 1L, paste, collapse = ">"))
}

test_that("plotAlluvial checks its arguments", {
    skip_if_not_installed("ggalluvial")
    expect_error(suppressWarnings(plotAlluvial(toy, "none", "v", "id")),
        "'state.col'")
    expect_error(plotAlluvial(toy, "state", "v", NULL), "'group'")
    expect_error(suppressWarnings(plotAlluvial(toy, "state", "v", "id",
        min.flow = 0)), "'min.flow'")
    expect_error(suppressWarnings(plotAlluvial(toy, "state", "v", "id",
        missing = "break")))
})

test_that("plotAlluvial counts subjects per path", {
    skip_if_not_installed("ggalluvial")
    p <- suppressWarnings(plotAlluvial(toy, "state", "v", "id"))
    f <- flows(p$data)
    expect_equal(f[["A>B"]], 2)
    expect_equal(f[["A>A"]], 1)
    expect_equal(f[["B>missing"]], 1)
    expect_identical(levels(p$data$.state), c("A", "B", "missing"))
    expect_s3_class(p, "ggplot")
})

test_that("plotAlluvial drops subjects and hides small flows", {
    skip_if_not_installed("ggalluvial")
    expect_message(
        p <- suppressWarnings(plotAlluvial(toy, "state", "v", "id",
            missing = "drop")),
        "Removed 1 subjects")
    expect_false("missing" %in% levels(p$data$.state))
    expect_message(
        p <- suppressWarnings(plotAlluvial(toy, "state", "v", "id",
            min.flow = 2)),
        "Hid 2 subjects")
    expect_identical(names(flows(p$data)), "A>B")
    expect_error(suppressWarnings(plotAlluvial(toy, "state", "v", "id",
        min.flow = 5)), "No path")
})

test_that("plotAlluvial colours states in order and missing grey", {
    skip_if_not_installed("ggalluvial")
    p <- suppressWarnings(plotAlluvial(toy, "state", "v", "id"))
    fill <- ggplot_build(p)$plot$scales$get_scales("fill")
    expect_identical(fill$map(c("A", "B", "missing")),
        c(.okabe_ito[1:2], "grey50"))
    expect_identical(p$theme$legend.position, "bottom")
})

test_that("plotAlluvial orders numeric states as numbers", {
    skip_if_not_installed("ggalluvial")
    toy$state <- c(2, 10, 2, 10, 2, 2, 10)
    p <- suppressWarnings(plotAlluvial(toy, "state", "v", "id"))
    expect_identical(levels(p$data$.state), c("2", "10", "missing"))
})

test_that("plotAlluvial draws Other in light grey before missing", {
    skip_if_not_installed("ggalluvial")
    toy$state <- c("Z", "Other", "Z", "Other", "Z", "Z", "Other")
    p <- suppressWarnings(plotAlluvial(toy, "state", "v", "id"))
    expect_identical(levels(p$data$.state), c("Z", "Other", "missing"))
    fill <- ggplot_build(p)$plot$scales$get_scales("fill")
    expect_identical(fill$map(c("Z", "Other", "missing")),
        c(.okabe_ito[1L], "grey75", "grey50"))
    # Four subjects: whole numbers on the axis.
    y <- layer_scales(p)$y$get_breaks()
    expect_equal(y[!is.na(y)], 0:4)
})

# Changes of five genera. e has no row at t2 and d no class at t3.
changes <- data.frame(
    feature = c("a", "b", "c", "d", "e", "a", "b", "c", "d",
        "a", "b", "c", "d", "e"),
    t = rep(c("t1", "t2", "t3"), c(5, 4, 5)),
    change = c("up", "up", "up", "down", "same", "up", "up", "same", "down",
        "up", "up", "down", NA, "same"))
changes$t <- factor(changes$t)
changes$change <- factor(changes$change, levels = c("up", "same", "down"))
paths <- function(df) {
    w <- tapply(as.character(df$.state), list(df$.flow, df$.time), c)
    setNames(df$.n[df$.time == "t1"], apply(w, 1L, paste, collapse = ">"))
}

test_that("plotAlluvial counts features of a table per path", {
    skip_if_not_installed("ggalluvial")
    expect_no_warning(p <- plotAlluvial(changes, "change", "t"))
    f <- paths(p$data)
    expect_length(f, 4L)
    expect_equal(f[["up>up>up"]], 2)
    expect_equal(f[["up>same>down"]], 1)
    expect_equal(f[["down>down>missing"]], 1)
    expect_equal(f[["same>missing>same"]], 1)
    expect_identical(levels(p$data$.state),
        c("up", "same", "down", "missing"))
    # The unit is named, and every feature is drawn at every time.
    expect_identical(p$labels$y, "features")
    expect_identical(p$labels$x, "t")
    expect_identical(p$labels$fill, "change")
    strata <- layer_data(p, 2L)
    height <- strata$ymax - strata$ymin
    expect_equal(as.vector(tapply(height, as.integer(strata$x), sum)),
        c(5, 5, 5))
    at.t1 <- as.integer(strata$x) == 1L
    expect_equal(setNames(height[at.t1],
        as.character(strata$stratum[at.t1]))[c("up", "same", "down")],
        c(up = 3, same = 1, down = 1))
    # The order of the rows does not matter.
    q <- plotAlluvial(changes[rev(seq_len(nrow(changes))), ], "change", "t")
    expect_identical(paths(q$data)[names(f)], f)
})

test_that("plotAlluvial draws a table as it draws the same samples", {
    skip_if_not_installed("ggalluvial")
    df <- as.data.frame(colData(toy))
    p <- suppressWarnings(plotAlluvial(toy, "state", "v", "id"))
    q <- plotAlluvial(df, "state", "v", feature.col = "id")
    expect_identical(q$data, p$data)
    expect_identical(p$labels$y, "subjects")
    expect_identical(q$labels$y, "features")
    expect_identical(plotAlluvial(DataFrame(df), "state", "v", "id")$data,
        q$data)
})

test_that("plotAlluvial drops features and hides small flows of a table", {
    skip_if_not_installed("ggalluvial")
    expect_message(p <- plotAlluvial(changes, "change", "t",
        missing = "drop"), "Removed 2 features with missing time points")
    expect_setequal(names(paths(p$data)), c("up>up>up", "up>same>down"))
    expect_message(p <- plotAlluvial(changes, "change", "t", min.flow = 2),
        "Hid 3 features on paths followed by fewer than 2 features")
    expect_identical(names(paths(p$data)), "up>up>up")
    expect_error(plotAlluvial(changes, "change", "t", min.flow = 3),
        "No path is followed by 'min.flow' features")
    none <- changes[changes$feature %in% c("d", "e"), ]
    expect_error(plotAlluvial(none, "change", "t", missing = "drop"),
        "All features have missing time points")
})

test_that("plotAlluvial orders the times of a table", {
    skip_if_not_installed("ggalluvial")
    times <- function(t) {
        df <- data.frame(feature = "a", t = t, change = "up")
        levels(plotAlluvial(df, "change", "t")$data$.time)
    }
    expect_identical(times(c(10, 2, 30)), c("2", "10", "30"))
    expect_identical(times(as.Date("2026-01-01") + c(31, 0)),
        c("2026-01-01", "2026-02-01"))
    # Levels without rows are no time points.
    expect_identical(times(factor(c("after", "before"),
        levels = c("before", "during", "after"))), c("before", "after"))
})

test_that("plotAlluvial checks a table", {
    skip_if_not_installed("ggalluvial")
    expect_error(plotAlluvial(changes, "none", "t"), "'state.col'")
    expect_error(plotAlluvial(changes, "change", "none"), "'time.col'")
    expect_error(plotAlluvial(changes, "change", "t", feature.col = "genus"),
        "'feature.col' must be one column name of 'x'")
    # The argument of the other method is not passed on, also if 'x' has a
    # column "feature".
    expect_error(plotAlluvial(changes, "change", "t", group = "feature"),
        "'group' is for a SummarizedExperiment; in a table, 'feature.col'")
    expect_error(plotAlluvial(DataFrame(changes), "change", "t",
        group = "feature"), "'group' is for a SummarizedExperiment")
    expect_error(plotAlluvial(changes, "change", "t", min.flow = 0),
        "'min.flow'")
    expect_error(plotAlluvial(rbind(changes, changes[2, ]), "change", "t"),
        "one row per feature and time point; 'b' has several at t1")
    x <- changes
    x$t <- as.character(x$t)
    expect_error(plotAlluvial(x, "change", "t"), "convert it to a factor")
    x <- changes
    x$t[3] <- NA
    expect_error(plotAlluvial(x, "change", "t"), "NA values; 1 of 14 rows")
    x <- changes
    x$feature[3] <- NA
    expect_error(plotAlluvial(x, "change", "t"), "'feature.col'.*NA")
    expect_error(plotAlluvial(changes[1:5, ], "change", "t"),
        "at least two time points")
    expect_error(plotAlluvial(changes[0, ], "change", "t"),
        "at least two time points")
})
