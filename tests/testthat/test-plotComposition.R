library(SummarizedExperiment)
library(ggplot2)

data("minimalgut", package = "miaTime")
mg <- minimalgut
prop <- prop.table(assay(mg, "counts"), 2L)

data("hitchip1006", package = "miaTime")
# Subjects sampled five times, without the profiles that are stored twice.
h <- hitchip1006[, !duplicated(t(assay(hitchip1006, "counts")))]
h <- h[, h$subject %in% names(which(table(h$subject) == 5))]
h$visit <- factor(ave(h$time, h$subject, FUN = rank))

test_that("plotComposition checks its arguments", {
    expect_error(plotComposition(mg, "Time_hr_num", "StudyIdentifier",
        top = 0), "'top'")
    expect_error(plotComposition(mg, "Time_hr_num", "StudyIdentifier",
        layout = "muller"))
})

test_that("plotComposition stacks proportions that sum to one", {
    p <- plotComposition(mg, "Time_hr_num", "StudyIdentifier", top = 5)
    ld <- layer_data(p, 1L)
    tops <- tapply(ld$ymax, interaction(ld$PANEL, ld$x), max)
    expect_equal(as.vector(tops[!is.na(tops)]), rep(1, ncol(mg)))
    expect_length(unique(ld$PANEL), length(unique(mg$StudyIdentifier)))
})

test_that("plotComposition keeps the most abundant features and Other", {
    p <- plotComposition(mg, "Time_hr_num", "StudyIdentifier", top = 5)
    expected <- names(sort(rowMeans(prop), decreasing = TRUE))[1:5]
    expect_identical(levels(p$data$.feature), c(expected, "Other"))
    # The first six rows are the first sample.
    d <- p$data[1:6, ]
    expect_identical(as.character(d$.feature), c(expected, "Other"))
    expect_equal(d$.value[1:5], unname(prop[expected, 1L]))
    expect_equal(d$.value[6L], 1 - sum(prop[expected, 1L]))

    p <- plotComposition(mg, "Time_hr_num", "StudyIdentifier", top = 50)
    expect_identical(nlevels(p$data$.feature), nrow(mg))
})

test_that("plotComposition reads counts by default and selects features", {
    # The first assay is not counts. s2 is ten times deeper than s1.
    counts <- matrix(c(1, 2, 7, 60, 30, 10), 3L,
        dimnames = list(c("a", "b", "c"), c("s1", "s2")))
    toy <- SummarizedExperiment(
        assays = list(other = counts * 0 + 1, counts = counts),
        colData = DataFrame(t = c(1, 2)))
    expect_error(plotComposition(toy, "t", assay.type = "none"),
        "'assay.type'")
    # Top by mean plotted value: c by proportion (0.4 against 0.35 for a),
    # a by count (30.5 against 8.5).
    df <- plotComposition(toy, "t", top = 1)$data
    expect_identical(levels(df$.feature), c("c", "Other"))
    df <- plotComposition(toy, "t", top = 1, as.relative = FALSE)$data
    expect_identical(levels(df$.feature), c("a", "Other"))
    expect_equal(df$.value[df$.feature == "a"], c(1, 60))
    df <- plotComposition(toy, "t", features = c("b", "a"))$data
    expect_identical(levels(df$.feature), c("b", "a", "Other"))
    expect_error(plotComposition(toy, "t", features = "z"), "'features'")
})

test_that("plotComposition colours features in order and Other grey", {
    p <- plotComposition(mg, "Time_hr_num", "StudyIdentifier", top = 3)
    ld <- layer_data(p, 1L)
    fill <- as.vector(tapply(ld$fill, ld$group, unique))
    expect_identical(fill, c(.okabe_ito[1:3], "grey75"))
    expect_identical(p$theme$legend.position, "bottom")
    # More features keep the colours, and Other stays grey.
    p <- plotComposition(mg, "Time_hr_num", "StudyIdentifier", top = 8)
    ld <- layer_data(p, 1L)
    fill <- as.vector(tapply(ld$fill, ld$group, unique))
    expect_identical(fill, c(.palette_categorical(8), "grey75"))
    expect_identical(fill[1:3], .okabe_ito[1:3])
})

test_that("plotComposition sums into a feature already named Other", {
    # "Other" is the most abundant row, as after mia::subsetBy(collapse).
    toy <- SummarizedExperiment(
        assays = list(counts = matrix(c(5, 4, 3, 9, 6, 2, 1, 6), 4L,
            dimnames = list(c("a", "b", "c", "Other"), c("s1", "s2")))),
        colData = DataFrame(t = c(1, 2)))
    df <- plotComposition(toy, "t", top = 1)$data
    expect_identical(levels(df$.feature), c("a", "Other"))
    expect_equal(df$.value[df$.feature == "Other"], c(16, 9) / c(21, 15))
    df <- plotComposition(toy, "t", top = 5)$data
    expect_identical(levels(df$.feature), c("a", "b", "c", "Other"))
})

test_that("plotComposition averages groups at each time", {
    p <- plotComposition(h, "visit", "subject", top = 3, level = "group",
        group.by = "sex")
    hp <- prop.table(assay(h, "counts"), 2L)
    f <- levels(p$data$.feature)[1L]
    first <- h$visit == "1" & h$sex == "female"
    d <- p$data[p$data$visit == "1" & p$data$sex == "female" &
        p$data$.feature == f, ]
    expect_equal(d$.value, mean(hp[f, first]))
    expect_length(unique(layer_data(p, 1L)$PANEL), length(unique(h$sex)))
    # Without group.by, all subjects form one group in one panel.
    p <- plotComposition(h, "visit", "subject", top = 3, level = "group")
    d <- p$data[p$data$visit == "1" & p$data$.feature == f, ]
    expect_equal(d$.value, mean(hp[f, h$visit == "1"]))
    expect_s3_class(p$facet, "FacetNull")
})

test_that("plotComposition draws areas and keeps unused visits", {
    p <- plotComposition(mg, "Time_hr_num", "StudyIdentifier",
        layout = "area", alpha = 0.5)
    expect_s3_class(p$layers[[1L]]$geom, "GeomRibbon")
    # Areas stack from zero, the first feature on top.
    d <- p$data
    key <- paste(d$Time_hr_num, d$StudyIdentifier)
    expect_equal(unname(tapply(d$.ymin, key, min)),
        rep(0, length(unique(key))), ignore_attr = TRUE)
    first <- d$.feature == levels(d$.feature)[1L]
    expect_equal(d$.ymax[first], unname(tapply(d$.ymax, key, max)[key[first]]),
        ignore_attr = TRUE)
    expect_true(all(layer_data(p, 1L)$alpha == 0.5))

    h$visit <- factor(h$visit, levels = c(levels(h$visit), "6"))
    p <- plotComposition(h, "visit", "subject")
    expect_true("6" %in% layer_scales(p)$x$get_limits())
})

test_that("plotComposition stacks absolute values and streams", {
    p <- plotComposition(mg, "Time_hr_num", "StudyIdentifier", top = 3,
        as.relative = FALSE)
    d <- p$data
    s1 <- d[d$Time_hr_num == d$Time_hr_num[1] &
        d$StudyIdentifier == d$StudyIdentifier[1], ]
    expect_equal(sum(s1$.value),
        sum(assay(mg, "counts")[, colnames(mg)[mg$Time_hr_num ==
            s1$Time_hr_num[1] & mg$StudyIdentifier ==
            s1$StudyIdentifier[1]]]))
    expect_identical(p$labels$y, "counts")
    p <- plotComposition(mg, "Time_hr_num", "StudyIdentifier", top = 3,
        as.relative = FALSE, layout = "stream")
    d <- p$data
    expect_identical(class(p$layers[[1L]]$geom)[1L], "GeomRibbon")
    key <- list(d$Time_hr_num, d$StudyIdentifier)
    lo <- tapply(d$.ymin, key, min)
    hi <- tapply(d$.ymax, key, max)
    expect_equal(lo[!is.na(lo)], -hi[!is.na(hi)])
    # The first feature is on top, as in bars, and the centred y axis is
    # unlabelled.
    first <- d[d$.feature == levels(d$.feature)[1L], ]
    expect_equal(first$.ymax, as.vector(hi[cbind(
        as.character(first$Time_hr_num), first$StudyIdentifier)]))
    expect_s3_class(p$theme$axis.text.y, "element_blank")
    expect_error(plotComposition(mg, "Time_hr_num", "StudyIdentifier",
        as.relative = "yes"), "'as.relative'")
})

test_that("plotComposition breaks areas at skipped visits", {
    s <- unique(h$subject)[1L]
    g <- h[, !(h$subject == s & h$visit == "3")]
    p <- plotComposition(g, "visit", "subject", layout = "area")
    d <- p$data[p$data$subject == s, ]
    expect_identical(sort(unique(d$.segment)), 1:2)
    expect_identical(unique(d$.segment[d$visit %in% c("4", "5")]), 2L)
    p <- plotComposition(g, "visit", "subject", layout = "area",
        max.gap = 2)
    expect_identical(unique(p$data$.segment), 1L)
})

# Subject a at 0, 10, 10.5 and 20, b at 0 and 10, c at 3 only.
irregular <- SummarizedExperiment(
    assays = list(counts = matrix(c(1, 3), 2L, 7L,
        dimnames = list(c("f1", "f2"), paste0("s", 1:7)))),
    colData = DataFrame(id = rep(c("a", "b", "c"), c(4L, 2L, 1L)),
        t = c(0, 10, 10.5, 20, 0, 10, 3)))
# Left and right edges of the bars of one panel, in time order.
bars <- function(p, panel) {
    ld <- layer_data(p, 1L)
    ld <- ld[ld$PANEL == panel & ld$group == 1L, ]
    ld <- ld[order(ld$x), ]
    list(as.numeric(ld$xmin), as.numeric(ld$xmax))
}

test_that("plotComposition bars reach halfway to their neighbours", {
    p <- suppressWarnings(plotComposition(irregular, "t", "id"))
    # The small gap of subject a does not narrow the other bars.
    expect_equal(bars(p, 1L), list(c(-5, 5, 10.25, 15.25),
        c(5, 10.25, 15.25, 24.75)))
    expect_equal(bars(p, 2L), list(c(-5, 5), c(5, 15)))
    # One sample: the median of the widths 10, 5.25, 5, 9.5, 10 and 10.
    expect_equal(bars(p, 3L), list(3 - 9.75 / 2, 3 + 9.75 / 2))
    # Each bar still stacks to one.
    ld <- layer_data(p, 1L)
    expect_equal(as.vector(tapply(ld$ymax, paste(ld$PANEL, ld$x), max)),
        rep(1, 7L))
    expect_identical(p$labels$x, "t")
})

test_that("plotComposition bars leave gaps longer than max.gap blank", {
    p <- suppressWarnings(plotComposition(irregular, "t", "id",
        max.gap = 4))
    expect_equal(bars(p, 1L), list(c(-2, 8, 10.25, 18),
        c(2, 10.25, 12.5, 22)))
    expect_error(suppressWarnings(plotComposition(irregular, "t", "id",
        max.gap = 0)), "'max.gap'")
})

test_that("plotComposition bars take a fixed width", {
    p <- suppressWarnings(plotComposition(irregular, "t", "id",
        width = 0.4))
    expect_equal(bars(p, 1L), list(c(0, 10, 10.5, 20) - 0.2,
        c(0, 10, 10.5, 20) + 0.2))
})

test_that("plotComposition bars keep the units of dates and times", {
    d <- irregular[, 1:3]
    d$t <- as.Date("2026-01-01") + c(0, 2, 6)
    p <- plotComposition(d, "t")
    expect_equal(bars(p, 1L), list(as.numeric(d$t) - c(1, 1, 2),
        as.numeric(d$t) + c(1, 2, 2)))
    expect_s3_class(layer_scales(p)$x, "ScaleContinuousDate")
    # Six hours between samples, in seconds.
    d$t <- as.POSIXct("2026-01-01", tz = "UTC") + c(0, 6, 12) * 3600
    p <- plotComposition(d, "t")
    expect_equal(bars(p, 1L), list(as.numeric(d$t) - 3 * 3600,
        as.numeric(d$t) + 3 * 3600))
    expect_s3_class(layer_scales(p)$x, "ScaleContinuousDatetime")
})

# Two subjects per arm at two visits. s2 has no reads and s3 an unknown
# count.
failed <- SummarizedExperiment(
    assays = list(counts = matrix(c(
        1, 3, 0, 0, NA, 1, 2, 2,
        1, 1, 3, 1, 1, 0, 0, 1), 2L,
        dimnames = list(c("f1", "f2"), paste0("s", 1:8)))),
    colData = DataFrame(id = rep(c("a", "b", "c", "d"), 2L),
        visit = factor(rep(1:2, each = 4L)),
        arm = factor(rep(c("Placebo", "Placebo", "Low", "Low"), 2L),
            levels = c("Placebo", "Low"))))

test_that("plotComposition leaves out samples without a composition", {
    expect_message(p <- plotComposition(failed, "visit", "id"),
        "Removed 2 samples with a total of zero or NA")
    expect_false(anyNA(p$data$.value))
    expect_identical(nrow(p$data), 12L)
    # The other sample of the arm makes the mean.
    p <- suppressMessages(plotComposition(failed, "visit", "id",
        features = "f1", level = "group", group.by = "arm"))
    d <- p$data[p$data$.feature == "f1", ]
    d <- d[order(d$visit, d$arm), ]
    expect_equal(d$.value, c(0.25, 0.5, mean(c(0.5, 0.75)),
        mean(c(1, 0))))
    # A total of zero is a value of an absolute abundance.
    expect_message(p <- plotComposition(failed, "visit", "id",
        features = "f1", as.relative = FALSE, level = "group"),
        "Removed 1 samples")
    d <- p$data[p$data$.feature == "f1", ]
    expect_equal(d$.value[order(d$visit)], c(1, 5 / 4))
    none <- failed[, 2:3]
    none$t <- 1:2
    expect_error(suppressMessages(plotComposition(none, "t")),
        "No sample has a known total")
})

test_that("plotComposition stops on log ratios and unnamed rows", {
    assay(failed, "clr") <- log(assay(failed, "counts") + 1) - 1
    for (relative in c(TRUE, FALSE)) {
        expect_error(plotComposition(failed, "visit", "id",
            assay.type = "clr", as.relative = relative),
            "non-negative abundances, not log ratios")
    }
    rownames(failed) <- NULL
    expect_error(plotComposition(failed, "visit", "id"),
        "rows without a name")
})

test_that("plotComposition keeps the group order and reports groups", {
    p <- suppressMessages(plotComposition(failed, "visit", "id",
        level = "group", group.by = "arm"))
    # Panels are in level order.
    expect_identical(levels(p$data$arm), c("Placebo", "Low"))
    expect_length(unique(layer_data(p, 1L)$PANEL), 2L)
    unknown <- failed[, failed$id %in% c("a", "d")]
    unknown$arm[unknown$id == "d"] <- NA
    expect_message(p <- plotComposition(unknown, "visit", "id",
        level = "group", group.by = "arm"),
        "Removed 2 samples with a missing 'arm'")
    expect_false(anyNA(p$data$arm))
    expect_warning(suppressMessages(plotComposition(failed, "visit", "id",
        group.by = "arm")), "'group.by' is not used")
})

test_that("plotComposition warns when group means are single samples", {
    expect_warning(plotComposition(irregular[, 1:6], "t", "id",
        level = "group"), "Most times have a single sample")
})
