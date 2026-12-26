library(SummarizedExperiment)
library(ggplot2)

data("hitchip1006", package = "miaTime")

# Subjects with 3 or more samples. All start at time 0, so age at each
# sample gives start times that differ between subjects.
x <- hitchip1006[, hitchip1006$subject %in%
    names(which(table(hitchip1006$subject) >= 3))]
x$age.time <- x$age + x$time
n_subjects <- length(unique(x$subject))

test_that("plotSwimmer checks its arguments", {
    expect_error(plotSwimmer(x, "time", group = NULL), "'group'")
    expect_error(
        plotSwimmer(x, "time", "subject", colour.by = "missing"),
        "'colour.by'"
    )
    expect_error(plotSwimmer(x, "time", "subject", order.by = "last"))
    x_chr <- x
    x_chr$time <- as.character(x_chr$time)
    expect_error(plotSwimmer(x_chr, "time", "subject"), "factor")
})

test_that("plotSwimmer draws a point per sample and a lane per subject", {
    p <- plotSwimmer(x, "time", "subject")
    expect_s3_class(p, "ggplot")
    expect_identical(nrow(layer_data(p, 2L)), ncol(x))
    expect_length(unique(layer_data(p, 1L)$group), n_subjects)

    colData(x)[["sampling time"]] <- x$time
    p <- plotSwimmer(x, "sampling time", "subject", size = 4)
    expect_true(all(layer_data(p, 2L)$size == 4))
})

test_that("plotSwimmer orders subjects by first time, first at the top", {
    ld <- layer_data(plotSwimmer(x, "age.time", "subject"), 2L)
    # tapply() returns rows bottom to top.
    start <- rev(tapply(ld$x, ld$y, min))
    expect_gt(length(unique(start)), 1L)
    expect_true(all(diff(start) >= 0))
})

test_that("plotSwimmer orders subjects by number of samples", {
    ld <- layer_data(plotSwimmer(x, "time", "subject", order.by = "n"), 2L)
    n <- rev(as.vector(table(ld$y)))
    expect_gt(length(unique(n)), 1L)
    expect_true(all(diff(n) <= 0))
})

test_that("plotSwimmer breaks lanes at gaps larger than max.gap", {
    gaps <- unlist(tapply(x$time, x$subject, function(t) diff(sort(t))))
    p <- plotSwimmer(x, "time", "subject", max.gap = 5)
    expect_length(
        unique(layer_data(p, 1L)$group),
        n_subjects + sum(gaps > 5)
    )
})

test_that("plotSwimmer colours points by colour.by", {
    p <- plotSwimmer(x, "time", "subject", colour.by = "bmi_group")
    expect_length(
        unique(layer_data(p, 2L)$colour),
        length(unique(x$bmi_group))
    )
    expect_true(all(layer_data(p, 2L)$colour %in% c(.okabe_ito, "grey50")))
    p <- plotSwimmer(x, "time", "subject")
    expect_length(unique(layer_data(p, 2L)$colour), 1L)
    expect_identical(p$theme$legend.position, "bottom")
    p <- plotSwimmer(x, "time", "subject", colour.by = "age")
    expect_s3_class(p$scales$get_scales("colour"), "ScaleContinuous")
})

test_that("plotSwimmer keeps subjects with a single sample", {
    n <- sum(table(hitchip1006$subject) == 1L)
    expect_warning(
        p <- plotSwimmer(hitchip1006, "time", "subject"),
        paste("'group' has", n, "subjects with a single sample."),
        fixed = TRUE
    )
    ld <- layer_data(p, 2L)
    expect_identical(nrow(ld), ncol(hitchip1006))
    expect_length(unique(ld$y), length(unique(hitchip1006$subject)))
})

test_that("plotSwimmer draws visits in level order with unused levels", {
    x$visit <- factor(x$time, levels = c(-1, sort(unique(x$time))))
    ld <- layer_data(plotSwimmer(x, "visit", "subject"), 2L)
    expect_identical(
        sort(unique(as.integer(ld$x))),
        sort(unique(as.integer(x$visit)))
    )
})

test_that("plotSwimmer breaks ties by the longest follow-up", {
    # All start at 0; b has the last sample at 5, c at 3 and a and d at 1.
    toy <- SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 9L)),
        colData = DataFrame(id = c("a", "a", "b", "b", "c", "c", "c", "d",
            "d"), t = c(0, 1, 0, 5, 0, 2, 3, 0, 1)))
    rows <- function(...) rev(levels(plotSwimmer(toy, "t", "id",
        ...)$data$id))
    expect_identical(rows(), c("b", "c", "a", "d"))
    expect_identical(rows(order.by = "n"), c("c", "b", "a", "d"))
    # The first sample still comes first.
    toy$t[toy$id == "d"] <- c(-1, 0)
    expect_identical(rows(), c("d", "b", "c", "a"))
})

test_that("plotSwimmer leaves out labels that overlap", {
    many <- hitchip1006[, hitchip1006$subject %in%
        names(which(table(hitchip1006$subject) >= 2))]
    p <- plotSwimmer(many, "time", "subject")
    expect_false(inherits(p$theme$axis.text.y, "element_blank"))
    guide <- p$scales$get_scales("y")$guide
    expect_true(guide$params$check.overlap)
})

test_that("plotSwimmer draws Date times on a continuous axis", {
    x$date <- as.Date("2000-01-01") + round(x$time * 30)
    p <- plotSwimmer(x, "date", "subject")
    expect_s3_class(layer_scales(p)$x, "ScaleContinuousDate")
    expect_equal(sort(layer_data(p, 2L)$x), sort(as.numeric(x$date)))
})

test_that("plotSwimmer checks missing and events", {
    expect_error(plotSwimmer(x, "time", "subject", missing = "skip"))
    expect_error(
        plotSwimmer(x, "time", "subject", missing = "show"),
        "requires 'max.gap'"
    )
    expect_error(
        plotSwimmer(x, "time", "subject", events = data.frame(end = 1)),
        "'start'"
    )
    expect_error(
        plotSwimmer(x, "time", "subject",
            events = data.frame(start = "a")),
        "type of 'time.col'"
    )
    expect_error(
        plotSwimmer(x, "time", "subject",
            events = data.frame(start = 2, end = 1)),
        "before"
    )
    x$visit <- factor(x$time)
    expect_error(
        plotSwimmer(x, "visit", "subject",
            events = data.frame(start = "not a visit")),
        "levels"
    )
})

# Subjects 1-3 have visits 1-3; subject 2 misses visit 2 and subject 3
# misses visit 3 (dropout).
v <- x[, seq_len(9L)]
v$id <- rep(c("s1", "s2", "s3"), each = 3L)
v$visit <- factor(rep(c("v1", "v2", "v3"), 3L), levels = c("v1", "v2", "v3"))
v <- v[, -c(5L, 9L)]

test_that("plotSwimmer breaks lanes at missed visits", {
    ld <- layer_data(plotSwimmer(v, "visit", "id"), 1L)
    # s1 one lane, s2 two lanes, s3 one lane
    expect_length(unique(ld$group), 4L)
})

test_that("plotSwimmer shows missing samples", {
    p <- plotSwimmer(v, "visit", "id", missing = "show")
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    gap <- layer_data(p, which(geoms == "GeomSegment"))
    expect_identical(nrow(gap), 1L)
    expect_equal(as.numeric(c(gap$x, gap$xend)), c(1, 3))
    missed <- layer_data(p, which(geoms == "GeomPoint")[2L])
    expect_identical(nrow(missed), 2L)
    expect_setequal(as.numeric(missed$x), c(2, 3))

    gaps <- unlist(tapply(x$time, x$subject, function(t) diff(sort(t))))
    p <- plotSwimmer(x, "time", "subject", max.gap = 5, missing = "show")
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    expect_identical(
        nrow(layer_data(p, which(geoms == "GeomSegment"))),
        sum(gaps > 5)
    )
})

test_that("plotSwimmer drops subjects with missing samples", {
    expect_message(
        p <- plotSwimmer(v, "visit", "id", missing = "drop"),
        "Removed 2 subjects"
    )
    expect_identical(levels(p$data$id), "s1")
    expect_identical(p$labels$caption,
        "Not shown: 2 subjects with missing samples")
    expect_error(
        plotSwimmer(v[, v$id != "s1"], "visit", "id", missing = "drop"),
        "All subjects"
    )
    # Factor subjects whose labels look like the codes of other subjects:
    # subject "3" (code 2) has a gap, so subject "2" must stay.
    v$id <- factor(c("2", "2", "2", "3", "3", "9", "9"))
    expect_message(
        p <- plotSwimmer(v, "visit", "id", missing = "drop"),
        "Removed 2 subjects"
    )
    expect_identical(levels(p$data$id), "2")
})

test_that("plotSwimmer draws events on subject rows and across subjects", {
    events <- data.frame(
        subject = c(NA, NA, "217", "218"),
        start = c(1, 2, 0, 3),
        end = c(NA, 4, 1, NA),
        label = c("a", "b", "c", "d")
    )
    # Events without a subject span all subjects.
    p <- plotSwimmer(x, "time", "subject", events = events[1:2, -1L])
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    expect_identical(geoms[[1L]], "GeomRect")
    expect_true(is.infinite(layer_data(p, 1L)$ymin))
    expect_true("GeomVline" %in% geoms)
    expect_identical(p$labels$fill, "event")

    # Events of a subject are drawn on its row.
    p <- plotSwimmer(x, "time", "subject", events = events[3:4, ])
    rows <- levels(p$data$subject)
    band <- layer_data(p, 1L)
    expect_equal(band$ymin, match("217", rows) - 0.4)
    marker <- layer_data(p, length(p$layers))
    expect_equal(marker$y, match("218", rows) + 0.3)
    expect_identical(c(band$fill, marker$fill), .okabe_ito[1:2])

    # Events of absent subjects are not drawn.
    p <- plotSwimmer(x, "time", "subject",
        events = data.frame(subject = "none", start = 1))
    expect_length(p$layers, 2L)
})

test_that("plotSwimmer draws visit events at their levels", {
    p <- plotSwimmer(v, "visit", "id",
        events = data.frame(start = "v2", end = "v3"))
    band <- layer_data(p, 1L)
    expect_equal(as.numeric(c(band$xmin, band$xmax)), c(2, 3))
})

test_that("plotSwimmer draws one band per experiment", {
    cd <- DataFrame(id = c("s1", "s1", "s2", "s2"), t = c(0, 1, 0, 2),
        row.names = paste0("p", 1:4))
    e1 <- SummarizedExperiment(matrix(1, 1L, 4L,
        dimnames = list("f", paste0("p", 1:4))))
    e2 <- SummarizedExperiment(matrix(1, 1L, 2L,
        dimnames = list("g", c("p1", "p4"))))
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        list(a = e1, b = e2), colData = cd)
    p <- plotSwimmer(mae, "t", "id")
    df <- p$data
    expect_identical(nrow(df), 6L)
    expect_identical(as.character(df$.primary[df$.experiment == "b"]),
        c("p1", "p4"))
    # Both subjects start at 0; s2 has the longer follow-up, so it is on top.
    expect_equal(unique(df$.row[df$id == "s2"]), 2)
    expect_equal(unique(df$.y[df$.experiment == "a" & df$id == "s2"]),
        2.3)
    expect_identical(unique(layer_data(p, 2L)$colour), .okabe_ito[1:2])
    expect_identical(p$theme$legend.position, "bottom")
    guide <- p$scales$get_scales("y")$guide
    expect_true(guide$params$check.overlap)
    expect_error(plotSwimmer(mae, "none", "id"), "'time.col'")
    # Arguments of the SummarizedExperiment method do not reach geom_point.
    expect_error(plotSwimmer(mae, "t", "id", max.gap = 1), "'max.gap'")
    MultiAssayExperiment::colData(mae)$hour <-
        as.POSIXct("2020-01-01", tz = "UTC") + cd$t * 3600
    expect_s3_class(layer_scales(plotSwimmer(mae, "hour", "id"))$x,
        "ScaleContinuousDatetime")
})

test_that("every plot has a white panel", {
    skip_if_not_installed("ggalluvial")
    skip_if_not_installed("igraph")
    skip_if_not_installed("patchwork")
    # Four subjects on 12 days; s3 is the partner of s1 and s4 of s2.
    set.seed(1)
    n <- 48L
    x <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = matrix(rpois(5L * n, 20) + 1, 5L,
            dimnames = list(paste0("f", 1:5), paste0("c", seq_len(n))))),
        colData = DataFrame(id = rep(paste0("s", 1:4), each = 12L),
            day = rep(1:12, 4L), visit = factor(rep(1:12, 4L)),
            date = as.Date("2024-01-01") + rep(1:12, 4L),
            state = sample(c("A", "B"), n, replace = TRUE),
            score = rnorm(n), score2 = rnorm(n),
            partner = rep(c("s3", "s4", NA, NA), each = 12L),
            mean = rep(1:4, each = 12L), sd = rep(4:1, each = 12L)),
        rowData = DataFrame(cluster = c("k", "k", "l", "l", "l"),
            effect = c(-2, -1, 0, 1, 2), p = c(0.01, 0.2, 0.9, 0.3, 0.02)))
    pc <- matrix(rnorm(2L * n), n, dimnames = list(colnames(x), NULL))
    SingleCellExperiment::reducedDim(x, "PC") <- pc
    SingleCellExperiment::reducedDim(x, "PC2") <- pc + rnorm(n)
    d <- as.matrix(dist(pc))
    S4Vectors::metadata(x) <- list(d = d, o = 1 - d / max(d),
        edges = data.frame(from = c("f1", "f2"), to = c("f2", "f3"),
            weight = c(0.5, -0.5)),
        loadings = data.frame(time = 1:3, a = c(0.1, 0.3, 0.2)))
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        list(e = SummarizedExperiment(assays = list(counts = assay(x)))),
        colData = colData(x))
    line <- data.frame(lag = 1:3, t = 1:3, estimate = 1:3, lower = 0:2,
        upper = 2:4)
    y <- x
    assay(y, "strain") <- matrix("A", 5L, n, dimnames = dimnames(x))
    plots <- list(
        plotAlluvial = function() plotAlluvial(x, "state", "visit", "id"),
        plotCalendar = function() plotCalendar(x, "date"),
        plotChanges = function() plotChanges(x, "day", "id"),
        plotComposition = function() plotComposition(x, "day", "id"),
        plotDOC = function() plotDOC(x, "o", "d"),
        plotDirection = function() plotDirection(x, "day", "id", "PC"),
        plotExposure = function() plotExposure(x, "day", "id",
            data.frame(id = "s1", start = 2, end = 5), min.n = 1),
        plotFate = function() plotFate(data.frame(FeatureID = "f1",
            fate = "kept")),
        plotFeatureScatter = function() plotFeatureScatter(x, "mean",
            "variance"),
        plotFingerprint = function() plotFingerprint(x, "d", "visit", "id",
            c("1", "2")),
        plotGaps = function() plotGaps(x, "day", "id"),
        plotHorizon = function() plotHorizon(x, "day", "id"),
        plotIndividuality = function() plotIndividuality(x, "d", "id"),
        plotIntervals = function() plotIntervals(data.frame(feature = "f1",
            start = 1, end = 2)),
        plotLagHeatmap = function() plotLagHeatmap(x, "score", "day", "id"),
        plotLagProfile = function() plotLagProfile(line),
        plotLandscape = function() plotLandscape(x, "score"),
        plotNetwork = function() plotNetwork(x, "edges"),
        plotNoise = function() plotNoise(x, "day", "id"),
        plotOrigin = function() plotOrigin(x, "day", "id", "partner"),
        plotPartner = function() plotPartner(x, "d", "day", "id",
            "partner"),
        plotPath = function() plotPath(x, "day", "id", dimred = "PC"),
        plotPhase = function() plotPhase(x, "effect", 24, "p"),
        plotProcrustes = function() plotProcrustes(x, "PC", "PC2"),
        plotProfiles = function() plotProfiles(x, "day", "id"),
        plotRanks = function() plotRanks(x, "day", "id"),
        plotRecurrence = function() plotRecurrence(x, "d", "day", "id"),
        plotRmcorr = function() plotRmcorr(x, "score", "score2", "id"),
        plotRuns = function() plotRuns(x, "day", "id", state.col = "state"),
        plotSpectrum = function() plotSpectrum(x, "score", "day", "id"),
        plotStates = function() plotStates(x, "state", "id"),
        plotStats = function() plotStats(x, "effect"),
        plotStrains = function() plotStrains(y, "day", "id", "f1"),
        plotSubjectScatter = function() plotSubjectScatter(x, "mean", "sd",
            "id"),
        plotSurvival = function() plotSurvival(x, "day", "id",
            event = "state.exit", state.col = "state"),
        plotSwimmer = function() plotSwimmer(x, "day", "id"),
        plotTBI = function() plotTBI(x, "visit", "id", c("1", "2")),
        plotTiles = function() plotTiles(x, "day", "id"),
        plotTimeEffect = function() plotTimeEffect(line, "t"),
        plotTimeLoadings = function() plotTimeLoadings(x, "loadings"),
        plotTimeline = function() plotTimeline(x, "day", "id",
            subject = "s1"),
        plotTransitionMatrix = function() plotTransitionMatrix(x, "state",
            "day", "id"),
        plotTrend = function() plotTrend(x, "score", "day", "id"),
        plotTurnover = function() plotTurnover(x, "day", "id"),
        plotVolcano = function() plotVolcano(x, "effect", "p"))
    exported <- grep("^plot", getNamespaceExports("tempoPlot"),
        value = TRUE)
    expect_setequal(names(plots), exported)
    plots$`plotSwimmer of a MultiAssayExperiment` <- function()
        plotSwimmer(mae, "day", "id")
    for (name in names(plots)) {
        p <- suppressWarnings(suppressMessages(plots[[name]]()))
        if (inherits(p, "patchwork")) {
            p <- p[[1L]]
        }
        panel <- calc_element("panel.background", p$theme)
        expect_identical(panel$fill, "white", label = name)
    }
})
