library(SummarizedExperiment)
library(SingleCellExperiment)
library(ggplot2)

data("minimalgut", package = "miaTime")
x <- minimalgut
n_subjects <- length(unique(x$StudyIdentifier))
n_times <- length(unique(x$Time_hr_num))

test_that("plotTrend checks its arguments", {
    expect_error(
        plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
            group.by = "missing"),
        "'group.by'"
    )
    expect_error(
        plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
            facet.by = "missing"),
        "'facet.by'"
    )
    expect_error(
        plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
            layout = "invalid")
    )
    expect_error(
        plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
            smooth = "invalid")
    )
    expect_error(
        plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
            show.individuals = "yes"),
        "'show.individuals'"
    )
    expect_error(
        plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
            baseline = "yes"),
        "should be one of"
    )
    expect_error(
        plotTrend(x, "Acetate", "Time_hr_num"),
        "duplicated"
    )
    x_chr <- x
    x_chr$Time_hr_num <- as.character(x_chr$Time_hr_num)
    expect_error(
        plotTrend(x_chr, "Acetate", "Time_hr_num", "StudyIdentifier"),
        "factor"
    )
    expect_error(
        plotTrend(x, "missing", "Time_hr_num", "StudyIdentifier"),
        "not found"
    )
})

test_that("plotTrend draws a line per subject and a point per sample", {
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier")
    expect_s3_class(p, "ggplot")
    expect_length(p$layers, 2L)
    expect_length(unique(layer_data(p, 1L)$group), n_subjects)
    expect_identical(nrow(layer_data(p, 2L)), ncol(x))

    # ... goes to geom_line
    p_lw <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        linewidth = 2.5)
    expect_true(all(layer_data(p_lw, 1L)$linewidth == 2.5))
})

test_that("plotTrend supports layout = 'box'", {
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        layout = "box")
    expect_s3_class(p, "ggplot")
    expect_length(p$layers, 3L)
    expect_identical(length(unique(layer_data(p, 1L)$x)), n_times)
    expect_length(unique(layer_data(p, 2L)$group), n_subjects)
    expect_identical(nrow(layer_data(p, 3L)), ncol(x))

    # ... goes to geom_boxplot
    p_box <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        layout = "box", notch = TRUE)
    expect_true(all(layer_data(p_box, 1L)$notchupper >
        layer_data(p_box, 1L)$middle))
})

test_that("show.individuals = FALSE hides subject lines and points", {
    # In layout = 'line', smooth is left
    p_line <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        layout = "line", show.individuals = FALSE, smooth = "mean")
    expect_length(p_line$layers, 1L)
    expect_identical(nrow(layer_data(p_line, 1L)), n_times)

    # In layout = 'box', boxes are left
    p_box <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        layout = "box", show.individuals = FALSE)
    expect_length(p_box$layers, 1L)
    expect_identical(length(unique(layer_data(p_box, 1L)$x)), n_times)
})

test_that("smooth = 'mean' draws the mean per time point on top", {
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        smooth = "mean")
    expect_length(p$layers, 3L)
    ld_mean <- layer_data(p, 3L)
    expect_identical(nrow(ld_mean), n_times)

    # Check that calculated values match actual means
    expected_means <- as.vector(tapply(x$Acetate, x$Time_hr_num, mean))
    expect_equal(ld_mean$y, expected_means)
})

test_that("individuals fade under a summary, which is drawn thicker", {
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier")
    expect_true(all(is.na(layer_data(p, 1L)$alpha)))
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        smooth = "mean")
    expect_true(all(layer_data(p, 1L)$alpha == 0.3))
    expect_true(all(layer_data(p, 2L)$alpha == 0.3))
    expect_gt(layer_data(p, 3L)$linewidth[1L],
        layer_data(p, 1L)$linewidth[1L])
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        layout = "box")
    expect_true(all(layer_data(p, 2L)$alpha == 0.3))

    # Individual points replace the outlier points of the boxes.
    data("hitchip1006", package = "miaTime")
    h <- hitchip1006[, hitchip1006$subject %in%
        names(which(table(hitchip1006$subject) >= 3))]
    h$visit <- factor(ave(h$time, h$subject, FUN = rank))
    outliers <- function(show) {
        p <- plotTrend(h, "diversity", "visit", "subject", layout = "box",
            show.individuals = show)
        sum(lengths(layer_data(p, 1L)$outliers))
    }
    expect_identical(outliers(TRUE), 0L)
    expect_gt(outliers(FALSE), 0L)
})

test_that("smooth = 'loess' overlays a loess curve", {
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        smooth = "loess")
    expect_length(p$layers, 3L)
    ld_loess <- layer_data(p, 3L)
    expect_gt(nrow(ld_loess), 0L)
    expect_s3_class(p$layers[[3L]]$stat, "StatSmooth")
})

test_that("baseline expresses values relative to the first sample", {
    # Value at the earliest time of each subject line.
    first_y <- function(p) {
        ld <- layer_data(p, 1L)
        vapply(split(ld, ld$group), function(d) d$y[which.min(d$x)],
            numeric(1))
    }
    expected <- c(difference = 0, fold = 1, log2fold = 0)
    labels <- c(difference = "Change in Acetate",
        fold = "Fold change in Acetate",
        log2fold = "log2 fold change in Acetate")
    for (b in names(expected)) {
        p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
            baseline = b)
        expect_equal(unname(first_y(p)), rep(expected[[b]], n_subjects))
        expect_identical(get_labs(p)$y, labels[[b]])
    }

    # Last value of one bioreactor against its first, from the data.
    a <- x[, x$StudyIdentifier == "Bioreactor A"]
    a <- a[, order(a$Time_hr_num)]
    ratio <- a$Acetate[ncol(a)] / a$Acetate[1L]
    last_y <- function(b) {
        ld <- layer_data(plotTrend(a, "Acetate", "Time_hr_num",
            "StudyIdentifier", baseline = b), 1L)
        ld$y[which.max(ld$x)]
    }
    expect_equal(last_y("difference"), a$Acetate[ncol(a)] - a$Acetate[1L])
    expect_equal(last_y("fold"), ratio)
    expect_equal(last_y("log2fold"), log2(ratio))

    # Samples stored in reverse time order, starting after time 0.
    x_rev <- x[, rev(which(x$Time_hr_num >= 48))]
    p_rev <- plotTrend(x_rev, "Acetate", "Time_hr_num", "StudyIdentifier",
        baseline = "difference")
    expect_equal(unname(first_y(p_rev)), rep(0, n_subjects))

    # Ratios need positive values, at the first sample and later.
    for (i in c(which.min(x$Time_hr_num), which.max(x$Time_hr_num))) {
        x_zero <- x
        x_zero$Acetate[i] <- 0
        for (b in c("fold", "log2fold")) {
            expect_error(plotTrend(x_zero, "Acetate", "Time_hr_num",
                "StudyIdentifier", baseline = b),
                paste("positive values, but 1 of", ncol(x)))
        }
        expect_no_error(plotTrend(x_zero, "Acetate", "Time_hr_num",
            "StudyIdentifier", baseline = "difference"))
    }
})

test_that("group.by colours subjects and smooths", {
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        group.by = "StudyIdentifier", smooth = "mean")
    expect_identical(
        length(unique(layer_data(p, 1L)$colour)),
        n_subjects
    )
    expect_identical(
        length(unique(layer_data(p, 2L)$colour)),
        n_subjects
    )
    expect_identical(
        length(unique(layer_data(p, 3L)$colour)),
        n_subjects
    )
})

test_that("facet.by facets the plot", {
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        facet.by = "Pertubation")
    expect_s3_class(p$facet, "FacetWrap")
})

test_that("max.gap breaks trajectories", {
    # Gaps in minimalgut Time_hr_num: consecutive points are 4, 16, etc.
    p_gap <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        max.gap = 10)
    expect_gt(
        length(unique(layer_data(p_gap, 1L)$group)),
        n_subjects
    )
})

test_that("plotTrend resolves assay features and reducedDim", {
    taxon <- rownames(x)[[1L]]
    p_feat <- plotTrend(x, taxon, "Time_hr_num", "StudyIdentifier",
        assay.type = "counts")
    expect_identical(nrow(layer_data(p_feat, 2L)), ncol(x))

    x_sce <- as(x, "SingleCellExperiment")
    reducedDim(x_sce, "PCA") <- matrix(
        seq_len(ncol(x_sce) * 2),
        ncol = 2
    )
    colnames(reducedDim(x_sce, "PCA")) <- c("PC1", "PC2")
    p_pca <- plotTrend(x_sce, "PCA:1", "Time_hr_num", "StudyIdentifier")
    expect_identical(nrow(layer_data(p_pca, 2L)), ncol(x_sce))
})

test_that("plotTrend handles group = NULL", {
    # Subset to distinct times
    x_one <- x[, x$StudyIdentifier == "Bioreactor A"]
    p_none <- plotTrend(x_one, "Acetate", "Time_hr_num")
    expect_s3_class(p_none, "ggplot")
    expect_length(unique(layer_data(p_none, 1L)$group), 1L)

    # Without group, all samples form one series in either layout.
    p_box_none <- plotTrend(x_one, "Acetate", "Time_hr_num", layout = "box")
    expect_length(unique(layer_data(p_box_none, 2L)$group), 1L)
})

test_that("plotTrend handles Date and factor time types", {
    x_date <- x
    colData(x_date)$date <- as.Date("2020-01-01") +
        as.integer(x_date$Time_hr_num)
    p_date <- plotTrend(x_date, "Acetate", "date", "StudyIdentifier")
    expect_s3_class(layer_scales(p_date)$x, "ScaleContinuousDate")

    x_fac <- x
    t <- colData(x_fac)$Time_hr_num
    colData(x_fac)$visit <- factor(
        paste0("H", t),
        levels = paste0("H", sort(unique(t)))
    )
    p_fac <- plotTrend(x_fac, "Acetate", "visit", "StudyIdentifier")
    expect_identical(
        sort(unique(as.integer(layer_data(p_fac, 2L)$x))),
        sort(unique(as.integer(x_fac$visit)))
    )
})

test_that("plotTrend draws fitted values per sample", {
    cd <- as.data.frame(colData(x))
    model <- lm(Acetate ~ poly(Time_hr_num, 3) * StudyIdentifier, data = cd)
    x$fitted <- fitted(model)
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        group.by = "StudyIdentifier", fit = "fitted")
    ld <- layer_data(p, 3L)
    ord <- order(x$StudyIdentifier, x$Time_hr_num)
    expect_equal(ld$y, unname(x$fitted[ord]))
    expect_true(all(ld$linetype == "dashed"))
    expect_true(all(layer_data(p, 1L)$alpha == 0.3))

    expect_error(plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        fit = "StudyIdentifier"), "numeric")
    expect_error(plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        fit = "missing"), "'fit'")
    expect_error(plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        fit = "fitted", baseline = "difference"), "baseline")
})

test_that("plotTrend draws a table of model results with intervals", {
    cd <- as.data.frame(colData(x))
    model <- lm(Acetate ~ poly(Time_hr_num, 2) * StudyIdentifier, data = cd)
    grid <- expand.grid(Time_hr_num = c(0, 100, 200, 300, 400),
        StudyIdentifier = unique(x$StudyIdentifier))
    grid <- cbind(grid, predict(model, grid, interval = "confidence"))
    names(grid)[3:5] <- c("estimate", "lower", "upper")

    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        group.by = "StudyIdentifier", fit = grid)
    ribbon <- layer_data(p, 3L)
    line <- layer_data(p, 4L)
    expect_equal(sort(ribbon$ymin), sort(grid$lower))
    expect_equal(sort(ribbon$ymax), sort(grid$upper))
    expect_equal(sort(line$y), sort(grid$estimate))
    expect_length(unique(line$colour), n_subjects)

    # Without an interval or groups: one line and no ribbon.
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        fit = grid[grid$StudyIdentifier == "Bioreactor A",
            c("Time_hr_num", "estimate")])
    expect_length(p$layers, 3L)
    expect_length(unique(layer_data(p, 3L)$group), 1L)

    expect_error(plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        fit = grid[, c("StudyIdentifier", "estimate")]), "estimate")
})

test_that("plotTrend checks align.to", {
    data("minimalgut", package = "miaTime")
    m <- minimalgut
    m$event <- "a"
    expect_error(plotTrend(m, "Acetate", "Time_hr_num",
        "StudyIdentifier", align.to = "event"), "'align.to'")
    m$event <- seq_len(ncol(m))
    expect_error(plotTrend(m, "Acetate", "Time_hr_num",
        "StudyIdentifier", align.to = "event"), "constant")
    # A subject without the event is not dropped silently.
    m$event <- c(`Bioreactor A` = 100, `Bioreactor B` = NA,
        `Bioreactor C` = 0)[m$StudyIdentifier]
    expect_error(plotTrend(m, "Acetate", "Time_hr_num",
        "StudyIdentifier", align.to = "event"), "NA values")
})

test_that("plotTrend aligns time to an event per subject", {
    data("minimalgut", package = "miaTime")
    m <- minimalgut
    m$event <- c(`Bioreactor A` = 100, `Bioreactor B` = 152,
        `Bioreactor C` = 0)[m$StudyIdentifier]
    p <- plotTrend(m, "Acetate", "Time_hr_num", "StudyIdentifier",
        align.to = "event")
    a <- p$data$StudyIdentifier == "Bioreactor A"
    expect_equal(sort(p$data$Time_hr_num[a]),
        sort(m$Time_hr_num[m$StudyIdentifier == "Bioreactor A"] - 100))
    expect_identical(p$labels$x, "Time_hr_num since event")
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    expect_equal(layer_data(p, which(geoms == "GeomVline"))$xintercept, 0)
    m$date <- as.Date("2020-01-01") + round(m$Time_hr_num / 24)
    m$start <- as.Date("2020-01-05")
    p <- plotTrend(m[, !duplicated(paste(m$StudyIdentifier, m$date))],
        "Acetate", "date", "StudyIdentifier", align.to = "start")
    expect_true(min(p$data$date) == -4)
    # POSIXct times are aligned in hours.
    m$hour <- as.POSIXct("2020-01-01", tz = "UTC") + m$Time_hr_num * 3600
    m$at <- as.POSIXct("2020-01-01", tz = "UTC") + 100 * 3600
    p <- plotTrend(m, "Acetate", "hour", "StudyIdentifier", align.to = "at")
    expect_equal(sort(p$data$hour), sort(m$Time_hr_num - 100))
    expect_error(plotTrend(m, "Acetate", "hour", "StudyIdentifier",
        align.to = "start"), "type of 'time.col'")
})

test_that("plotTrend draws rolling statistics", {
    toy <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 6L)),
        colData = S4Vectors::DataFrame(t = 1:6, v = c(1, 2, 3, 10, 20, 30)))
    p <- plotTrend(toy, "v", "t", rolling = "mean", window = 3)
    expect_equal(p$data$.y, c(2, 5, 11, 20))
    p <- plotTrend(toy, "v", "t", rolling = "variance", window = 2)
    expect_equal(p$data$.y[1], 0.5)
    expect_identical(p$labels$y, "Rolling variance of v (2 samples)")
    expect_error(plotTrend(toy, "v", "t", window = 1), "'window'")
    # No subject reaches the window: an error, not an empty plot.
    expect_error(plotTrend(toy, "v", "t", rolling = "mean", window = 7),
        "'window'")
    # Fitted values are on the scale of y, not of the rolling statistic.
    toy$fitted <- toy$v
    expect_error(plotTrend(toy, "v", "t", rolling = "mean", window = 3,
        fit = "fitted"), "'rolling'")
})

test_that("rolling statistics leave out missing values", {
    y <- c(2, 4, 6, 8, NA)
    expect_equal(.rolling(y, "slope", 5L, 1:5)[5L], 2)
    expect_equal(.rolling(y, "mean", 5L, 1:5)[5L], 5)
    # Fewer than two values have no slope.
    expect_identical(.rolling(c(1, NA, NA), "slope", 2L, 1:3),
        rep(NA_real_, 3L))
    toy <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 6L)),
        colData = DataFrame(t = 1:6, v = c(1, 2, NA, NA, NA, 3)))
    p <- plotTrend(toy, "v", "t", rolling = "slope", window = 3)
    expect_equal(p$data$t, 3)
    expect_equal(p$data$.y, 1)
})

test_that("rolling autocorrelation warns about short windows", {
    toy <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 12L)),
        colData = DataFrame(t = 1:12, v = sin(1:12)))
    expect_warning(plotTrend(toy, "v", "t", rolling = "acf1", window = 9),
        "fewer than 10 samples")
    expect_no_warning(plotTrend(toy, "v", "t", rolling = "acf1",
        window = 10))
    expect_no_warning(plotTrend(toy, "v", "t", rolling = "variance",
        window = 5))
})

test_that("baseline counts the subjects that miss the first visit", {
    toy <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 5L)),
        colData = DataFrame(id = c("a", "a", "b", "b", "b"),
            visit = factor(c("V2", "V3", "V1", "V2", "V3"),
                levels = c("V0", "V1", "V2", "V3")),
            t = c(2, 3, 1, 2, 3), v = 1:5))
    # V0 has no samples, so V1 is the first visit.
    expect_message(plotTrend(toy, "v", "visit", "id",
        baseline = "difference"),
        "1 of 2 subjects have no sample at the first visit, 'V1'")
    expect_no_message(plotTrend(toy, "v", "visit", "id"))
    expect_no_message(plotTrend(toy, "v", "t", "id",
        baseline = "difference"))
    expect_no_message(plotTrend(toy[, 3:5], "v", "visit", "id",
        baseline = "difference"))
})

test_that("plotTrend wraps time into periods", {
    toy <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 6L)),
        colData = S4Vectors::DataFrame(t = c(0, 6, 12, 24, 30, 36),
            v = 1:6))
    p <- plotTrend(toy, "v", "t", period = 24)
    expect_equal(p$data$t, c(0, 6, 12, 0, 6, 12))
    expect_identical(nlevels(p$data$.line), 2L)
    # The axis spans the whole period, also where there are no samples.
    scale <- layer_scales(p)$x
    expect_equal(scale$get_limits(), c(0, 24))
    expect_equal(scale$get_breaks(), c(0, 6, 12, 18, 24))
    expect_identical(get_labs(p)$x, "t within a period of 24")
    # Boxes at the ends of the period are not cut.
    p_box <- plotTrend(toy, "v", "t", period = 24, layout = "box")
    expect_no_warning(box <- layer_data(p_box, 1L))
    expect_identical(nrow(box), 3L)
    expect_false(anyNA(box$xmin))
    # POSIXct times wrap in hours.
    toy$h <- as.POSIXct("2020-01-01", tz = "UTC") + toy$t * 3600
    expect_equal(plotTrend(toy, "v", "h", period = 24)$data$h,
        c(0, 6, 12, 0, 6, 12))
    expect_error(plotTrend(toy, "v", "t", period = -1), "'period'")
    toy$visit <- factor(1:6)
    expect_error(plotTrend(toy, "v", "visit", period = 24),
        "'period' needs numeric, Date or POSIXct times.", fixed = TRUE)
})

# Layers of p with the geom, as drawn.
drawn <- function(p, geom) {
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    lapply(unname(which(geoms == geom)), function(i) layer_data(p, i))
}
# Two cycles of 24 h.
cycles <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 6L)),
    colData = DataFrame(t = c(0, 6, 12, 24, 30, 36), v = 1:6))

test_that("events are drawn in cycle time with period", {
    events <- data.frame(start = c(8, 20), end = c(10, NA),
        label = c("lunch", "bed"))
    p <- plotTrend(cycles, "v", "t", period = 24, events = events)
    band <- drawn(p, "GeomRect")[[1L]]
    expect_equal(c(band$xmin, band$xmax), c(8, 10))
    expect_equal(drawn(p, "GeomVline")[[1L]]$xintercept, 20)
    text <- do.call(rbind, lapply(drawn(p, "GeomText"),
        function(d) d[c("x", "label", "hjust")]))
    expect_equal(text$x, c(8, 20))
    expect_identical(text$label, c("lunch", "bed"))
    # Sides follow the axis from 0 to 24, not the samples from 0 to 12.
    expect_equal(text$hjust, c(-0.05, 1.05))
    expect_equal(layer_scales(p)$x$get_limits(), c(0, 24))
    expect_equal(p$data$t, c(0, 6, 12, 0, 6, 12))
})

test_that("an event over the end of the cycle is two bands", {
    bands <- function(start, end, label = NULL, ...) {
        events <- data.frame(start = start, end = end)
        events$label <- label
        p <- plotTrend(cycles, "v", "t", period = 24, events = events, ...)
        expect_no_warning(rect <- drawn(p, "GeomRect")[[1L]])
        list(x = rect[order(rect$xmin), c("xmin", "xmax")],
            text = if (!is.null(label)) drawn(p, "GeomText")[[1L]])
    }
    night <- bands(22, 6, "night")
    expect_equal(night$x$xmin, c(0, 22))
    expect_equal(night$x$xmax, c(6, 24))
    # The label is once, on the longer part.
    text <- night$text[night$text$label != "", ]
    expect_identical(text$label, "night")
    expect_equal(text$x, 0)
    text <- bands(14, 2, factor("night"))$text
    expect_equal(text$x[text$label == "night"], 24)
    # Of two equal parts, the first has the label.
    text <- bands(18, 6, "night")$text
    expect_equal(text$x[text$label == "night"], 24)
    # Both ends of the cycle are the same time.
    expect_equal(unlist(bands(22, 0)$x, use.names = FALSE), c(22, 24))
    expect_equal(unlist(bands(24, 6)$x, use.names = FALSE), c(0, 6))
    # The whole cycle, and other events beside a night.
    expect_equal(unlist(bands(0, 24)$x, use.names = FALSE), c(0, 24))
    both <- bands(c(22, 12), c(6, 13), c("night", "lunch"))
    expect_equal(both$x$xmin, c(0, 12, 22))
    expect_equal(both$x$xmax, c(6, 13, 24))
    expect_setequal(both$text$label, c("night", "lunch", ""))
    # Without period, the end must still follow the start.
    expect_error(plotTrend(cycles, "v", "t",
        events = data.frame(start = 22, end = 6)), "'events$end'",
        fixed = TRUE)
})

test_that("a fit table is drawn in cycle time with period", {
    fit <- data.frame(t = c(0, 12, 24), estimate = c(1, 3, 1),
        lower = c(0, 2, 0), upper = c(2, 4, 2))
    p <- plotTrend(cycles, "v", "t", period = 24, fit = fit,
        events = data.frame(start = 22, end = 6))
    # The subject lines are first, the fit is last.
    line <- drawn(p, "GeomLine")[[2L]]
    expect_equal(line$x, c(0, 12, 24))
    expect_equal(line$y, c(1, 3, 1))
    ribbon <- drawn(p, "GeomRibbon")[[1L]]
    expect_equal(ribbon$ymax, c(2, 4, 2))
    band <- drawn(p, "GeomRect")[[1L]]
    band <- band[order(band$xmin), ]
    expect_equal(band$xmin, c(0, 22))
    expect_equal(band$xmax, c(6, 24))
})

test_that("Date and POSIXct cycles take events and fits as numbers", {
    # 1970-01-01 starts the first week; 2020-01-02 is a Thursday too.
    cycles$day <- as.Date("2020-01-02") + 0:5
    cycles$h <- as.POSIXct("2020-01-01", tz = "UTC") + cycles$t * 3600
    p <- plotTrend(cycles, "v", "day", period = 7,
        events = data.frame(start = 2, end = 4),
        fit = data.frame(day = c(0, 7), estimate = 1:2))
    expect_equal(p$data$day, 0:5)
    band <- drawn(p, "GeomRect")[[1L]]
    expect_equal(c(band$xmin, band$xmax), c(2, 4))
    expect_equal(drawn(p, "GeomLine")[[2L]]$x, c(0, 7))
    p <- plotTrend(cycles, "v", "h", period = 24,
        events = data.frame(start = 22, end = 6))
    expect_setequal(drawn(p, "GeomRect")[[1L]]$xmin, c(0, 22))
    expect_error(plotTrend(cycles, "v", "h", period = 24,
        events = data.frame(start = cycles$h[1L])),
        "'events$start' must hold numbers from 0 to 24", fixed = TRUE)
    expect_error(plotTrend(cycles, "v", "day", period = 7,
        fit = data.frame(day = cycles$day[1L], estimate = 1)),
        "'fit$day' must hold numbers from 0 to 7", fixed = TRUE)
})

test_that("times outside the cycle are errors with period", {
    draw <- function(...) plotTrend(cycles, "v", "t", period = 24, ...)
    expect_error(draw(events = data.frame(start = 30)),
        "'events$start' must hold numbers from 0 to 24", fixed = TRUE)
    expect_error(draw(events = data.frame(start = -1)), "events$start",
        fixed = TRUE)
    expect_error(draw(events = data.frame(start = 22, end = 30)),
        "'events$end' must hold numbers from 0 to 24", fixed = TRUE)
    expect_error(draw(fit = data.frame(t = 30, estimate = 1)),
        "'fit$t' must hold numbers from 0 to 24", fixed = TRUE)
    expect_error(draw(events = data.frame(start = c(1, NA))),
        "must not contain NA")
    expect_error(draw(events = data.frame(end = 1)), "column 'start'")
    expect_error(draw(events = 22), "'events' must be a data.frame")
})

test_that("plotTrend draws medians and quantile bands", {
    toy <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 8L)),
        colData = S4Vectors::DataFrame(
            id = rep(c("a", "b", "c", "d"), each = 2), t = rep(1:2, 4),
            v = c(1, 10, 2, 20, 3, 30, 100, 40)))
    expect_error(plotTrend(toy, "v", "t", "id", band = c(0.8, 0.2)),
        "'band'")
    p <- plotTrend(toy, "v", "t", "id", smooth = "median",
        band = c(0.25, 0.75))
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    ribbon <- layer_data(p, which(geoms == "GeomRibbon"))
    expect_equal(ribbon$ymin, c(quantile(c(1, 2, 3, 100), 0.25),
        quantile(c(10, 20, 30, 40), 0.25)), ignore_attr = TRUE)
    expect_equal(ribbon$ymax, c(quantile(c(1, 2, 3, 100), 0.75),
        quantile(c(10, 20, 30, 40), 0.75)), ignore_attr = TRUE)
    med <- layer_data(p, length(p$layers))
    expect_equal(med$y, c(2.5, 25))

    # Two values at time 2 are no spread: the band ends, the median not.
    p <- plotTrend(toy[, -c(2, 4)], "v", "t", "id", smooth = "median",
        band = c(0.25, 0.75)) |> suppressWarnings()
    ribbon <- layer_data(p, 3L)
    expect_identical(is.na(ribbon$ymin), c(FALSE, TRUE))
    expect_identical(is.na(ribbon$ymax), c(FALSE, TRUE))
    expect_equal(layer_data(p, 4L)$y, c(2.5, 35))
    # Drawing the end of the band gives no warning.
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    expect_no_warning(ggplotGrob(p))
})

test_that("plotTrend draws violins", {
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        layout = "violin")
    expect_identical(class(p$layers[[1L]]$geom)[1L], "GeomViolin")
    expect_true(all(layer_data(p, 2L)$alpha == 0.3))
})

test_that("boxes and violins are drawn per group.by group", {
    data("hitchip1006", package = "miaTime")
    h <- hitchip1006[, !is.na(hitchip1006$sex) & hitchip1006$subject %in%
        names(which(table(hitchip1006$subject) >= 3))]
    h$visit <- factor(ave(h$time, h$subject, FUN = rank))
    # Visits 1 to 4 have at least two samples of each sex, which violins
    # need.
    h <- h[, as.integer(h$visit) <= 4L]
    cells <- nrow(unique(colData(h)[, c("visit", "sex")]))
    for (layout in c("box", "violin")) {
        p <- plotTrend(h, "diversity", "visit", "subject", group.by = "sex",
            layout = layout)
        ld <- layer_data(p, 1L)
        expect_length(unique(ld$group), cells)
        expect_setequal(ld$fill, .okabe_ito[1:2])
        # Boxes of one visit sit side by side.
        expect_length(unique(ld$x), cells)
    }
})

test_that("subjects are drawn on the box of their own group", {
    # Group b has no sample at time 30.
    toy <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 10L)),
        colData = DataFrame(id = c(rep(c("s1", "s2"), each = 3),
                rep(c("s3", "s4"), each = 2)),
            t = c(10, 20, 30, 10, 20, 30, 10, 20, 10, 20),
            arm = factor(rep(c("b", "a"), c(6, 4)), levels = c("b", "a")),
            v = c(1, 3, 5, 2, 4, 6, 7, 9, 8, 10)))
    toy$visit <- factor(toy$t)
    toy$date <- as.Date("2020-01-01") + toy$t
    # Centres of the boxes of b, then a, in units of the axis.
    centre <- list(t = c(8.125, 18.125, 28.125, 11.875, 21.875),
        visit = c(0.8125, 1.8125, 2.8125, 1.1875, 2.1875),
        date = as.numeric(as.Date("2020-01-01")) +
            c(8.125, 18.125, 28.125, 11.875, 21.875))
    place <- function(ld, colour) {
        ld <- unique(data.frame(x = round(as.numeric(ld$x), 6),
            colour = ld[[colour]]))
        ld <- ld[order(match(ld$colour, .okabe_ito), ld$x), ]
        list(ld$x, ld$colour)
    }
    for (time in names(centre)) {
        p <- plotTrend(toy, "v", time, "id", group.by = "arm",
            layout = "box", smooth = "mean")
        expected <- list(centre[[time]], .okabe_ito[c(1, 1, 1, 2, 2)])
        expect_equal(place(layer_data(p, 1L), "fill"), expected)
        for (i in 2:4) {
            expect_equal(place(layer_data(p, i), "colour"), expected)
        }
        box <- layer_data(p, 1L)
        expect_equal(as.numeric(box$xmax - box$xmin),
            rep(if (time == "visit") 0.3375 else 3.375, 5L))
        expect_true(all(box$alpha == 0.4))
    }
    expect_identical(as.vector(layer_scales(plotTrend(toy, "v", "visit",
        "id", group.by = "arm", layout = "box"))$x$get_limits()),
        c("10", "20", "30"))
    # Violins are a little wider.
    p <- plotTrend(toy, "v", "visit", "id", group.by = "arm",
        layout = "violin")
    expected <- list(c(0.775, 1.775, 2.775, 1.225, 2.225),
        .okabe_ito[c(1, 1, 1, 2, 2)])
    expect_equal(place(layer_data(p, 1L), "fill"), expected)
    for (i in 2:3) {
        expect_equal(place(layer_data(p, i), "colour"), expected)
    }
    # width sets the space of all boxes at one time.
    box <- layer_data(plotTrend(toy, "v", "visit", "id", group.by = "arm",
        layout = "box", width = 0.4), 1L)
    expect_equal(sort(unique(round(as.numeric(box$x) %% 1, 6))),
        c(0.1, 0.9))
    # A fit table follows its group.
    fit <- data.frame(visit = c("10", "20", "10", "20"),
        arm = factor(rep(c("a", "b"), each = 2), levels = c("b", "a")),
        estimate = 1:4)
    p <- plotTrend(toy, "v", "visit", "id", group.by = "arm",
        layout = "box", fit = fit)
    expect_equal(place(layer_data(p, 4L), "colour"),
        list(c(0.8125, 1.8125, 1.1875, 2.1875), .okabe_ito[c(1, 1, 2, 2)]))
})

test_that("visits next to each other can be renamed", {
    toy <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 8L)),
        colData = DataFrame(id = rep(c("a", "b", "c", "d"), each = 2),
            visit = factor(rep(c("V1", "V2"), 4), c("V0", "V1", "V2")),
            v = 1:8, arm = rep(c("x", "y"), each = 4)))
    p <- plotTrend(toy, "v", "visit", "id", group.by = "arm",
        layout = "box")
    p <- suppressMessages(p + scale_x_discrete(labels = tolower))
    # The first visit has no samples, but keeps its place.
    expect_equal(sort(as.numeric(layer_data(p, 1L)$x)),
        c(1.8125, 2.1875, 2.8125, 3.1875))
    expect_identical(as.vector(layer_scales(p)$x$get_limits()),
        c("V0", "V1", "V2"))
    expect_identical(as.character(get_guide_data(p, "x")$.label),
        c("v0", "v1", "v2"))
})

test_that("a single box per time stays at the centre", {
    centres <- function(...) {
        p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
            layout = "box", ...)
        lapply(1:3, function(i)
            sort(unique(round(as.numeric(layer_data(p, i)$x), 6))))
    }
    times <- sort(unique(as.numeric(x$Time_hr_num)))
    expect_equal(centres(), rep(list(times), 3L))
    # One group in each panel, or at each time.
    x$phase <- ifelse(x$Time_hr_num < 152, "before", "after")
    expect_equal(centres(group.by = "phase"), rep(list(times), 3L))
    expect_equal(centres(group.by = "StudyIdentifier",
        facet.by = "StudyIdentifier"), rep(list(times), 3L))
})

test_that("samples without a group have their own boxes", {
    toy <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 8L)),
        colData = DataFrame(id = rep(c("a", "b", "c", "d"), each = 2),
            visit = factor(rep(1:2, 4)), v = 1:8,
            arm = rep(c("x", NA), each = 4)))
    box <- layer_data(plotTrend(toy, "v", "visit", "id", group.by = "arm",
        layout = "box"), 1L)
    expect_equal(sort(as.numeric(box$x)), c(0.8125, 1.1875, 1.8125, 2.1875))
    expect_equal(sort(box$middle), c(2, 3, 6, 7))
})

test_that("many subject lines fade", {
    data("hitchip1006", package = "miaTime")
    h <- hitchip1006[, hitchip1006$subject %in%
        names(which(table(hitchip1006$subject) >= 3))]
    p <- plotTrend(h, "diversity", "time", "subject")
    expect_equal(unique(layer_data(p, 1L)$alpha),
        30 / length(unique(h$subject)))
})

test_that("summaries over single samples per time warn", {
    data("hitchip1006", package = "miaTime")
    h <- hitchip1006[, hitchip1006$subject %in%
        names(which(table(hitchip1006$subject) >= 3))]
    h$age.time <- h$age + h$time
    expect_warning(plotTrend(h, "diversity", "age.time", "subject",
        smooth = "mean"), "single sample")
    expect_no_warning(plotTrend(x, "Acetate", "Time_hr_num",
        "StudyIdentifier", smooth = "mean"))
})

test_that("plotTrend keeps all colData columns for further layers", {
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier")
    expect_true(all(names(colData(x)) %in% names(p$data)))
    expect_s3_class(p + facet_wrap(~ Pertubation), "ggplot")
})

test_that("plotTrend draws the rolling slope", {
    toy <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 6L)),
        colData = S4Vectors::DataFrame(t = c(0, 1, 3, 4, 6, 7),
            v = c(0, 2, 6, 8, 6, 4)))
    p <- plotTrend(toy, "v", "t", rolling = "slope", window = 3)
    # Slope 2 while v = 2t, then falling.
    expect_equal(p$data$.y[1:2], c(2, 2))
    expect_lt(p$data$.y[4], 0)
    expect_match(p$labels$y, "Rolling slope")
})

test_that("plotTrend marks events and intervals", {
    events <- data.frame(start = c(0, 152), end = c(24, NA),
        label = c("batch", "added"))
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        group.by = "StudyIdentifier", events = events)
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    expect_identical(unname(geoms[1:2]), c("GeomRect", "GeomText"))
    band <- layer_data(p, 1L)
    expect_equal(c(band$xmin, band$xmax), c(0, 24))
    expect_identical(layer_data(p, 2L)$label, "batch")
    expect_equal(layer_data(p, which(geoms == "GeomVline"))$xintercept,
        152)
    # Both kinds are named in the panel, without a legend.
    text <- layer_data(p, max(which(geoms == "GeomText")))
    expect_identical(text$label, "added")
    expect_equal(text$x, 152)
    expect_null(p$labels$linetype)
    # The labels have room above the data.
    top <- function(p) {
        range <- ggplot_build(p)$layout$panel_params[[1L]]$y.range
        (range[2L] - max(x$Acetate)) / diff(range(x$Acetate))
    }
    expect_equal(top(p), 0.15)
    expect_equal(top(plotTrend(x, "Acetate", "Time_hr_num",
        "StudyIdentifier", events = events[c("start", "end")])), 0.05)
    # They follow the text size of the theme.
    old <- theme_set(theme_bw(7))
    on.exit(theme_set(old))
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        events = events)
    expect_equal(layer_data(p, 2L)$size, 7 * 0.8 / .pt)
    theme_set(old)
    # A label in the right half ends at its band, inside the plot.
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        events = data.frame(start = c(0, 432), end = c(24, 436),
            label = c("batch", "dilution")))
    expect_equal(layer_data(p, 2L)$x, c(0, 436))
    expect_equal(layer_data(p, 2L)$hjust, c(-0.05, 1.05))
    # Labelled bands alone name no linetype legend.
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        events = events[1L, ])
    expect_null(p$labels$linetype)
    expect_no_message(ggplot_build(p))
    expect_error(plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        events = data.frame(start = "a")), "type of 'time.col'")
    # Events of single subjects belong to align.to.
    expect_error(plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        events = data.frame(StudyIdentifier = "Bioreactor A", start = 152)),
        "'align.to'")
    # Visits are drawn at their level codes.
    x$visit <- factor(ave(x$Time_hr_num, x$StudyIdentifier, FUN = rank))
    p <- plotTrend(x, "Acetate", "visit", "StudyIdentifier",
        events = data.frame(start = "2", end = "4", label = "a"))
    expect_equal(c(layer_data(p, 1L)$xmin, layer_data(p, 1L)$xmax), c(2, 4))
    expect_equal(as.numeric(layer_data(p, 2L)$x), 2)
})

test_that("lines break at skipped visits unless max.gap joins them", {
    # Subject a skips visit 3, b does not.
    toy <- SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 5L)),
        colData = DataFrame(id = c("a", "a", "a", "b", "b"),
            v = factor(c(1, 2, 4, 1, 2), levels = 1:4), y = 1:5))
    p <- plotTrend(toy, "y", "v", "id")
    line <- split(layer_data(p, 1L)$x, layer_data(p, 1L)$group)
    expect_setequal(lapply(line, as.numeric), list(c(1, 2), 4, c(1, 2)))
    p <- plotTrend(toy, "y", "v", "id", max.gap = 2)
    expect_length(unique(layer_data(p, 1L)$group), 2L)
    # Numeric times are not broken without max.gap.
    toy$t <- c(1, 2, 4, 1, 2)
    expect_length(unique(layer_data(plotTrend(toy, "y", "t", "id"),
        1L)$group), 2L)
})

test_that("assay.type defaults to counts and is checked", {
    toy <- SummarizedExperiment(
        assays = list(clr = matrix(c(-1, 0, 1), 1L), counts = matrix(1:3, 1L)),
        colData = DataFrame(t = 1:3))
    rownames(toy) <- "f"
    expect_equal(layer_data(plotTrend(toy, "f", "t"), 2L)$y, c(1, 2, 3))
    expect_equal(layer_data(plotTrend(toy, "f", "t", assay.type = "clr"),
        2L)$y, c(-1, 0, 1))
    expect_error(plotTrend(toy, "f", "t", assay.type = "relabundance"),
        "'assay.type' must be one of assayNames")
    # A colData y needs no assay.
    toy$v <- 3:1
    expect_no_error(plotTrend(toy, "v", "t", assay.type = "relabundance"))
})

test_that("plotTrend colours groups with the package palette and theme", {
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        group.by = "StudyIdentifier", smooth = "mean")
    for (i in 1:3) {
        expect_setequal(layer_data(p, i)$colour, .okabe_ito[1:3])
    }
    expect_identical(p$theme$legend.position, "bottom")
    expect_identical(calc_element("panel.background", p$theme)$fill,
        "white")
    # A numeric group.by is coloured on the sequential scale.
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        group.by = "Time_hr_num")
    expect_s3_class(p$scales$get_scales("colour"), "ScaleContinuous")
    # Fit tables share the colours of their group.
    grid <- data.frame(Time_hr_num = c(0, 400, 0, 400),
        StudyIdentifier = rep(c("Bioreactor A", "Bioreactor B"), each = 2),
        estimate = 1:4, lower = 0:3, upper = 2:5)
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        group.by = "StudyIdentifier", fit = grid)
    expect_setequal(layer_data(p, 3L)$fill, .okabe_ito[1:2])
})

test_that("detection splits y into prevalence and values when present", {
    # Subject a is absent at times 1 and 3, b at time 3.
    toy <- SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 8L)),
        colData = DataFrame(id = rep(c("a", "b"), each = 4), t = rep(1:4, 2),
            v = c(0, 5, 0, 7, 3, 4, 0, 6)))
    p <- plotTrend(toy, "v", "t", "id", detection = 0, smooth = "mean")
    expect_s3_class(p$facet, "FacetGrid")
    expect_identical(levels(p$data$.part), c("Prevalence", "When present"))
    by_panel <- function(i) split(layer_data(p, i), layer_data(p, i)$PANEL)
    # Prevalence per time; the mean of the values when present.
    mean_line <- by_panel(3L)
    expect_equal(mean_line[[1L]]$y, c(0.5, 1, 0, 1))
    expect_equal(mean_line[[2L]]$x, c(1, 2, 4))
    expect_equal(mean_line[[2L]]$y, c(3, 4.5, 6.5))
    # One presence line per subject; the lines of values break at absences:
    # a at 2 and at 4, b at 1-2 and at 4.
    lines <- by_panel(1L)
    expect_length(unique(lines[[1L]]$group), 2L)
    expect_length(unique(lines[[2L]]$group), 4L)
    # Presence is a value above detection.
    p <- plotTrend(toy, "v", "t", "id", detection = 4, smooth = "mean")
    expect_equal(by_panel(3L)[[1L]]$y, c(0, 0.5, 0, 1))
    # facet.by adds columns of panels.
    p <- plotTrend(toy, "v", "t", "id", detection = 0, facet.by = "id")
    expect_identical(nrow(p$facet$compute_layout(list(p$data),
        p$facet$params)), 4L)
    expect_error(plotTrend(toy, "v", "t", "id", detection = "a"),
        "'detection'")
    toy$clr <- toy$v - 3
    expect_error(plotTrend(toy, "clr", "t", "id", detection = 0),
        "non-negative")
    for (args in list(list(layout = "box"), list(baseline = "difference"),
            list(rolling = "mean", window = 2), list(fit = "v"))) {
        expect_error(do.call(plotTrend, c(list(toy, "v", "t", "id",
            detection = 0), args)), "'detection'")
    }
})

test_that("summaries and fits stop at an aligned event", {
    m <- x
    m$added <- 152
    side_groups <- function(ld) {
        lapply(split(ld$x, ld$group), function(t) unique(t >= 0))
    }
    geom_of <- function(p, geom) {
        geoms <- vapply(p$layers, function(l) class(l$geom)[1L], "")
        layer_data(p, max(which(geoms == geom)))
    }
    # One mean line before the event and one from time 0 on.
    p <- plotTrend(m, "Acetate", "Time_hr_num", "StudyIdentifier",
        align.to = "added", smooth = "mean")
    expect_setequal(side_groups(layer_data(p, 3L)), list(FALSE, TRUE))
    p <- plotTrend(m, "Acetate", "Time_hr_num", "StudyIdentifier",
        align.to = "added", smooth = "loess", group.by = "StudyIdentifier")
    expect_length(side_groups(layer_data(p, 3L)), 2L * n_subjects)
    expect_true(all(lengths(side_groups(layer_data(p, 3L))) == 1L))
    # Fitted values per sample and fit tables split too.
    m$fitted <- m$Acetate
    p <- plotTrend(m, "Acetate", "Time_hr_num", "StudyIdentifier",
        align.to = "added", fit = "fitted")
    expect_length(side_groups(layer_data(p, 3L)), 2L * n_subjects)
    fit <- data.frame(Time_hr_num = c(-100, -1, 0, 100), estimate = 1:4)
    p <- plotTrend(m, "Acetate", "Time_hr_num", "StudyIdentifier",
        align.to = "added", fit = fit)
    expect_setequal(side_groups(geom_of(p, "GeomLine")),
        list(FALSE, TRUE))
    # Without align.to, the curves continue.
    p <- plotTrend(m, "Acetate", "Time_hr_num", "StudyIdentifier",
        smooth = "mean")
    expect_length(unique(layer_data(p, 3L)$group), 1L)
})

test_that("events of single subjects are drawn in their panels", {
    events <- data.frame(StudyIdentifier = c("Bioreactor A", "Bioreactor C"),
        start = c(100, 200))
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        facet.by = "StudyIdentifier", events = events)
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
    vline <- layer_data(p, which(geoms == "GeomVline"))
    # Panels follow the sorted subjects: A is 1, C is 3.
    expect_equal(vline$xintercept[order(vline$PANEL)], c(100, 200))
    expect_equal(as.integer(sort(vline$PANEL)), c(1L, 3L))
})

test_that("a column named like .part does not split the panels", {
    # df$.part would partially match a column .partition.
    x$.partition <- x$StudyIdentifier
    p <- plotTrend(x, "Acetate", "Time_hr_num", "StudyIdentifier",
        group.by = ".partition")
    expect_s3_class(p$facet, "FacetNull")
    expect_no_error(ggplot_build(p))
})

# Two people per sequence, at weeks 0 to 3. The levels are not in
# alphabetical order.
crossover <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 16L)),
    colData = DataFrame(id = rep(c("a", "b", "c", "d"), each = 4L),
        week = rep(0:3, 4L), y = 1:16,
        sequence = factor(rep(c("BA", "AB"), each = 8L), c("BA", "AB"))))
treatments <- data.frame(sequence = c("AB", "AB", "BA", "BA"),
    start = c(0, 2, 0.5, 2.5), end = c(1, 3, 1.5, 3),
    label = c("A", "B", "B", "A"))

test_that("events with the facet.by column are drawn in their panels", {
    p <- plotTrend(crossover, "y", "week", "id", facet.by = "sequence",
        smooth = "mean", events = treatments)
    # Events as text keep the panels in level order.
    layout <- ggplot_build(p)$layout$layout
    expect_identical(as.character(layout$sequence), c("BA", "AB"))
    band <- drawn(p, "GeomRect")[[1L]]
    band <- band[order(band$PANEL, band$xmin), ]
    expect_equal(as.integer(band$PANEL), c(1L, 1L, 2L, 2L))
    expect_equal(band$xmin, c(0.5, 2.5, 0, 2))
    expect_equal(band$xmax, c(1.5, 3, 1, 3))
    text <- drawn(p, "GeomText")[[1L]]
    text <- text[order(text$PANEL, text$x), ]
    expect_identical(text$label, c("B", "A", "A", "B"))
    # The mean of the two people of each sequence: a and b have 1:4 and
    # 5:8, c and d have 9:12 and 13:16.
    line <- drawn(p, "GeomLine")[[2L]]
    expect_equal(line$y[order(line$PANEL, line$x)], c(3:6, 11:14))
    # Without the column, events are in every panel.
    p <- plotTrend(crossover, "y", "week", "id", facet.by = "sequence",
        events = treatments[1L, c("start", "end")])
    expect_equal(as.integer(drawn(p, "GeomRect")[[1L]]$PANEL), 1:2)
})

test_that("events of unknown panels are removed with a message", {
    events <- rbind(treatments, list("CC", 0, 1, "C"))
    expect_message(p <- plotTrend(crossover, "y", "week", "id",
        facet.by = "sequence", events = events),
        "Removed 1 rows of 'events' whose 'sequence' is not in 'x'.",
        fixed = TRUE)
    expect_identical(nrow(ggplot_build(p)$layout$layout), 2L)
    expect_identical(nrow(drawn(p, "GeomRect")[[1L]]), 4L)
    # Unknown subjects are kept, in a panel without data.
    expect_no_message(p <- plotTrend(crossover, "y", "week", "id",
        facet.by = "id", events = data.frame(id = c("a", "z"), start = 1)))
    expect_identical(as.character(ggplot_build(p)$layout$layout$id),
        c("a", "b", "c", "d", "z"))
})

test_that("events per panel work with period and detection", {
    nights <- data.frame(sequence = c("AB", "BA"), start = c(3, 1),
        end = c(1, 2))
    p <- plotTrend(crossover, "y", "week", "id", facet.by = "sequence",
        period = 4, events = nights)
    band <- drawn(p, "GeomRect")[[1L]]
    band <- band[order(band$PANEL, band$xmin), ]
    expect_equal(as.integer(band$PANEL), c(1L, 2L, 2L))
    expect_equal(band$xmin, c(1, 0, 3))
    expect_equal(band$xmax, c(2, 1, 4))
    # Rows of panels are the two parts, columns the sequences.
    p <- plotTrend(crossover, "y", "week", "id", facet.by = "sequence",
        detection = 4, events = treatments[1L, ])
    layout <- ggplot_build(p)$layout$layout
    band <- drawn(p, "GeomRect")[[1L]]
    expect_setequal(as.integer(band$PANEL),
        as.integer(layout$PANEL[layout$sequence == "AB"]))
    expect_identical(nrow(band), 2L)
})

# Subjects with a value at V1, V2, V3: a, b, c in arm A give 3, 2, 1 (the
# value of c at V3 is missing), d and e in arm B give 1, 2, 2. Nobody has V4.
leaving <- SummarizedExperiment(colData = DataFrame(
    id = rep(c("a", "b", "c", "d", "e"), c(3, 2, 2, 3, 2)),
    week = c(0, 2, 4, 0, 2, 0, 4, 0, 2, 4, 2, 4),
    y = c(1:6, NA, 8:12),
    arm = rep(c("A", "B"), c(7, 5))))
leaving$visit <- factor(paste0("V", leaving$week / 2 + 1), paste0("V", 1:4))
counted <- c(3, 2, 1, 0, 1, 2, 2, 0)
# Layer data of the numbers below the panel.
numbers <- function(p) {
    i <- which(vapply(p$layers, function(l)
        is.data.frame(l$data) && ".n" %in% names(l$data), logical(1L)))
    layer_data(p, i)
}
n_of <- function(p) {
    expect_no_warning(d <- numbers(p))
    as.numeric(d$label)
}
# Range, breaks and labels of the y axis of a panel.
y_axis <- function(p, panel) {
    y <- ggplot_build(p)$layout$panel_params[[panel]]$y
    list(y$continuous_range, as.numeric(y$get_breaks()),
        as.character(y$get_labels()))
}

test_that("n.table counts the subjects with a value at each visit", {
    trend <- function(...) plotTrend(leaving, "y", "visit", "id",
        group.by = "arm", ...)
    p <- trend(n.table = TRUE)
    d <- numbers(p)
    expect_equal(as.numeric(d$label), counted)
    expect_equal(as.numeric(d$x), rep(1:4, 2))
    expect_identical(unique(d$colour), .okabe_ito[1:2])
    expect_identical(as.integer(unique(d$PANEL)), 2L)
    # The first group is above the second, as on the axis.
    expect_true(all(d$y[1:4] > d$y[5:8]))
    expect_equal(y_axis(p, 2L)[[2L]], unique(d$y))
    expect_identical(y_axis(p, 2L)[[3L]], c("A", "B"))
    # The values and their axis are those of the plot without numbers.
    plain <- trend()
    expect_equal(y_axis(p, 1L), y_axis(plain, 1L))
    expect_equal(layer_data(p, 2L)$y, layer_data(plain, 2L)$y)
    expect_s3_class(plain$facet, "FacetNull")
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    # The missing value is removed with a warning, as without numbers.
    expect_s3_class(suppressWarnings(ggplotGrob(p)), "gtable")
    # Boxes side by side have the numbers at their visit.
    p <- plotTrend(leaving, "y", "visit", "id", group.by = "arm",
        layout = "box", n.table = TRUE)
    d <- suppressWarnings(numbers(p))
    expect_equal(as.numeric(d$label), counted)
    expect_equal(as.numeric(d$x), rep(1:4, 2))
})

test_that("n.table keeps the axis of values far from zero", {
    for (shift in c(-1000, 0.001, 1e6)) {
        leaving$z <- leaving$y / 7 + shift
        expect_no_warning(p <- plotTrend(leaving, "z", "visit", "id",
            n.table = TRUE))
        plain <- plotTrend(leaving, "z", "visit", "id")
        expect_equal(y_axis(p, 1L), y_axis(plain, 1L))
        expect_equal(n_of(p), counted[1:4] + counted[5:8])
        expect_identical(y_axis(p, 2L)[[3L]], "subjects")
    }
    # All values the same.
    leaving$z <- 5
    p <- plotTrend(leaving, "z", "visit", "id", n.table = TRUE)
    expect_equal(n_of(p), c(4, 4, 4, 0))
    expect_equal(unique(layer_data(p, 2L)$y), 5)
})

test_that("n.table has a column for each shared time", {
    p <- plotTrend(leaving, "y", "week", "id", group.by = "arm",
        n.table = TRUE)
    expect_equal(n_of(p), counted[-c(4, 8)])
    expect_equal(numbers(p)$x, rep(c(0, 2, 4), 2))
    expect_equal(as.numeric(layer_scales(p)$x$get_breaks()), c(0, 2, 4))
    # Relative to an event at week 2 in arm A and week 0 in arm B.
    leaving$op <- ifelse(leaving$arm == "A", 2, 0)
    p <- plotTrend(leaving, "y", "week", "id", group.by = "arm",
        align.to = "op", n.table = TRUE)
    expect_equal(numbers(p)$x, rep(c(-2, 0, 2, 4), 2))
    expect_equal(n_of(p), c(3, 2, 1, 0, 0, 1, 2, 2))
    leaving$date <- as.Date("2024-01-01") + 7 * leaving$week
    expect_no_warning(p <- plotTrend(leaving, "y", "date", "id",
        group.by = "arm", n.table = TRUE))
    expect_equal(n_of(p), counted[-c(4, 8)])
    expect_equal(as.numeric(numbers(p)$x[1:3]),
        as.numeric(as.Date("2024-01-01") + c(0, 14, 28)))
})

test_that("n.table counts per interval when samples have their own times", {
    own <- SummarizedExperiment(colData = DataFrame(
        id = rep(c("a", "b", "c"), c(4, 3, 2)),
        t = c(0.5, 0.7, 1.2, 3.1, 0.1, 2, 3.9, 1.9, 2.2),
        y = c(1:8, NA)))
    p <- plotTrend(own, "y", "t", "id", n.table = TRUE)
    # a has two samples before 1; b is sampled at 2, in the interval from 2
    # to 3; the value of c at 2.2 is missing.
    expect_equal(n_of(p), c(2, 2, 1, 2))
    expect_equal(numbers(p)$x, 1:4 - 0.5)
    lines <- drawn(p, "GeomSegment")[[1L]]
    expect_equal(lines$x, 0:4)
    # They end between the numbers and the heading.
    expect_equal(unique(lines$y), numbers(p)$y[1L] + 0.5)
    expect_identical(as.integer(unique(lines$PANEL)), 2L)
    expect_equal(as.numeric(layer_scales(p)$x$get_breaks()), 0:4)
    expect_identical(drawn(p, "GeomText")[[2L]]$label, "subjects per interval")
    # Dates and times of day: the same count between the lines drawn.
    start <- list(as.Date("2024-01-01"),
        as.POSIXct("2024-01-01", tz = "UTC"))
    for (from in start) {
        step <- if (inherits(from, "Date")) 100 else 36000
        own$when <- from + step * own$t
        expect_no_warning(p <- plotTrend(own, "y", "when", "id",
            n.table = TRUE))
        at <- drawn(p, "GeomSegment")[[1L]]$x
        i <- findInterval(as.numeric(own$when), as.numeric(at),
            rightmost.closed = TRUE)
        n <- vapply(seq_len(length(at) - 1L), function(k)
            length(unique(own$id[i == k & !is.na(own$y)])), integer(1L))
        expect_equal(n_of(p), n)
        expect_true(all(n_of(p) <= 3))
    }
    # Quarters of a cycle: weeks 0 to 3 are at 0 and 1 of a period of 2.
    expect_no_message(p <- plotTrend(crossover, "y", "week", "id",
        period = 2, n.table = TRUE))
    expect_equal(n_of(p), c(4, 0, 4, 0))
})

test_that("n.table works with one subject and with one time", {
    # a is sampled at 0, 2 and 4: the last interval includes its end.
    p <- plotTrend(leaving[, leaving$id == "a"], "y", "week", "id",
        n.table = TRUE)
    expect_equal(n_of(p), c(1, 0, 1, 1))
    expect_equal(numbers(p)$x, 1:4 - 0.5)
    expect_equal(drawn(p, "GeomSegment")[[1L]]$x, 0:4)
    # At week 0, a, b and c of arm A and d of arm B.
    expect_warning(p <- plotTrend(leaving[, leaving$week == 0], "y", "week",
        "id", group.by = "arm", n.table = TRUE), "single sample")
    expect_equal(n_of(p), c(3, 1))
    expect_equal(numbers(p)$x, c(0, 0))
    expect_length(drawn(p, "GeomSegment"), 0L)
    expect_equal(as.numeric(layer_scales(p)$x$get_breaks()), 0)
})

test_that("n.table counts in each facet and works with events and fits", {
    crossover$y[1L] <- NA
    model <- data.frame(week = 0:3, estimate = 5, lower = -30, upper = 40)
    expect_no_warning(p <- plotTrend(crossover, "y", "week", "id",
        facet.by = "sequence", fit = model, events = treatments,
        n.table = TRUE))
    expect_no_warning(d <- numbers(p))
    layout <- ggplot_build(p)$layout$layout
    expect_identical(nrow(layout), 4L)
    d$sequence <- layout$sequence[match(d$PANEL, layout$PANEL)]
    # Subject a, of the sequence BA, has no value at week 0.
    expect_equal(as.numeric(d$label[d$sequence == "BA"]), c(1, 2, 2, 2))
    expect_equal(as.numeric(d$label[d$sequence == "AB"]), c(2, 2, 2, 2))
    # The fit is drawn in the panels of the values only.
    ribbon <- drawn(p, "GeomRibbon")[[1L]]
    top <- layout$PANEL[layout$.part == "values"]
    expect_setequal(as.integer(ribbon$PANEL), as.integer(top))
    expect_equal(unique(ribbon$ymin), -30)
})

test_that("n.table counts samples without a group and changing groups", {
    leaving$arm[leaving$id == "e"] <- NA
    p <- plotTrend(leaving, "y", "visit", "id", group.by = "arm",
        n.table = TRUE)
    expect_equal(n_of(p), c(3, 2, 1, 0, 1, 1, 1, 0, 0, 1, 1, 0))
    expect_identical(y_axis(p, 2L)[[3L]], c("A", "B", "NA"))
    expect_identical(unique(numbers(p)$colour),
        c(.okabe_ito[1:2], .na_colour))
    leaving$arm <- ifelse(leaving$week == 0, "before", "after")
    p <- plotTrend(leaving, "y", "visit", "id", group.by = "arm",
        n.table = TRUE)
    expect_equal(n_of(p), c(0, 4, 3, 0, 4, 0, 0, 0))
})

test_that("n.table says what it cannot count", {
    trend <- function(...) plotTrend(leaving, "y", "visit", ...)
    expect_error(trend("id", n.table = NA), "'n.table' must be TRUE")
    one <- leaving[, leaving$id == "a"]
    expect_error(plotTrend(one, "y", "visit", n.table = TRUE),
        "'n.table' needs 'group'")
    expect_error(trend("id", n.table = TRUE, detection = 0),
        "cannot be combined with 'detection'")
    expect_error(trend("id", n.table = TRUE, group.by = "week"),
        "'week' has numbers")
    leaving$y <- NA_real_
    expect_error(trend("id", n.table = TRUE), "nothing to count")
})
