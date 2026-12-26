library(SummarizedExperiment)
library(ggplot2)

# Peak times in a day of 24 h. With four sectors, centred on 0, 6, 12 and
# 18, they hold 3, 2, 1 and 0 features: 23.5 and 24 belong to the one at 0.
toy <- data.frame(taxon = letters[1:6], peak = c(0, 23.5, 24, 6, 6, 12),
    p = c(0.01, 0.01, 0.2, 0.01, 0.01, 0.01), size = c(1, 0, 3, 2, 4, 5),
    phylum = c("A", "A", "B", "A", "B", "B"))

# All features, without the warning that they are not tested.
plot_all <- function(x = toy, ..., period = 24) {
    suppressWarnings(plotPhase(x, "peak", period, ...))
}
# Layer data of the features: the layer without data of its own.
features <- function(p) {
    own <- vapply(p$layers, function(l) is.data.frame(l$data), logical(1L))
    layer_data(p, which(!own))
}
# Layer data of the i-th layer of a geom with data of its own.
extra <- function(p, geom, i = 1L) {
    is <- vapply(p$layers, function(l) inherits(l$geom, geom) &&
        is.data.frame(l$data), logical(1L))
    layer_data(p, which(is)[i])
}
draw <- function(p) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    ggplotGrob(p)
}

test_that("plotPhase counts the features in sectors around their times", {
    p <- plot_all(bins = 4)
    d <- features(p)
    expect_equal(d$xmin, c(-3, 3, 9))
    expect_equal(d$xmax, c(3, 9, 15))
    expect_equal(p$data$.n, c(3, 2, 1))
    expect_equal(d$ymin, c(0, 0, 0))
    expect_equal(d$ymax, sqrt(c(3, 2, 1)))
    expect_identical(unique(d$fill), .okabe_ito[[1L]])
    expect_match(p$labels$caption, "^6 features not tested")
    expect_no_warning(expect_s3_class(draw(p), "gtable"))
})

test_that("plotPhase draws only features below the threshold", {
    p <- plotPhase(toy, "peak", 24, "p", bins = 4)
    expect_equal(p$data$.n, c(2, 2, 1))
    expect_equal(features(p)$ymax, sqrt(c(2, 2, 1)))
    expect_identical(p$labels$caption,
        "5 of 6 tested features with p < 0.05")
    # A p-value equal to the threshold is not below it.
    expect_identical(plotPhase(toy, "peak", 24, "p", threshold = 0.2,
        bins = 4)$labels$caption, "5 of 6 tested features with p < 0.2")
    # A missing p-value is not a test.
    toy$p[1:2] <- NA
    expect_message(p <- plotPhase(toy, "peak", 24, "p", bins = 4),
        "missing 'p', not counted as tested: 2")
    expect_identical(p$labels$caption,
        "3 of 4 tested features with p < 0.05")
})

test_that("plotPhase stacks colours by area", {
    x <- data.frame(peak = c(0, 1, 2, 12), phylum = c("A", "B", "A", "B"))
    p <- plot_all(x, colour.by = "phylum", bins = 4)
    d <- features(p)
    d <- d[order(d$xmin, d$ymin), ]
    expect_equal(d$ymin, c(0, sqrt(2), 0))
    expect_equal(d$ymax, c(sqrt(2), sqrt(3), 1))
    expect_identical(d$fill, .okabe_ito[c(1, 2, 2)])
    # On the page, the areas are to each other as 2, 1 and 1.
    b <- ggplot_build(p)
    r <- function(y) b$layout$coord$transform(data.frame(x = 0, y = y),
        b$layout$panel_params[[1L]])$r
    area <- r(d$ymax)^2 - r(d$ymin)^2
    expect_equal(area / area[3L], c(2, 1, 1))
    expect_identical(get_guide_data(p, "fill")$.label, c("A", "B"))
})

test_that("plotPhase runs clockwise from the top", {
    for (p in list(plot_all(bins = 4), plot_all(bins = 12),
            plot_all(bins = 12, sampled = c(2, 8, 14, 20)),
            plot_all(strength = "size"))) {
        b <- ggplot_build(p)
        panel <- b$layout$panel_params[[1L]]
        at <- panel$theta$get_breaks()
        expect_identical(as.character(panel$theta$get_labels()),
            c("0", "6", "12", "18"))
        d <- b$layout$coord$transform(data.frame(x = at, y = 1), panel)
        expect_equal(d$x > 0.5 + 1e-6, c(FALSE, TRUE, FALSE, FALSE))
        expect_equal(d$x < 0.5 - 1e-6, c(FALSE, FALSE, FALSE, TRUE))
        expect_equal(d$y > 0.5 + 1e-6, c(TRUE, FALSE, FALSE, FALSE))
        expect_equal(d$y < 0.5 - 1e-6, c(FALSE, FALSE, TRUE, FALSE))
    }
})

test_that("plotPhase draws points at the distance of 'strength'", {
    p <- plotPhase(toy, "peak", 24, "p", strength = "size")
    d <- features(p)
    # Without c, whose p is 0.2; d has peak 6 and size 2.
    expect_equal(d$x, c(0, 23.5, 6, 6, 12))
    expect_equal(d$y, c(1, 0, 2, 4, 5))
    geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1L))
    expect_false("GeomRect" %in% geoms)
    # The distance is linear from 0 at the centre.
    b <- ggplot_build(p)
    r <- b$layout$coord$transform(data.frame(x = 0, y = c(0, 2, 4)),
        b$layout$panel_params[[1L]])$r
    expect_equal(r[1L], 0)
    expect_equal(r[3L], 2 * r[2L])
    expect_identical(p$labels$y, "size")
    # The rim is at 1.08 * 5. As for sectors, the centre has no label.
    expect_equal(b$layout$panel_params[[1L]]$r$get_breaks(), 1:5)
    expect_no_warning(draw(p))

    # A strength of 0 for all features.
    toy$size <- 0
    expect_equal(features(plot_all(toy, strength = "size"))$y, rep(0, 6))
    # A missing strength is told, and not drawn.
    toy$size[1] <- NA
    expect_message(p <- plotPhase(toy, "peak", 24, "p", strength = "size"),
        "'strength', not drawn: 1")
    expect_identical(p$labels$caption, paste("4 of 6 tested features with",
        "p < 0.05 and a known peak time and size"))
})

test_that("plotPhase splits a night that runs over the end of the cycle", {
    for (p in list(plot_all(bins = 4, night = c(18, 6)),
            plot_all(bins = 12, night = c(18, 6)),
            plot_all(strength = "size", night = c(18, 6)))) {
        d <- extra(p, "GeomRect")
        expect_identical(nrow(d), 2L)
        expect_equal(sum(d$xmax - d$xmin), 12)
        # Midnight and 3 are dark, 7, 12 and 17 are not.
        dark <- vapply(c(0, 3, 7, 12, 17), function(t)
            any(d$xmin <= t & t <= d$xmax), logical(1L))
        expect_identical(dark, c(TRUE, TRUE, FALSE, FALSE, FALSE))
        # The dark arc on the rim is in one piece, from 18 to 6 (30).
        arc <- extra(p, "GeomSegment", 2L)
        expect_equal(c(arc$x, arc$xend), c(18, 30))
        expect_match(p$labels$caption, "Grey: night (18 to 6)",
            fixed = TRUE)
        expect_no_warning(draw(p))
    }
    # Points start at 0, so a night until 24 is one piece.
    d <- extra(plot_all(strength = "size", night = c(12, 24)), "GeomRect")
    expect_equal(c(d$xmin, d$xmax), c(12, 24))
    # A night from 0 to 24 is the whole day.
    d <- extra(plot_all(bins = 12, night = c(0, 24)), "GeomRect")
    expect_equal(sum(d$xmax - d$xmin), 24)
})

test_that("plotPhase marks the sampled times and centres sectors on them", {
    # Every 6 h from 2 h on, over two days: 2, 8, 14 and 20.
    p <- plot_all(bins = 4, sampled = seq(2, 44, by = 6))
    expect_equal(extra(p, "GeomSegment", 2L)$x, c(2, 8, 14, 20))
    # The first sector is from -1 to 5: 0, 23.5 (as -0.5) and 24. From 5 to
    # 11: 6 and 6. From 11 to 17: 12.
    d <- features(p)
    expect_equal(d$xmin, c(-1, 5, 11))
    expect_equal(p$data$.n, c(3, 2, 1))
    expect_match(p$labels$caption, "sampled times")
    # A sample at 24 is one at 0.
    p <- plot_all(strength = "size", sampled = c(0, 12, 24))
    expect_equal(extra(p, "GeomSegment", 2L)$x, c(0, 12))

    expect_warning(plotPhase(toy, "peak", 24, "p", sampled = 0:3 * 6),
        "'bins' = 12 is more than the 4 sampled times")
    expect_no_warning(plotPhase(toy, "peak", 24, "p", sampled = 0:3 * 6,
        bins = 4))
    # Points have no sectors.
    expect_no_warning(plotPhase(toy, "peak", 24, "p", strength = "size",
        sampled = 0:3 * 6))
})

test_that("plotPhase counts a time between two sectors in the later one", {
    # Tenths do not add up exactly: the edges are at 0.05, 0.15, and so on.
    x <- data.frame(peak = c(0.05, 0.15, 0.95, 0.3))
    p <- plot_all(x, period = 1, bins = 10)
    expect_equal(p$data$.xmin, c(-0.05, 0.05, 0.15, 0.25))
    expect_equal(p$data$.n, c(1, 1, 1, 1))
    # With 12 sectors of 2 h, 1 is in the one at 2, and 23 in the one at 0.
    p <- plot_all(data.frame(peak = c(1, 23)))
    expect_equal(p$data$.xmin, c(-1, 1))
    expect_equal(p$data$.n, c(1, 1))
})

test_that("plotPhase wraps peak times outside the cycle", {
    toy$peak <- toy$peak + c(24, -24, 0, 48, 0, 0)
    expect_message(p <- plotPhase(toy, "peak", 24, "p", bins = 4),
        "outside 0 to 24, wrapped into the cycle: 2")
    expect_equal(p$data,
        plotPhase(within(toy, peak <- peak %% 24), "peak", 24, "p",
            bins = 4)$data)
    # Times from 0 to the period are left alone.
    expect_no_message(plot_all(bins = 4))
})

test_that("plotPhase leaves out features without a peak time", {
    toy$peak[4] <- NA
    expect_message(p <- plotPhase(toy, "peak", 24, "p", bins = 4),
        "Features without a peak time, not drawn: 1")
    expect_equal(p$data$.n, c(2, 1, 1))
    expect_match(p$labels$caption, "^4 of 6 .* and a known peak time$")
    # Not tested: the number is that of the features drawn.
    suppressMessages(p <- plot_all(toy, bins = 4))
    expect_match(p$labels$caption, "^5 features not tested")
})

test_that("plotPhase has one panel per group with its own numbers", {
    x <- data.frame(taxon = rep(c("a", "b", "c"), 3),
        peak = c(0, 6, 6, 12, 12, 12, 1, 2, 3),
        q = c(0.01, 0.01, 0.5, 0.01, 0.02, NA, 0.5, 0.6, 0.7),
        arm = factor(rep(c("wild", "fed", "none"), each = 3),
            levels = c("wild", "fed", "none")))
    suppressMessages(p <- plotPhase(x, "peak", 24, "q", facet.by = "arm",
        bins = 4, feature.col = "taxon"))
    expect_identical(levels(p$data$.panel),
        c("wild\n2 of 3 tested features", "fed\n2 of 2 tested features",
            "none\n0 of 3 tested features"))
    # The empty panel is kept.
    b <- ggplot_build(p)
    expect_identical(nrow(b$layout$layout), 3L)
    d <- features(p)
    expect_equal(as.integer(d$PANEL), c(1L, 1L, 2L))
    expect_equal(d$ymax, sqrt(c(1, 1, 2)))
    # One radius for all panels.
    top <- lapply(b$layout$panel_params, function(v) v$r.range)
    expect_equal(top[[1L]], top[[2L]])
    expect_identical(p$labels$caption,
        "Features with q < 0.05, of those tested")
    expect_no_warning(draw(p))

    x$arm[1] <- NA
    expect_message(suppressWarnings(plotPhase(x, "peak", 24, "q",
        facet.by = "arm", bins = 4)), "Removed 1 features")
})

test_that("plotPhase warns of features that count more than once", {
    twice <- rbind(toy, toy)
    twice$arm <- rep(c("x", "y"), each = 6)
    expect_warning(plotPhase(twice, "peak", 24, "p", feature.col = "taxon"),
        "more than once in the table .* first is 'a'; use 'facet.by'")
    expect_no_warning(plotPhase(twice, "peak", 24, "p",
        feature.col = "taxon", facet.by = "arm"))
    expect_warning(plotPhase(toy, "peak", 24), "Without 'p.col'")
})

test_that("plotPhase colours by categories and numbers", {
    # The levels of a factor set the order; a missing one is grey and last.
    toy$phylum <- factor(c("B", "B", "C", "A", NA, "A"),
        levels = c("C", "B", "A"))
    p <- plotPhase(toy, "peak", 24, "p", colour.by = "phylum", bins = 4)
    # C has only a feature that is not rhythmic.
    expect_identical(get_guide_data(p, "fill")$.label,
        c("B", "A", "missing"))
    expect_identical(get_guide_data(p, "fill")$fill,
        c(.okabe_ito[1:2], .na_colour))
    expect_identical(p$labels$fill, "phylum")
    p <- plot_all(strength = "size", colour.by = "size")
    expect_s3_class(p$scales$get_scales("fill"), "ScaleContinuous")
    expect_error(plotPhase(toy, "peak", 24, "p", colour.by = "size"),
        "categories")
    # No legend without 'colour.by'.
    expect_null(get_guide_data(plot_all(bins = 4), "fill"))
})

test_that("plotPhase passes on ...", {
    d <- features(plot_all(bins = 4, fill = "red", color = "black"))
    expect_identical(unique(d$fill), "red")
    expect_identical(unique(d$colour), "black")
    d <- features(plot_all(strength = "size", size = 5))
    expect_identical(unique(d$size), 5)
    expect_identical(unique(d$colour), "white")
    # R reads 'colour' as 'colour.by'; the error names the other arguments.
    expect_error(plot_all(colour = "black"),
        "'colour.by' .* of 'x'; .* fill = .* outline color = ")
    se <- SummarizedExperiment(list(counts = matrix(1, 6, 2)),
        rowData = DataFrame(toy))
    expect_error(plot_all(se, colour = "black"),
        "'colour.by' .* of rowData\\(x\\); .* fill = .* outline color = ")
})

test_that("plotPhase draws one feature", {
    p <- plotPhase(toy[1, ], "peak", 24, "p")
    expect_equal(features(p)$ymax, 1)
    expect_identical(p$labels$caption,
        "1 of 1 tested features with p < 0.05")
    expect_no_warning(draw(p))
})

test_that("plotPhase has rings at squares of whole numbers", {
    expect_equal(.square_breaks(c(0, 1.08^2)), 1)
    expect_equal(.square_breaks(c(0, 9)), c(1, 4, 9))
    expect_equal(.square_breaks(c(0, 36)), c(4, 16, 36))
})

test_that("plotPhase takes a DataFrame as a data.frame", {
    # A column name that is not a valid name in R is kept.
    names(toy)[names(toy) == "p"] <- "adj. p"
    p <- plotPhase(DataFrame(toy, check.names = FALSE), "peak", 24, "adj. p",
        colour.by = "phylum", bins = 4)
    expect_equal(p$data, plotPhase(toy, "peak", 24, "adj. p",
        colour.by = "phylum", bins = 4)$data)
    # A, A in the sector at 0, A and B in the one at 6, B in the one at 12.
    expect_equal(p$data$.n[order(p$data$.xmin, p$data$.from)], c(2, 1, 1, 1))
    expect_identical(p$labels$caption,
        "5 of 6 tested features with adj. p < 0.05")
})

test_that("plotPhase reads rowData and a MultiAssayExperiment", {
    se <- SummarizedExperiment(list(counts = matrix(1, 6, 2,
        dimnames = list(toy$taxon, c("s1", "s2")))),
        rowData = DataFrame(toy))
    expected <- plotPhase(toy, "peak", 24, "p", colour.by = "phylum",
        bins = 4)
    p <- plotPhase(se, "peak", 24, "p", colour.by = "phylum", bins = 4)
    expect_equal(p$data, expected$data)
    expect_identical(p$labels$caption, expected$labels$caption)
    mae <- MultiAssayExperiment::MultiAssayExperiment(list(taxa = se))
    p <- plotPhase(mae, "peak", 24, "p", colour.by = "phylum", bins = 4,
        experiment = "taxa")
    expect_equal(p$data, expected$data)
    expect_error(plotPhase(se, "none", 24), "'peak'.*rowData")
    expect_error(plotPhase(se, "peak", 24, "none"), "'p.col'.*rowData")
})

test_that("plotPhase checks its arguments", {
    plot_toy <- function(..., peak = "peak", period = 24, p.col = "p")
        plotPhase(toy, peak, period, p.col, ...)
    expect_error(plot_toy(peak = "none"), "'peak'")
    expect_error(plot_toy(peak = "taxon"), "'peak' must be a numeric")
    expect_error(plot_toy(p.col = "taxon"), "'p.col' must be a numeric")
    expect_error(plot_toy(p.col = "size"), "between 0 and 1")
    expect_error(plot_toy(period = 0), "'period'")
    expect_error(plot_toy(threshold = 2), "'threshold'")
    expect_error(plot_toy(bins = 1), "'bins'")
    expect_error(plot_toy(strength = "taxon"), "'strength' must be a num")
    expect_error(plot_toy(strength = "p"), "-log10")
    expect_warning(plot_toy(strength = "size", bins = 4), "'bins'")
    expect_error(plot_toy(colour.by = "none"), "'colour.by'")
    expect_error(plot_toy(facet.by = "none"), "'facet.by'")
    expect_error(plot_toy(feature.col = "none"), "'feature.col'")
    expect_error(plot_toy(threshold = 0.001),
        "below 'threshold' = 0.001; 6 were tested")
    for (night in list(6, c(6, 6), c(18, 30), c(NA, 6), c("18", "6"))) {
        expect_error(plot_toy(night = night), "'night'")
    }
    for (sampled in list("0", c(0, NA), numeric())) {
        expect_error(plot_toy(sampled = sampled), "'sampled'")
    }
    toy$size[1] <- -1
    expect_error(plot_toy(strength = "size"), "at least 0")
    toy$size[1] <- Inf
    expect_error(plot_toy(strength = "size"), "finite")
    toy$peak <- NA_real_
    expect_error(suppressMessages(plot_toy()), "has a peak time")
    expect_error(plotPhase(toy[0, ], "peak", 24, "p"), "no features")
})
