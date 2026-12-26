library(SummarizedExperiment)
library(ggplot2)

# Six features at three times, each sample with a total of 100. By mean
# share: a (P1) 0.3, b (P2) 0.25, c (P1) 0.2, d (none) 0.12, e (P2) 0.08,
# f (P3) 0.05.
counts <- matrix(c(30, 25, 20, 12, 8, 5), 6L, 3L,
    dimnames = list(letters[1:6], paste0("s", 1:3)))
counts["a", ] <- c(20, 30, 40)
counts["b", ] <- c(35, 25, 15)
se <- SummarizedExperiment(list(counts = counts),
    rowData = DataFrame(phylum = c("P1", "P2", "P1", NA, "P2", "P3")),
    colData = DataFrame(t = 1:3, id = "x"))

# Fill of each feature in the data drawn, by name.
fills <- function(p) {
    b <- ggplot_build(p)
    lv <- levels(b$plot$data$.feature)
    b$plot$scales$get_scales("fill")$map(lv)
}
key <- function(p) {
    guide <- get_guide_data(p, "fill")
    vapply(guide$.label, function(l) if (is.call(l)) l[[2L]] else l, "")
}

test_that("parent.col puts the features of a parent together", {
    p <- plotComposition(se, "t", top = 5, parent.col = "phylum")
    # P1 has the most abundant feature; those without a parent come last.
    expect_identical(levels(p$data$.feature),
        c("a", "c", "b", "e", "d", "Other"))
    # Values stay with their feature.
    flat <- plotComposition(se, "t", top = 5)
    for (f in c("a", "c", "d", "Other")) {
        expect_equal(p$data$.value[p$data$.feature == f],
            flat$data$.value[flat$data$.feature == f])
    }
    expect_equal(p$data$.value[p$data$.feature == "a"], c(0.2, 0.3, 0.4))
    # Two shades each of the first two hues, one of the third, and grey.
    expect_identical(fills(p), c(.parent_shades[[1L]][c(2L, 4L)],
        .parent_shades[[2L]][c(2L, 4L)], .parent_shades[[3L]][3L],
        "grey75"))
    ld <- layer_data(p)
    # From the top at the first time: a, c, b, e, d and Other.
    first <- ld[ld$x == 1, ]
    first <- first[order(-first$ymax), ]
    expect_identical(first$fill, fills(p))
    expect_equal(first$ymax, c(1, 0.8, 0.6, 0.25, 0.17, 0.05))
})

test_that("parent.col follows the order of the features given", {
    p <- plotComposition(se, "t", features = c("d", "e", "f", "b"),
        parent.col = "phylum")
    expect_identical(levels(p$data$.feature),
        c("e", "b", "f", "d", "Other"))
    # All features drawn: no Other.
    p <- plotComposition(se, "t", top = 6, parent.col = "phylum")
    expect_identical(levels(p$data$.feature), c("a", "c", "b", "e", "f",
        "d"))
    expect_false(any(grepl("Other", key(p))))
    # "" is no parent, and factors and numbers are parents.
    rowData(se)$phylum[6L] <- ""
    p <- plotComposition(se, "t", top = 6, parent.col = "phylum")
    expect_identical(levels(p$data$.feature), c("a", "c", "b", "e", "d",
        "f"))
    rowData(se)$cluster <- factor(c(2, 1, 2, 1, 2, 1))
    p <- plotComposition(se, "t", top = 6, parent.col = "cluster")
    expect_identical(levels(p$data$.feature), c("a", "c", "e", "b", "d",
        "f"))
})

test_that("parent.col works in all layouts and for group means", {
    for (layout in c("bar", "area", "stream")) {
        p <- plotComposition(se, "t", top = 5, parent.col = "phylum",
            layout = layout)
        ld <- layer_data(p)
        ld <- ld[ld$x == 2, ]
        # From the top: shares of 0.3, 0.2, 0.25, 0.08, 0.12 and 0.05.
        ld <- ld[order(-ld$ymax), ]
        expect_identical(ld$fill, fills(p))
        expect_equal(ld$ymax - ld$ymin, c(0.3, 0.2, 0.25, 0.08, 0.12,
            0.05))
    }
    two <- se[, c(1:3, 1:3)]
    colnames(two) <- paste0("s", 1:6)
    two$id <- rep(c("x", "y"), each = 3L)
    two$visit <- factor(two$t)
    p <- plotComposition(two, "visit", "id", top = 5, level = "group",
        parent.col = "phylum")
    expect_identical(levels(p$data$.feature),
        c("a", "c", "b", "e", "d", "Other"))
    expect_equal(p$data$.value[p$data$.feature == "a"], c(0.2, 0.3, 0.4))
    p <- plotComposition(two, "t", "id", parent.col = "phylum")
    expect_length(unique(layer_data(p)$PANEL), 2L)
})

test_that("the legend names each parent above its features", {
    p <- plotComposition(se, "t", top = 5, parent.col = "phylum")
    # Three columns of three keys, read down.
    expect_identical(unname(key(p)), c("P1", "a", "c", "P2", "b", "e",
        "unknown phylum", "d", "Other, any phylum"))
    labels <- get_guide_data(p, "fill")$.label
    expect_identical(vapply(labels, is.call, logical(1)),
        c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE))
    expect_identical(p$labels$fill, "feature")
    # Long names leave room for two columns: six keys, then three.
    long <- se
    rownames(long) <- paste0(strrep("n", 30), 1:6)
    p <- plotComposition(long, "t", top = 5, parent.col = "phylum")
    expect_identical(unname(key(p)), c("P1", rownames(long)[c(1, 3)],
        "P2", rownames(long)[c(2, 5)], "unknown phylum",
        rownames(long)[4L], "Other, any phylum"))
})

test_that("the legend of parents is drawn in columns or in one column", {
    grDevices::pdf(NULL, width = 89 / 25.4, height = 70 / 25.4)
    on.exit(grDevices::dev.off())
    old <- theme_set(theme_bw(7))
    on.exit(theme_set(old), add = TRUE)
    box <- function(p, side) {
        g <- ggplotGrob(p)
        g <- g$grobs[[which(g$layout$name == paste0("guide-box-", side))]]
        list(width = grid::convertWidth(sum(g$widths), "mm",
            valueOnly = TRUE), keys = g$grobs[[1L]]$layout[
            grep("^label", g$grobs[[1L]]$layout$name), ])
    }
    # Blocks of 4 (P1 and three features), 2, 2 and 1 keys: three columns
    # of 4, 4 and 1.
    rowData(se)$phylum[5L] <- "P1"
    p <- plotComposition(se, "t", top = 5, parent.col = "phylum")
    expect_identical(unname(key(p)), c("P1", "a", "c", "e", "P2", "b",
        "unknown phylum", "d", "Other, any phylum"))
    below <- box(p, "bottom")
    expect_length(unique(below$keys$l), 3L)
    expect_length(unique(below$keys$t), 4L)
    # Two columns of 4 and 5 keys: a blank fills up the first.
    rownames(se) <- paste("A genus with a name of thirty", 1:6)
    p <- plotComposition(se, "t", top = 5, parent.col = "phylum")
    expect_identical(unname(key(p))[4:7], c(rownames(se)[5L], "", "P2",
        rownames(se)[2L]))
    below <- box(p, "bottom")
    expect_equal(nrow(below$keys), 10L)
    expect_length(unique(below$keys$l), 2L)
    expect_lt(below$width, 89)
    # At the side, one column without the blank.
    side <- box(p + theme(legend.position = "right"), "right")
    expect_equal(nrow(side$keys), 9L)
    expect_length(unique(side$keys$l), 1L)
})

test_that("parent.col stops where colours cannot be told apart", {
    expect_error(plotComposition(se, "t", parent.col = "Phylum"),
        "'parent.col' must be NULL or one column name of rowData")
    many <- se[rep(1L, 7L), ]
    rownames(many) <- paste0("f", 1:7)
    rowData(many)$one <- "Bacillota"
    rowData(many)$own <- paste0("P", 1:7)
    expect_error(plotComposition(many, "t", top = 6, parent.col = "one"),
        paste("6 of the features drawn have 'one' Bacillota, but at most",
            "5 shades"))
    expect_error(plotComposition(many, "t", top = 6, parent.col = "own"),
        "have 6 different values of 'own', but at most 5 hues")
    # Features without a parent count as one.
    rowData(many)$own[6L] <- NA
    expect_error(plotComposition(many, "t", top = 6, parent.col = "own"),
        paste("have 6 different values of 'own', counting \"unknown\" for",
            "those without one, but at most 5 hues"))
    # Five of each can be drawn, and the default top is five.
    p <- plotComposition(many, "t", parent.col = "one")
    expect_identical(fills(p), c(.parent_shades[[1L]], "grey75"))
    p <- plotComposition(many, "t", parent.col = "own")
    expect_identical(fills(p), c(vapply(.parent_shades, `[`, "", 3L),
        "grey75"))
})

test_that(".palette_shades gives distinct colours, far apart for few", {
    expect_length(unique(.palette_shades(rep(5L, 5L))), 25L)
    expect_identical(.palette_shades(c(1L, 3L)),
        c(.parent_shades[[1L]][3L], .parent_shades[[2L]][c(1L, 3L, 5L)]))
    expect_identical(.palette_shades(integer()), character())
    # Shades get lighter.
    light <- function(x) colSums(grDevices::col2rgb(x) *
        c(0.299, 0.587, 0.114))
    for (s in .parent_shades) {
        expect_true(all(diff(light(s)) > 0))
    }
})

test_that("three parents differ with red-green colour blindness", {
    # Simulated as in Machado et al. (2009), distances in OKLab x 100.
    protan <- rbind(c(0.152286, 1.052583, -0.204868),
        c(0.114503, 0.786281, 0.099216), c(-0.003882, -0.048116, 1.051998))
    deutan <- rbind(c(0.367322, 0.860646, -0.227968),
        c(0.280085, 0.672501, 0.047413), c(-0.011820, 0.042940, 0.968881))
    to_lms <- rbind(c(0.4122214708, 0.5363325363, 0.0514459929),
        c(0.2119034982, 0.6806995451, 0.1073969566),
        c(0.0883024619, 0.2817188376, 0.6299787005))
    to_lab <- rbind(c(0.2104542553, 0.7936177850, -0.0040720468),
        c(1.9779984951, -2.4285922050, 0.4505937099),
        c(0.0259040371, 0.7827717662, -0.8086757660))
    # Smallest distance between the shades of two of the hues.
    closest <- function(hues, vision) {
        s <- grDevices::col2rgb(unlist(.parent_shades[hues])) / 255
        rgb <- ifelse(s <= 0.04045, s / 12.92, ((s + 0.055) / 1.055)^2.4)
        rgb <- pmin(pmax(vision %*% rgb, 0), 1)
        d <- as.matrix(dist(100 * t(to_lab %*% (to_lms %*% rgb)^(1 / 3))))
        hue <- rep(hues, each = 5L)
        min(d[outer(hue, hue, "!=")])
    }
    expect_equal(closest(1:3, protan), 11.7, tolerance = 0.01)
    expect_equal(closest(1:3, deutan), 11.4, tolerance = 0.01)
    # The help says that the fourth and the fifth do not.
    expect_equal(closest(1:5, protan), 6.9, tolerance = 0.01)
    expect_equal(closest(1:5, deutan), 6.9, tolerance = 0.01)
})

test_that(".block_columns fills columns without splitting a block", {
    # Three columns fit names of 20 characters.
    expect_equal(.block_columns(c(3, 2, 5, 2, 1), 20), c(1, 1, 2, 3, 3))
    # Two for names of 30: 5 and 8 rows.
    expect_equal(.block_columns(c(3, 2, 5, 2, 1), 30), c(1, 1, 2, 2, 2))
    expect_equal(.block_columns(c(3, 2, 5, 2, 1), 80), rep(1, 5))
    expect_equal(.block_columns(4, 5), 1)
})

test_that("plotTimeline gives states the colours of parent.col", {
    skip_if_not_installed("patchwork")
    se$dominant <- c("b", "a", "e")
    p <- plotTimeline(se, "t", state.col = "dominant", parent.col = "phylum",
        features = c("a", "b", "c"))
    # e is not drawn above, so it is part of Other.
    ld <- layer_data(p[[2L]])
    expect_identical(ld$fill[order(ld$x)],
        c(.parent_shades[[2L]][3L], .parent_shades[[1L]][2L], "grey75"))
    expect_null(get_guide_data(p[[2L]], "fill"))
})
