library(SummarizedExperiment)
library(ggplot2)

geoms <- function(p) {
    unname(vapply(p$layers, function(l) class(l$geom)[1L], character(1)))
}

# Layer number i of a geom, from the bottom row up, by position.
layer <- function(p, geom, i = 1L) {
    ld <- layer_data(p, which(geoms(p) == geom)[i])
    x <- if ("xmin" %in% names(ld)) ld$xmin else ld$x
    ld[order(as.numeric(ld$y), x), ]
}

# Subjects from top to bottom.
rows <- function(p) rev(levels(p$data$id))

# Five subjects, with samples in mixed order. First samples: a, b and c at 0,
# e at 1, d at 2. Time to the last one: b 5, c 3, d 2, a and e 1.
five <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 11L)),
    colData = DataFrame(
        id = c("e", "d", "c", "b", "a", "a", "b", "c", "c", "d", "e"),
        t = c(2, 4, 3, 5, 1, 0, 0, 0, 2, 2, 1)))
per_subject <- function(a, b, c, d, e) {
    c(a, b, c, d, e)[match(five$id, c("a", "b", "c", "d", "e"))]
}
five$score <- per_subject(2, 1, 2, NA, 1.5)
five$arm <- per_subject("y", "x", "y", "x", "x")

test_that("subjects are ordered by a column", {
    order_by <- function(...) rows(plotSwimmer(five, "t", "id", ...))
    # Numbers from the smallest. a and c have the same score and first time,
    # and c the longer follow-up. d has no score.
    expect_identical(order_by(order.by = "score"),
        c("b", "e", "c", "a", "d"))
    # Text by the alphabet, then by the first time.
    expect_identical(order_by(order.by = "arm"), c("b", "e", "d", "c", "a"))
    # Factors by their levels, of which one is not used.
    five$arm <- factor(five$arm, levels = c("z", "y", "x"))
    expect_identical(order_by(order.by = "arm"), c("c", "a", "b", "e", "d"))
    five$day <- as.Date("2024-01-01") + per_subject(5, 4, 3, 2, 1)
    expect_identical(order_by(order.by = "day"), c("e", "d", "c", "b", "a"))
    # The subjects themselves.
    five$id <- factor(five$id, levels = c("d", "b", "a", "e", "c"))
    expect_identical(order_by(order.by = "id"), levels(five$id))
})

test_that("ordering by a column moves rows and nothing else", {
    p <- plotSwimmer(five, "t", "id", colour.by = "arm", order.by = "score")
    expect_identical(geoms(p), c("GeomLine", "GeomPoint"))
    # From the bottom: d, a, c, e, b.
    ld <- layer(p, "GeomPoint")
    expect_equal(ld$x, c(2, 4, 0, 1, 0, 2, 3, 1, 2, 0, 5))
    p <- plotSwimmer(five, "t", "id", colour.by = "arm", order.by = "score",
        layout = "tile")
    ld <- layer(p, "GeomTile", 2L)
    expect_equal(ld$xmin, c(2, 4, 0, 1, 0, 2, 3, 1, 2, 0, 5))
    # Panels keep the order of their own rows: d, e, b and a, c.
    p <- p + facet_wrap(vars(arm), scales = "free_y")
    ld <- layer_data(p, 3L)
    ld <- ld[order(ld$PANEL, as.numeric(ld$y), ld$xmin), ]
    expect_equal(ld$xmin, c(2, 4, 1, 2, 0, 5, 0, 1, 0, 2, 3))
})

test_that("first and n keep their meaning", {
    order_by <- function(...) rows(plotSwimmer(five, "t", "id", ...))
    by_first <- c("b", "c", "a", "e", "d")
    by_n <- c("c", "b", "d", "a", "e")
    expect_identical(order_by(), by_first)
    expect_identical(order_by(order.by = "n"), by_n)
    # Also if columns have these names, and abbreviated.
    five$n <- five$first <- five$f <- per_subject(1, 2, 3, 4, 5)
    expect_identical(order_by(order.by = "first"), by_first)
    expect_identical(order_by(order.by = "n"), by_n)
    expect_identical(order_by(order.by = "fi"), by_first)
    expect_identical(order_by(order.by = "f"), by_first)
    # A longer name is a column.
    five$first.arm <- five$f
    expect_identical(order_by(order.by = "first.arm"),
        c("a", "b", "c", "d", "e"))
})

test_that("order.by is checked", {
    wrong <- "'order.by' must be \"first\", \"n\" or one column name"
    for (value in list("none", c("score", "arm"), NA_character_, 1)) {
        expect_error(plotSwimmer(five, "t", "id", order.by = value), wrong)
    }
    # c and a differ. The first sample that shows it is of a.
    five$score[c(6L, 8L)] <- 9
    expect_error(plotSwimmer(five, "t", "id", order.by = "score"),
        paste("'order.by' must be constant within each subject, but",
            "'score' differs between the samples of 'a'."), fixed = TRUE)
    # So is a value that only some samples have.
    five$arm[10L] <- NA
    expect_error(plotSwimmer(five, "t", "id", order.by = "arm"),
        "samples of 'd'")
})

test_that("a MultiAssayExperiment is ordered by a column", {
    samples <- paste0("p", seq_len(ncol(five)))
    e <- SummarizedExperiment(matrix(1, 1L, ncol(five),
        dimnames = list("f", samples)))
    cd <- colData(five)
    rownames(cd) <- samples
    swim <- function(cd, ...) {
        mae <- MultiAssayExperiment::MultiAssayExperiment(list(e = e),
            colData = cd)
        p <- plotSwimmer(mae, "t", "id", ...)
        rev(p$scales$get_scales("y")$labels)
    }
    expect_identical(swim(cd, order.by = "score"),
        c("b", "e", "c", "a", "d"))
    expect_identical(swim(cd), c("b", "c", "a", "e", "d"))
    expect_error(swim(cd, order.by = "t"), "samples of 'a'")
    expect_error(swim(cd, order.by = "none"), "'order.by'")
    expect_error(swim(cd, align.to = "score"),
        "'align.to' is not available")
})

# Events at 2 in a and at 5 in b. c has none.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 7L)),
    colData = DataFrame(
        id = c("b", "a", "c", "a", "b", "a", "c"),
        t = c(10, 6, 4, 0, 0, 2, 8),
        ev = c(5, 2, NA, 2, 5, 2, NA),
        state = c("B", "A", "A", "A", "A", "B", "B")))
left_out <- "Removed 1 subjects without a time in 'align.to'."
align <- function(x = toy, time.col = "t", align.to = "ev", ...) {
    suppressMessages(plotSwimmer(x, time.col, "id", align.to = align.to,
        ...))
}

test_that("lanes are aligned to the event of each subject", {
    expect_message(p <- plotSwimmer(toy, "t", "id", align.to = "ev"),
        left_out, fixed = TRUE)
    # b starts 5 before its event and a 2, so b is at the top.
    expect_identical(rows(p), c("b", "a"))
    expect_identical(geoms(p), c("GeomVline", "GeomLine", "GeomPoint"))
    ld <- layer(p, "GeomPoint")
    expect_equal(as.numeric(ld$y), c(1, 1, 1, 2, 2))
    expect_equal(ld$x, c(-2, 0, 4, -5, 5))
    line <- layer_data(p, 1L)
    expect_equal(line$xintercept, 0)
    expect_identical(line$linetype, "dashed")
    expect_identical(p$labels$x, "t since ev")
    # The figure tells of the subject that is not in it.
    left <- "Not shown: 1 subject without a time in 'ev'"
    expect_identical(p$labels$caption, left)
    # a has steps of 2 and 4, b one of 10.
    expect_identical(align(max.gap = 5, missing = "drop")$labels$caption,
        paste0(left, "\nNot shown: 1 subject with missing samples"))
    # Without the argument there is no line.
    p <- plotSwimmer(toy, "t", "id")
    expect_null(p$labels$caption)
    expect_identical(geoms(p), c("GeomLine", "GeomPoint"))
    expect_identical(p$labels$x, "t")
    # The subjects by the time of their event.
    expect_identical(rows(align(order.by = "ev")), c("a", "b"))
    # One subject, and no message if all have the event.
    expect_no_message(p <- plotSwimmer(toy[, toy$id == "a"], "t", "id",
        align.to = "ev"))
    expect_equal(layer(p, "GeomPoint")$x, c(-2, 0, 4))
    expect_null(p$labels$caption)
})

test_that("tiles are aligned, and the line leaves the ticks visible", {
    p <- align(colour.by = "state", layout = "tile")
    # The line is over the tiles, black on white; then come its cover at the
    # height of the ticks, and the ticks.
    expect_identical(geoms(p), c("GeomBlank", "GeomTile", "GeomVline",
        "GeomVline", "GeomTile", "GeomTile"))
    # Tiles of a from 0, 1 and 4 to 6, of b from 0 and 5 to 10.
    ld <- layer(p, "GeomTile")
    expect_equal(ld$xmin, c(-2, -1, 2, -5, 0))
    expect_equal(ld$xmax, c(-1, 2, 4, 0, 5))
    expect_identical(ld$fill, .okabe_ito[c(1, 2, 1, 1, 2)])
    lines <- lapply(3:4, function(i) layer_data(p, i))
    expect_equal(c(lines[[1L]]$xintercept, lines[[2L]]$xintercept), c(0, 0))
    expect_identical(c(lines[[1L]]$colour, lines[[2L]]$colour),
        c("white", "black"))
    cover <- layer(p, "GeomTile", 2L)
    expect_equal(cover$xmin, c(0, 0))
    expect_equal(as.numeric(cover$ymax), c(0.75, 1.75))
    expect_identical(unique(cover$colour), "white")
    expect_equal(layer(p, "GeomTile", 3L)$xmin, c(-2, 0, 4, -5, 5))
})

test_that("dates are aligned in days and POSIXct times in hours", {
    day <- as.Date("2024-01-01")
    start <- as.POSIXct("2024-01-01", tz = "UTC")
    toy$date <- day + toy$t
    toy$date.ev <- day + toy$ev
    toy$hour <- start + toy$t * 3600
    toy$hour.ev <- start + toy$ev * 3600
    # A gap of 4 in a and of 10 in b; tiles reach 1.5 to each side.
    for (time in c("date", "hour")) {
        p <- align(toy, time, paste0(time, ".ev"), colour.by = "state",
            layout = "tile", max.gap = 3)
        ld <- layer(p, "GeomTile")
        expect_equal(ld$xmin, c(-2, -1, 2.5, -5, 3.5))
        expect_equal(ld$xmax, c(-1, 1.5, 4, -3.5, 5))
        expect_identical(p$labels$x, paste0(time, " since ", time, ".ev"))
        events <- data.frame(start = toy[[time]][toy$t == 6])
        p <- align(toy, time, paste0(time, ".ev"), events = events)
        expect_equal(layer(p, "GeomPoint")$x, c(-2, 0, 4, -5, 5))
        # 6 is 4 after the event of a and 1 after that of b.
        expect_equal(layer(p, "GeomPoint", 2L)$x, c(4, 1))
    }
})

test_that("events move with their subject", {
    events <- data.frame(id = c("b", "a", "c"), start = c(1, 3, 5),
        end = c(4, NA, 6), label = c("drug", "visit", "other"))
    p <- align(events = events)
    band <- layer_data(p, 1L)
    expect_equal(c(band$xmin, band$xmax), c(-4, -1))
    expect_equal(band$ymin, 1.6)
    marker <- layer(p, "GeomPoint", 2L)
    expect_equal(c(marker$x, marker$y), c(1, 1.3))
    # In tiles, the event of c is not in the legend.
    p <- align(events = events, colour.by = "state", layout = "tile")
    box <- layer_data(p, which(geoms(p) == "GeomRect")[2L])
    expect_equal(c(box$xmin, box$xmax), c(-4, -1))
    expect_identical(p$scales$get_scales("shape")$get_limits(),
        c("drug", "visit"))
    # Only an event of c.
    p <- align(events = events[3L, ])
    expect_identical(geoms(p), c("GeomVline", "GeomLine", "GeomPoint"))
})

test_that("events of all subjects are at their own time in each row", {
    events <- data.frame(start = c(6, 1), end = c(NA, 3),
        label = c("visit", "drug"))
    p <- align(events = events)
    marker <- layer(p, "GeomPoint", 2L)
    expect_equal(marker$x, c(4, 1))
    expect_equal(as.numeric(marker$y), c(1.3, 2.3))
    band <- layer_data(p, 1L)
    band <- band[order(band$ymin), ]
    expect_equal(band$xmin, c(-1, -4))
    expect_equal(band$xmax, c(1, -2))
    expect_equal(band$ymin, c(0.6, 1.6))
    # The only line over all rows is the one at 0.
    expect_identical(sum(geoms(p) == "GeomVline"), 1L)
    p <- align(events = events, colour.by = "state", layout = "tile")
    expect_equal(layer(p, "GeomPoint", 2L)$x, c(4, 1))
    expect_identical(sum(geoms(p) == "GeomVline"), 2L)
})

test_that("missing samples are found in aligned times", {
    p <- align(max.gap = 3, missing = "show")
    gap <- layer(p, "GeomSegment")
    expect_equal(gap$x, c(0, -5))
    expect_equal(gap$xend, c(4, 5))
    p <- align(max.gap = 5, missing = "drop")
    expect_identical(rows(p), "a")
    expect_equal(layer(p, "GeomPoint")$x, c(-2, 0, 4))
})

test_that("align.to is checked", {
    expect_error(align(align.to = "none"), "'align.to'")
    toy$visit <- factor(paste0("v", c(3, 3, 1, 1, 1, 2, 2)))
    expect_error(align(toy, "visit"), "must be numeric, Date")
    toy$date <- as.Date("2024-01-01") + toy$ev
    expect_error(align(toy, align.to = "date"), "type of 'time.col'")
    toy$none <- NA_real_
    expect_error(align(toy, align.to = "none"), "No subject has a time")
    differs <- "constant within each subject, but 'ev' differs"
    toy$ev[5L] <- 6
    expect_error(align(toy), paste(differs, "between the samples of 'b'"))
    # An event that only some samples have.
    toy$ev[5L] <- NA
    expect_error(align(toy), paste(differs, "between the samples of 'b'"))
})
