library(SummarizedExperiment)
library(ggplot2)

# Three subjects with uneven times, in mixed order. a and b start at 0 and b
# has the longer follow-up, so the rows are c, a, b from bottom to top.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 6L)),
    colData = DataFrame(
        id = c("b", "a", "c", "a", "b", "a"),
        t = c(10, 6, 4, 0, 0, 2),
        state = c("B", NA, "A", "A", "A", "B"),
        score = c(1, 2, NA, 4, 5, 6),
        arm = c("y", "x", "y", "x", "y", "x")))

# c has a single sample, which plotSwimmer() warns about.
swim <- function(x, time.col, ..., colour.by = "state", layout = "tile") {
    suppressWarnings(plotSwimmer(x, time.col, "id", colour.by = colour.by,
        layout = layout, ...))
}

geoms <- function(p) {
    unname(vapply(p$layers, function(l) class(l$geom)[1L], character(1)))
}

# Tiles from the bottom row up, by time. The ticks are the second layer of
# this geom. With events that cross all rows, the cover of their lines comes
# first, so that the tiles are the second and the ticks the third.
tiles <- function(p, i = 1L) {
    ld <- layer_data(p, which(geoms(p) == "GeomTile")[i])
    ld[order(as.numeric(ld$y), ld$xmin), ]
}

test_that("tiles reach halfway to the neighbouring samples", {
    p <- swim(toy, "t")
    ld <- tiles(p)
    expect_identical(levels(p$data$id), c("c", "a", "b"))
    expect_equal(round(as.numeric(ld$y)), c(1, 2, 2, 2, 3, 3))
    # Rows start at the first and end at the last sample. The bars of a and b
    # are 2, 3, 4, 10 and 10 wide before that, so c gets the median, 4.
    expect_equal(ld$xmin, c(2, 0, 1, 4, 0, 5))
    expect_equal(ld$xmax, c(6, 1, 4, 6, 5, 10))
    # A row takes 0.4 to each side, like the bands of events.
    expect_equal(as.numeric(ld$ymin), c(1, 2, 2, 2, 3, 3) - 0.25)
    expect_equal(as.numeric(ld$ymax), c(1, 2, 2, 2, 3, 3) + 0.4)
})

test_that("gaps longer than max.gap stay blank between tiles", {
    ld <- tiles(swim(toy, "t", max.gap = 3))
    expect_equal(ld$xmin, c(2.5, 0, 1, 4.5, 0, 8.5))
    expect_equal(ld$xmax, c(5.5, 1, 3.5, 6, 1.5, 10))
    # A gap as long as max.gap is not blank.
    ld <- tiles(swim(toy, "t", max.gap = 4))
    expect_equal(ld$xmax[3L], ld$xmin[4L])
    expect_error(swim(toy, "t", max.gap = 0), "'max.gap'")
})

test_that("ticks below the tiles mark the sampling times", {
    p <- swim(toy, "t", max.gap = 3)
    expect_identical(geoms(p), c("GeomBlank", "GeomTile", "GeomTile"))
    ld <- tiles(p, 2L)
    expect_equal(ld$xmin, c(4, 0, 2, 6, 0, 10))
    expect_equal(ld$xmax, ld$xmin)
    expect_equal(as.numeric(ld$ymin), c(1, 2, 2, 2, 3, 3) - 0.4)
    expect_equal(as.numeric(ld$ymax), c(1, 2, 2, 2, 3, 3) - 0.25)
    # Arguments in ... go to the tiles, not to the ticks.
    p <- swim(toy, "t", colour = "white", alpha = 0.5)
    expect_identical(unique(tiles(p)$alpha), 0.5)
    expect_identical(unique(tiles(p)$colour), "white")
    expect_identical(unique(tiles(p, 2L)$colour), "black")
})

test_that("tiles are filled by a discrete or a numeric column", {
    p <- swim(toy, "t")
    # c: A; a: A, B, NA; b: A, B
    expect_identical(tiles(p)$fill, c(.okabe_ito[c(1, 1, 2)], "grey50",
        .okabe_ito[1:2]))
    expect_identical(p$labels$fill, "state")
    expect_null(p$scales$get_scales("colour"))

    p <- swim(toy, "t", colour.by = "score")
    expect_s3_class(p$scales$get_scales("fill"), "ScaleContinuous")
    fill <- tiles(p)$fill
    expect_identical(which(fill == "grey50"), 1L)
    expect_length(unique(fill), 6L)
    # Dates have a colour bar as well.
    toy$day <- as.Date("2024-01-01") + toy$score
    p <- swim(toy, "t", colour.by = "day")
    expect_identical(tiles(p)$fill, fill)

    # The levels in use keep their order: B has the first colour.
    toy$state <- factor(toy$state, levels = c("C", "B", "A"))
    expect_identical(tiles(swim(toy, "t"))$fill[1:3],
        .okabe_ito[c(2, 2, 1)])
})

test_that("tiles work with Date and POSIXct times", {
    day <- as.Date("2024-01-01")
    toy$date <- day + toy$t
    p <- swim(toy, "date", max.gap = 3)
    expect_s3_class(layer_scales(p)$x, "ScaleContinuousDate")
    expect_equal(tiles(p)$xmin - as.numeric(day), c(2.5, 0, 1, 4.5, 0, 8.5))
    # max.gap is in hours, positions are in seconds.
    start <- as.POSIXct("2024-01-01", tz = "UTC")
    toy$hour <- start + toy$t * 3600
    p <- swim(toy, "hour", max.gap = 3)
    expect_s3_class(layer_scales(p)$x, "ScaleContinuousDatetime")
    expect_equal((tiles(p)$xmax - as.numeric(start)) / 3600,
        c(5.5, 1, 3.5, 6, 1.5, 10))
})

test_that("a single time gives tiles one unit wide", {
    one <- toy[, toy$t == 0]
    ld <- tiles(swim(one, "t"))
    expect_equal(ld$xmin, c(-0.5, -0.5))
    expect_equal(ld$xmax, c(0.5, 0.5))
    # One subject.
    ld <- tiles(swim(toy[, toy$id == "a"], "t"))
    expect_equal(ld$xmax, c(1, 4, 6))
})

# a misses v3; b leaves after v3.
visits <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 6L)),
    colData = DataFrame(id = rep(c("a", "b"), each = 3L),
        visit = factor(paste0("v", c(1, 2, 4, 1, 2, 3))),
        state = c("A", "A", "B", "B", "B", "A")))

test_that("visits fill their place and missed visits stay blank", {
    for (gap in list(NULL, 5)) {
        ld <- tiles(swim(visits, "visit", max.gap = gap))
        a <- round(as.numeric(ld$y)) == 2
        expect_equal(as.numeric(ld$xmin[a]), c(0.5, 1.5, 3.5))
        expect_equal(as.numeric(ld$xmax[a]), c(1.5, 2.5, 4.5))
        expect_equal(as.numeric(ld$xmax[!a]), c(1.5, 2.5, 3.5))
    }
})

test_that("missing samples are shown in the blank gaps", {
    p <- swim(visits, "visit", missing = "show")
    # The dashed line lies under the tiles.
    expect_identical(geoms(p),
        c("GeomBlank", "GeomSegment", "GeomTile", "GeomPoint", "GeomTile"))
    # Only a has a gap, which does not move its row.
    expect_identical(layer_scales(p)$y$get_limits(), c("b", "a"))
    gap <- layer_data(p, 2L)
    expect_equal(as.numeric(c(gap$x, gap$xend)), c(2, 4))
    missed <- layer_data(p, 4L)
    expect_equal(as.numeric(missed$x), c(3, 4))
    expect_equal(as.numeric(missed$y), c(2, 1))

    gap <- layer_data(swim(toy, "t", missing = "show", max.gap = 3), 2L)
    expect_equal(sort(as.numeric(gap$x)), c(0, 2))
    expect_equal(sort(as.numeric(gap$xend)), c(6, 10))

    expect_message(p <- swim(toy, "t", missing = "drop", max.gap = 5),
        "Removed 1 subjects")
    # Without b, the median width is that of the bars of a, 3.
    expect_equal(tiles(p)$xmax, c(5.5, 1, 4, 6))
})

test_that("events stay visible on tiles", {
    events <- data.frame(id = c("b", "a"), start = c(1, 3), end = c(5, NA),
        label = c("drug", "visit"))
    p <- swim(toy, "t", events = events)
    # A box and a marker over the tiles, each on a white edge, and the ticks
    # on top. Nothing is drawn that the legend does not show.
    expect_identical(geoms(p), c("GeomBlank", "GeomTile", "GeomRect",
        "GeomRect", "GeomPoint", "GeomPoint", "GeomTile"))
    # The box ends above the ticks.
    box <- layer_data(p, 4L)
    expect_equal(as.numeric(box[c("xmin", "xmax", "ymin", "ymax")]),
        c(1, 5, 2.75, 3.4))
    expect_true(is.na(box$fill))
    expect_identical(c(layer_data(p, 3L)$colour, box$colour),
        c("white", "black"))
    marker <- layer_data(p, 6L)
    expect_equal(as.numeric(c(marker$x, marker$y)), c(3, 2.3))
    # The fill still belongs to colour.by, and the events have one legend.
    expect_identical(tiles(p)$fill, tiles(swim(toy, "t"))$fill)
    # The legend of colour.by is the first.
    legends <- function(p) {
        unname(vapply(ggplot_build(p)$plot$guides$params,
            function(g) g$title, character(1)))
    }
    expect_identical(legends(p), c("state", "event"))
    expect_identical(legends(swim(toy, "t", colour.by = "score",
        events = events[-1L])), c("score", "event"))

    # Events of all subjects, with a numeric fill and without labels, are
    # behind the tiles: edges, line, cover of the ticks, grey band.
    p <- swim(toy, "t", colour.by = "score", events = events[2:3])
    expect_identical(geoms(p), c("GeomBlank", "GeomRect", "GeomVline",
        "GeomTile", "GeomRect", "GeomTile", "GeomTile"))
    edge <- layer_data(p, 2L)
    expect_equal(as.numeric(edge[c("xmin", "xmax", "ymin", "ymax")]),
        c(1, 5, -Inf, Inf))
    expect_true(is.na(edge$fill))
    expect_equal(layer_data(p, 3L)$xintercept, 3)
    band <- layer_data(p, 5L)
    expect_equal(as.numeric(band[c("xmin", "xmax", "ymin", "ymax")]),
        c(1, 5, -Inf, Inf))
    expect_identical(band$fill, "grey50")
    expect_true(is.na(band$colour))
    expect_null(p$scales$get_scales("linetype"))

    # Two events have two line types or two shapes.
    events$end <- NULL
    p <- swim(toy, "t", events = events)
    expect_length(unique(layer_data(p, 4L)$shape), 2L)
    p <- swim(toy, "t", events = events[-1L])
    expect_length(unique(layer_data(p, 2L)$linetype), 2L)
})

test_that("ticks stay visible where lines of events cross the rows", {
    # Lines at 0, 2 and 5: a and b have samples at 0, a at 2, none at 5.
    events <- data.frame(start = c(0, 5), end = c(2, NA))
    p <- swim(toy, "t", events = events)
    expect_identical(geoms(p), c("GeomBlank", "GeomRect", "GeomVline",
        "GeomTile", "GeomRect", "GeomTile", "GeomTile"))
    # The lines are covered in white in every row at the height of the ticks.
    # The grey band comes after the cover, which leaves no gap in it.
    cover <- unique(tiles(p)[c("xmin", "xmax", "ymin", "ymax",
        "colour")])
    expect_equal(cover$xmin, rep(c(0, 2, 5), 3L))
    expect_equal(cover$xmax, cover$xmin)
    expect_equal(as.numeric(cover$ymin), rep(1:3, each = 3L) - 0.4)
    expect_equal(as.numeric(cover$ymax), rep(1:3, each = 3L) - 0.25)
    expect_identical(unique(cover$colour), "white")
    # The cover is wider than the edges of the band and the line.
    expect_gt(tiles(p)$linewidth[1L], layer_data(p, 2L)$linewidth[1L])
    expect_gt(tiles(p)$linewidth[1L], layer_data(p, 3L)$linewidth[1L])
    # The tiles are drawn after all of these, so none of them is hidden.
    expect_equal(tiles(p, 2L)[c("xmin", "xmax")],
        tiles(swim(toy, "t"))[c("xmin", "xmax")], ignore_attr = TRUE)
    # Then come the ticks, as without events.
    expect_equal(tiles(p, 3L)$xmin, tiles(swim(toy, "t"), 2L)$xmin)
    expect_identical(unique(tiles(p, 3L)$colour), "black")
    # They are thinner than the lines, as samples may be close together.
    expect_equal(unique(tiles(p, 3L)$linewidth), 0.2)
    expect_lt(tiles(p, 3L)$linewidth[1L], layer_data(p, 3L)$linewidth[1L])

    # Dates stay dates, with and without bands.
    day <- as.Date("2024-01-01")
    toy$date <- day + toy$t
    dated <- data.frame(start = day + c(0, 5), end = c(day + 2, NA))
    for (ev in list(dated, dated["start"])) {
        p <- swim(toy, "date", events = ev)
        expect_s3_class(layer_scales(p)$x, "ScaleContinuousDate")
        expect_true(all(c(0, 5) %in% (tiles(p)$xmin - as.numeric(day))))
    }

    # A panel covers only its own subjects.
    p <- swim(toy, "t", events = events) +
        facet_wrap(vars(arm), scales = "free_y")
    cover <- tiles(p)
    expect_equal(tapply(as.numeric(cover$ymin) + 0.4, cover$PANEL, max),
        c(1, 2), ignore_attr = TRUE)
})

test_that("events without a label have a mark of their own", {
    events <- data.frame(id = c("b", "a", "a"), start = c(1, 3, 5),
        label = c(NA, "visit", "a drug"))
    p <- swim(toy, "t", events = events)
    limits <- c("a drug", "visit", "no label")
    expect_identical(p$scales$get_scales("shape")$get_limits(), limits)
    expect_length(unique(layer_data(p, 4L)$shape), 3L)

    p <- swim(toy, "t", events = events[-1L])
    expect_identical(p$scales$get_scales("linetype")$get_limits(), limits)
    line <- layer_data(p, 2L)
    expect_equal(line$xintercept, c(1, 3, 5))
    expect_length(unique(line$linetype), 3L)
    expect_false(anyNA(line$linetype))

    # A band without a label, next to a labelled marker.
    events$end <- c(2, NA, NA)
    p <- swim(toy, "t", events = events[-1L])
    expect_false(layer_data(p, 2L)$linetype %in% layer_data(p, 3L)$linetype)

    # Without any label there is no legend.
    events$label <- NA
    p <- swim(toy, "t", events = events[c("id", "start", "label")])
    expect_null(p$scales$get_scales("shape"))
    expect_identical(unique(layer_data(p, 4L)$shape), 25)
})

test_that("bands cover their first and last visit", {
    events <- data.frame(start = c("v2", "v4", "v1"),
        end = c("v3", "v4", NA), label = c("diet", "drug", "test"))
    p <- swim(visits, "visit", events = events)
    # The tiles of v2 and v3 span 1.5 to 3.5, that of v4 spans 3.5 to 4.5.
    # Both the edges and the grey do.
    for (i in c(2L, 5L)) {
        ld <- layer_data(p, i)
        expect_equal(as.numeric(ld$xmin), c(1.5, 3.5))
        expect_equal(as.numeric(ld$xmax), c(3.5, 4.5))
    }
    # A single visit is a line in the middle of its tile.
    expect_equal(as.numeric(layer_data(p, 3L)$xintercept), 1)
    expect_identical(layer_scales(p)$x$get_limits(), paste0("v", 1:4))
    # The edges lie between visits, so that only the line at v1 is covered.
    expect_equal(unique(as.numeric(tiles(p)$xmin)), 1)
    expect_identical(sum(geoms(swim(visits, "visit",
        events = events[1:2, ])) == "GeomTile"), 2L)
    # On the row of one subject.
    events$id <- "a"
    ld <- layer_data(swim(visits, "visit", events = events), 4L)
    expect_equal(as.numeric(ld$xmin), c(1.5, 3.5))
    # Lanes keep their bands from visit to visit.
    lane <- swim(visits, "visit", events = events, layout = "lane")
    expect_equal(as.numeric(layer_data(lane, 1L)$xmin), c(2, 4))
    expect_equal(as.numeric(layer_data(lane, 1L)$xmax), c(3, 4))
})

test_that("tiles can be split into panels", {
    p <- swim(toy, "t") + facet_wrap(vars(arm))
    expect_equal(as.vector(table(tiles(p)$PANEL)), c(3, 3))
    # Panel x has row a alone, panel y rows c and b.
    p <- swim(toy, "t") + facet_wrap(vars(arm), scales = "free_y")
    ld <- tiles(p, 2L)
    expect_equal(tapply(as.numeric(ld$ymin) + 0.4, ld$PANEL, max),
        c(1, 2), ignore_attr = TRUE)
})

test_that("layout is checked and lanes stay the default", {
    expect_error(swim(toy, "t", colour.by = NULL),
        "layout = 'tile' requires 'colour.by'")
    expect_error(swim(toy, "t", layout = "bar"), "should be one of")
    lane <- suppressWarnings(plotSwimmer(toy, "t", "id",
        colour.by = "state"))
    expect_identical(geoms(lane), c("GeomLine", "GeomPoint"))
    expect_identical(lane$labels$colour, "state")
    lane <- swim(toy, "t", layout = "lane", colour = "red")
    expect_identical(unique(layer_data(lane, 2L)$colour), "red")

    mae <- MultiAssayExperiment::MultiAssayExperiment(
        list(e = SummarizedExperiment(matrix(1, 1L, 2L,
            dimnames = list("f", c("p1", "p2"))))),
        colData = DataFrame(id = "s", t = 1:2, row.names = c("p1", "p2")))
    expect_error(plotSwimmer(mae, "t", "id", layout = "tile"),
        "'layout' is not available")
})
