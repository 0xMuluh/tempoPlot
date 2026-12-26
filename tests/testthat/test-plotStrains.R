library(SummarizedExperiment)
library(ggplot2)

# One character per visit: a letter is a strain, "?" is present without a
# call, "-" is not detected and a space is no sample.
strain_se <- function(..., species = "sp") {
    rows <- list(...)
    n <- nchar(rows[[1L]][[1L]])
    ids <- names(rows[[1L]])
    code <- do.call(rbind, lapply(rows, function(r)
        unlist(strsplit(unname(r), ""))))
    rownames(code) <- species
    strain <- code
    strain[code %in% c("?", "-", " ")] <- NA
    x <- SummarizedExperiment(
        list(counts = ifelse(code == "-", 0, 10), strain = strain),
        colData = DataFrame(id = rep(ids, each = n),
            t = rep(seq_len(n), length(ids)),
            visit = factor(rep(seq_len(n), length(ids)))))
    x[, code[1L, ] != " "]
}
toy <- strain_se(c(s1 = "AAB?A", s2 = "A-A  ", s3 = "A A  "))

plot_toy <- function(x = toy, time.col = "visit", features = "sp", ...) {
    plotStrains(x, time.col, "id", features, ...)
}
layers_of <- function(p, geom) {
    which(vapply(p$layers, function(l) inherits(l$geom, geom), logical(1L)))
}
# The strain points, and the marks of samples without a call.
calls <- function(p) {
    i <- layers_of(p, "GeomPoint")
    layer_data(p, i[length(i)])
}
others <- function(p) {
    d <- layer_data(p, layers_of(p, "GeomPoint")[1L])
    d$shape <- unname(d$shape)
    d
}
# All lines as x, xend, y and the line type.
lines_of <- function(p) {
    d <- do.call(rbind, lapply(layers_of(p, "GeomSegment"), function(i)
        layer_data(p, i)[c("x", "xend", "y", "linetype", "colour")]))
    d <- d[order(-d$y, d$x), ]
    data.frame(x = as.numeric(d$x), xend = as.numeric(d$xend),
        y = as.numeric(d$y), solid = d$linetype != "22", colour = d$colour)
}
titles <- function(p) levels(p$data$.panel)

test_that("plotStrains draws calls, samples without a call and no sample", {
    p <- plot_toy()
    d <- calls(p)
    expect_equal(nrow(d), 8L)
    expect_identical(unique(d$shape), 19)
    # s1 is on top, in row 3, as it is followed longest.
    o <- others(p)
    expect_equal(as.numeric(o$x), c(4, 2))
    expect_equal(as.numeric(o$y), c(3, 2))
    expect_equal(o$shape, c(21, 4))
    # Nothing at visit 2 of s3, in row 1.
    expect_equal(as.numeric(d$x[d$y == 1]), c(1, 3))
    # The key has an empty mark for no sample.
    scale <- p$scales$get_scales("shape")
    expect_identical(scale$get_limits(),
        c("not typed", "not detected", "blank: no sample"))
    expect_equal(scale$map("blank: no sample"), 32, ignore_attr = TRUE)
    key <- get_guide_data(p, "shape")
    expect_equal(key$shape, c(21, 4, 32), ignore_attr = TRUE)
})

test_that("plotStrains joins the same strain, dashed when interrupted", {
    p <- plot_toy()
    d <- lines_of(p)
    # s1: 1-2 and 2-5 in the upper lane; s2: 1-3; s3: none.
    expect_equal(d$x, c(1, 2, 1))
    expect_equal(d$xend, c(2, 5, 3))
    expect_equal(d$y, c(3.3, 3.3, 2))
    expect_identical(d$solid, c(TRUE, FALSE, FALSE))
    expect_match(p$labels$caption, "No line crosses a visit without")
    # A gap of two visits is allowed: s3 gets a solid line.
    p <- plot_toy(max.gap = 2)
    d <- lines_of(p)
    expect_equal(d$x, c(1, 2, 1, 1))
    expect_equal(d$xend, c(2, 5, 3, 3))
    expect_identical(d$solid, c(TRUE, FALSE, FALSE, TRUE))
    expect_match(p$labels$caption, "more than 2 visits apart")
})

test_that("plotStrains counts the strain changes", {
    # A to B and B to A in s1.
    expect_identical(titles(plot_toy()), "sp\n2 strain changes in 3 subjects")
    # A change across a gap counts, one subject and one change.
    expect_identical(titles(plot_toy(strain_se(c(s1 = "A  BB")))),
        "sp\n1 strain change in 1 subject")
    expect_identical(titles(plot_toy(strain_se(c(s1 = "AA", s2 = "BB")))),
        "sp\n0 strain changes in 2 subjects")
})

test_that("plotStrains orders lanes and colours by first appearance", {
    d <- calls(plot_toy())
    s1 <- d[d$y > 2.5, ]
    s1 <- s1[order(s1$x), ]
    expect_equal(as.numeric(s1$y), c(3.3, 3.3, 2.7, 3.3))
    expect_identical(s1$colour, .okabe_ito[c(1, 1, 2, 1)])
    # Other names, in another alphabetical order, change nothing.
    x <- toy
    assay(x, "strain")[] <- c(A = "z", B = "a")[assay(x, "strain")]
    expect_equal(calls(plot_toy(x)), d)
    expect_equal(lines_of(plot_toy(x)), lines_of(plot_toy()))
    # Three strains have three lanes, and the third of four lines is free.
    p <- plot_toy(strain_se(c(s1 = "CBAAB")))
    expect_equal(as.numeric(calls(p)$y), c(1.3, 1.1, 0.7, 0.7, 1.1))
    expect_identical(p$scales$get_scales("colour")$get_limits(),
        c("1st", "2nd", "3rd"))
})

test_that("plotStrains draws samples without a call on no strain's lane", {
    p <- plot_toy(strain_se(c(s1 = "ABC?C")))
    expect_equal(as.numeric(calls(p)$y), c(1.3, 1.1, 0.7, 0.7))
    expect_equal(as.numeric(others(p)$x), 4)
    expect_equal(as.numeric(others(p)$y), 0.9)
    p <- plot_toy(strain_se(c(s1 = "ABCD-D")))
    expect_equal(as.numeric(calls(p)$y), c(1.3, 1.15, 0.85, 0.7, 0.7))
    expect_equal(as.numeric(others(p)$y), 1)
    # The lanes and the free line are evenly spaced over the row.
    for (n in 2:12) {
        y <- .lane_offset(c(seq_len(n), NA), rep(n, n + 1))
        expect_equal(sort(y), seq(-0.3, 0.3, length.out = n + 1))
        expect_false(is.unsorted(-y[seq_len(n)]))
    }
})

test_that("plotStrains colours strains by the partner", {
    x <- toy
    x$partner <- ifelse(x$id == "s1", "s2", NA)
    expect_message(p <- plot_toy(x, partner.col = "partner"),
        "Subjects without a partner, left out: 1.")
    d <- p$data[order(p$data$visit), ]
    expect_identical(unique(d$id), "s1")
    expect_identical(d$.colour, c("partner's strain", "partner's strain",
        "other strain", "partner's strain"))
    expect_identical(p$scales$get_scales("colour")$get_limits(),
        c("partner's strain", "other strain"))
    expect_identical(calls(p)$colour, .okabe_ito[c(1, 1, 2, 1)])

    # The lanes stay those of the order of appearance. Partners need no time,
    # and one without a call, not typed or not detected, has its own colour.
    x <- strain_se(c(a = "AB", b = "CC", m = "BB", n = "?-"))
    x$t[x$id %in% c("m", "n")] <- NA
    x$partner <- c(a = "m", b = "n")[x$id]
    p <- plot_toy(x, "t", partner.col = "partner")
    d <- p$data[order(p$data$id, p$data$t), ]
    expect_identical(d$.colour, c("other strain", "partner's strain",
        "partner: no strain call", "partner: no strain call"))
    expect_equal(d$.offset, c(0.3, -0.3, 0, 0))
    grey <- calls(p)$colour[calls(p)$y == 1]
    expect_identical(unique(grey), .na_colour)
})

test_that("plotStrains without abundances has one mark for no call", {
    p <- plot_toy(assay.type = NULL)
    expect_equal(others(p)$shape, c(21, 21))
    expect_identical(p$scales$get_scales("shape")$get_limits(),
        c("not typed or not detected", "blank: no sample"))
    # The lines do not depend on the abundances.
    expect_equal(lines_of(p), lines_of(plot_toy()))
    # An abundance of NA is no proof of absence.
    x <- toy
    assay(x, "counts")[] <- NA_real_
    expect_equal(others(plot_toy(x))$shape, c(21, 21))
})

test_that("plotStrains does not depend on the order of the samples", {
    p <- plot_toy()
    set.seed(1)
    q <- plot_toy(toy[, sample(ncol(toy))])
    expect_equal(calls(q), calls(p))
    expect_equal(others(q), others(p))
    expect_equal(lines_of(q), lines_of(p))
    expect_identical(titles(q), titles(p))
})

test_that("plotStrains breaks lines at gaps in numbers, dates and hours", {
    x <- strain_se(c(s1 = "AAAA"))
    x$t <- c(0, 1, 5, 6)
    expect_equal(lines_of(plot_toy(x, "t"))$x, c(0, 1, 5))
    p <- plot_toy(x, "t", max.gap = 3)
    expect_equal(lines_of(p)$x, c(0, 5))
    expect_match(p$labels$caption, "more than 3 apart in 't'\\.")
    x$date <- as.Date("2024-02-27") + x$t
    p <- plot_toy(x, "date", max.gap = 3)
    expect_equal(lines_of(p)$x, as.numeric(x$date[c(1, 3)]))
    expect_match(p$labels$caption, "more than 3 days apart")
    x$hour <- as.POSIXct("2024-02-27", tz = "UTC") + 3600 * x$t
    p <- plot_toy(x, "hour", max.gap = 3)
    expect_equal(lines_of(p)$x, as.numeric(x$hour[c(1, 3)]))
    expect_match(p$labels$caption, "more than 3 hours apart")
    # A dashed line does not cross a gap either: 1 to 6 crosses 1-5.
    y <- strain_se(c(s1 = "AA?A"))
    y$t <- x$t
    expect_equal(lines_of(plot_toy(y, "t"))$solid, c(TRUE, FALSE))
    expect_equal(lines_of(plot_toy(y, "t", max.gap = 3))$x, 0)
})

test_that("plotStrains has one panel per species with its own subjects", {
    x <- strain_se(c(a = "AB", b = "CC"), c(a = "DD", b = "EF"),
        species = c("one", "two"))
    p <- plot_toy(x, features = c("two", "one"))
    expect_identical(titles(p), c("two\n1 strain change in 2 subjects",
        "one\n1 strain change in 2 subjects"))
    expect_false(p$facet$params$free$y)

    # b has no strain of two: its row is left out of that panel only.
    x <- strain_se(c(a = "AB", b = "CC"), c(a = "DD", b = "?-"),
        species = c("one", "two"))
    expect_message(p <- plot_toy(x, features = c("one", "two")),
        "Subjects without a strain of 'two', left out of its panel: 1.")
    expect_identical(titles(p)[2L], "two\n0 strain changes in 1 subject")
    expect_true(p$facet$params$free$y)
    # Rows 2 and 1 in the first panel, 3 in the second; one line, between
    # the two rows of the first.
    rows <- unique(p$data[c("id", ".row")])
    expect_identical(as.character(rows$id), c("a", "b", "a"))
    expect_equal(rows$.row, c(2, 1, 3))
    d <- layer_data(p, layers_of(p, "GeomHline"))
    expect_equal(d$yintercept, 1.5)
    expect_equal(as.integer(d$PANEL), 1L)
    labels <- lapply(ggplot_build(p)$layout$panel_params, function(v) {
        lab <- v$y$get_labels()
        sort(lab[!is.na(lab)])
    })
    expect_identical(labels, list(c("a", "b"), "a"))
    # With all samples typed, there is no legend of the other marks.
    expect_length(layers_of(p, "GeomPoint"), 1L)
    expect_null(p$scales$get_scales("shape"))
    expect_match(p$labels$caption, "Blank: no sample")
})

test_that("plotStrains has no panel for a species without a strain call", {
    x <- strain_se(c(a = "AB", b = "CC"), c(a = "??", b = "?-"),
        species = c("one", "two"))
    text <- capture_messages(p <- plot_toy(x, features = c("two", "one")))
    expect_identical(text,
        "No strain of 'two' in the subjects drawn: no panel.\n")
    expect_identical(titles(p), "one\n1 strain change in 2 subjects")
})

test_that("plotStrains draws a single visit without lines", {
    x <- strain_se(c(a = "A", b = "A", c = "A"))
    expect_warning(p <- plot_toy(x), "3 subjects with a single sample")
    expect_equal(sort(as.numeric(calls(p)$y)), 1:3)
    expect_length(layers_of(p, "GeomSegment"), 0L)
    expect_identical(titles(p), "sp\n0 strain changes in 3 subjects")
})

test_that("plotStrains draws one subject and keeps the level order", {
    p <- plot_toy(toy[, toy$id == "s1"])
    expect_equal(nrow(calls(p)), 4L)
    # Subjects with equal times are in the order of the factor.
    x <- strain_se(c(a = "AA", b = "AA", c = "AA"))
    x$id <- factor(x$id, levels = c("c", "a", "b"))
    p <- plot_toy(x)
    top <- unique(p$data[c("id", ".row")])
    expect_identical(as.character(top$id[order(-top$.row)]),
        c("c", "a", "b"))
    # The earliest first sample is on top, then the longest follow-up. Samples
    # without a call count: c starts at visit 1, and a is followed longest.
    p <- plot_toy(strain_se(c(a = " AAAA", b = "AA   ", c = "-AA  ")))
    top <- unique(p$data[c("id", ".row")])
    expect_identical(as.character(top$id[order(-top$.row)]),
        c("c", "b", "a"))
    expect_identical(unique(calls(plot_toy(x, colour = "red"))$colour),
        "red")
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    expect_s3_class(ggplotGrob(plot_toy()), "gtable")
})

test_that("plotStrains takes empty names as no call and uses detection", {
    x <- toy
    assay(x, "strain")[is.na(assay(x, "strain"))] <- ""
    expect_equal(others(plot_toy(x)), others(plot_toy()))
    # All abundances are 10 or 0, so the eight calls are doubtful.
    expect_message(p <- plot_toy(detection = 10),
        "not above 'detection', drawn as strains: 8.")
    expect_equal(nrow(calls(p)), 8L)
    expect_equal(others(p)$shape, c(4, 4))
})

test_that("plotStrains checks its input", {
    expect_error(plotStrains(toy, "visit", "id"), "'features' must name")
    expect_error(plot_toy(features = "none"), "'features' must be row names")
    expect_error(plot_toy(features = character()), "at least one row")
    expect_error(plot_toy(strain.type = "none"), "'strain.type' must be one")
    expect_error(plot_toy(strain.type = "counts"), "must be character")
    expect_error(plot_toy(assay.type = "none"), "'assay.type' must be one")
    expect_error(plot_toy(assay.type = "strain"), "must be numeric")
    expect_error(plot_toy(partner.col = "none"), "'partner.col'")
    expect_error(plot_toy(max.gap = 0), "'max.gap'")
    x <- toy
    x$t[2L] <- 1L
    expect_error(plot_toy(x, "t"),
        "duplicated subject-time pairs; 1 found, the first for 's1' at 1")
    x <- toy
    assay(x, "counts")[1L, 1L] <- -1
    expect_error(plot_toy(x), "non-negative")
    x <- toy
    assay(x, "strain")[] <- NA_character_
    expect_error(suppressMessages(plot_toy(x)), "No sample has a strain")
    many <- strain_se(c(s1 = "ABCDEFGHIJKLM"))
    expect_error(plot_toy(many, "t"), "'s1' has 13 strains of 'sp'")
    expect_warning(p <- plot_toy(many[, 1:12], "t"), "the same strain twice")
    expect_length(unique(calls(p)$colour), 12L)
})

test_that("plotStrains warns when there is too much to read", {
    ids <- paste0("s", 1:41)
    x <- strain_se(setNames(rep("AA", 41L), ids))
    expect_warning(plot_toy(x), "41 subjects are too many to read")
    x <- do.call(strain_se, c(rep(list(c(s1 = "AA")), 7L),
        list(species = paste0("f", 1:7))))
    expect_warning(plot_toy(x, features = rownames(x)), "7 species")
})

test_that("plotStrains takes one experiment of a MultiAssayExperiment", {
    x <- toy
    colnames(x) <- paste0("c", seq_len(ncol(x)))
    se <- x
    colData(se) <- DataFrame(row.names = colnames(x))
    mae <- MultiAssayExperiment::MultiAssayExperiment(list(e = se),
        colData = colData(x))
    p <- plotStrains(mae, "visit", "id", "sp", experiment = "e")
    expect_equal(calls(p), calls(plot_toy(x)))
})

test_that("plotStrains separates the rows of the subjects", {
    d <- layer_data(plot_toy(), layers_of(plot_toy(), "GeomHline"))
    expect_equal(sort(d$yintercept), c(1.5, 2.5))
    # The outer lanes are clear of the panel edge.
    range <- ggplot_build(plot_toy())$layout$panel_params[[1L]]$y.range
    expect_equal(range, c(0.4, 3.6))
    expect_length(layers_of(plot_toy(toy[, toy$id == "s2"]), "GeomHline"),
        0L)
})
