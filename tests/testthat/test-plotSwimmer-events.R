library(SummarizedExperiment)
library(ggplot2)

# Three subjects with uneven times. a and b start at 0 and b has the longer
# follow-up, so the rows are c, a, b from bottom to top.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 7L)),
    colData = DataFrame(
        id = c("b", "a", "c", "a", "b", "a", "c"),
        t = c(10, 6, 4, 0, 0, 2, 8),
        state = c("B", "A", "A", "A", "A", "B", "B")))

geoms <- function(p) {
    unname(vapply(p$layers, function(l) class(l$geom)[1L], character(1)))
}

# What the only layer of a geom draws: its data and the number of lines,
# after ggplot2 has left out those with missing values.
drawn_lines <- function(p) {
    i <- which(geoms(p) == "GeomVline")
    list(data = layer_data(p, i), n = length(layer_grob(p, i)[[1L]]$x0))
}

test_that("lanes draw the lines of events without a label", {
    events <- data.frame(start = c(1, 3, 5), label = c("visit", NA, "drug"))
    for (none in c(NA, "")) {
        events$label[2L] <- none
        p <- plotSwimmer(toy, "t", "id", events = events)
        expect_no_warning(line <- drawn_lines(p))
        expect_identical(line$n, 3L)
        expect_equal(line$data$xintercept, c(1, 3, 5))
        # Three line types, none of them invisible.
        expect_false(anyNA(line$data$linetype))
        expect_false("blank" %in% line$data$linetype)
        expect_length(unique(line$data$linetype), 3L)
        # The last key of the legend names it.
        expect_identical(
            p$scales$get_scales("linetype")$get_labels(),
            c("drug", "visit", "no label"))
    }
})

test_that("lanes draw events when no event has a label", {
    for (none in c(NA_character_, "")) {
        p <- plotSwimmer(toy, "t", "id",
            events = data.frame(start = c(1, 3), label = none))
        expect_no_warning(line <- drawn_lines(p))
        expect_identical(line$n, 2L)
        expect_identical(unique(line$data$linetype), "dashed")
        expect_null(p$scales$get_scales("linetype"))
    }
})

test_that("events without a label give no warning where labels are text", {
    events <- data.frame(start = c(1, 3), label = c("visit", NA))
    p <- plotTrend(toy, "t", "t", "id", events = events)
    expect_no_warning(ggplotGrob(p))
    expect_identical(drawn_lines(p)$n, 2L)
    text <- layer_data(p, which(geoms(p) == "GeomText"))
    expect_identical(as.character(text$label), "visit")

    p <- plotProfiles(toy, "t", "id", events = events)
    expect_no_warning(ggplotGrob(p))
})
