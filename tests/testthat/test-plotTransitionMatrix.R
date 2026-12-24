library(SummarizedExperiment)
library(ggplot2)

# Two subjects: s1 goes A, A, B; s2 goes B, NA, A, A.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 7L)),
    colData = DataFrame(
        id = c("s1", "s1", "s1", "s2", "s2", "s2", "s2"),
        t = c(1, 2, 3, 1, 2, 3, 4),
        state = c("A", "A", "B", "B", NA, "A", "A"),
        arm = c("x", "x", "x", "y", "y", "y", "y")))
cell <- function(df, from, to, col = "n") {
    df[[col]][df$from == from & df$to == to]
}

test_that("plotTransitionMatrix checks its arguments", {
    expect_error(plotTransitionMatrix(toy, "state", "t", group = NULL),
        "'group'")
    expect_error(plotTransitionMatrix(toy, "none", "t", "id"), "state.col")
    expect_error(plotTransitionMatrix(toy, "t", "t", "id"), "factor")
    expect_error(plotTransitionMatrix(toy, "state", "t", "id",
        as.relative = "row"), "'as.relative'")
    toy$state <- NA_character_
    expect_error(plotTransitionMatrix(toy, "state", "t", "id"),
        "consecutive")
})

test_that("plotTransitionMatrix counts transitions within subjects", {
    df <- plotTransitionMatrix(toy, "state", "t", "id",
        as.relative = FALSE)$data
    # A->A twice (s1, s2), A->B once; B->NA and NA->A are skipped, and
    # s1's last B does not lead into s2.
    expect_identical(cell(df, "A", "A"), 2L)
    expect_identical(cell(df, "A", "B"), 1L)
    expect_identical(cell(df, "B", "A"), 0L)
    expect_identical(sum(df$n), 3L)
})

test_that("plotTransitionMatrix shows shares of each row", {
    df <- plotTransitionMatrix(toy, "state", "t", "id")$data
    expect_equal(cell(df, "A", "A", "value"), 2 / 3)
    expect_equal(cell(df, "A", "B", "value"), 1 / 3)
    expect_true(all(is.na(df$value[df$from == "B"])))
    expect_identical(cell(df, "A", "A", ".label"), "0.67")
})

test_that("plotTransitionMatrix splits panels by facet.by", {
    p <- plotTransitionMatrix(toy, "state", "t", "id", as.relative = FALSE,
        facet.by = "arm")
    df <- p$data
    expect_identical(cell(df[df$arm == "x", ], "A", "A"), 1L)
    expect_identical(cell(df[df$arm == "y", ], "A", "A"), 1L)
    expect_s3_class(p$facet, "FacetWrap")
    # Each transition takes the arm of its later sample.
    toy$arm[3L] <- "z"
    df <- plotTransitionMatrix(toy, "state", "t", "id", as.relative = FALSE,
        facet.by = "arm")$data
    expect_identical(cell(df[df$arm == "z", ], "A", "B"), 1L)
    expect_identical(cell(df[df$arm == "x", ], "A", "B"), 0L)
})

test_that("plotTransitionMatrix keeps factor levels", {
    toy$state <- factor(toy$state, levels = c("B", "A", "C"))
    df <- plotTransitionMatrix(toy, "state", "t", "id")$data
    expect_identical(levels(df$from), c("B", "A", "C"))
    expect_identical(nrow(df), 9L)
})

test_that("plotTransitionMatrix skips transitions across gaps", {
    # s1 misses visit v3: its B at v4 does not follow A at v2.
    toy$v <- factor(c("v1", "v2", "v4", "v1", "v2", "v3", "v4"),
        levels = paste0("v", 1:4))
    df <- plotTransitionMatrix(toy, "state", "v", "id",
        as.relative = FALSE)$data
    expect_identical(cell(df, "A", "B"), 0L)
    expect_identical(sum(df$n), 2L)
    df <- plotTransitionMatrix(toy, "state", "v", "id", as.relative = FALSE,
        max.gap = 2)$data
    expect_identical(cell(df, "A", "B"), 1L)
    # Numeric times are skipped only beyond max.gap.
    toy$t <- c(1, 2, 9, 1, 2, 3, 4)
    df <- plotTransitionMatrix(toy, "state", "t", "id", as.relative = FALSE,
        max.gap = 3)$data
    expect_identical(cell(df, "A", "B"), 0L)
    expect_error(plotTransitionMatrix(toy, "state", "t", "id", max.gap = 0),
        "'max.gap'")
})

test_that("plotTransitionMatrix fills shares on the sequential scale", {
    p <- plotTransitionMatrix(toy, "state", "t", "id")
    ld <- layer_data(p, 1L)
    # Rows without transitions (from B) are NA and grey.
    expect_true(all(ld$fill[is.na(p$data$value)] == "grey50"))
    expect_identical(ld$fill[which.max(p$data$value)], "#FDE725")
    expect_identical(p$theme$legend.position, "bottom")
})

test_that("plotTransitionMatrix draws transitions as a graph", {
    expect_error(plotTransitionMatrix(toy, "state", "t", "id",
        layout = "net"), "'arg'")
    p <- plotTransitionMatrix(toy, "state", "t", "id", layout = "graph")
    # One arrow, A to B, with the share 1/3 of transitions from A
    arrows <- layer_data(p, 1L)
    expect_identical(nrow(arrows), 1L)
    expect_equal(p$layers[[1L]]$data$value, 1 / 3)
    # A sits at the top and B at the bottom; the arrow stops short of both.
    expect_true(arrows$y < 1 && arrows$yend > -1 && arrows$y > arrows$yend)
    # States sized by the transitions from them, filled by the share that
    # stayed; B has no transitions from it.
    nodes <- p$layers[[2L]]$data
    expect_identical(as.character(nodes$from), "A")
    expect_identical(nodes$.out, 3L)
    expect_equal(nodes$.stay, 2 / 3)
    expect_setequal(layer_data(p, 3L)$label, c("A", "B"))
    # Counts per panel
    p <- plotTransitionMatrix(toy, "state", "t", "id", layout = "graph",
        as.relative = FALSE, facet.by = "arm")
    expect_identical(p$layers[[1L]]$data$value, 1L)
    expect_identical(as.character(p$layers[[1L]]$data$arm), "x")
    expect_s3_class(p$facet, "FacetWrap")
})

test_that("the graph has its legends at the right and shows whole names", {
    lv <- c("Bacteroides vulgatus et rel.",
        "Faecalibacterium prausnitzii et rel.",
        "Oscillospira guillermondii et rel.", "Other",
        "Prevotella melaninogenica et rel.")
    # Every state is followed by every other one, and once by itself.
    pairs <- expand.grid(from = lv, to = lv, stringsAsFactors = FALSE)
    long <- SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 2L * nrow(pairs))),
        colData = DataFrame(id = rep(seq_len(nrow(pairs)), each = 2L),
            t = rep(1:2, nrow(pairs)),
            state = as.vector(t(as.matrix(pairs)))))
    graph <- function() {
        plotTransitionMatrix(long, "state", "t", "id", layout = "graph")
    }
    mm <- function(u) grid::convertUnit(sum(u), "mm", valueOnly = TRUE)
    box <- function(g, side) {
        g$grobs[[which(g$layout$name == paste0("guide-box-", side))]]
    }
    # Width and height in mm and text size of a page and of a column
    for (page in list(c(183, 113, 11), c(89, 70, 7))) {
        old <- theme_set(theme_bw(page[3L]))
        grDevices::pdf(NULL, width = page[1L] / 25.4,
            height = page[2L] / 25.4)
        p <- graph()
        g <- ggplotGrob(p)
        range <- ggplot_build(p)$layout$panel_params[[1L]]
        names <- layer_data(p, 3L)
        # The panel gets what the other parts leave, with equal axes.
        room <- page[1:2] - c(mm(g$widths), mm(g$heights))
        scale <- min(room / c(diff(range$x.range), diff(range$y.range)))
        text <- lapply(seq_len(nrow(names)), function(i) {
            grid::textGrob(names$label[i], gp = grid::gpar(
                fontsize = names$size[i] * .pt, lineheight = 1.2))
        })
        w <- vapply(text, function(x) mm(grid::grobWidth(x)), 1) / scale
        h <- vapply(text, function(x) mm(grid::grobHeight(x)), 1) / scale
        legend <- mm(box(g, "right")$heights)
        grDevices::dev.off()
        theme_set(old)

        expect_gt(min(names$x - names$hjust * w), range$x.range[1L])
        expect_lt(max(names$x + (1 - names$hjust) * w), range$x.range[2L])
        expect_gt(min(names$y - names$vjust * h), range$y.range[1L])
        expect_lt(max(names$y + (1 - names$vjust) * h), range$y.range[2L])
        expect_gt(legend, 0)
        expect_lt(legend, room[2L])
    }
    expect_identical(graph()$theme$legend.position, "right")
    # The position of the user wins.
    p <- graph() + theme(legend.position = "bottom")
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    g <- ggplotGrob(p)
    expect_gt(mm(box(g, "bottom")$heights), 0)
    expect_true(inherits(box(g, "right"), "zeroGrob"))
})
