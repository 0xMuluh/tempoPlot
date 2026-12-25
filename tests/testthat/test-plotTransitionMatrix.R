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

# Ends of the arrows (layer 1) of the first panel and the centres of the
# nodes they join, in mm, when the panel is width mm wide.
arrows_mm <- function(p, width) {
    panel <- ggplot_build(p)$layout$panel_params[[1L]]
    x <- panel$x.range
    y <- panel$y.range
    scale <- width / diff(x)
    grob <- layer_grob(p, 1L)[[1L]]
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grid::pushViewport(grid::viewport(width = grid::unit(width, "mm"),
        height = grid::unit(scale * diff(y), "mm")))
    d <- layer_data(p, 1L)
    # Thick arrows are drawn first, each after its white outline.
    drawn <- 2L * order(order(-d$linewidth))
    mm <- function(u, convert) convert(u, "mm", valueOnly = TRUE)[drawn]
    data.frame(linewidth = d$linewidth,
        x1 = mm(grob$x1, grid::convertX), y1 = mm(grob$y1, grid::convertY),
        x2 = mm(grob$x2, grid::convertX), y2 = mm(grob$y2, grid::convertY),
        from.x = (d$x - x[1L]) * scale, from.y = (d$y - y[1L]) * scale,
        to.x = (d$xend - x[1L]) * scale, to.y = (d$yend - y[1L]) * scale)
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
    # A sits at the top and B at the bottom.
    expect_equal(c(arrows$y, arrows$yend), c(1, -1))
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
        expect_true(all(names$dx^2 + names$dy^2 > 1))
        # The panel gets what the other parts leave, with equal axes.
        room <- page[1:2] - c(mm(g$widths), mm(g$heights))
        scale <- min(room / c(diff(range$x.range), diff(range$y.range)))
        text <- lapply(seq_len(nrow(names)), function(i) {
            grid::textGrob(names$label[i], gp = grid::gpar(
                fontsize = names$size[i] * .pt, lineheight = 1.2))
        })
        w <- vapply(text, function(x) mm(grid::grobWidth(x)), 1) / scale
        h <- vapply(text, function(x) mm(grid::grobHeight(x)), 1) / scale
        # The names are moved away from the points by some mm.
        names$x <- names$x + names$dx / scale
        names$y <- names$y + names$dy / scale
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

test_that("arrows of the graph end at the edge of the states", {
    # A and B follow each other, and A follows itself five times.
    long <- SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 10L)),
        colData = DataFrame(id = rep(c("s1", "s2"), c(7L, 3L)),
            t = c(1:7, 1:3),
            state = c(rep("A", 6L), "B", "B", "A", "C")))
    p <- plotTransitionMatrix(long, "state", "t", "id", layout = "graph")
    # Transitions from A: 5 to A, 1 to B and 1 to C; from B: 1 to A.
    nodes <- layer_data(p, 2L)
    expect_equal(nodes$size, c(10, 10 * sqrt(1 / 7)))
    radius <- 0.375 * nodes$size + 0.5 * nodes$stroke
    edges <- p$layers[[1L]]$data
    pair <- paste(edges$from, edges$to)
    expect_setequal(pair, c("A B", "B A", "A C"))
    r <- c(A = radius[1L], B = radius[2L], C = 0)
    for (width in c(45, 130)) {
        a <- arrows_mm(p, width)
        half <- a$linewidth * .pt / 96 * 25.4 / 2
        tip <- sqrt((a$x2 - a$to.x)^2 + (a$y2 - a$to.y)^2) - half
        tail <- sqrt((a$x1 - a$from.x)^2 + (a$y1 - a$from.y)^2)
        # The space between arrow and state is the same at every size.
        expect_equal(tip, unname(r[as.character(edges$to)]) + 0.4,
            tolerance = 0.01)
        expect_equal(tail, unname(r[as.character(edges$from)]) + 0.4,
            tolerance = 0.01)
        # The two arrows between A and B are apart at both ends.
        ab <- a[pair == "A B", ]
        ba <- a[pair == "B A", ]
        expect_gt(sqrt((ab$x1 - ba$x2)^2 + (ab$y1 - ba$y2)^2), 0.9)
        expect_gt(sqrt((ab$x2 - ba$x1)^2 + (ab$y2 - ba$y1)^2), 0.9)
    }
    # Names stand 1 mm outside the radius of their state: A at the top, B at
    # the lower right and C, without a point, at the lower left.
    names <- layer_data(p, 3L)
    expect_equal(names$dx, c(0, 1, -1) * unname(r + 1),
        tolerance = 0.001)
    expect_equal(names$dy, c(1, -0.5, -0.5) * unname(r + 1),
        tolerance = 0.001)
    # Arguments of geom_curve() still apply.
    p <- plotTransitionMatrix(long, "state", "t", "id", layout = "graph",
        curvature = 0, colour = "red")
    expect_true(all(layer_data(p, 1L)$colour == "red"))
    a <- arrows_mm(p, 100)
    expect_equal(atan2(a$y2 - a$y1, a$x2 - a$x1),
        atan2(a$to.y - a$from.y, a$to.x - a$from.x))
})

test_that("the ends of the arrows at a state are apart", {
    lv <- LETTERS[1:5]
    pairs <- expand.grid(from = lv, to = lv, stringsAsFactors = FALSE)
    all <- SummarizedExperiment(
        assays = list(counts = matrix(1, 1L, 50L)),
        colData = DataFrame(id = rep(1:25, each = 2L), t = rep(1:2, 25L),
            state = as.vector(t(as.matrix(pairs)))))
    p <- plotTransitionMatrix(all, "state", "t", "id", layout = "graph")
    a <- arrows_mm(p, 100)
    edges <- p$layers[[1L]]$data
    from <- edges$from == "A"
    to <- edges$to == "A"
    ends <- c(atan2(a$y1 - a$from.y, a$x1 - a$from.x)[from],
        atan2(a$y2 - a$to.y, a$x2 - a$to.x)[to])
    # Four arrows leave A and four arrive, at least 18 degrees apart.
    expect_length(ends, 8L)
    expect_equal(min(diff(sort(ends))) * 180 / pi, 18)
    # Each arrow is drawn on a white outline, and all heads on top.
    red <- col2rgb(layer_grob(p, 1L)[[1L]]$gp$col)["red", ]
    expect_equal(unname(red), c(rep(c(255, 102), 20L), rep(102, 20L)))
})

test_that("rows of shares give the number of transitions", {
    rows <- function(p) {
        scale <- layer_scales(p)$y
        setNames(as.character(scale$get_labels()), scale$get_breaks())
    }
    p <- plotTransitionMatrix(toy, "state", "t", "id")
    expect_identical(rows(p), c(B = "B (n = 0)", A = "A (n = 3)"))
    expect_identical(p$labels$y, "state before")
    p <- plotTransitionMatrix(toy, "state", "t", "id", facet.by = "arm")
    expect_identical(rows(p), c(B = "B (n = 0, 0)", A = "A (n = 2, 1)"))
    expect_identical(p$labels$y, "state before (n: x, y)")
    # Counts need no totals; their legend has whole numbers only.
    p <- plotTransitionMatrix(toy, "state", "t", "id", as.relative = FALSE)
    expect_identical(rows(p), c(B = "B", A = "A"))
    breaks <- ggplot_build(p)$plot$scales$get_scales("fill")$get_breaks()
    breaks <- breaks[!is.na(breaks)]
    expect_equal(breaks, round(breaks))
})

test_that("panels follow the levels of facet.by", {
    toy$arm <- factor(toy$arm, levels = c("y", "x"))
    df <- plotTransitionMatrix(toy, "state", "t", "id",
        facet.by = "arm")$data
    expect_identical(levels(df$arm), c("y", "x"))
    # Transitions to a sample without a value are left out.
    toy$arm[toy$id == "s1"] <- NA
    expect_message(p <- plotTransitionMatrix(toy, "state", "t", "id",
        as.relative = FALSE, facet.by = "arm"), "Removed 3 samples")
    expect_identical(sum(p$data$n), 1L)
    toy$arm <- NA_character_
    expect_error(suppressMessages(plotTransitionMatrix(toy, "state", "t",
        "id", facet.by = "arm")), "a state and a value of 'arm'")
})
