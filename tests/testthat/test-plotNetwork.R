library(SummarizedExperiment)
library(SingleCellExperiment)
library(ggplot2)

toy <- SingleCellExperiment(assays = list(counts = matrix(1, 3L, 2L,
    dimnames = list(c("a", "b", "c"), c("s1", "s2")))))
S4Vectors::metadata(toy)$e <- data.frame(
    from = c("a", "b", "a", "a"), to = c("b", "c", "b", "c"),
    weight = c(0.8, -0.5, 0.7, 0.9), t = c("t1", "t1", "t2", "t2"))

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

test_that("plotNetwork checks its arguments", {
    skip_if_not_installed("igraph")
    expect_error(plotNetwork(toy, "none"), "'edges'")
    expect_error(plotNetwork(toy, "e", split.by = "none"), "'split.by'")
    expect_error(plotNetwork(toy, "e", diff = TRUE), "two levels")
})

test_that("plotNetwork draws edges from metadata in panels", {
    skip_if_not_installed("igraph")
    p <- plotNetwork(toy, "e", split.by = "t")
    df <- p$layers[[1L]]$data
    expect_identical(nrow(df), 4L)
    expect_identical(as.character(df$.sign), c("positive", "negative",
        "positive", "positive"))
    # Negative blue and positive red, the ends of the scale of the matrix.
    expect_identical(layer_data(p)$colour,
        c("#B2182B", "#2166AC", "#B2182B", "#B2182B"))
    expect_identical(p$labels$linewidth, "|weight|")
    # The same node sits at the same place in every panel.
    a <- df[df$from == "a", ]
    expect_identical(length(unique(a$.x)), 1L)
    expect_s3_class(p$facet, "FacetWrap")
})

test_that("plotNetwork marks gained, lost and kept edges", {
    skip_if_not_installed("igraph")
    df <- plotNetwork(toy, "e", split.by = "t", diff = TRUE)$layers[[1L]]$data
    ch <- setNames(as.character(df$.change), paste(df$from, df$to))
    expect_identical(ch[["a b"]], "kept")
    expect_identical(ch[["b c"]], "only t1")
    expect_identical(ch[["a c"]], "only t2")
    expect_identical(nrow(df), 3L)
})

test_that("plotNetwork reads rowPairs", {
    skip_if_not_installed("igraph")
    rowPair(toy, "net") <- S4Vectors::SelfHits(c(1L, 2L), c(2L, 3L),
        nnode = 3L, value = c(0.5, -0.2))
    df <- plotNetwork(toy, "net")$layers[[1L]]$data
    expect_identical(paste(df$from, df$to), c("a b", "b c"))
    expect_equal(df$weight, c(0.5, -0.2))
})

test_that("plotNetwork matches undirected edges in either orientation", {
    skip_if_not_installed("igraph")
    rev <- toy
    S4Vectors::metadata(rev)$e$from[3:4] <- c("b", "c")
    S4Vectors::metadata(rev)$e$to[3:4] <- c("a", "a")
    df <- plotNetwork(rev, "e", split.by = "t", diff = TRUE)$layers[[1L]]$data
    ch <- setNames(as.character(df$.change), paste(df$from, df$to))
    expect_identical(ch[["a b"]], "kept")
    expect_identical(nrow(df), 3L)
    # Directed, b -> a is a different edge from a -> b.
    df <- plotNetwork(rev, "e", split.by = "t", diff = TRUE,
        directed = TRUE)$layers[[1L]]$data
    expect_identical(nrow(df), 4L)
    expect_identical(as.character(df$.change[df$from == "b" &
        df$to == "a"]), "only t2")
})

test_that("plotNetwork draws arrows and self-loops of directed edges", {
    skip_if_not_installed("igraph")
    S4Vectors::metadata(toy)$m <- data.frame(from = c("a", "a", "b"),
        to = c("a", "b", "a"), weight = c(5, 2, 1))
    p <- plotNetwork(toy, "m", directed = TRUE)
    expect_false(is.null(p$layers[[1L]]$geom_params$arrow))
    expect_identical(paste(p$layers[[1L]]$data$from, p$layers[[1L]]$data$to),
        c("a b", "b a"))
    loop <- p$layers[[2L]]$data
    expect_identical(class(p$layers[[2L]]$geom)[1L], "GeomPoint")
    expect_identical(c(loop$from, loop$to), c("a", "a"))
    expect_null(plotNetwork(toy, "e")$layers[[1L]]$geom_params$arrow)
})

test_that("plotNetwork names nodes of unnamed colPairs by index", {
    skip_if_not_installed("igraph")
    colnames(toy) <- NULL
    colPair(toy, "net") <- S4Vectors::SelfHits(1L, 2L, nnode = 2L)
    df <- plotNetwork(toy, "net")$layers[[1L]]$data
    expect_identical(c(df$from, df$to), c("1", "2"))
})

test_that("plotNetwork draws a symmetric matrix of undirected edges", {
    p <- plotNetwork(toy, "e", split.by = "t", layout = "matrix")
    df <- p$data
    # t1 has a-b and b-c, t2 a-b and a-c: each filled in both orientations.
    expect_setequal(paste(df$.split, df$from, df$to), c("t1 a b", "t1 b a",
        "t1 b c", "t1 c b", "t2 a b", "t2 b a", "t2 a c", "t2 c a"))
    expect_equal(df$weight[df$.split == "t1" & df$from == "c"], -0.5)
    expect_s3_class(p$facet, "FacetWrap")
    # Nodes sorted by name: a in the first column and the top row.
    expect_identical(p$scales$get_scales("x")$get_limits(), c("a", "b", "c"))
    expect_identical(p$scales$get_scales("y")$get_limits(), c("c", "b", "a"))
    # Negative blue, positive red.
    ld <- layer_data(p)
    rgb <- col2rgb(ld$fill[df$weight == -0.5])
    expect_true(all(rgb["blue", ] > rgb["red", ]))
    rgb <- col2rgb(ld$fill[which.max(df$weight)])
    expect_gt(rgb["red", 1L], rgb["blue", 1L])
    # A table listing both orientations collapses to one tile each.
    both <- toy
    S4Vectors::metadata(both)$e <- data.frame(from = c("a", "b"),
        to = c("b", "a"), weight = 0.3)
    expect_identical(nrow(plotNetwork(both, "e", layout = "matrix")$data), 2L)
})

test_that("plotNetwork matrix keeps directions and the diagonal", {
    # Illustrative interactions: self-limitation on the diagonal, a
    # inhibits b, b promotes a.
    S4Vectors::metadata(toy)$glv <- data.frame(from = c("a", "b", "a", "b"),
        to = c("a", "b", "b", "a"), weight = c(-1, -2, -0.5, 0.4),
        p = c(0.001, 0.2, 0.01, 0.3))
    p <- plotNetwork(toy, "glv", directed = TRUE, layout = "matrix",
        p.col = "p")
    df <- p$data
    expect_identical(nrow(df), 4L)
    expect_equal(df$weight[df$from == "b" & df$to == "a"], 0.4)
    expect_identical(sum(df$from == df$to), 2L)
    dots <- p$layers[[2L]]$data
    expect_identical(paste(dots$from, dots$to), c("a a", "a b"))
    expect_identical(p$labels$caption, "Dots: p < 0.05")
    expect_error(plotNetwork(toy, "glv", layout = "matrix", p.col = "from"),
        "'p.col'")
    expect_error(plotNetwork(toy, "glv", p.col = "p"), "layout")
    expect_error(plotNetwork(toy, "glv", layout = "matrix", p.col = "p",
        threshold = 2), "'threshold'")
    # Undirected, b-a and a-b are the same pair with two weights.
    expect_error(plotNetwork(toy, "glv", layout = "matrix"), "one row per")
})

test_that("plotNetwork matrix fills gained, lost and kept edges", {
    p <- plotNetwork(toy, "e", split.by = "t", diff = TRUE,
        layout = "matrix")
    ch <- setNames(as.character(p$data$.change),
        paste(p$data$from, p$data$to))
    expect_identical(ch[c("a b", "b a", "b c", "a c")],
        c(`a b` = "kept", `b a` = "kept", `b c` = "only t1",
            `a c` = "only t2"))
    expect_null(p$facet$params$facets)
    expect_identical(p$labels$fill, "t")
})

test_that("plotNetwork draws weights without a sign in grey", {
    skip_if_not_installed("igraph")
    S4Vectors::metadata(toy)$m <- data.frame(from = c("a", "a", "b", "c"),
        to = c("a", "b", "a", "c"), weight = c(5, 2, 1, 3))
    p <- plotNetwork(toy, "m", directed = TRUE)
    expect_true(all(layer_data(p, 1L)$colour == "grey40"))
    expect_true(all(layer_data(p, 2L)$colour == "grey40"))
    expect_null(p$scales$get_scales("colour"))
    expect_identical(p$labels$linewidth, "weight")
    # Rings are as wide as edges of their weight; 5 is the largest and 1
    # the smallest weight. The outline of a point is stroke * .stroke / 2.
    width <- layer_data(p, 1L)$linewidth
    ring <- layer_data(p, 2L)$stroke * .stroke / 2 / .pt
    expect_equal(width, c(0.6, 0.3))
    expect_equal(ring, c(1.5, 0.9))
    # Counts have whole numbers in the legend.
    breaks <- ggplot_build(p)$plot$scales$get_scales("linewidth")
    breaks <- breaks$get_breaks()
    breaks <- breaks[!is.na(breaks)]
    expect_equal(breaks, round(breaks))
    # With a negative weight anywhere, all edges show their sign.
    S4Vectors::metadata(toy)$m$weight[1L] <- -5
    p <- plotNetwork(toy, "m", directed = TRUE)
    expect_identical(layer_data(p, 2L)$colour, c("#2166AC", "#B2182B"))
    expect_true(all(layer_data(p, 1L)$colour == "#B2182B"))
})

test_that("directed edges end at the edge of their nodes", {
    skip_if_not_installed("igraph")
    S4Vectors::metadata(toy)$m <- data.frame(from = c("a", "a", "b", "b"),
        to = c("a", "b", "a", "c"), weight = c(5, 2, 1, 1))
    p <- plotNetwork(toy, "m", directed = TRUE)
    expect_identical(p$coordinates$ratio, 1)
    ring <- layer_data(p, 2L)
    # The radius of the ring of a, and of the points of b and c.
    r <- c(a = 0.375 * ring$size + 0.5 * ring$stroke,
        b = 0.375 * 2.5 + 0.25, c = 0.375 * 2.5 + 0.25)
    to <- p$layers[[1L]]$data$to
    for (width in c(40, 120)) {
        a <- arrows_mm(p, width)
        half <- a$linewidth * .pt / 96 * 25.4 / 2
        tip <- sqrt((a$x2 - a$to.x)^2 + (a$y2 - a$to.y)^2) - half
        expect_equal(tip, unname(r[to]) + 0.4, tolerance = 0.01)
        # a to b and b to a are two lines.
        expect_gt(sqrt((a$x1[1L] - a$x2[2L])^2 +
            (a$y1[1L] - a$y2[2L])^2), 1)
    }
})

test_that("plotNetwork marks edges that change sign", {
    skip_if_not_installed("igraph")
    # b-a has the opposite sign in t2, c-b the same.
    S4Vectors::metadata(toy)$s <- data.frame(
        from = c("a", "b", "a", "b", "c"), to = c("b", "c", "c", "a", "b"),
        weight = c(0.8, -0.5, 0.7, -0.6, -0.9),
        t = c("t1", "t1", "t1", "t2", "t2"))
    p <- plotNetwork(toy, "s", split.by = "t", diff = TRUE)
    df <- p$layers[[1L]]$data
    ch <- setNames(as.character(df$.change), paste(df$from, df$to))
    expect_identical(ch, c(`a b` = "sign changed", `b c` = "kept",
        `a c` = "only t1"))
    expect_identical(levels(df$.change), c("only t1", "only t2", "kept",
        "sign changed"))
    # The matrix has the same levels; without a change there are three.
    p <- plotNetwork(toy, "s", split.by = "t", diff = TRUE,
        layout = "matrix")
    expect_identical(as.character(p$data$.change[p$data$from == "b" &
        p$data$to == "a"]), "sign changed")
    p <- plotNetwork(toy, "e", split.by = "t", diff = TRUE)
    expect_identical(levels(p$layers[[1L]]$data$.change), c("only t1",
        "only t2", "kept"))
    # Zero has no sign: only b-c changes.
    S4Vectors::metadata(toy)$z <- data.frame(
        from = c("a", "b", "a"), to = c("b", "c", "c"),
        weight = c(0, 0.1, -0.2, -0.2, -0.1, 0),
        t = rep(c("t1", "t2"), each = 3L))
    p <- plotNetwork(toy, "z", split.by = "t", diff = TRUE)
    expect_identical(as.character(p$layers[[1L]]$data$.change),
        c("kept", "sign changed", "kept"))
})

test_that("plotNetwork matrix has upright names and no grid", {
    p <- plotNetwork(toy, "e", split.by = "t", layout = "matrix")
    expect_null(p$labels$x)
    expect_null(p$labels$y)
    expect_identical(p$theme$axis.text.x$angle, 90)
    expect_s3_class(p$theme$panel.grid, "element_blank")
    p <- plotNetwork(toy, "e", split.by = "t", layout = "matrix",
        directed = TRUE)
    expect_identical(c(p$labels$x, p$labels$y), c("to", "from"))
})

test_that("node names have a white halo", {
    skip_if_not_installed("igraph")
    p <- plotNetwork(toy, "e")
    names <- p$layers[[3L]]
    expect_identical(names$aes_params$bg.colour, "white")
    expect_identical(names$aes_params$bg.r, 0.15)
})

test_that("names of directed networks keep off the arrows", {
    skip_if_not_installed("igraph")
    genus <- c(B = "Bacteroides vulgatus et rel.",
        C = "Clostridium cellulosi et rel.",
        F = "Faecalibacterium prausnitzii et rel.",
        O = "Oscillospira guillermondii et rel.",
        P = "Prevotella melaninogenica et rel.",
        R = "Ruminococcus obeum et rel.",
        S = "Subdoligranulum variable at rel.")
    from <- c("B", "P", "F", "F", "B", "F", "R", "F", "O", "F", "S", "S",
        "C", "F", "P")
    to <- c("P", "B", "P", "B", "O", "R", "F", "O", "F", "S", "F", "C",
        "S", "F", "P")
    S4Vectors::metadata(toy)$m <- data.frame(from = genus[from],
        to = genus[to], weight = c(3, 2, 2, 2, 2, 4, 2, 2, 2, 5, 6, 2, 2,
        40, 20))
    # Sides (mm) of the names on the first panel, width mm wide.
    names_mm <- function(p, width) {
        panel <- ggplot_build(p)$layout$panel_params[[1L]]
        height <- width * diff(panel$y.range) / diff(panel$x.range)
        grob <- layer_grob(p, length(p$layers))[[1L]]
        grDevices::pdf(NULL)
        on.exit(grDevices::dev.off())
        grid::pushViewport(grid::viewport(width = grid::unit(width, "mm"),
            height = grid::unit(height, "mm")))
        text <- grid::makeContent(grob)$children
        text <- text[grepl("^textrepelgrob[0-9]+$", names(text))]
        side <- function(t, theta) {
            c(grid::convertX(grid::grobX(t, theta), "mm", TRUE),
                grid::convertY(grid::grobY(t, theta), "mm", TRUE))
        }
        do.call(rbind, lapply(text, function(t) {
            data.frame(left = side(t, "west")[1L],
                right = side(t, "east")[1L],
                bottom = side(t, "south")[2L],
                top = side(t, "north")[2L])
        }))
    }
    # Text of 11 pt on a page and of 7 pt in a column
    for (page in list(c(170, 11), c(85, 7))) {
        old <- theme_set(theme_bw(page[2L]))
        p <- plotNetwork(toy, "m", directed = TRUE)
        a <- arrows_mm(p, page[1L])
        box <- names_mm(p, page[1L])
        again <- names_mm(p, page[1L])
        theme_set(old)
        expect_identical(nrow(box), 7L)
        # Every drawing has the names at the same places.
        expect_identical(box, again)
        # From the tip of a head to its base, away from the node
        r <- sqrt((a$x2 - a$to.x)^2 + (a$y2 - a$to.y)^2)
        for (d in c(0, 1, 2) * page[2L] / 11) {
            x <- a$to.x + (a$x2 - a$to.x) * (r + d) / r
            y <- a$to.y + (a$y2 - a$to.y) * (r + d) / r
            hidden <- outer(x, box$left, ">") & outer(x, box$right, "<") &
                outer(y, box$bottom, ">") & outer(y, box$top, "<")
            expect_false(any(hidden))
        }
    }
    # Long names have several lines, and the network is wider than high.
    expect_true("Faecalibacterium\nprausnitzii et rel." %in%
        layer_data(p, length(p$layers))$label)
    nodes <- layer_data(p, 3L)
    expect_gt(diff(range(nodes$x)), diff(range(nodes$y)))
    expect_equal(cov(nodes$x, nodes$y), 0)
    # A name has the same start in every panel.
    p <- plotNetwork(toy, "e", split.by = "t", directed = TRUE)
    names <- layer_data(p, 3L)
    names <- split(names[c("x", "y", "label")], names$PANEL)
    expect_equal(names[[1L]], names[[2L]], ignore_attr = TRUE)
})
