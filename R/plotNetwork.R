#' Plot a network of features or samples
#'
#' \code{plotNetwork()} draws a node-edge graph from pairs stored in
#' \code{x}: feature pairs (\code{rowPair}), sample pairs (\code{colPair})
#' or an edge table in \code{metadata(x)}, such as transitions between
#' states or associations estimated in time windows.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object; for \code{rowPair} and \code{colPair} a
#'   \code{\link[SingleCellExperiment]{SingleCellExperiment}}.
#'
#' @param edges \code{Character scalar}. Specifies the edges: the name of a
#'   \code{rowPair} or \code{colPair} of \code{x}, or of a \code{data.frame}
#'   in \code{metadata(x)} with the columns \code{from} and \code{to},
#'   optionally \code{weight} and the \code{split.by} column.
#'
#' @param split.by \code{Character scalar}. Specifies a column of the edge
#'   table that splits the edges into panels, for example time windows,
#'   drawn with the same node positions. (Default: \code{NULL})
#'
#' @param diff \code{Logical scalar}. With a \code{split.by} of two levels,
#'   draws one network that marks the edges only in the first level
#'   (lost), only in the second (gained), in both (kept) or in both with
#'   weights of opposite sign (sign changed).
#'   (Default: \code{FALSE})
#'
#' @param directed \code{Logical scalar}. Whether edges point from
#'   \code{from} to \code{to}, such as transitions between states. Directed
#'   edges are drawn as curved arrows, one for each direction, and
#'   \code{diff} tells a-b from b-a; otherwise they are the same edge.
#'   (Default: \code{FALSE})
#'
#' @param layout \code{Character scalar}. Draws nodes joined by edges
#'   (\code{"graph"}) or a matrix of tiles, \code{from} in rows and
#'   \code{to} in columns (\code{"matrix"}). (Default: \code{"graph"})
#'
#' @param p.col \code{Character scalar}. With \code{layout = "matrix"}, a
#'   numeric column of the edge table holding p-values or adjusted
#'   p-values; tiles below \code{threshold} are marked with a dot.
#'   (Default: \code{NULL})
#'
#' @param threshold \code{Numeric scalar}. Significance level for
#'   \code{p.col}. (Default: \code{0.05})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_segment]{geom_segment}}, to
#'   \code{\link[ggplot2:geom_segment]{geom_curve}} for directed edges, or
#'   to \code{\link[ggplot2:geom_tile]{geom_tile}} for the matrix.
#'
#' @details
#' Requires igraph for the layout (Kamada-Kawai, which gives the same
#' positions on every run). The width of an edge follows the absolute value
#' of \code{weight}. Edges are blue below zero and red above, as in the
#' matrix, or all grey when no weight is negative. Self-loops (\code{from}
#' equal to \code{to}), such as staying in a state, are drawn as rings
#' around their node, as wide as an edge of the same weight. Node names are
#' drawn for up to 40 nodes. Where there is room, they keep off the nodes
#' and, with up to 40 directed edges, off the arrows; a grey line joins a
#' name that is moved away to its node. A directed network is turned so that
#' it is widest from left to right, and its long names have several lines.
#'
#' The matrix shows interaction strengths, such as those of a generalised
#' Lotka-Volterra model (Bucci et al. 2016, Fig. 4a,
#' \doi{10.1186/s13059-016-0980-6}). Tiles are filled by \code{weight},
#' blue below zero and red above, or by the change with \code{diff}.
#' Self-loops fill the diagonal; pairs without an edge stay blank. Nodes are
#' sorted by name in rows and columns, so a node keeps its place in every
#' panel. Undirected edges fill both a-b and b-a, so the matrix is
#' symmetric. The matrix does not need igraph.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @name plotNetwork
#'
#' @examples
#' # Correlations above 0.4 between 15 genera, in women and men
#' data("hitchip1006", package = "miaTime")
#' tse <- hitchip1006[, hitchip1006$time == 0 & !is.na(hitchip1006$sex)]
#' tse <- mia::transformAssay(tse, method = "clr", pseudocount = 1)
#' top <- names(sort(rowMeans(SummarizedExperiment::assay(tse, "counts")),
#'     decreasing = TRUE))[1:15]
#' edges <- do.call(rbind, lapply(c("female", "male"), function(s) {
#'     r <- cor(t(SummarizedExperiment::assay(tse, "clr")[top,
#'         tse$sex == s]))
#'     i <- which(abs(r) > 0.4 & upper.tri(r), arr.ind = TRUE)
#'     data.frame(from = top[i[, 1]], to = top[i[, 2]], weight = r[i],
#'         sex = s)
#' }))
#' S4Vectors::metadata(tse)$correlations <- edges
#' plotNetwork(tse, edges = "correlations", split.by = "sex") +
#'     ggplot2::labs(colour = "correlation", linewidth = "|correlation|")
#'
#' # Edges gained and lost from women to men
#' plotNetwork(tse, edges = "correlations", split.by = "sex", diff = TRUE)
#'
#' # All correlations of ten genera as a matrix, with FDR q-values below
#' # 0.05 marked
#' pairs <- t(combn(top[1:10], 2))
#' edges <- do.call(rbind, lapply(c("female", "male"), function(s) {
#'     m <- SummarizedExperiment::assay(tse, "clr")[, tse$sex == s]
#'     test <- apply(pairs, 1, function(p) cor.test(m[p[1], ], m[p[2], ]))
#'     data.frame(from = pairs[, 1], to = pairs[, 2], sex = s,
#'         weight = vapply(test, `[[`, numeric(1), "estimate"),
#'         p = vapply(test, `[[`, numeric(1), "p.value"))
#' }))
#' edges$q <- p.adjust(edges$p, method = "fdr")
#' S4Vectors::metadata(tse)$all <- edges
#' plotNetwork(tse, edges = "all", split.by = "sex", layout = "matrix",
#'     p.col = "q") +
#'     ggplot2::labs(fill = "correlation")
#'
#' # Moves from one dominant genus to another between consecutive samples,
#' # those seen at least twice
#' tse <- mia::addDominant(hitchip1006, name = "dominant")
#' cd <- as.data.frame(SummarizedExperiment::colData(tse))
#' cd <- cd[order(cd$subject, cd$time), ]
#' n <- nrow(cd)
#' moved <- cd$subject[-1] == cd$subject[-n] &
#'     cd$dominant[-1] != cd$dominant[-n]
#' moves <- data.frame(from = cd$dominant[-n][moved],
#'     to = cd$dominant[-1][moved], weight = 1)
#' moves <- aggregate(weight ~ from + to, data = moves, FUN = sum)
#' S4Vectors::metadata(tse)$moves <- moves[moves$weight > 1, ]
#' plotNetwork(tse, edges = "moves", directed = TRUE) +
#'     ggplot2::labs(linewidth = "transitions")
NULL

#' @rdname plotNetwork
#' @importFrom S4Vectors metadata
#' @importFrom methods setMethod
#' @export
setMethod("plotNetwork", signature = c(x = "SummarizedExperiment"),
    function(x, edges, split.by = NULL, diff = FALSE, directed = FALSE,
            layout = c("graph", "matrix"), p.col = NULL, threshold = 0.05,
            ...) {
        layout <- match.arg(layout)
        .check_flag(diff)
        .check_flag(directed)
        df <- .edge_table(x, edges)
        if (!is.null(split.by)) {
            if (!.is_one_name(split.by) || !split.by %in% names(df)) {
                stop("'split.by' must be one column of the edge table.",
                    call. = FALSE)
            }
            df$.split <- factor(df[[split.by]])
        }
        if (diff) {
            if (is.null(split.by) || nlevels(df$.split) != 2L) {
                stop("'diff' needs a 'split.by' with two levels.",
                    call. = FALSE)
            }
            df <- .edge_diff(df, directed)
        }
        if (layout == "matrix") {
            return(.plot_edge_matrix(df, split.by, diff, directed, p.col,
                threshold, ...))
        }
        if (!is.null(p.col)) {
            stop("'p.col' needs layout = \"matrix\".", call. = FALSE)
        }
        if (!requireNamespace("igraph", quietly = TRUE)) {
            stop("plotNetwork() requires the igraph package.",
                call. = FALSE)
        }
        nodes <- unique(c(df$from, df$to))
        g <- igraph::graph_from_data_frame(
            unique(df[c("from", "to")]), vertices = nodes)
        pos <- igraph::layout_with_kk(g)
        if (directed) {
            pos <- .turn_flat(pos)
        }
        pos <- data.frame(.node = nodes, .x = pos[, 1L], .y = pos[, 2L])
        df <- cbind(df,
            .x = pos$.x[match(df$from, nodes)],
            .y = pos$.y[match(df$from, nodes)],
            .xend = pos$.x[match(df$to, nodes)],
            .yend = pos$.y[match(df$to, nodes)])
        .plot_network(df, pos, split.by, diff, directed, ...)
    }
)

# Edge table with from, to and weight (1 if absent), as characters.
#' @importFrom S4Vectors metadata mcols from to nnode
#' @importFrom SingleCellExperiment rowPair colPair rowPairNames
#'   colPairNames
.edge_table <- function(x, edges) {
    if (!.is_one_name(edges)) {
        stop("'edges' must be a single name.", call. = FALSE)
    }
    if (inherits(x, "SingleCellExperiment") &&
            edges %in% c(rowPairNames(x), colPairNames(x))) {
        row <- edges %in% rowPairNames(x)
        h <- if (row) rowPair(x, edges) else colPair(x, edges)
        ids <- (if (row) rownames(x) else colnames(x)) %||%
            as.character(seq_len(nnode(h)))
        w <- mcols(h)$value
        return(data.frame(from = ids[from(h)], to = ids[to(h)],
            weight = if (is.null(w)) 1 else as.numeric(w)))
    }
    df <- metadata(x)[[edges]]
    if (!is.data.frame(df) || !all(c("from", "to") %in% names(df))) {
        stop("'edges' must name a rowPair, a colPair or a data.frame ",
            "with the columns from and to in metadata(x).", call. = FALSE)
    }
    df <- as.data.frame(df)
    df$from <- as.character(df$from)
    df$to <- as.character(df$to)
    if (!"weight" %in% names(df)) {
        df$weight <- 1
    }
    df
}

# One table of the edges of two levels: lost, gained, kept or, if there are
# any, with weights of opposite sign. Undirected edges a-b and b-a are the
# same edge.
.edge_diff <- function(df, directed) {
    lv <- levels(df$.split)
    key <- if (directed) paste(df$from, df$to, sep = "\r") else
        paste(pmin(df$from, df$to), pmax(df$from, df$to), sep = "\r")
    i1 <- which(df$.split == lv[1L])
    i2 <- which(df$.split == lv[2L])
    in1 <- key %in% key[i1]
    in2 <- key %in% key[i2]
    # The sign of each edge in the two levels; NA where it is absent. A
    # weight of zero has no sign to change.
    sign1 <- sign(df$weight[i1][match(key, key[i1])])
    sign2 <- sign(df$weight[i2][match(key, key[i2])])
    turned <- (sign1 * sign2 < 0) %in% TRUE
    only <- paste("only", lv)
    df$.change <- ifelse(turned, "sign changed", ifelse(in1 & in2, "kept",
        ifelse(in1, only[1L], only[2L])))
    df$.change <- factor(df$.change, levels = c(only, "kept",
        if (any(turned)) "sign changed"))
    df[!duplicated(key), , drop = FALSE]
}

# The points xy (two columns) turned so that they vary most from left to
# right, which leaves room for names beside them.
#' @importFrom stats cov
.turn_flat <- function(xy) {
    if (nrow(xy) < 2L) {
        return(xy)
    }
    v <- cov(xy)
    a <- atan2(2 * v[1L, 2L], v[1L, 1L] - v[2L, 2L]) / 2
    cbind(xy[, 1L] * cos(a) + xy[, 2L] * sin(a),
        xy[, 2L] * cos(a) - xy[, 1L] * sin(a))
}

# Edges between the nodes at pos. Directed edges are the arrows of the
# transition graph, which need axes of equal scale. Lines, nodes and rings
# grow with the text.
#' @importFrom ggrepel geom_text_repel
#' @importFrom ggplot2 ggplot aes .data geom_segment geom_point
#'   labs facet_wrap vars theme element_blank coord_equal
#'   scale_colour_manual scale_linewidth_continuous scale_x_continuous
#'   scale_y_continuous expansion arrow unit waiver
#' @importFrom utils modifyList
.plot_network <- function(df, pos, split.by, diff, directed, ...) {
    k <- .base_size() / 11
    signs <- !diff && any(df$weight < 0, na.rm = TRUE)
    df$.sign <- factor(ifelse(df$weight < 0, "negative", "positive"),
        levels = c("negative", "positive"))
    df$.colour <- if (diff) df$.change else df$.sign
    w <- abs(df$weight)
    range <- c(0.3, 1.5) * k
    loop <- df$from == df$to
    # The ring of a self-loop is as wide as an edge of the same weight.
    df$.stroke <- .line_stroke(if (diff) 0.5 * k else
        .edge_width(w, range))
    ring <- 5 * k
    room <- if (directed) .panel_room(pos)
    pos$.radius <- .node_radius(2.5 * k, 0.5)
    for (i in which(loop)) {
        j <- match(df$from[i], pos$.node)
        pos$.radius[j] <- max(pos$.radius[j],
            .node_radius(ring, df$.stroke[i]), na.rm = TRUE)
    }
    df$.gap <- pos$.radius[match(df$from, pos$.node)]
    df$.gap_end <- pos$.radius[match(df$to, pos$.node)]

    p <- ggplot() + .edge_layer(df[!loop, , drop = FALSE], diff || signs,
        !diff, directed, k, ...)
    if (any(loop)) {
        mapping <- aes(x = .data$.x, y = .data$.y, stroke = .data$.stroke,
            colour = .data$.colour)
        rings <- list(data = df[loop, , drop = FALSE], shape = 1,
            size = ring, show.legend = all(loop))
        if (!(diff || signs)) {
            mapping <- mapping[c("x", "y", "stroke")]
            rings$colour <- "grey40"
        }
        p <- p + do.call(geom_point, c(list(mapping = mapping), rings))
    }
    if (diff) {
        p <- p + .scale_categorical("colour", drop = FALSE) +
            labs(colour = split.by)
    } else {
        # A legend of whole numbers for counts, such as transitions.
        whole <- all(w == round(w), na.rm = TRUE)
        p <- p + scale_linewidth_continuous(range = range,
                limits = range(w, na.rm = TRUE),
                breaks = if (whole) .whole_breaks else waiver()) +
            labs(linewidth = if (signs) "|weight|" else "weight")
    }
    if (signs) {
        # The ends of the scale of the matrix.
        ends <- .scale_diverging("colour")$palette(c(0, 1))
        p <- p + scale_colour_manual(values = c(negative = ends[1L],
                positive = ends[2L]), na.value = .na_colour,
                guide = .guide_names(order = 1)) +
            labs(colour = "weight")
    }
    if (!diff && !is.null(split.by)) {
        p <- p + facet_wrap(vars(.data$.split))
    }
    p <- p + geom_point(aes(x = .data$.x, y = .data$.y), data = pos,
        size = 2.5 * k, stroke = 0.5, colour = "grey20")
    if (nrow(pos) <= 40L) {
        names <- .name_space(pos, df[!loop, , drop = FALSE], room,
            list(...)[["curvature"]] %||% 0.2, k)
        # The seed gives the names the same places in every drawing.
        p <- p + geom_text_repel(aes(x = .data$.x, y = .data$.y,
            label = .data$.label, point.size = .data$.size),
            data = names, nudge_x = names$.dx, nudge_y = names$.dy,
            size = .text_size(), seed = 1,
            max.overlaps = Inf, max.iter = 1e5, box.padding = 0.15,
            bg.colour = "white", bg.r = 0.15,
            segment.colour = "grey50", segment.size = 0.3 * k,
            min.segment.length = unit(1.5 * k, "mm"))
    }
    # Room for node names at the edges of the panels.
    p + scale_x_continuous(expand = expansion(mult = 0.2)) +
        scale_y_continuous(expand = expansion(mult = 0.1)) +
        (if (directed) coord_equal(xlim = room$x, ylim = room$y,
            expand = FALSE)) +
        .theme_tempoPlot() +
        theme(axis.title = element_blank(), axis.text = element_blank(),
            axis.ticks = element_blank(), panel.grid = element_blank())
}

# Layer of the edges in df: straight or, if directed, curved arrows;
# coloured by the column .colour or grey; weighted edges by their width.
.edge_layer <- function(df, coloured, weighted, directed, k, ...) {
    mapping <- aes(x = .data$.x, y = .data$.y, xend = .data$.xend,
        yend = .data$.yend, colour = .data$.colour,
        linewidth = abs(.data$weight), gap = .data$.gap,
        gap_end = .data$.gap_end)
    mapping <- mapping[c("x", "y", "xend", "yend", if (coloured) "colour",
        if (weighted) "linewidth", if (directed) c("gap", "gap_end"))]
    args <- list(mapping = mapping, data = df)
    if (!coloured) {
        args$colour <- "grey40"
    }
    if (directed) {
        args$arrow <- arrow(length = unit(0.2 * k, "cm"), type = "closed")
        args$outline <- 0.5 * k
    }
    do.call(if (directed) .geom_arrow else geom_segment,
        modifyList(args, list(...)))
}

# Limits of the panel of a directed network with nodes at pos: space for
# names at every side, also when all nodes are in a line or there is one.
.panel_room <- function(pos) {
    x <- range(pos$.x)
    y <- range(pos$.y)
    width <- if (x[1L] < x[2L]) x[2L] - x[1L] else 1
    list(x = x + c(-0.5, 0.5) * width, y = y + c(-0.2, 0.2) * width)
}

# Data for the names of the nodes at pos: their labels, the size at which
# geom_text_repel() keeps names off a point, and the move (.dx, .dy) from
# the node to where a name starts. The arrows in df are rows without a
# label, which names keep off as well; among more than 40 arrows there is no
# room for that. The rows are the same in every panel, and so are the names.
# room has the limits of the panel of a directed network.
.name_space <- function(pos, df, room, curvature, k) {
    names <- data.frame(pos[c(".x", ".y")], .label = pos$.node,
        .size = .repel_size(pos$.radius), .dx = 0, .dy = 0)
    df <- df[!duplicated(df[c("from", "to")]), , drop = FALSE]
    if (is.null(room) || nrow(df) == 0L) {
        return(names)
    }
    width <- diff(room$x)
    ratio <- width / diff(room$y)
    names$.size <- .repel_size(pos$.radius, ratio)
    lines <- lapply(pos$.node, strwrap, width = 23L)
    names$.label <- vapply(lines, paste, character(1L), collapse = "\n")
    # A name at the side starts further away by about half its width.
    half <- 0.004 * vapply(lines, function(l) max(nchar(l), 0L), 1)
    start <- .name_starts(pos, df, curvature, 0.04 * width, half * width)
    names$.dx <- start[, 1L]
    names$.dy <- start[, 2L]
    if (nrow(df) > 40L) {
        return(names)
    }
    # Points closer to each other than the height of a name, each as wide as
    # the head of a thick arrow.
    points <- .arrow_points(df, curvature, width / 50)
    rbind(names, data.frame(points, .label = "",
        .size = .repel_size(1.6 * k, ratio), .dx = 0, .dy = 0))
}

# Size of a point that geom_text_repel() keeps names mm away from, on a panel
# of this ratio of width to height. ggrepel (makeContent.textrepeltree) takes
# 1/13 of a line of 14.4 pt for a size of 1, times a power of the ratio, as a
# share of the width of the panel and uses the same share of the height.
#' @importFrom ggplot2 .pt
.repel_size <- function(mm, ratio = 1) {
    if (ratio > 1) {
        ratio <- ratio^(1 / (1.15 * ratio) - 1)
    }
    mm / (14.4 / .pt / 13 * ratio)
}

# Moves (x, y) of the names from the nodes at pos to a side with room between
# the arrows of df: one without an arrow within 60 degrees or, if there is
# none, the one furthest from an arrow; below and above count half then. The
# nodes with the least room are first; of several sides, a name takes the one
# furthest from the other nodes and the names before it. gap is the distance
# from the node and half that from the middle of a name to its side.
.name_starts <- function(pos, df, curvature, gap, half) {
    # Arrows leave and arrive turned as in .GeomArrow.
    along <- atan2(df$.yend - df$.y, df$.xend - df$.x)
    turn <- 2 * atan(curvature)
    at <- c(df$from, df$to)
    angle <- c(along - turn, along + turn + pi)
    side <- c(-2, 2, 0, 4, 1, 3, -1, -3) * pi / 4
    free <- do.call(rbind, lapply(pos$.node, function(node) {
        vapply(side, function(s) {
            min(pi / 3, acos(cos(s - angle[at == node])))
        }, numeric(1L))
    }))
    # Between two close arrows a name below or above its node lies on both.
    tight <- free < pi / 3 & col(free) <= 2L
    free[tight] <- free[tight] / 2
    move <- matrix(0, nrow(pos), 2L)
    x <- pos$.x
    y <- pos$.y
    for (i in order(apply(free, 1L, max))) {
        best <- side[free[i, ] > max(free[i, ]) - 1e-8]
        dx <- gap * cos(best) + half[i] * sign(round(cos(best), 1L))
        dy <- gap * sin(best)
        # Names are wider than high.
        space <- vapply(seq_along(best), function(j) {
            min(pmax(abs(pos$.x[i] + dx[j] - x[-i]),
                2.5 * abs(pos$.y[i] + dy[j] - y[-i])))
        }, numeric(1L))
        j <- which.max(space)
        move[i, ] <- c(dx[j], dy[j])
        x <- c(x, pos$.x[i] + dx[j])
        y <- c(y, pos$.y[i] + dy[j])
    }
    move
}

# Points along the curved arrows of df, at most step apart.
.arrow_points <- function(df, curvature, step) {
    dx <- df$.xend - df$.x
    dy <- df$.yend - df$.y
    n <- pmax(ceiling(sqrt(dx^2 + dy^2) / step), 2)
    i <- rep(seq_along(n), n - 1)
    t <- sequence(n - 1) / n[i]
    # Arrows bend to their right.
    bend <- 2 * curvature * t * (1 - t)
    data.frame(.x = df$.x[i] + t * dx[i] + bend * dy[i],
        .y = df$.y[i] + t * dy[i] - bend * dx[i])
}

# Line widths of the values w on a linear scale over range, as
# scale_linewidth_continuous() draws them.
.edge_width <- function(w, range) {
    r <- range(w, na.rm = TRUE)
    if (r[1L] == r[2L]) {
        return(rep(mean(range), length(w)))
    }
    range[1L] + (w - r[1L]) / (r[2L] - r[1L]) * (range[2L] - range[1L])
}

# Tiles of the edges, from in rows and to in columns, nodes sorted by name.
# Undirected edges fill both a-b and b-a; a table that already lists both
# orientations collapses to one tile each.
#' @importFrom ggplot2 ggplot aes .data geom_tile geom_point labs
#'   facet_wrap vars scale_x_discrete scale_y_discrete coord_equal theme
#'   element_text element_blank
.plot_edge_matrix <- function(df, split.by, diff, directed, p.col,
        threshold, ...) {
    if (!is.null(p.col) && !(.is_one_name(p.col) && p.col %in% names(df) &&
            is.numeric(df[[p.col]]))) {
        stop("'p.col' must be one numeric column of the edge table.",
            call. = FALSE)
    }
    .check_number(threshold, 0, 1, open = TRUE)
    if (!directed) {
        flip <- df[df$from != df$to, , drop = FALSE]
        flip[c("from", "to")] <- flip[c("to", "from")]
        df <- unique(rbind(df, flip))
    }
    if (anyDuplicated(df[intersect(c(".split", "from", "to"), names(df))])) {
        stop("'edges' must have one row per pair of nodes",
            if (!is.null(split.by)) " in each 'split.by' level", ".",
            call. = FALSE)
    }
    nodes <- sort(unique(c(df$from, df$to)))
    fill <- if (diff) ".change" else "weight"
    p <- ggplot(df, aes(x = .data$to, y = .data$from)) +
        geom_tile(aes(fill = .data[[fill]]), ...) +
        (if (diff) .scale_categorical("fill", drop = FALSE) else
            .scale_diverging("fill", n.breaks = 4)) +
        scale_x_discrete(limits = nodes) +
        scale_y_discrete(limits = rev(nodes)) +
        coord_equal() +
        # An undirected pair has no from and to.
        labs(x = if (directed) "to", y = if (directed) "from",
            fill = if (diff) split.by else "weight") +
        .theme_tempoPlot() +
        theme(axis.text.x = element_text(angle = 90, hjust = 1,
            vjust = 0.5), panel.grid = element_blank())
    if (!is.null(p.col)) {
        p <- p + geom_point(data = df[which(df[[p.col]] < threshold), ,
                drop = FALSE], size = .base_size() / 11) +
            labs(caption = paste("Dots:", p.col, "<", threshold))
    }
    if (!diff && !is.null(split.by)) {
        p <- p + facet_wrap(vars(.data$.split))
    }
    p
}
