library(ggplot2)

df <- data.frame(x = 1:4, y = 1:4, g = c("a", "b", "a", NA),
    v = c(-1, 0, 1, NA))

test_that(".theme_tempoPlot has a white panel and a light major grid", {
    th <- .theme_tempoPlot()
    expect_identical(calc_element("panel.background", th)$fill, "white")
    expect_identical(col2rgb(calc_element("panel.grid.major", th)$colour),
        col2rgb("grey92"))
    expect_true(inherits(calc_element("panel.grid.minor", th),
        "element_blank"))
    expect_identical(th$legend.position, "bottom")
    th <- th + theme(legend.position = "right")
    expect_identical(th$legend.position, "right")
})

test_that(".theme_tempoPlot takes its text size from the active theme", {
    size <- function(...) calc_element("text", .theme_tempoPlot())$size
    expect_equal(size(), 11)
    expect_equal(.text_size(1), 11 / .pt)
    old <- theme_set(theme_bw(7))
    on.exit(theme_set(old))
    expect_equal(size(), 7)
    expect_equal(.text_size(), 7 * 0.8 / .pt)
    # Legend keys follow the text.
    expect_equal(as.numeric(.theme_tempoPlot()$legend.key.size), 1.6 * 7)
})

test_that(".legend_columns follows the length and number of labels", {
    expect_equal(.legend_columns(rep(strrep("x", 28), 9)), 2)
    expect_equal(.legend_columns(rep("abcdef", 3)), 3)
    # Two rows are needed: 5 and 4 keys, not 7 and 2.
    expect_equal(.legend_columns(rep("abcdef", 9)), 5)
    expect_equal(.legend_columns(strrep("x", 200)), 1)
    expect_equal(.legend_columns(character()), 1)
})

test_that("the legend of names is drawn within the width of a page", {
    d <- data.frame(x = 1:9, g = paste0(strrep("n", 27), 1:9))
    p <- ggplot(d, aes(x, x, colour = g)) + geom_point() +
        .scale_categorical("colour") + .theme_tempoPlot()
    keys <- function(p, side = "bottom") {
        box <- get_guide_box(p, side)
        labels <- grep("^label", box$grobs[[1L]]$layout$name)
        box$grobs[[1L]]$layout[labels, ]
    }
    get_guide_box <- function(p, side) {
        g <- ggplotGrob(p)
        g$grobs[[which(g$layout$name == paste0("guide-box-", side))]]
    }
    width <- function(p) grid::convertWidth(
        sum(get_guide_box(p, "bottom")$widths), "mm", valueOnly = TRUE)
    grDevices::pdf(NULL, width = 183 / 25.4, height = 113 / 25.4)
    on.exit(grDevices::dev.off())
    k <- keys(p)
    expect_equal(nrow(k), 9L)
    expect_length(unique(k$l), 2L)
    # The keys are read along the rows.
    expect_identical(k$t[1L], k$t[2L])
    expect_lt(width(p), 183)
    # At the side of the plot, one column.
    expect_length(unique(keys(p + theme(legend.position = "right"),
        "right")$l), 1L)
    # Users choose the columns.
    expect_length(unique(keys(p + guides(colour = guide_legend(ncol = 3)))$l),
        3L)
    old <- theme_set(theme_bw(7))
    on.exit(theme_set(old), add = TRUE)
    small <- ggplot(d, aes(x, x, colour = g)) + geom_point() +
        .scale_categorical("colour") + .theme_tempoPlot()
    expect_lt(width(small), 89)
})

test_that(".whole_breaks gives whole numbers and starts at 1", {
    expect_equal(.whole_breaks(c(0.4, 12.6)), c(1, 5, 10))
    expect_equal(.whole_breaks(c(1, 15)), c(1, 5, 10, 15))
    expect_equal(.whole_breaks(c(15.7, 0.3)), c(1, 5, 10, 15))
    expect_equal(.whole_breaks(c(-0.1, 2.1)), 0:2)
    expect_equal(.whole_breaks(c(2.8, 3.2)), 3)
    expect_length(.whole_breaks(c(1.2, 1.8)), 0L)
})

test_that(".palette_categorical keeps colours up to 12, then viridis", {
    expect_identical(.palette_categorical(2), c("#0072B2", "#E69F00"))
    expect_identical(.palette_categorical(6), .okabe_ito)
    twelve <- .palette_categorical(12)
    expect_length(unique(twelve), 12L)
    for (n in 1:11) {
        expect_identical(.palette_categorical(n), twelve[seq_len(n)])
    }
    expect_identical(.palette_categorical(13),
        grDevices::hcl.colors(13, "viridis"))
})

test_that(".scale_categorical colours levels in order and NA grey", {
    p <- ggplot(df, aes(x, y, colour = g)) + geom_point() +
        .scale_categorical("colour")
    expect_identical(layer_data(p)$colour,
        c("#0072B2", "#E69F00", "#0072B2", "grey50"))
    p <- ggplot(df, aes(x, y, fill = g)) + geom_col() +
        .scale_categorical("fill")
    expect_identical(layer_data(p)$fill[1:2], c("#0072B2", "#E69F00"))
    many <- data.frame(x = 1:14, g = letters[1:14])
    p <- ggplot(many, aes(x, x, colour = g)) + geom_point() +
        .scale_categorical("colour")
    expect_identical(layer_data(p)$colour, grDevices::hcl.colors(14,
        "viridis"))
})

test_that(".scale_categorical draws the grey level in neutral grey", {
    d <- data.frame(x = 1:3, g = factor(c("a", "Other", "b"),
        levels = c("a", "b", "Other")))
    p <- ggplot(d, aes(x, x, colour = g)) + geom_point() +
        .scale_categorical("colour", grey = "Other")
    expect_identical(layer_data(p)$colour, c("#0072B2", "grey50",
        "#E69F00"))
    key <- get_guide_data(p, "colour")
    expect_identical(key$.label, c("a", "b", "Other"))
    expect_identical(key$colour, c("#0072B2", "#E69F00", "grey50"))
    # Without the grey level, every level keeps its palette colour.
    p <- ggplot(d[-2L, ], aes(x, x, colour = g)) + geom_point() +
        .scale_categorical("colour", grey = "Other")
    expect_identical(layer_data(p)$colour, c("#0072B2", "#E69F00"))
})

test_that(".scale_categorical draws several levels in their own grey", {
    d <- data.frame(x = 1:4, g = factor(c("Other", "a", "missing", "b"),
        levels = c("a", "b", "Other", "missing")))
    p <- ggplot(d, aes(x, x, colour = g)) + geom_point() +
        .scale_categorical("colour",
            grey = c(Other = "grey75", missing = "grey50"))
    expect_identical(layer_data(p)$colour, c("grey75", "#0072B2", "grey50",
        "#E69F00"))
    key <- get_guide_data(p, "colour")
    expect_identical(key$.label, c("a", "b", "Other", "missing"))
    expect_identical(key$colour, c("#0072B2", "#E69F00", "grey75",
        "grey50"))
})

test_that(".scale_highlight draws yes in the first colour, no grey", {
    d <- data.frame(x = 1:3, h = c(FALSE, TRUE, NA))
    p <- ggplot(d, aes(x, x, colour = h)) + geom_point() +
        .scale_highlight("colour")
    expect_identical(layer_data(p)$colour, c("grey80", "#0072B2",
        "grey50"))
    key <- get_guide_data(p, "colour")
    expect_identical(key$.label, c("yes", "no"))
    expect_identical(key$colour, c("#0072B2", "grey80"))
})

test_that(".scale_sequential is viridis with grey NA", {
    p <- ggplot(df, aes(x, y, fill = v)) + geom_tile() +
        .scale_sequential("fill")
    expect_true(inherits(p$scales$get_scales("fill"), "ScaleContinuous"))
    fill <- layer_data(p)$fill
    expect_identical(fill[1L], "#440154")
    expect_identical(fill[4L], "grey50")
})

test_that(".scale_diverging is blue below 0, light grey at 0, red above", {
    p <- ggplot(df, aes(x, y, fill = v)) + geom_tile() +
        .scale_diverging("fill")
    expect_identical(layer_data(p)$fill,
        c("#2166AC", "#E5E5E5", "#B2182B", "grey50"))
    # 0 stays light grey when the data are not symmetric around it.
    p <- ggplot(data.frame(v = c(-1, 0, 3)), aes(v, v, colour = v)) +
        geom_point() + .scale_diverging("colour")
    expect_identical(layer_data(p)$colour[2:3], c("#E5E5E5", "#B2182B"))
})

test_that(".scale_by picks sequential for numbers, else categorical", {
    expect_true(inherits(.scale_by(df, "v", "colour"), "ScaleContinuous"))
    expect_true(inherits(.scale_by(df, "g", "colour"), "ScaleDiscrete"))
    expect_true(inherits(.scale_by(df, NULL, "colour"), "ScaleDiscrete"))
    expect_identical(.scale_by(df, "g", "fill")$aesthetics, "fill")
})

test_that(".scale_by draws dates, times and time differences", {
    day <- as.Date("2020-01-01") + c(0, 10, 40)
    d <- data.frame(x = 1:3, date = day, time = as.POSIXct(day))
    d$gap <- day - day[1L]
    for (col in c("date", "time", "gap")) {
        s <- .scale_by(d, col, "colour")
        expect_true(inherits(s, "ScaleContinuous"))
        p <- ggplot(d, aes(x, x, colour = .data[[col]])) + geom_point() + s
        colour <- layer_data(p)$colour
        expect_identical(colour[c(1L, 3L)], c("#440154", "#FDE725"))
        expect_false(anyNA(get_guide_data(p, "colour")$.label))
    }
})

test_that("users override the shared scales with + scale_*()", {
    p <- ggplot(df, aes(x, y, colour = g)) + geom_point() +
        .scale_categorical("colour")
    expect_message(p <- p + scale_colour_manual(values = c("red", "blue")),
        "already present")
    expect_identical(layer_data(p)$colour[1:2], c("red", "blue"))
    p <- ggplot(df, aes(x, y, fill = v)) + geom_tile() +
        .scale_diverging("fill")
    expect_message(p <- p + scale_fill_viridis_c(), "already present")
    expect_identical(layer_data(p)$fill[1L], "#440154")
})
