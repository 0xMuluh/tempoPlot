# Shared look of the plot builders: one theme and four colour scales.
# Not exported. Users override with + theme() or + scale_*(); ggplot2 then
# reports that the scale is replaced.

# Missing values in every scale: a mid grey, distinct from the white panel
# and from the light grey of zero on the diverging scale.
.na_colour <- "grey50"

# Okabe-Ito without yellow and black, in a fixed order. Every prefix passes
# the colour-vision check on a white panel (all pairs; worst deutan
# Delta E 7.6, first three 11.4).
.okabe_ito <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9",
    "#D55E00")

# Six darker colours for levels 7 to 12. With them the worst pair of the
# twelve for red-green colour blindness is still the 7.6 of Okabe-Ito
# (protan and deutan, Delta E in OKLab x 100).
.more_colours <- c("#0D5C5A", "#7C7FE5", "#9B4089", "#7F2022", "#4E387B",
    "#7B5A19")

# Text size of the active theme, so that theme_set(theme_bw(7)) also sizes
# the plots of this package.
#' @importFrom ggplot2 theme_get
.base_size <- function() {
    theme_get()$text$size %||% 11
}

# Size (mm) of text inside the panel, rel times the text of the theme.
#' @importFrom ggplot2 .pt
.text_size <- function(rel = 0.8) {
    .base_size() * rel / .pt
}

# White panel, light grey major grid, legend below the panel so that long
# time axes keep the full width. The legend has its title on top and is
# centred on the whole plot, which leaves the full width to its keys; its
# rows are close together, which leaves the height to the panel. Keys are
# sized by the text (the "lines" of ggplot2 are always those of 12 pt).
#' @importFrom ggplot2 theme_bw theme element_blank rel unit
.theme_tempoPlot <- function() {
    size <- .base_size()
    theme_bw(base_size = size) +
        theme(panel.grid.minor = element_blank(), legend.position = "bottom",
            legend.location = "plot", legend.title.position = "top",
            legend.byrow = TRUE, legend.key.size = unit(1.6 * size, "pt"),
            legend.key.height = rel(0.7), legend.key.spacing.y = rel(0.4),
            legend.box.spacing = rel(1))
}

# Columns of a legend below the plot: as many as fit in about 90 characters
# (a key takes about six), but no more than the number of rows needs.
.legend_columns <- function(labels) {
    n <- max(length(labels), 1L)
    width <- max(nchar(as.character(labels), "width"), 0L)
    fit <- max(1, 90 %/% (width + 6))
    max(1, ceiling(n / ceiling(n / fit)))
}

# Legend with columns that suit the length of its labels, which are known
# only when the plot is drawn. A legend at the side keeps one column.
#' @importFrom ggplot2 guide_legend ggproto ggproto_parent
.guide_names <- function(...) {
    legend <- guide_legend(...)
    ggproto(NULL, legend, setup_params = function(self, params) {
        if (params$direction == "horizontal" && is.null(params$nrow) &&
            is.null(params$ncol)) {
            params$ncol <- .legend_columns(params$key$.label)
        }
        ggproto_parent(legend, self)$setup_params(params)
    })
}

# Column of each block of size keys in a legend below the plot, filled down
# the columns in order: the fewest rows for which the columns fit in the
# width of .legend_columns() and no block is split. width is that of the
# longest label.
.block_columns <- function(size, width) {
    fit <- max(1, 90 %/% (width + 6))
    for (rows in seq(max(size), sum(size))) {
        column <- integer(length(size))
        col <- 1L
        used <- 0
        for (i in seq_along(size)) {
            if (used + size[i] > rows) {
                col <- col + 1L
                used <- 0
            }
            used <- used + size[i]
            column[i] <- col
        }
        if (col <= fit) {
            break
        }
    }
    column
}

# Legend read down its columns of nrow keys, with the keys of a parent close
# together. The levels in blank only fill up the columns below the plot, so
# that a legend at the side, in one column, leaves them out.
#' @importFrom ggplot2 guide_legend ggproto ggproto_parent theme unit
.guide_blocks <- function(nrow, blank) {
    legend <- guide_legend(theme = theme(legend.byrow = FALSE,
        legend.key.spacing.y = unit(0, "pt")))
    ggproto(NULL, legend, setup_params = function(self, params) {
        if (params$direction == "horizontal") {
            params$nrow <- nrow
        } else {
            keep <- !params$key$.value %in% blank
            params$key <- params$key[keep, , drop = FALSE]
            params$decor <- lapply(params$decor, function(d) {
                d$data <- d$data[keep, , drop = FALSE]
                d
            })
            params$ncol <- 1L
        }
        ggproto_parent(legend, self)$setup_params(params)
    })
}

# Axis breaks at whole numbers, for counts, lags, visits and ranks. An axis
# that starts at 1 has a break there and fewer others, such as 1, 5, 10.
.whole_breaks <- function(limits) {
    from <- ceiling(min(limits))
    to <- floor(max(limits))
    if (from >= to) {
        return(if (from == to) from else numeric())
    }
    n <- if (from == 1) 3 else 5
    breaks <- unique(round(pretty(c(from, to), n)))
    breaks <- breaks[breaks >= from & breaks <= to]
    if (from == 1) union(1, breaks) else breaks
}

# n categorical colours in a fixed order, so that a level keeps its colour
# when levels are added. With more than twelve levels the whole scale
# switches to viridis, so that no colour repeats.
#' @importFrom grDevices hcl.colors
.palette_categorical <- function(n) {
    colours <- c(.okabe_ito, .more_colours)
    if (n <= length(colours)) colours[seq_len(n)] else
        hcl.colors(n, "viridis")
}

# Five shades, dark to light, of each of five hues for the children of up to
# five parents: blue, gold, magenta, green and violet. The worst pair of all
# 25 and the grey of "Other" is 6.9 for red-green and blue-yellow colour
# blindness, on the scale above, which is less than the 7.6 of the colours
# above. For red-green colour blindness, shades of the first three hues are
# at least 11.4 apart, but green is as close as 6.9 to gold and magenta, and
# violet to blue and magenta. For blue-yellow, gold and magenta are 6.9
# apart. So the order in the stack and in the legend must carry the parent
# as well.
.parent_shades <- list(
    c("#0C1AA4", "#274CC4", "#456DDA", "#628AEE", "#7EA4FF"),
    c("#694C01", "#876100", "#A5790E", "#D09E30", "#FDC34C"),
    c("#620143", "#7A2058", "#93386E", "#AC4F85", "#CA6AA0"),
    c("#0F4112", "#517550", "#668E65", "#7AA679", "#C3F4C1"),
    c("#47077A", "#69419A", "#8364AF", "#AA91CF", "#E0CFFE"))

# Colours of the children of each parent, n of them, at most five of five.
# Few children take shades that are far apart.
.palette_shades <- function(n) {
    shades <- list(3L, c(2L, 4L), c(1L, 3L, 5L), c(1L, 2L, 4L, 5L), 1:5)
    as.character(unlist(lapply(seq_along(n), function(i)
        .parent_shades[[i]][shades[[n[i]]]])))
}

# The levels in grey ("Other", "missing") are left out of the palette. They
# are drawn in the neutral grey of missing values, or in their own colour
# when grey is named: c(Other = "grey75", missing = "grey50").
#' @importFrom ggplot2 discrete_scale ggproto ggproto_parent
#' @importFrom stats setNames
.scale_categorical <- function(aesthetics, grey = NULL, ...,
    guide = .guide_names()) {
    scale <- discrete_scale(aesthetics, palette = .palette_categorical,
        na.value = .na_colour, guide = guide, ...)
    if (is.null(grey)) {
        return(scale)
    }
    if (is.null(names(grey))) {
        grey <- setNames(rep(.na_colour, length(grey)), grey)
    }
    ggproto(NULL, scale, map = function(self, x,
        limits = self$get_limits()) {
        colours <- ggproto_parent(scale, self)$map(x,
            setdiff(limits, names(grey)))
        own <- match(as.character(x), names(grey))
        colours[!is.na(own)] <- grey[own[!is.na(own)]]
        colours
    })
}

# Highlight of a logical: TRUE ("yes") in the first categorical colour,
# FALSE ("no") in light grey.
.scale_highlight <- function(aesthetics, ...) {
    discrete_scale(aesthetics, palette = function(n)
        c(.okabe_ito[[1L]], "grey80"), limits = c("TRUE", "FALSE"),
        labels = c("yes", "no"), na.value = .na_colour, ...)
}

#' @importFrom ggplot2 scale_colour_viridis_c
.scale_sequential <- function(aesthetics, ...) {
    scale_colour_viridis_c(..., na.value = .na_colour,
        aesthetics = aesthetics)
}

# Centred on 0: blue below, red above (the direction of miaViz), light grey
# at 0.
#' @importFrom ggplot2 scale_colour_gradient2
.scale_diverging <- function(aesthetics, ...) {
    scale_colour_gradient2(..., low = "#2166AC", mid = "grey90",
        high = "#B2182B", midpoint = 0, na.value = .na_colour,
        aesthetics = aesthetics)
}

# Scale for the column col of df (colour.by, may be NULL): sequential for
# numbers, dates, times and time differences, else categorical.
.scale_by <- function(df, col, aesthetics, ...) {
    x <- if (!is.null(col)) df[[col]]
    if (is.numeric(x)) {
        .scale_sequential(aesthetics, ...)
    } else if (inherits(x, "Date")) {
        .scale_sequential(aesthetics, transform = "date", ...)
    } else if (inherits(x, "POSIXct")) {
        .scale_sequential(aesthetics, transform = "time", ...)
    } else if (inherits(x, "difftime")) {
        .scale_sequential(aesthetics, transform = "timespan", ...)
    } else {
        .scale_categorical(aesthetics, ...)
    }
}
