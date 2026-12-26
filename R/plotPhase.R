#' Plot at what time of a cycle features peak
#'
#' \code{plotPhase()} draws the peak times of rhythmic features, such as
#' taxa, around a clock: one day, one year or a cycle of any other length.
#' The peak times come from a rhythm analysis done before; the plot neither
#' fits nor tests a rhythm.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object, with the results of a rhythm analysis in \code{rowData(x)}, or a
#'   \code{data.frame} or \code{\link[S4Vectors:DataFrame-class]{DataFrame}}
#'   of results from any tool, with one row per feature or, with
#'   \code{facet.by}, per feature and group.
#'
#' @param peak \code{Character scalar}. Specifies the column holding the peak
#'   time of each feature: numbers from 0 to \code{period}, counted from the
#'   start of the cycle, such as midnight, lights on or 1 January. Other
#'   numbers are wrapped into the cycle, with a message.
#'
#' @param period \code{Numeric scalar}. The length of the cycle, in the units
#'   of \code{peak}: 24 for hours of the day, 12 for months of the year.
#'
#' @param p.col \code{Character scalar}. Specifies the column holding the
#'   p-values or, better, the adjusted p-values of the rhythm. If
#'   \code{NULL}, all features with a peak time are drawn, with a warning.
#'   (Default: \code{NULL})
#'
#' @param threshold \code{Numeric scalar}. Only features with \code{p.col}
#'   below this are drawn. (Default: \code{0.05})
#'
#' @param strength \code{Character scalar}. Specifies a column with the
#'   strength of the rhythm, such as its amplitude: numbers of at least 0. If
#'   given, each feature is a point, and its distance from the centre is
#'   \code{strength}. If \code{NULL}, sectors show the number of features.
#'   (Default: \code{NULL})
#'
#' @param colour.by \code{Character scalar}. Specifies the column that
#'   colours the features, such as their phylum: categories for sectors,
#'   categories or numbers for points. The legend title is set with
#'   \code{labs(fill = )}. (Default: \code{NULL})
#'
#' @param facet.by \code{Character scalar}. Specifies the column that splits
#'   the features into panels, such as the group of subjects in which the
#'   rhythm was tested. (Default: \code{NULL})
#'
#' @param bins \code{Integer scalar}. Number of sectors of equal width. The
#'   first is centred on time 0 or, with \code{sampled}, on the first sampled
#'   time of the cycle. A peak time on the edge of two sectors counts in the
#'   later one. Not used with \code{strength}. (Default: \code{12})
#'
#' @param night \code{Numeric vector} of length 2. The start and the end of
#'   darkness, from 0 to \code{period}, drawn in grey. A night from 18 to 6
#'   runs over the end of the cycle. (Default: \code{NULL})
#'
#' @param sampled \code{Numeric vector}. The times at which samples were
#'   taken, drawn as ticks at the rim. The times of all samples can be given:
#'   they are wrapped into the cycle, and repeated ones count once.
#'   (Default: \code{NULL})
#'
#' @param feature.col \code{Character scalar}. Specifies the column of
#'   feature names, only used to warn about a feature that is more than once
#'   in a panel. (Default: \code{NULL})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_tile]{geom_rect}}, or with \code{strength} to
#'   \code{\link[ggplot2:geom_point]{geom_point}}. In both, \code{fill} is
#'   the main colour and \code{color} the outline; \code{colour} would be
#'   read as \code{colour.by}.
#'
#' @details
#' Time runs clockwise, with 0 at the top. The radius of the sectors is on a
#' square-root scale, so that the area follows the number of features, also
#' for each colour within a sector. The outer colours of a sector therefore
#' look thinner than an inner one of the same number: compare areas, not
#' widths. The distance of points from the centre is on a linear scale. The
#' centre is 0 in both, without a label. All panels have the same scale.
#'
#' A fit gives every feature a peak time, also those without a rhythm. So
#' only features with \code{p.col} below \code{threshold} are drawn, and the
#' caption gives their number and the number of features tested, those with a
#' value in \code{p.col}. With \code{facet.by}, both numbers are above each
#' panel, and a panel can be empty. If \code{x} was filtered by p-value
#' before, the second number is too small.
#'
#' A peak time is no better known than the time between samples, and some
#' methods return only sampled times as peaks. Give the \code{sampled} times
#' and use no more \code{bins} than there are; a warning says so. For daily
#' rhythms, Hughes et al. (2017) recommend samples at least every 2 hours
#' over two full cycles.
#'
#' The plot does not show how uncertain a peak time is, and it does not test
#' whether taxa or groups peak at different times. A feature that is drawn in
#' one group only need not differ between the groups. If the subjects peak at
#' different times, a peak fitted to all of them may be that of none.
#'
#' Relative abundances sum to one, so a strong rhythm of one taxon gives
#' others a peak at the opposite time. Fit the rhythm to absolute abundances
#' or log ratios (Gloor et al. 2017). In mice, the absolute amount of
#' faecal bacteria itself had a daily rhythm (Liang et al. 2015), which
#' relative abundances cannot show.
#'
#' Munyoki et al. (2023, Fig. 1F) draw the peak times of gut taxa in female
#' and male mice as sectors. Ellison et al. (2021, Fig. 5A) draw genera of
#' fish skin as points, with the significance as the distance from the
#' centre. The distance differs between papers, so name it in the axis title.
#' For the significance, add a column with \eqn{-\log_{10}} of the p-values:
#' \code{strength} cannot be \code{p.col} itself, which would put the
#' clearest rhythms at the centre.
#'
#' Titles and single settings of \code{theme()} can be added as usual, but
#' other scales of the axes or other coordinates break the layout.
#'
#' @references
#' Ellison AR, et al. (2021). Circadian dynamics of the teleost skin
#' immune-microbiome interface. \emph{Microbiome} 9:222.
#' doi:10.1186/s40168-021-01160-4
#'
#' Gloor GB, et al. (2017). Microbiome datasets are compositional: and this
#' is not optional. \emph{Frontiers in Microbiology} 8:2224.
#' doi:10.3389/fmicb.2017.02224
#'
#' Hughes ME, et al. (2017). Guidelines for genome-scale analysis of
#' biological rhythms. \emph{Journal of Biological Rhythms} 32(5):380-393.
#' doi:10.1177/0748730417728663
#'
#' Liang X, et al. (2015). Rhythmicity of the intestinal microbiota is
#' regulated by gender and the host circadian clock. \emph{PNAS}
#' 112(33):10479-10484. doi:10.1073/pnas.1501305112
#'
#' Munyoki SK, et al. (2023). Intestinal microbial circadian rhythms drive
#' sex differences in host immunity and metabolism. \emph{iScience}
#' 26(10):107999. doi:10.1016/j.isci.2023.107999
#'
#' @return
#' A \code{ggplot} object.
#'
#' @seealso \code{\link{plotTrend}} with \code{period} for the values of one
#'   feature over the cycle, \code{\link{plotSpectrum}} to look for the
#'   length of a cycle.
#'
#' @name plotPhase
#'
#' @examples
#' # INVENTED results, not data: peak times (h after lights on), amplitudes
#' # and adjusted p-values of 140 taxa, as from samples every four hours
#' set.seed(1)
#' phylum <- sample(c("Bacillota", "Bacteroidota", "Pseudomonadota"), 140,
#'     replace = TRUE, prob = c(0.5, 0.3, 0.2))
#' usual <- c(Bacillota = 21, Bacteroidota = 8, Pseudomonadota = 15)
#' res <- data.frame(taxon = paste("taxon", 1:140), phylum = phylum,
#'     peak_time = (usual[phylum] + rnorm(140, sd = 3)) %% 24,
#'     amplitude = runif(140, 0.1, 1.6))
#' res$q <- 10^(-3 * res$amplitude * runif(140))
#' plotPhase(res, peak = "peak_time", period = 24, p.col = "q",
#'     colour.by = "phylum", bins = 6, night = c(12, 24),
#'     sampled = seq(0, 20, by = 4)) +
#'     ggplot2::labs(x = "Peak time (h after lights on)", y = "Taxa",
#'         fill = "Phylum", title = "Invented results, not data")
#'
#' # One point per taxon, at the distance of its amplitude
#' plotPhase(res, peak = "peak_time", period = 24, p.col = "q",
#'     strength = "amplitude", colour.by = "phylum", night = c(12, 24),
#'     sampled = seq(0, 20, by = 4)) +
#'     ggplot2::labs(x = "Peak time (h after lights on)",
#'         y = "Amplitude (clr)", fill = "Phylum",
#'         title = "Invented results, not data")
#'
#' # Invented results of two groups of mice, with one row per taxon and group
#' groups <- rbind(cbind(res, feeding = "fed at any time"),
#'     cbind(res, feeding = "fed at night only"))
#' second <- groups$feeding == "fed at night only"
#' groups$peak_time[second] <- (15 + rnorm(140, sd = 2)) %% 24
#' groups$q[second] <- 10^(-3 * runif(140))
#' plotPhase(groups, peak = "peak_time", period = 24, p.col = "q",
#'     colour.by = "phylum", facet.by = "feeding", bins = 6,
#'     night = c(12, 24), sampled = seq(0, 20, by = 4),
#'     feature.col = "taxon") +
#'     ggplot2::labs(x = "Peak time (h after lights on)", y = "Taxa",
#'         fill = "Phylum", title = "Invented results, not data")
#'
#' # Results in rowData: invented months of the peak in the year, counted
#' # from 1 January, of 60 marine taxa
#' tse <- SummarizedExperiment::SummarizedExperiment(
#'     list(counts = matrix(1, 60, 2)), rowData = S4Vectors::DataFrame(
#'         peak_month = c(rnorm(35, 3.5, 1), rnorm(25, 8, 1.5)) %% 12,
#'         q = rep(c(0.001, 0.01, 0.2), 20)))
#' plotPhase(tse, peak = "peak_month", period = 12, p.col = "q") +
#'     ggplot2::labs(x = "Months from 1 January", y = "Taxa",
#'         title = "Invented results, not data")
NULL

#' @rdname plotPhase
#' @importFrom SummarizedExperiment rowData
#' @importFrom methods setMethod
#' @export
setMethod("plotPhase", signature = c(x = "SummarizedExperiment"),
    function(x, peak, period, p.col = NULL, threshold = 0.05,
            strength = NULL, colour.by = NULL, facet.by = NULL, bins = 12,
            night = NULL, sampled = NULL, feature.col = NULL, ...) {
        .require_column(x, peak, where = "rowData")
        .check_column(x, p.col, where = "rowData")
        .check_column(x, strength, where = "rowData")
        .check_phase_colour(colour.by, names(rowData(x)), "rowData(x)")
        .check_column(x, facet.by, where = "rowData")
        .check_column(x, feature.col, where = "rowData")
        cols <- unique(c(peak, p.col, strength, colour.by, facet.by,
            feature.col))
        df <- as.data.frame(rowData(x)[, cols, drop = FALSE],
            optional = TRUE)
        plotPhase(df, peak, period, p.col, threshold, strength, colour.by,
            facet.by, bins, night, sampled, feature.col, ...)
    }
)

#' @rdname plotPhase
#' @importFrom methods setMethod
#' @export
setMethod("plotPhase", signature = c(x = "data.frame"),
    function(x, peak, period, p.col = NULL, threshold = 0.05,
            strength = NULL, colour.by = NULL, facet.by = NULL, bins = 12,
            night = NULL, sampled = NULL, feature.col = NULL, ...) {
        .check_table_columns(x, peak = peak, null = FALSE)
        .check_table_columns(x, p.col = p.col, strength = strength,
            facet.by = facet.by, feature.col = feature.col)
        .check_phase_colour(colour.by, names(x), "'x'")
        if (nrow(x) == 0L) {
            stop("'x' has no features.", call. = FALSE)
        }
        .check_number(period, 0, open = TRUE)
        .check_number(threshold, 0, 1, open = TRUE)
        .check_number(bins, 2)
        bins <- as.integer(bins)
        .check_phase_columns(x, peak, p.col, strength, colour.by)
        .check_night(night, period)
        sampled <- .sampled_times(sampled, period)
        if (!is.null(strength) && bins != 12L) {
            warning("'bins' is not used with 'strength'.", call. = FALSE)
        }
        if (is.null(strength) && !is.null(sampled) &&
                bins > length(sampled)) {
            warning("'bins' = ", bins, " is more than the ",
                length(sampled), " sampled times of the cycle; a peak time ",
                "is no better known than the time between samples.",
                call. = FALSE)
        }

        df <- .phase_features(x, peak, period, p.col, threshold, strength,
            colour.by, facet.by, feature.col)
        numbers <- attr(df, "numbers")
        # The strip of a panel has the numbers of its features.
        if (!is.null(facet.by)) {
            .check_panels(nlevels(df$.panel), "fewer values of 'facet.by'")
            levels(df$.panel) <- paste0(levels(df$.panel), "\n", numbers)
        }
        rule <- if (is.null(p.col)) "not tested for a rhythm" else
            paste0("with ", p.col, " < ", threshold,
                if (attr(df, "unknown")) paste(c(" and a known peak time",
                    strength), collapse = " and "))
        caption <- c(
            if (is.null(facet.by)) paste(numbers, rule) else if (
                is.null(p.col)) paste("Features", rule) else
                paste0("Features ", rule, ", of those tested"),
            paste(c(if (!is.null(night)) paste0("Grey: night (",
                format(night[1L]), " to ", format(night[2L]), ")"),
                if (!is.null(sampled)) "Ticks at the rim: sampled times"),
                collapse = ". "))
        # The time at which the circle starts, for the plot of ggplot2.
        from <- if (!is.null(strength)) 0 else
            (if (is.null(sampled)) 0 else sampled[1L]) - period / bins / 2
        if (is.null(strength)) {
            df <- .phase_sectors(df, from, period, bins)
        }
        .plot_phase(df, from, period, strength, colour.by, facet.by, night,
            sampled, ...) +
            labs(x = peak, y = strength %||% "features", fill = colour.by,
                caption = paste(caption[nzchar(caption)], collapse = "\n"))
    }
)

#' @rdname plotPhase
#' @importClassesFrom S4Vectors DataFrame
#' @importFrom methods setMethod
#' @export
setMethod("plotPhase", signature = c(x = "DataFrame"),
    function(x, ...) {
        plotPhase(as.data.frame(x, optional = TRUE), ...)
    }
)

# Error unless colour.by is NULL or one of the columns cols of where. R also
# reads an argument colour as colour.by, so the hint names the others.
.check_phase_colour <- function(colour.by, cols, where) {
    if (!is.null(colour.by) &&
            !(.is_one_name(colour.by) && colour.by %in% cols)) {
        stop("'colour.by' must be NULL or one column name of ", where,
            "; for one fixed colour use fill = \"...\", and for the outline ",
            "color = \"...\".", call. = FALSE)
    }
}

# Errors for columns of the table x whose values plotPhase() cannot draw.
.check_phase_columns <- function(x, peak, p.col, strength, colour.by) {
    cols <- list(peak = peak, p.col = p.col, strength = strength)
    for (arg in names(cols)) {
        if (!is.null(cols[[arg]]) && !is.numeric(x[[cols[[arg]]]])) {
            stop("'", arg, "' must be a numeric column", if (arg == "peak")
                ", the time from the start of the cycle", ".",
                call. = FALSE)
        }
    }
    if (!is.null(p.col) &&
            any(x[[p.col]] < 0 | x[[p.col]] > 1, na.rm = TRUE)) {
        stop("'p.col' must contain values between 0 and 1.", call. = FALSE)
    }
    if (is.null(strength)) {
        colour <- if (!is.null(colour.by)) x[[colour.by]]
        if (!(is.null(colour) || is.character(colour) ||
                is.factor(colour) || is.logical(colour))) {
            stop("'colour.by' must hold categories to colour sectors; make ",
                "them with factor() or cut(), or give 'strength' to draw ",
                "points.", call. = FALSE)
        }
        return(invisible())
    }
    if (identical(strength, p.col)) {
        stop("'strength' cannot be the column of 'p.col', which would put ",
            "the smallest p-values at the centre; use a column of their ",
            "-log10().", call. = FALSE)
    }
    if (any(x[[strength]] < 0 | is.infinite(x[[strength]]), na.rm = TRUE)) {
        stop("'strength' must contain finite numbers of at least 0, the ",
            "distance from the centre.", call. = FALSE)
    }
}

# Error unless night is NULL or two different times of the cycle.
.check_night <- function(night, period) {
    if (!is.null(night) && !(is.numeric(night) && length(night) == 2L &&
            !anyNA(night) && all(night >= 0 & night <= period) &&
            night[1L] != night[2L])) {
        stop("'night' must be NULL or two different numbers from 0 to ",
            period, ", the start and the end of darkness.", call. = FALSE)
    }
}

# Times t as times of the cycle that starts at from. Rounding keeps a time
# that is a multiple of the period, up to its last digits, at the start.
.wrap_time <- function(t, period, from = 0) {
    from + round((t - from) %% period, 8) %% period
}

# The different sampled times of the cycle, in order, or NULL.
.sampled_times <- function(sampled, period) {
    if (is.null(sampled)) {
        return(NULL)
    }
    if (!is.numeric(sampled) || length(sampled) == 0L ||
            !all(is.finite(sampled))) {
        stop("'sampled' must be NULL or a vector of numbers without NA ",
            "values.", call. = FALSE)
    }
    sort(unique(.wrap_time(sampled, period)))
}

# The features to draw: .peak within the cycle, .strength, .colour and
# .panel. Attributes: numbers, the text with the number drawn (and tested)
# in each panel, and unknown, whether features below threshold are left out
# because they have no peak time or strength.
.phase_features <- function(x, peak, period, p.col, threshold, strength,
        colour.by, facet.by, feature.col) {
    df <- data.frame(.peak = as.numeric(x[[peak]]))
    df$.peak[is.infinite(df$.peak)] <- NA
    df$.strength <- if (is.null(strength)) 0 else x[[strength]]
    df$.p <- if (is.null(p.col)) 0 else x[[p.col]]
    df$.colour <- if (is.null(colour.by)) "" else x[[colour.by]]
    df$.panel <- if (is.null(facet.by)) factor(rep("", nrow(x))) else
        factor(as.character(x[[facet.by]]),
            levels = .levels_of(x[[facet.by]]))
    df$.feature <- if (is.null(feature.col)) seq_len(nrow(x)) else
        as.character(x[[feature.col]])
    if (anyNA(df$.panel)) {
        message("Removed ", sum(is.na(df$.panel)), " features with a ",
            "missing '", facet.by, "'.")
        df <- df[!is.na(df$.panel), , drop = FALSE]
    }
    dup <- duplicated(df[c(".feature", ".panel")]) & !is.na(df$.feature)
    if (any(dup)) {
        warning("Some features are more than once in ",
            if (is.null(facet.by)) "the table" else "a panel", " and count ",
            "each time, the first is '", df$.feature[dup][1L], "'",
            if (is.null(facet.by)) "; use 'facet.by' for groups", ".",
            call. = FALSE)
    }

    if (is.null(p.col)) {
        warning("Without 'p.col', all features with a peak time are drawn; ",
            "a fit also gives one to features without a rhythm.",
            call. = FALSE)
    }
    tested <- !is.na(df$.p)
    if (!all(tested)) {
        message("Features with a missing '", p.col, "', not counted as ",
            "tested: ", sum(!tested), ".")
    }
    rhythmic <- tested & (is.null(p.col) | df$.p < threshold)
    if (!any(rhythmic)) {
        stop("No feature has ", if (is.null(p.col)) "a peak time" else
            paste0("a '", p.col, "' below 'threshold' = ", threshold, "; ",
                sum(tested), " were tested"), ".", call. = FALSE)
    }
    known <- !is.na(df$.peak) & !is.na(df$.strength)
    unknown <- sum(rhythmic & !known)
    if (unknown > 0L) {
        message("Features without a ", if (is.null(strength)) "peak time"
            else "peak time or 'strength'", ", not drawn: ", unknown, ".")
    }
    drawn <- rhythmic & known
    if (!any(drawn)) {
        stop("No feature to draw has a peak time",
            if (!is.null(strength)) " and 'strength'", ".", call. = FALSE)
    }
    numbers <- paste0(as.vector(table(df$.panel[drawn])), if (!is.null(
        p.col)) paste0(" of ", as.vector(table(df$.panel[tested])),
        " tested"), " features")

    df <- df[drawn, , drop = FALSE]
    outside <- df$.peak < 0 | df$.peak > period
    if (any(outside)) {
        message("Peak times outside 0 to ", period, ", wrapped into the ",
            "cycle: ", sum(outside), ".")
    }
    df$.peak <- .wrap_time(df$.peak, period)
    if (is.character(df$.colour) || is.factor(df$.colour) ||
            is.logical(df$.colour)) {
        lv <- .levels_of(df$.colour)
        v <- as.character(df$.colour)
        if (anyNA(v)) {
            v[is.na(v)] <- "missing"
            lv <- c(setdiff(lv, "missing"), "missing")
        }
        df$.colour <- factor(v, levels = lv)
    }
    structure(df[c(".peak", ".strength", ".colour", ".panel")],
        numbers = numbers, unknown = unknown > 0L && !is.null(p.col))
}

# Number of features (.n) of each colour in each sector and panel, from
# .xmin to .xmax and stacked from .from to .to features. The first sector
# starts at from; a time between two sectors counts in the later one.
#' @importFrom stats ave
.phase_sectors <- function(df, from, period, bins) {
    w <- period / bins
    k <- floor(round((df$.peak - from) %% period / w, 8)) %% bins
    n <- as.data.frame(table(.sector = factor(k, levels = seq_len(bins) - 1),
        .colour = df$.colour, .panel = df$.panel), responseName = ".n")
    n$.to <- ave(n$.n, n$.sector, n$.panel, FUN = cumsum)
    n$.from <- n$.to - n$.n
    n$.xmin <- from + (as.integer(n$.sector) - 1) * w
    n$.xmax <- n$.xmin + w
    n[n$.n > 0, c(".xmin", ".xmax", ".from", ".to", ".n", ".colour",
        ".panel")]
}

# Start and end of the night on a circle from from to from + period: two
# rows if it runs over the end.
.night_bands <- function(night, period, from) {
    start <- .wrap_time(night[1L], period, from)
    # A night from 0 to the period is the whole cycle.
    span <- (night[2L] - night[1L]) %% period
    end <- start + if (span == 0) period else span
    to <- from + period
    if (end <= to) {
        return(data.frame(.start = start, .end = end))
    }
    data.frame(.start = c(start, from), .end = c(to, end - period))
}

# Sectors of .phase_sectors() or, with strength, points of
# .phase_features(), on a circle that starts at the time from.
#' @importFrom ggplot2 ggplot aes .data coord_radial element_blank element_text
#'   facet_wrap geom_point geom_rect geom_segment guide_axis scale_x_continuous
#'   scale_y_continuous scale_y_sqrt theme unit vars
#' @importFrom utils modifyList
.plot_phase <- function(df, from, period, strength, colour.by, facet.by,
        night, sampled, ...) {
    sectors <- is.null(strength)
    to <- from + period
    # Radius of the rim, with room for the ticks outside the features.
    top <- if (sectors) sqrt(max(df$.to)) else max(df$.strength)
    rim <- 1.08 * if (top > 0) top else 1
    tick <- 0.94 * rim
    size <- .base_size() / 11

    args <- list(...)
    names(args)[names(args) == "color"] <- "colour"
    args <- modifyList(c(list(colour = "white"),
        if (is.null(colour.by)) list(fill = .okabe_ito[[1L]]),
        if (!sectors) list(shape = 21, size = 2.5 * size,
            stroke = 0.4 * size)), args)

    p <- ggplot(df, aes(fill = if (!is.null(colour.by)) .data$.colour))
    if (!is.null(night)) {
        night <- .night_bands(night, period, from)
        p <- p + geom_rect(aes(xmin = .data$.start, xmax = .data$.end,
            ymin = 0, ymax = Inf), data = night, inherit.aes = FALSE,
            fill = "grey50", alpha = 0.2)
    }
    p <- p + if (sectors) {
        do.call(geom_rect, c(list(aes(xmin = .data$.xmin,
            xmax = .data$.xmax, ymin = .data$.from, ymax = .data$.to)),
            args))
    } else {
        do.call(geom_point, c(list(aes(x = .data$.peak,
            y = .data$.strength)), args))
    }
    p <- p + .rim_arc(data.frame(.start = from, .end = to),
        colour = "grey60", linewidth = 0.4 * size)
    if (!is.null(night)) {
        # In one piece, as an arc may run over the end of the time axis.
        start <- night$.start[1L]
        arc <- data.frame(.start = start,
            .end = start + sum(night$.end - night$.start))
        p <- p + .rim_arc(arc, colour = "grey30", linewidth = 1.4 * size)
    }
    if (!is.null(sampled)) {
        ticks <- data.frame(.t = .wrap_time(sampled, period, from),
            .y = if (sectors) tick^2 else tick)
        p <- p + geom_segment(aes(x = .data$.t, xend = .data$.t,
            y = .data$.y, yend = Inf), data = ticks, inherit.aes = FALSE,
            colour = "black", linewidth = 0.6 * size)
    }
    if (!is.null(facet.by)) {
        p <- p + facet_wrap(vars(.data$.panel), drop = FALSE)
    }

    quarters <- period * 0:3 / 4
    quarters <- if (period < 40) signif(quarters, 3) else round(quarters)
    guide <- guide_axis(check.overlap = TRUE)
    p + scale_x_continuous(limits = c(from, to), expand = c(0, 0),
            breaks = .wrap_time(quarters, period, from),
            labels = as.character(quarters),
            # The end of the last sector can differ from to by rounding.
            oob = function(x, ...) x) +
        (if (sectors) scale_y_sqrt(limits = c(0, rim^2), expand = c(0, 0),
            breaks = .square_breaks, guide = guide) else
            scale_y_continuous(limits = c(0, rim), expand = c(0, 0),
                breaks = .breaks_above_0, guide = guide)) +
        # Clockwise, with time 0 at the top.
        coord_radial(start = 2 * pi * from / period, expand = FALSE) +
        (if (is.null(colour.by)) NULL else if (is.factor(df$.colour))
            .scale_categorical("fill", grey = "missing",
                limits = levels(df$.colour)) else
            .scale_by(df, ".colour", "fill")) +
        .theme_tempoPlot() +
        # A round panel leaves room at its side, but not below.
        theme(axis.ticks.theta = element_blank(),
            axis.ticks.length.theta = unit(2.5 * size, "pt"),
            legend.position = if (is.null(facet.by)) "right" else "bottom",
            plot.caption = element_text(hjust = 0),
            plot.caption.position = "plot")
}

# Arcs on the rim of the circle, from .start to .end.
#' @importFrom ggplot2 aes .data geom_segment
.rim_arc <- function(df, ...) {
    geom_segment(aes(x = .data$.start, xend = .data$.end, y = Inf,
        yend = Inf), data = df, inherit.aes = FALSE, ...)
}

# Squares of whole numbers, which are evenly spaced on a square-root scale,
# such as 1, 4 and 9 or 4, 16 and 36. The centre has no 0, as in
# .breaks_above_0().
.square_breaks <- function(limits) {
    to <- floor(round(sqrt(max(limits)), 6))
    at <- unique(round(pretty(c(0, to), 3)))
    at[at > 0 & at <= to]^2
}

# Breaks of a linear radius. The centre needs no 0, which would stand beside
# the time on the left of a small panel.
.breaks_above_0 <- function(limits) {
    at <- pretty(c(0, max(limits)))
    at[at > 0 & at <= max(limits)]
}
