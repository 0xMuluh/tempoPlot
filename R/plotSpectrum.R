#' Plot the power spectrum of a series
#'
#' \code{plotSpectrum()} draws the Lomb-Scargle periodogram of a variable,
#' one curve per subject. Peaks show periodic changes, such as daily
#' rhythms.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param y \code{Character scalar}. Specifies the variable: a column of
#'   \code{colData(x)}, a row of \code{assay(x, assay.type)}, or
#'   \code{"<dimred>:<component>"}.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date}
#'   or \code{POSIXct}.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects. If \code{NULL}, all samples
#'   form one series. (Default: \code{NULL})
#'
#' @param assay.type \code{Character scalar}. Specifies the assay to
#'   retrieve \code{y} from when \code{y} is a feature name.
#'   (Default: \code{"counts"})
#'
#' @param fit \code{Character scalar}. Draws no fit (\code{"none"}) or a
#'   straight line on log-log axes (\code{"power"}) for each subject; the
#'   subtitle gives its slope, or the median and range of the slopes of
#'   more than six subjects. With a fit the spectra are drawn pale, with
#'   \code{alpha = 0.3} unless \code{alpha} is given.
#'   (Default: \code{"none"})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_line]{geom_line}}.
#'
#' @details
#' Frequencies are in cycles per \code{time.col} unit (per day for
#' \code{Date}, per hour for \code{POSIXct} times), from one cycle over
#' the series to just below half the median sampling rate. A linear trend
#' is removed first, and the first and last tenth of the samples are
#' tapered with a cosine bell, as
#' \code{\link[stats:spectrum]{spectrum}} does by default; the taper
#' reduces the leakage of power from low to high frequencies.
#' Series of fewer than ten samples are not tapered. The power is
#' normalised by the variance of the series. The periodogram allows
#' uneven sampling; for even sampling it equals the classical
#' periodogram. Subjects with fewer than four samples, or with the same
#' value in all samples, are left out with a message.
#'
#' The slope of the log-log fit gives the noise colour of the series:
#' about 0 for white noise, -1 for pink, -2 for brown and below for black
#' noise (Faust et al. 2018, doi:10.1186/s40168-018-0496-2).
#' \code{\link{plotNoise}} classifies the features of each subject by
#' this slope.
#'
#' The colour legend is shown for up to six subjects; with more it is
#' dropped, which leaves its space to the panel.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Lomb NR (1976). Least-squares frequency analysis of unequally spaced
#' data. \emph{Astrophysics and Space Science} 39:447-462.
#'
#' Scargle JD (1982). Studies in astronomical time series analysis. II.
#' \emph{The Astrophysical Journal} 263:835-853.
#'
#' @name plotSpectrum
#'
#' @examples
#' # Acetate in three bioreactors fasted once a day: two peaks on either
#' # side of 1/24 per hour (dashed); the lowest frequencies carry the slow
#' # rise and fall of acetate
#' data("minimalgut", package = "miaTime")
#' plotSpectrum(minimalgut, y = "Acetate", time.col = "Time_hr_num",
#'     group = "StudyIdentifier") +
#'     ggplot2::geom_vline(xintercept = 1 / 24, linetype = "dashed") +
#'     ggplot2::labs(x = "frequency (cycles per hour)",
#'         colour = "bioreactor")
#'
#' # Hourly samples with reads of four vessels of an artificial gut, hours
#' # 476 to 592, one sample per hour: the slope of the spectrum of the most
#' # abundant taxon on log-log axes
#' data("SilvermanAGutData", package = "miaTime")
#' tse <- SilvermanAGutData
#' tse <- tse[, tse$SampleType == "Hourly" &
#'     tse$Normal_Noise_Sample == "Normal" & tse$Time.hr %in% 476:592 &
#'     colSums(SummarizedExperiment::assay(tse)) > 0]
#' tse <- tse[, !duplicated(paste(tse$Vessel, tse$Time.hr))]
#' tse <- mia::transformAssay(tse, method = "relabundance")
#' plotSpectrum(tse, y = mia::getTop(tse, top = 1), time.col = "Time.hr",
#'     group = "Vessel", assay.type = "relabundance", fit = "power") +
#'     ggplot2::labs(x = "frequency (cycles per hour)", colour = "vessel")
#'
#' # Microbial load of 20 women sampled about daily for six weeks: with
#' # more than six subjects the subtitle summarises the slopes
#' data("temporalMicrobiome20", package = "miaTime")
#' tse <- temporalMicrobiome20[, !is.na(temporalMicrobiome20$day)]
#' plotSpectrum(tse, y = "cell_count_per_gram", time.col = "day",
#'     group = "person_id", fit = "power") +
#'     ggplot2::labs(x = "frequency (cycles per day)",
#'         y = "power of the cell count")
NULL

#' @rdname plotSpectrum
#' @importFrom methods setMethod
#' @export
setMethod("plotSpectrum", signature = c(x = "SummarizedExperiment"),
    function(x, y, time.col, group = NULL, assay.type = "counts",
            fit = c("none", "power"), ...) {
        fit <- match.arg(fit)
        design <- .spectral_design(x, time.col, group)
        found <- .subject_series(design,
            unname(.resolve_y(x, y, assay.type)), 4L)
        series <- found$series
        if (length(series) == 0L) {
            stop("No subject has four or more samples of 'y' with ",
                "different values.", call. = FALSE)
        }
        .removed_series(length(found$short), "subjects",
            "fewer than four samples of 'y'")
        .removed_series(length(found$constant), "subjects",
            "the same 'y' in all samples")
        df <- do.call(rbind, Map(function(s, id)
            cbind(.subject = id, .lomb_scargle(s$t, s$v)),
            series, names(series)))
        df$.subject <- factor(df$.subject, levels = intersect(
            levels(design$subject), names(series)))
        .plot_spectrum(df, y, time.col, group, fit, ...)
    }
)

# Times as numbers and subjects (a factor) of the samples of x; time.col
# must be continuous.
#' @importFrom SummarizedExperiment colData
.spectral_design <- function(x, time.col, group) {
    if (.check_longitudinal(x, time.col, group) == "visit") {
        stop("'time.col' must be numeric, Date or POSIXct.",
            call. = FALSE)
    }
    list(t = .time_numeric(colData(x)[[time.col]]),
        subject = if (is.null(group)) factor(rep("", ncol(x))) else
            .group_factor(x, group, "group"))
}

# Series of value (one per sample) for each subject of design, ordered by
# time, without missing values. Also the names of the subjects left out:
# short, with fewer than n samples, and constant, with a single value.
.subject_series <- function(design, value, n) {
    keep <- !is.na(value)
    series <- split(data.frame(t = design$t[keep], v = value[keep]),
        design$subject[keep])
    series <- lapply(series, function(s) s[order(s$t), , drop = FALSE])
    size <- vapply(series, nrow, integer(1))
    varies <- vapply(series, function(s) length(unique(s$v)) > 1L,
        logical(1))
    list(series = series[size >= n & varies],
        short = names(series)[size < n],
        constant = names(series)[size >= n & !varies])
}

# Message on n series left out because of why.
.removed_series <- function(n, what, why) {
    if (n > 0L) {
        message("Removed ", n, " ", what, " with ", why, ".")
    }
}

# Normalised Lomb-Scargle periodogram on a grid from one cycle over the
# series to just below half the median sampling rate: at half the rate of
# even sampling the sine is zero at all samples, and its power undefined.
#' @importFrom stats median var lm residuals spec.taper
.lomb_scargle <- function(t, v, n = 200L) {
    span <- max(t) - min(t)
    # Remove a linear trend and taper a tenth of the samples at each end;
    # that is none below ten samples.
    v <- spec.taper(residuals(lm(v ~ t)), p = 0.1)
    s2 <- var(v)
    fmax <- 0.5 / median(diff(t))
    freq <- seq(1 / span, fmax, length.out = n + 1L)[seq_len(n)]
    power <- vapply(freq, function(f) {
        w <- 2 * pi * f
        tau <- atan2(sum(sin(2 * w * t)), sum(cos(2 * w * t))) / (2 * w)
        c <- cos(w * (t - tau))
        s <- sin(w * (t - tau))
        (sum(v * c)^2 / sum(c^2) + sum(v * s)^2 / sum(s^2)) / (2 * s2)
    }, numeric(1))
    data.frame(frequency = freq, power = power)
}

# Slopes of up to six subjects as text, in lines of up to 70 characters,
# which fit a plot of 89 mm.
.slope_label <- function(slope) {
    text <- sprintf("%s: slope %.2f", names(slope), slope)
    n <- max(1, 70 %/% (max(nchar(text, "width")) + 2))
    rows <- split(text, ceiling(seq_along(text) / n))
    paste(vapply(rows, paste, character(1), collapse = "; "),
        collapse = "\n")
}

# Slope of a straight line through a periodogram on log-log axes.
#' @importFrom stats lm coef
.spectral_slope <- function(spectrum) {
    coef(lm(log10(power) ~ log10(frequency), data = spectrum))[[2L]]
}

#' @importFrom ggplot2 ggplot aes .data geom_line geom_smooth labs
#'   scale_x_log10 scale_y_log10
#' @importFrom stats median
.plot_spectrum <- function(df, y, time.col, group, fit = "none", ...) {
    many <- nlevels(df$.subject) > length(.okabe_ito)
    # Pale spectra keep the fits on top readable.
    line <- list(...)
    if (fit == "power" && is.null(line[["alpha"]])) {
        line$alpha <- 0.3
    }
    p <- ggplot(df, aes(x = .data$frequency, y = .data$power,
            colour = if (!is.null(group)) .data$.subject,
            group = .data$.subject)) +
        do.call(geom_line, line) +
        .scale_categorical("colour",
            guide = if (many) "none" else .guide_names()) +
        labs(x = paste("frequency (cycles per", time.col, "unit)"),
            y = paste("power of", y), colour = group) +
        .theme_tempoPlot()
    if (fit == "power") {
        # geom_smooth() fits on the log scales: the line of
        # .spectral_slope().
        slope <- vapply(split(df, df$.subject), .spectral_slope,
            numeric(1))
        label <- if (many) {
            sprintf("slopes of %d subjects: median %.2f, range %.2f to %.2f",
                length(slope), median(slope), min(slope), max(slope))
        } else if (is.null(group)) {
            sprintf("slope %.2f", slope)
        } else {
            .slope_label(slope)
        }
        p <- p + do.call(geom_smooth, c(list(method = "lm",
                formula = y ~ x, se = FALSE),
                if (is.null(group)) list(colour = "black"))) +
            scale_x_log10() +
            scale_y_log10() +
            labs(subtitle = label)
    }
    p
}
