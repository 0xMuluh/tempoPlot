#' Plot dissimilarities between the samples of each subject
#'
#' \code{plotRecurrence()} draws, for each subject, a time by time matrix
#' of the dissimilarities between its samples. With \code{threshold}, it
#' draws a recurrence plot: the pairs of samples closer than the threshold.
#' With \code{level = "group"}, it draws one matrix with the mean of the
#' subjects for each pair of visits.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param dissimilarity \code{Character scalar}. Specifies the
#'   sample by sample dissimilarity in \code{metadata(x)}, as stored by
#'   \code{\link[mia:getDissimilarity]{mia::addDissimilarity()}}.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects.
#'
#' @param subjects \code{Character vector}. Subjects to draw, one panel
#'   each, or with \code{level = "group"} the subjects to average, such as
#'   those of one study arm. If \code{NULL}, draws all.
#'   (Default: \code{NULL})
#'
#' @param threshold \code{Numeric scalar}. Marks the pairs of samples with
#'   a dissimilarity of at most this. If \code{NULL}, colours by
#'   dissimilarity. With \code{level = "group"}, it is compared with the
#'   mean. (Default: \code{NULL})
#'
#' @param level \code{Character scalar}. Draws one matrix per subject
#'   (\code{"subject"}) or the mean over the subjects (\code{"group"}).
#'   (Default: \code{"subject"})
#'
#' @param min.n \code{Integer scalar}. With \code{level = "group"}, pairs of
#'   visits with fewer subjects are not drawn, and a caption says so. The
#'   default is a choice, not a rule. (Default: \code{5})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_rect]{geom_rect}}.
#'
#' @details
#' Each sample covers the time from halfway to its previous sample to
#' halfway to its next one, so the axes keep the spacing of the sampling
#' times. Visits are evenly spaced. The pairs of a sample with itself are
#' grey: their dissimilarity is zero by definition, so they are neither
#' recurrences nor part of the colour scale.
#'
#' With \code{level = "group"}, the value of two visits is the mean, over the
#' subjects with a sample at both, of the dissimilarity between the two
#' samples of the same subject. Samples of different subjects are never
#' compared, and each subject has the same weight. The matrix of ages in Dong
#' et al. (2023, doi:10.1128/spectrum.01722-23, Fig. 3E-F) looks alike but
#' shows something else: standardised mean similarities between samples of
#' pigs at two ages, which are not said to be of the same pig.
#'
#' The number of subjects is written in the tiles for a factor of up to ten
#' visits; else the caption gives its range, and column \code{n} of the
#' \code{data} of the plot all numbers.
#'
#' Each distinct value of \code{time.col} is one visit, and nothing is
#' interpolated. Uneven steps between visits are kept on numeric or date
#' axes. If the times differ between subjects, such as day 27 for one and
#' day 29 for another, they do not meet in a tile: first make a factor of
#' visits with one sample per subject and visit, such as with
#' \code{\link[base:cut]{cut()}}. When subjects miss visits, the means are
#' over different subjects, so a small difference between two tiles can come
#' from who was sampled. The colours of the means start at 0, the
#' dissimilarity of two equal samples, so means that are close together look
#' alike. To spread them, add a scale with other limits, such as
#' \code{ggplot2::scale_fill_viridis_c(limits = c(0.2, 0.4))}. The mean does
#' not show how much the subjects differ, and it is not a test; draw them with
#' \code{level = "subject"}.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @name plotRecurrence
#'
#' @examples
#' # Three bioreactors under the same perturbations
#' data("minimalgut", package = "miaTime")
#' tse <- mia::addDissimilarity(minimalgut, method = "bray",
#'     assay.type = "counts")
#' plotRecurrence(tse, dissimilarity = "bray", time.col = "Time.hr",
#'     group = "StudyIdentifier") +
#'     ggplot2::labs(x = "Time (h)", y = "Time (h)", fill = "Bray-Curtis")
#'
#' # Pairs of samples within a Bray-Curtis dissimilarity of 0.2
#' plotRecurrence(tse, dissimilarity = "bray", time.col = "Time.hr",
#'     group = "StudyIdentifier", subjects = "Bioreactor A",
#'     threshold = 0.2) +
#'     ggplot2::labs(x = "Time (h)", y = "Time (h)",
#'         fill = "Bray-Curtis dissimilarity of at most 0.2")
#'
#' # Mean of the three bioreactors
#' plotRecurrence(tse, dissimilarity = "bray", time.col = "Time.hr",
#'     group = "StudyIdentifier", level = "group", min.n = 3) +
#'     ggplot2::labs(x = "Time (h)", y = "Time (h)",
#'         fill = "Mean Bray-Curtis dissimilarity")
#'
#' # The pairs of times with a mean of at most 0.2
#' plotRecurrence(tse, dissimilarity = "bray", time.col = "Time.hr",
#'     group = "StudyIdentifier", threshold = 0.2, level = "group",
#'     min.n = 3) +
#'     ggplot2::labs(x = "Time (h)", y = "Time (h)",
#'         fill = "Mean Bray-Curtis dissimilarity of at most 0.2")
#'
#' # How far women are from their own earlier samples, week by week. Pairs of
#' # weeks with fewer than 12 women are not drawn.
#' data("temporalMicrobiome20", package = "miaTime")
#' tse <- temporalMicrobiome20
#' tse <- tse[, tse$day %in% seq(1, 36, by = 7)]
#' # Samples without a profile
#' empty <- is.na(colSums(SummarizedExperiment::assay(tse, "counts")))
#' tse <- mia::transformAssay(tse[, !empty], method = "relabundance")
#' tse <- mia::addDissimilarity(tse, method = "bray",
#'     assay.type = "relabundance")
#' tse$visit <- factor(tse$day)
#' plotRecurrence(tse, dissimilarity = "bray", time.col = "visit",
#'     group = "person_id", level = "group", min.n = 12) +
#'     ggplot2::labs(x = "Day", y = "Day",
#'         fill = "Mean Bray-Curtis dissimilarity")
NULL

#' @rdname plotRecurrence
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotRecurrence", signature = c(x = "SummarizedExperiment"),
    function(x, dissimilarity, time.col, group, subjects = NULL,
            threshold = NULL, level = c("subject", "group"), min.n = 5,
            ...) {
        level <- match.arg(level)
        .check_number(min.n, 1)
        .require_column(x, group)
        .check_longitudinal(x, time.col, group)
        d <- .get_dissimilarity(x, dissimilarity)
        .check_number(threshold, null = TRUE)
        subject <- as.character(colData(x)[[group]])
        if (is.null(subjects)) {
            subjects <- unique(subject)
        } else if (!is.character(subjects) ||
                !all(subjects %in% subject)) {
            stop("'subjects' must be values of the 'group' column.",
                call. = FALSE)
        }

        time <- colData(x)[[time.col]]
        tnum <- .time_numeric(time)
        if (level == "group") {
            return(.plot_mean_recurrence(d, subject, subjects, time,
                dissimilarity, time.col, threshold, min.n, ...))
        }
        df <- do.call(rbind, lapply(subjects, function(s) {
            i <- which(subject == s)
            i <- i[order(tnum[i])]
            edges <- .tile_edges(tnum[i], is.factor(time))
            k <- expand.grid(a = seq_along(i), b = seq_along(i))
            data.frame(.subject = s,
                xmin = edges$lower[k$a], xmax = edges$upper[k$a],
                ymin = edges$lower[k$b], ymax = edges$upper[k$b],
                # A sample is not compared with itself.
                dissimilarity = ifelse(k$a == k$b, NA_real_,
                    d[cbind(i[k$a], i[k$b])]))
        }))
        df$.subject <- factor(df$.subject, levels = subjects)
        names(df)[1L] <- group
        edges <- c("xmin", "xmax", "ymin", "ymax")
        df[edges] <- lapply(df[edges], .time_restore, time)
        .plot_recurrence(df, dissimilarity, time.col, group, threshold,
            levels(time), ...)
    }
)

#' @importFrom ggplot2 ggplot aes .data geom_rect labs facet_wrap vars
#'   scale_x_continuous scale_y_continuous theme
#' @importFrom utils modifyList
.plot_recurrence <- function(df, dissimilarity, time.col, group, threshold,
        levels, ..., limits = NULL) {
    p <- ggplot(df, aes(xmin = .data$xmin, xmax = .data$xmax,
        ymin = .data$ymin, ymax = .data$ymax))
    if (is.null(threshold)) {
        p <- p + geom_rect(aes(fill = .data$dissimilarity), ...) +
            .scale_sequential("fill", limits = limits) +
            labs(fill = dissimilarity)
    } else {
        df$recurrent <- df$dissimilarity <= threshold
        # Both keys are shown, also when no pair is recurrent.
        p <- p + do.call(geom_rect, modifyList(list(
            aes(fill = .data$recurrent), data = df, show.legend = TRUE),
            list(...))) +
            .scale_highlight("fill") +
            labs(fill = paste(dissimilarity, "<=", threshold))
    }
    if (!is.null(levels)) {
        breaks <- seq_along(levels)
        p <- p + scale_x_continuous(breaks = breaks, labels = levels) +
            scale_y_continuous(breaks = breaks, labels = levels)
    }
    if (!is.null(group)) {
        p <- p + facet_wrap(vars(.data[[group]]), scales = "free")
    }
    # Square panels: both axes are the same times.
    p + labs(x = time.col, y = time.col) +
        .theme_tempoPlot() +
        theme(aspect.ratio = 1)
}

# One matrix with the means of .mean_recurrence(). The number of subjects is
# in the tiles of up to ten visits, else its range is in the caption.
#' @importFrom ggplot2 aes .data geom_text labs theme element_blank
#'   element_text unit
.plot_mean_recurrence <- function(d, subject, subjects, time, dissimilarity,
        time.col, threshold, min.n, ...) {
    df <- .mean_recurrence(d, subject, subjects, .time_numeric(time),
        is.factor(time))
    shown <- df$n >= min.n
    same <- df$x == df$y
    if (!any(shown & !same)) {
        stop("No pair of times has at least 'min.n' = ", min.n, " subjects ",
            "with a sample at both; if their times differ, give 'time.col' ",
            "as a factor of visits.", call. = FALSE)
    }
    hidden <- !all(shown)
    df <- df[shown, , drop = FALSE]
    pairs <- df[df$x != df$y, , drop = FALSE]
    times <- c("x", "y", "xmin", "xmax", "ymin", "ymax")
    df[times] <- lapply(df[times], .time_restore, time)
    written <- nlevels(time) %in% seq_len(10L)
    p <- .plot_recurrence(df, paste("mean", dissimilarity), time.col, NULL,
        threshold, levels(time), ..., limits = .from_zero)
    if (written) {
        # White on the dark colours, which are those of low values.
        dark <- pairs$dissimilarity <=
            (threshold %||% mean(.from_zero(pairs$dissimilarity)))
        p <- p + geom_text(aes(x = .data$x, y = .data$y, label = .data$n),
            data = pairs, inherit.aes = FALSE, size = .text_size(),
            colour = ifelse(dark, "white", "black"))
    }
    p + labs(caption = paste(c(
            paste0(if (written) "Numbers: subjects with both visits." else
                paste0("Means of ", paste(unique(range(pairs$n)),
                    collapse = " to "), " subjects."),
                # The pairs above the threshold are light grey.
                if (is.null(threshold)) " Grey" else " Dark grey",
                ": the same visit."),
            if (hidden) paste("Not drawn: pairs of visits with fewer than",
                min.n, "subjects.")), collapse = "\n")) +
        # Pairs that are not drawn are blank.
        theme(panel.grid = element_blank(),
            plot.caption = element_text(hjust = 0),
            plot.caption.position = "plot",
            # Means are often close together. A wider bar helps to tell their
            # colours apart.
            legend.key.width = if (is.null(threshold))
                unit(3.2 * .base_size(), "pt"))
}

# Limits of a colour scale that starts at 0, or below if x has such values.
.from_zero <- function(x) {
    range(0, x)
}

# For each pair of times x and y of the subjects, the mean dissimilarity
# between the two samples of a subject and the number n of subjects it is
# the mean of, with the edges of the tile. A time with itself has no mean;
# its n is the number of samples.
.mean_recurrence <- function(d, subject, subjects, tnum, visit) {
    t <- sort(unique(tnum[subject %in% subjects]))
    total <- n <- matrix(0L, length(t), length(t))
    for (s in unique(subjects)) {
        i <- which(subject == s)
        k <- match(tnum[i], t)
        v <- d[i, i, drop = FALSE]
        known <- !is.na(v)
        v[!known] <- 0
        total[k, k] <- total[k, k] + v
        n[k, k] <- n[k, k] + known
    }
    edges <- .tile_edges(t, visit)
    k <- expand.grid(a = seq_along(t), b = seq_along(t))
    data.frame(x = t[k$a], y = t[k$b],
        xmin = edges$lower[k$a], xmax = edges$upper[k$a],
        ymin = edges$lower[k$b], ymax = edges$upper[k$b],
        dissimilarity = as.vector(ifelse(k$a == k$b | n == 0L, NA_real_,
            total / n)), n = as.vector(n))
}
