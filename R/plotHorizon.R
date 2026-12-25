#' Plot features over time as horizon strips
#'
#' \code{plotHorizon()} draws one strip per feature. Each value is centred,
#' cut into \code{bands} bands of equal height and the bands are overlaid,
#' so that larger deviations above and below the centre show as darker reds
#' and blues in a short strip.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits. Time differences, as in
#'   \code{max.gap}, are in days for \code{Date} and hours for
#'   \code{POSIXct} times.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects. If \code{NULL}, all samples
#'   form one series. (Default: \code{NULL})
#'
#' @param assay.type \code{Character scalar}. Specifies the assay to plot.
#'   (Default: \code{"counts"})
#'
#' @param features \code{Character vector}. Features to plot. If
#'   \code{NULL}, plots the \code{top} features with the largest mean.
#'   (Default: \code{NULL})
#'
#' @param top \code{Integer scalar}. Number of features to plot when
#'   \code{features} is \code{NULL}. (Default: \code{20})
#'
#' @param bands \code{Integer scalar}. Number of bands on each side of the
#'   centre. (Default: \code{3})
#'
#' @param centre \code{Character scalar}. Centres each series on its median
#'   (\code{"median"}), its first value (\code{"baseline"}) or its mean
#'   (\code{"mean"}). (Default: \code{"median"})
#'
#' @param level \code{Character scalar}. Draws one column of strips per
#'   subject (\code{"subject"}) or averages the subjects of each
#'   \code{group.by} group at each time (\code{"group"}).
#'   (Default: \code{"subject"})
#'
#' @param group.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that groups subjects when \code{level = "group"}. If
#'   \code{NULL}, all subjects form one group. It is not used, with a
#'   warning, when \code{level = "subject"}. (Default: \code{NULL})
#'
#' @param max.gap \code{Numeric scalar}. Breaks a strip where consecutive
#'   samples of a subject are further apart than this, in \code{time.col}
#'   units. For visits, \code{NULL} breaks strips at visits without a
#'   sample; otherwise \code{NULL} never breaks strips.
#'   (Default: \code{NULL})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_ribbon]{geom_ribbon}}.
#'
#' @details
#' The band height of a feature is the 95% quantile of its absolute
#' deviations from the centre, divided by \code{bands}. The quantile is taken
#' over all strips of the feature, without the samples that do not deviate,
#' so that a rare feature keeps its shades. Larger deviations are cut off at
#' the top of the darkest band: when more than 20 samples deviate, a single
#' extreme one does not flatten the strips. Strips of a feature are
#' comparable with each other, not with those of other features.
#'
#' Between two samples the deviation follows a straight line, and each band
#' starts where that line enters it. Visits are evenly spaced.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Fink I, et al. (2022). BiomeHorizon: visualizing microbiome time series
#' data in R. \emph{mSystems} 7(3):e01380-21.
#'
#' @name plotHorizon
#'
#' @examples
#' # 16 species in three bioreactors
#' data("minimalgut", package = "miaTime")
#' tse <- mia::transformAssay(minimalgut, method = "relabundance")
#' plotHorizon(tse, time.col = "Time.hr", group = "StudyIdentifier",
#'     assay.type = "relabundance", top = 8) +
#'     ggplot2::labs(x = "Time (h)")
#'
#' # Deviation from the first sample, averaged over the bioreactors
#' plotHorizon(tse, time.col = "Time.hr", group = "StudyIdentifier",
#'     assay.type = "relabundance", top = 8, centre = "baseline",
#'     level = "group") +
#'     ggplot2::labs(x = "Time (h)")
NULL

#' @rdname plotHorizon
#' @importFrom SummarizedExperiment colData
#' @importFrom stats ave median
#' @importFrom methods setMethod
#' @export
setMethod("plotHorizon", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, group = NULL, assay.type = "counts",
            features = NULL, top = 20, bands = 3,
            centre = c("median", "baseline", "mean"),
            level = c("subject", "group"), group.by = NULL, max.gap = NULL,
            ...) {
        centre <- match.arg(centre)
        level <- match.arg(level)
        .check_number(bands, 1)
        bands <- as.integer(bands)
        if (level == "subject" && !is.null(group.by)) {
            warning("'group.by' is used only with level = \"group\".",
                call. = FALSE)
        }
        df <- .feature_table(x, time.col, group, assay.type, features, top,
            "raw", level, group.by)
        time <- colData(x)[[time.col]]
        # Features in selection order, the most abundant at the top.
        df$.feature <- factor(df$.feature, levels = unique(df$.feature))
        df <- df[order(df$.feature, df$.panel, df$.time), , drop = FALSE]
        df$.series <- interaction(df$.feature, df$.panel, drop = TRUE)
        df <- .break_gaps(df, ".time", ".series", max.gap,
            visit = is.factor(time))

        mid <- switch(centre,
            median = ave(df$.value, df$.series, FUN = function(v)
                median(v, na.rm = TRUE)),
            mean = ave(df$.value, df$.series, FUN = function(v)
                mean(v, na.rm = TRUE)),
            baseline = ave(df$.value, df$.series, FUN = function(v) v[1L]))
        df$.value <- df$.value - mid
        df <- .horizon_bands(df, bands)
        df$.time <- .time_restore(df$.time, time)
        panel <- !is.null(if (level == "subject") group else group.by)
        .plot_horizon(df, time.col, bands, centre, panel, levels(time), ...)
    }
)

# One row per value and band: .band is +k above and -k below the centre,
# .y the part of the deviation inside band k, in band heights (0 to 1). df
# is sorted by .series and .time and has the .segment of .break_gaps().
#' @importFrom stats ave quantile
.horizon_bands <- function(df, bands) {
    height <- ave(abs(df$.value), df$.feature, FUN = function(v) {
        # Zeros, common in rare features, would pull the quantile to zero.
        v <- v[is.finite(v) & v > 0]
        if (length(v) == 0L) {
            return(1)
        }
        quantile(v, 0.95, names = FALSE) / bands
    })
    df$.z <- df$.value / height
    df <- .add_crossings(df, bands)
    res <- lapply(seq_len(bands), function(k) {
        up <- pmin(pmax(df$.z - (k - 1L), 0), 1)
        down <- pmin(pmax(-df$.z - (k - 1L), 0), 1)
        rbind(cbind(df, .band = k, .y = up),
            cbind(df, .band = -k, .y = down))
    })
    do.call(rbind, res)
}

# Add rows where the straight line between consecutive samples of a segment
# crosses the edge of a band (.z a whole number from -bands to bands), so
# that the bands keep the shape of the line when they are cut from it.
.add_crossings <- function(df, bands) {
    i <- .next_in_subject(df$.series, segment = df$.segment)
    i <- i[is.finite(df$.z[i]) & is.finite(df$.z[i + 1L])]
    from <- df$.z[i]
    to <- df$.z[i + 1L]
    added <- lapply(seq(-bands, bands), function(edge) {
        cross <- which((from < edge & to > edge) | (from > edge & to < edge))
        j <- i[cross]
        w <- (edge - from[cross]) / (to[cross] - from[cross])
        rows <- df[j, , drop = FALSE]
        for (col in c(".time", ".value")) {
            rows[[col]] <- df[[col]][j] +
                w * (df[[col]][j + 1L] - df[[col]][j])
        }
        rows$.z <- rep(edge, length(j))
        rows
    })
    df <- do.call(rbind, c(list(df), added))
    df[order(df$.series, df$.segment, df$.time), , drop = FALSE]
}

#' @importFrom ggplot2 ggplot aes .data geom_ribbon labs facet_grid vars
#'   scale_x_continuous theme element_blank element_text
.plot_horizon <- function(df, time.col, bands, centre, panel, levels, ...) {
    # Groups are drawn in the order of their levels: the darker bands lie on
    # top of the paler ones on both sides of the centre.
    df$.layer <- factor(df$.band, c(-seq_len(bands), seq_len(bands)))
    title <- paste0("deviation from ", centre, "\n(",
        if (bands > 1L) paste0("bands of 1/", bands) else "one band",
        " of the 95% quantile)")
    p <- ggplot(df, aes(x = .data$.time, ymin = 0, ymax = .data$.y,
            fill = .data$.band,
            group = interaction(.data$.layer, .data$.panel,
                .data$.segment))) +
        geom_ribbon(...) +
        # Legend from the highest band above the centre to the lowest below.
        .scale_diverging("fill", limits = c(-bands, bands),
            breaks = c(rev(seq_len(bands)), -seq_len(bands)),
            guide = .guide_names()) +
        facet_grid(rows = vars(.data$.feature),
            cols = if (panel) vars(.data$.panel), switch = "y") +
        labs(x = time.col, y = NULL, fill = title) +
        .theme_tempoPlot() +
        theme(axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            panel.grid.major.y = element_blank(),
            strip.text.y.left = element_text(angle = 0, hjust = 1))
    if (!is.null(levels)) {
        p <- p + scale_x_continuous(breaks = seq_along(levels),
            labels = levels)
    }
    p
}
