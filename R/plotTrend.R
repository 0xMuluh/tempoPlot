#' Plot longitudinal trends
#'
#' \code{plotTrend()} plots a feature, colData column or ordination
#' component over time: one line per subject or boxes per time point, with
#' optional group summaries, model fits, and values relative to each
#' subject's first sample or to an event.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param y \code{Character scalar}. Specifies the feature, column or
#'   ordination component to plot: a column of \code{colData(x)}, a row of
#'   \code{assay(x, assay.type)}, or \code{"<dimred>:<component>"}.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits. Time differences, as in
#'   \code{max.gap} and \code{period}, are in days for \code{Date} and
#'   hours for \code{POSIXct} times.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects. (Default: \code{NULL})
#'
#' @param assay.type \code{Character scalar}. Specifies the assay to
#'   retrieve \code{y} from when \code{y} is a feature name.
#'   (Default: \code{"counts"})
#'
#' @param layout \code{Character scalar}. Specifies the plot layout:
#'   \code{"line"} draws one line per subject; \code{"box"} and
#'   \code{"violin"} draw boxes or violins of \code{y} per time point, one
#'   per \code{group.by} group side by side, with the subject lines and
#'   points of each group on its own boxes. Each group keeps its place at
#'   every time. (Default: \code{"line"})
#'
#' @param show.individuals \code{Logical scalar}. When \code{TRUE}, draws
#'   subject lines and points. When \code{FALSE}, hides subject lines and
#'   points, leaving only boxes or the smooth curve. (Default: \code{TRUE})
#'
#' @param smooth \code{Character scalar}. Specifies a group summary on top:
#'   \code{"none"}, \code{"mean"} or \code{"median"} (over the samples at
#'   each distinct time), or \code{"loess"} (loess curve). With irregular
#'   times, where most times have one sample, use \code{"loess"} or a
#'   factor of visits. (Default: \code{"none"})
#'
#' @param band \code{Numeric vector} of length 2. Draws the range between
#'   these quantiles of \code{y} at each distinct time, such as
#'   \code{c(0.25, 0.75)} for the interquartile range, per
#'   \code{group.by} group. The band ends where a group has fewer than
#'   three values at a time, so it needs at least two neighbouring times
#'   with three values each. (Default: \code{NULL})
#'
#' @param fit Model results on the scale of \code{y}, drawn over the data:
#'   a \code{character scalar} naming a numeric \code{colData(x)} column of
#'   fitted values per sample, drawn as a dashed line per subject, or a
#'   \code{data.frame} with the columns \code{time.col} and
#'   \code{estimate}, optionally \code{lower} and \code{upper} for an
#'   interval and the \code{group.by} column for one curve per group.
#'   Without the \code{group.by} column, the table draws one curve, such
#'   as a microbiota-for-age reference. Not combined with \code{baseline}
#'   or \code{rolling}. For effects, such as differences between groups,
#'   use \code{\link{plotTimeEffect}}. (Default: \code{NULL})
#'
#' @param baseline \code{Character scalar}. Expresses \code{y} relative to
#'   each subject's first sample: unchanged (\code{"none"}), as the
#'   difference (\code{"difference"}), the ratio (\code{"fold"}) or its log2
#'   (\code{"log2fold"}). Ratios need positive values, such as an assay
#'   with a pseudocount. For visits, a message gives the number of subjects
#'   without a sample at the first visit, whose first sample is a later one.
#'   (Default: \code{"none"})
#'
#' @param rolling \code{Character scalar}. Replaces \code{y} by a rolling
#'   statistic over the last \code{window} samples of each subject:
#'   \code{"mean"}, \code{"variance"}, \code{"acf1"} (lag-1
#'   autocorrelation) or \code{"slope"} (change of \code{y} per
#'   \code{time.col} unit, from a least-squares line; per visit step for
#'   visits). Rising variance and autocorrelation are early warning signals
#'   of a transition. Windows count samples, also across breaks of the
#'   line; subjects with fewer than \code{window} samples are dropped.
#'   (Default: \code{"none"})
#'
#' @param window \code{Integer scalar}. Number of samples in the rolling
#'   window. (Default: \code{5})
#'
#' @param detection \code{Numeric scalar}. Splits \code{y} into two panels,
#'   as in two-part models of zero-inflated data: its presence, a value
#'   above \code{detection}, as 1 or 0 (\code{"Prevalence"}), and its values
#'   in the samples where it is present (\code{"When present"}). Subject
#'   lines of the values break at absences, and \code{smooth = "mean"} gives
#'   the prevalence at each time. Not combined with \code{baseline},
#'   \code{rolling}, \code{fit} or boxes and violins. (Default: \code{NULL})
#'
#' @param period \code{Numeric scalar}. Wraps time into cycles of this
#'   length, in \code{time.col} units, to show daily or seasonal patterns;
#'   each cycle is drawn as its own line. Cycles start at time 0, which for
#'   \code{Date} and \code{POSIXct} times is 1970-01-01 (UTC), a Thursday.
#'   The times of \code{events} and of a \code{fit} table are then numbers
#'   from 0 to \code{period}, the time within one cycle. For \code{POSIXct}
#'   times and \code{period = 24}, these are the hours of the day in UTC.
#'   (Default: \code{NULL})
#'
#' @param events \code{data.frame}. Events or intervals to mark, one per
#'   row, with columns \code{start} and optionally \code{end} and
#'   \code{label}, in the units of \code{time.col} (visit levels for
#'   visits), relative to the event with \code{align.to}: interventions
#'   such as antibiotic courses, or the time intervals where groups differ,
#'   as estimated by MetaLonDA or SplinectomeR. Rows with an \code{end} are
#'   drawn as grey bands, the others as dashed vertical lines, with their
#'   label at the top. Events apply to all panels, unless they have the
#'   \code{facet.by} column: then each event is drawn in the panel of its
#'   value, such as the treatments of each sequence of a crossover trial, or
#'   of its subject where \code{facet.by} is \code{group}. Events of values
#'   that are not in the data are removed with a message; events of unknown
#'   subjects are kept, in panels without data. With \code{period}, an event
#'   with its \code{end} before its \code{start} runs over the end of the
#'   cycle, such as a night from 22 to 6. It is drawn as two bands, with the
#'   label on the longer one. To draw time relative to an event of each
#'   subject, use \code{align.to}.
#'   (Default: \code{NULL})
#'
#' @param align.to \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} with the time of an event for each subject, such as
#'   the start of a treatment, in the units of \code{time.col}. Time is then
#'   drawn relative to the event, marked by a dashed line at 0, and
#'   \code{smooth}, \code{band} and \code{fit} are drawn separately before
#'   the event and from time 0 on. The column must not contain NA values, so
#'   remove subjects without the event first. Not available for visits.
#'   (Default: \code{NULL})
#'
#' @param group.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that colours subjects, smooth curves and fits and
#'   splits boxes and violins. (Default: \code{NULL})
#'
#' @param facet.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} to facet by. (Default: \code{NULL})
#'
#' @param max.gap \code{Numeric scalar}. Breaks a subject's line where
#'   consecutive samples are further apart than this, in \code{time.col}
#'   units. For visits, \code{NULL} breaks lines at visits without a
#'   sample; otherwise \code{NULL} never breaks lines. (Default: \code{NULL})
#'
#' @param n.table \code{Logical scalar}. Should the number of subjects with a
#'   value of \code{y} be written below the panel, per \code{group.by} group
#'   and visit? For other times, see Details. Needs \code{group}, and a
#'   \code{group.by} with groups, not numbers. Not combined with
#'   \code{detection}. (Default: \code{FALSE})
#'
#' @param ... additional arguments passed to the main layer
#'   (\code{\link[ggplot2:geom_line]{geom_line}} for \code{layout = "line"},
#'   \code{\link[ggplot2:geom_boxplot]{geom_boxplot}} for
#'   \code{layout = "box"} or \code{\link[ggplot2:geom_violin]{geom_violin}}
#'   for \code{layout = "violin"}).
#'
#' @details
#' Numeric and \code{Date} times are drawn on a continuous axis. Visits are
#' drawn in level order, including levels without samples. With
#' \code{align.to}, the times of \code{fit} tables and \code{events} are
#' relative to the event as well; for \code{Date} times they are in days.
#' The plot data hold all columns of \code{colData(x)}, so further layers
#' can use them.
#'
#' Rename visits with the \code{labels} of
#' \code{\link[ggplot2]{scale_x_discrete}}, and order them with the levels
#' of the factor.
#'
#' Labelled \code{events} set the y scale, for room above the data, and
#' \code{period} sets the x scale. A scale added to the plot replaces
#' them, so give that scale an \code{expand} or \code{limits}.
#'
#' Bands and curves on wrapped time come from \code{events} and \code{fit}
#' as they are given: \code{plotTrend()} neither fits a rhythm nor tests it.
#' All cycles are drawn over each other, so a change from cycle to cycle is
#' hard to see; draw it without \code{period}. To look for the length of a
#' cycle, use \code{\link{plotSpectrum}}.
#'
#' Panels per sequence of a crossover trial show the values under each
#' treatment and whether they return to the start in the washout. They do not
#' estimate the effect of the treatment, which needs a model with treatment,
#' period and sequence. The mean at each time is over the samples at that
#' time, so subjects who drop out change it.
#'
#' \strong{Numbers below the panel.} \code{n.table = TRUE} counts subjects,
#' not samples, among the values that are drawn: after \code{align.to},
#' \code{baseline} and \code{rolling}, and without missing values of
#' \code{y}. With visits, there is a column for each visit. With numbers or
#' dates as time, there is a column for each sampled time if most times have
#' several samples and all are at least 1/15 of the time axis apart. Else,
#' where nearly every sample has its own time, lines divide the table at the
#' breaks of the time axis. Each number is then the subjects with at least one
#' sample from the line on its left up to, but not at, the line on its right;
#' the last column also includes the line on its right. With \code{period}, the
#' columns are always the four quarters of the cycle. A number per interval is
#' not the number of subjects at one time, nor the number behind a point of a
#' curve. A subject counts once per column, but in several columns if it is
#' sampled again, so the columns do not add up to the number of subjects. A
#' subject whose group changes counts in each of its groups. The numbers do not
#' tell why subjects are missing. Numbers that would overlap are left out; 0 is
#' written as 0.
#'
#' The table is placed by the scale of the y axis and the theme. Titles and
#' single settings of \code{theme()} can be added as usual, but another y
#' scale or a complete theme such as \code{theme_bw()} breaks its layout. A
#' layer added to the plot is also drawn in the table unless its data have a
#' column \code{.part} with the value \code{"values"}.
#'
#' A trend of \code{y} within a window raises the rolling variance and
#' autocorrelation by itself. Dakos et al. (2012) therefore remove slow
#' trends, by subtracting a Gaussian smooth of the series, before they
#' compute both; here \code{y} is used as it is, so give a detrended column
#' to read them as early warning signals. The autocorrelation of a short
#' window is imprecise and biased towards negative values, so \code{"acf1"}
#' warns when \code{window} is below 10.
#'
#' Fits that stop at an aligned event follow DiGiulio et al. (2015,
#' doi:10.1073/pnas.1502875112, Fig. 5). The prevalence and non-zero panels
#' of \code{detection} follow MaAsLin 3 (Nickols et al. 2026,
#' doi:10.1038/s41592-025-02923-9, Fig. 1b). Cycles of varying length, such
#' as menstrual cycles, are compared by rescaling each cycle to a common
#' length in a time column, then wrapping it with \code{period} (Gajer et
#' al. 2012, doi:10.1126/scitranslmed.3003605).
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Bokulich NA, et al. (2018). q2-longitudinal: longitudinal and
#' paired-sample analyses of microbiome data. \emph{mSystems} 3(6):e00219-18.
#'
#' Dakos V, et al. (2012). Methods for detecting early warnings of critical
#' transitions in time series illustrated using simulated ecological data.
#' \emph{PLoS One} 7(7):e41010.
#'
#' DiGiulio DB, et al. (2015). Temporal and spatial variation of the human
#' microbiota during pregnancy. \emph{PNAS} 112(35):11060-11065.
#'
#' Gajer P, et al. (2012). Temporal dynamics of the human vaginal
#' microbiota. \emph{Sci Transl Med} 4(132):132ra52.
#'
#' Nickols WA, et al. (2026). MaAsLin 3: refining and extending generalized
#' multivariable linear models for meta-omic association discovery.
#' \emph{Nat Methods} 23(3):554-564.
#'
#' Subramanian S, et al. (2014). Persistent gut microbiota immaturity in
#' malnourished Bangladeshi children. \emph{Nature} 510(7505):417-421.
#'
#' @seealso \code{\link{plotTimeEffect}} for effects over time.
#'
#' @name plotTrend
#'
#' @examples
#' data("hitchip1006", package = "miaTime")
#' tse <- hitchip1006
#' # Some profiles are stored twice; keep the first copy
#' counts <- SummarizedExperiment::assay(tse, "counts")
#' tse <- tse[, !duplicated(t(counts))]
#' tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 3))]
#'
#' # Divergence from each subject's first sample, computed by miaTime,
#' # per visit (the order of each subject's samples), by sex
#' tse <- miaTime::addBaselineDivergence(tse, group = "subject",
#'     time.col = "time", assay.type = "counts")
#' tse$visit <- factor(ave(tse$time, tse$subject, FUN = rank))
#' plotTrend(tse, y = "divergence", time.col = "visit", group = "subject",
#'     group.by = "sex", layout = "box") +
#'     ggplot2::labs(x = "Visit", y = "Divergence from first sample")
#'
#' # Divergence from each subject's previous sample, computed by miaTime
#' tse <- miaTime::addStepwiseDivergence(tse, group = "subject",
#'     time.col = "time", assay.type = "counts",
#'     name = c("stepwise", "step_time", "step_ref"))
#' plotTrend(tse, y = "stepwise", time.col = "visit", group = "subject",
#'     group.by = "sex", layout = "box") +
#'     ggplot2::labs(x = "Visit", y = "Divergence from previous sample")
#'
#' # Change in diversity from the first visit, mean by sex
#' plotTrend(tse, y = "diversity", time.col = "visit", group = "subject",
#'     group.by = "sex", baseline = "difference", smooth = "mean") +
#'     ggplot2::labs(x = "Visit")
#'
#' # Median diversity with the interquartile range, by sex
#' plotTrend(tse, y = "diversity", time.col = "visit", group = "subject",
#'     group.by = "sex", smooth = "median", band = c(0.25, 0.75),
#'     show.individuals = FALSE) +
#'     ggplot2::labs(x = "Visit", y = "Diversity")
#'
#' # The same with the number of subjects at each visit
#' plotTrend(tse, y = "diversity", time.col = "visit", group = "subject",
#'     group.by = "sex", smooth = "median", band = c(0.25, 0.75),
#'     show.individuals = FALSE, n.table = TRUE) +
#'     ggplot2::labs(x = "Visit", y = "Diversity", colour = "Sex",
#'         fill = "Sex")
#'
#' # By the time of each sample in the first year, with the subjects sampled
#' # in each interval: nobody was sampled between 4 and 6 months, so the curves
#' # rest on no data there
#' plotTrend(tse[, tse$time < 12], y = "diversity", time.col = "time",
#'     group = "subject", group.by = "sex", smooth = "loess",
#'     n.table = TRUE) +
#'     ggplot2::labs(x = "Time from the first sample (months)",
#'         y = "Diversity", colour = "Sex", fill = "Sex")
#'
#' # Mean diversity per visit and sex from a linear model, with 95%
#' # confidence intervals; each subject has one sample per visit
#' cd <- as.data.frame(SummarizedExperiment::colData(tse))
#' model <- lm(diversity ~ visit * sex, data = cd)
#' means <- expand.grid(visit = levels(tse$visit), sex = levels(tse$sex))
#' means <- cbind(means, predict(model, means, interval = "confidence"))
#' names(means)[3:5] <- c("estimate", "lower", "upper")
#' plotTrend(tse, y = "diversity", time.col = "visit", group = "subject",
#'     group.by = "sex", fit = means) +
#'     ggplot2::labs(x = "Visit", y = "Diversity")
#'
#' # Acetate in three replicate bioreactors sampled every few hours
#' data("minimalgut", package = "miaTime")
#' tse <- minimalgut
#' plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
#'     group = "StudyIdentifier", group.by = "StudyIdentifier") +
#'     ggplot2::labs(x = "Time (h)", colour = NULL, fill = NULL)
#'
#' # Fitted acetate of each bioreactor from a cubic time trend per reactor
#' cd <- as.data.frame(SummarizedExperiment::colData(tse))
#' model <- lm(Acetate ~ poly(Time_hr_num, 3) * StudyIdentifier, data = cd)
#' tse$fitted <- fitted(model)
#' plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
#'     group = "StudyIdentifier", group.by = "StudyIdentifier",
#'     fit = "fitted") +
#'     ggplot2::labs(x = "Time (h)", colour = NULL, fill = NULL)
#'
#' # Hours since Blautia hydrogenotrophica was added at 152 h, against the
#' # range of acetate before it was added, with loess curves fitted
#' # separately before and after
#' tse$added <- 152
#' before <- range(tse$Acetate[tse$Time_hr_num < 152])
#' plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
#'     group = "StudyIdentifier", group.by = "StudyIdentifier",
#'     align.to = "added", smooth = "loess") +
#'     ggplot2::annotate("rect", xmin = -Inf, xmax = Inf,
#'         ymin = before[1L], ymax = before[2L], alpha = 0.2) +
#'     ggplot2::labs(x = "Time since Blautia was added (h)",
#'         colour = NULL, fill = NULL)
#'
#' # Share of bioreactors where Blautia was detected, and its counts when
#' # detected
#' plotTrend(tse, y = "Blautia_hydrogenotrophica", time.col = "Time_hr_num",
#'     group = "StudyIdentifier", align.to = "added", detection = 0,
#'     smooth = "mean") +
#'     ggplot2::labs(x = "Time since Blautia was added (h)",
#'         y = "Blautia hydrogenotrophica")
#'
#' # Acetate over the day, one line per day and bioreactor
#' plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
#'     group = "StudyIdentifier", group.by = "StudyIdentifier",
#'     period = 24) +
#'     ggplot2::labs(x = "Time (h) within a period of 24 h",
#'         colour = NULL, fill = NULL)
#'
#' # Rolling variance of acetate over 10 samples
#' plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
#'     group = "StudyIdentifier", group.by = "StudyIdentifier",
#'     rolling = "variance", window = 10) +
#'     ggplot2::labs(x = "Time (h)", colour = NULL, fill = NULL)
#'
#' # Acetate with the batch phase and the addition of Blautia marked
#' events <- data.frame(start = c(0, 152), end = c(24, NA),
#'     label = c("batch", "Blautia added"))
#' plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
#'     group = "StudyIdentifier", group.by = "StudyIdentifier",
#'     events = events) +
#'     ggplot2::labs(x = "Time (h)", colour = NULL, fill = NULL)
#'
#' # Simulated daily rhythm: six people sampled every three hours for two
#' # days, with the night from 22 to 6 and a cosinor curve with its 95%
#' # confidence interval, both in hours of the day. The people do not differ
#' # here; with real data, use a mixed model with an effect of each person
#' set.seed(1)
#' cd <- expand.grid(hour = seq(0, 45, by = 3), person = paste0("P", 1:6))
#' cd$diversity <- 3 + 0.4 * cos(2 * pi * (cd$hour - 15) / 24) +
#'     rnorm(nrow(cd), sd = 0.2)
#' tse <- SummarizedExperiment::SummarizedExperiment(
#'     colData = S4Vectors::DataFrame(cd))
#' model <- lm(diversity ~ cos(2 * pi * hour / 24) + sin(2 * pi * hour / 24),
#'     data = cd)
#' curve <- data.frame(hour = seq(0, 24, by = 0.5))
#' curve <- cbind(curve, predict(model, curve, interval = "confidence"))
#' names(curve)[2:4] <- c("estimate", "lower", "upper")
#' plotTrend(tse, y = "diversity", time.col = "hour", group = "person",
#'     period = 24, fit = curve,
#'     events = data.frame(start = 22, end = 6, label = "night")) +
#'     ggplot2::labs(x = "Hour of the day", y = "Diversity")
#'
#' # Simulated crossover trial: each sequence of treatments has its own
#' # panel and its own bands
#' cd <- expand.grid(week = seq(0, 14, by = 2), person = paste0("P", 1:12))
#' cd$sequence <- ifelse(cd$person %in% paste0("P", 1:6), "Inulin first",
#'     "Placebo first")
#' start <- ifelse(cd$sequence == "Inulin first", 2, 10)
#' cd$butyrate <- 10 + rnorm(nrow(cd)) +
#'     4 * (cd$week > start & cd$week <= start + 4)
#' tse <- SummarizedExperiment::SummarizedExperiment(
#'     colData = S4Vectors::DataFrame(cd))
#' events <- data.frame(
#'     sequence = c("Inulin first", "Inulin first", "Placebo first",
#'         "Placebo first"),
#'     start = c(2, 10, 2, 10), end = c(6, 14, 6, 14),
#'     label = c("inulin", "placebo", "placebo", "inulin"))
#' plotTrend(tse, y = "butyrate", time.col = "week", group = "person",
#'     facet.by = "sequence", smooth = "mean", events = events) +
#'     ggplot2::labs(x = "Week", y = "Butyrate (mM)")
NULL

#' @rdname plotTrend
#' @importFrom ggplot2 labs
#' @importFrom methods setMethod
#' @export
setMethod("plotTrend", signature = c(x = "SummarizedExperiment"),
    function(x, y, time.col, group = NULL, assay.type = "counts",
            layout = c("line", "box", "violin"), show.individuals = TRUE,
            smooth = c("none", "mean", "median", "loess"), band = NULL,
            fit = NULL,
            baseline = c("none", "difference", "fold", "log2fold"),
            rolling = c("none", "mean", "variance", "acf1", "slope"),
            window = 5, detection = NULL, period = NULL, events = NULL,
            align.to = NULL,
            group.by = NULL, facet.by = NULL, max.gap = NULL,
            n.table = FALSE, ...) {
        layout <- match.arg(layout)
        smooth <- match.arg(smooth)
        baseline <- match.arg(baseline)
        rolling <- match.arg(rolling)
        type <- .check_longitudinal(x, time.col, group)
        .check_column(x, group.by)
        .check_column(x, facet.by)
        x <- .align_time(x, time.col, group, align.to)
        .check_trend_args(x, time.col, group, type, layout,
            show.individuals, band, fit, baseline, rolling, window,
            detection, period, events, facet.by)
        .check_n_table(x, n.table, group, group.by, detection)
        events <- .trend_events(events, x, time.col, group, facet.by,
            period)
        df <- .trend_data(x, y, time.col, group, assay.type, baseline,
            rolling, window, period, max.gap)
        if (!is.null(detection)) {
            df <- .two_part(df, detection)
        }

        ylab <- switch(baseline, none = y,
            difference = paste("Change in", y),
            fold = paste("Fold change in", y),
            log2fold = paste("log2 fold change in", y))
        if (rolling != "none") {
            ylab <- paste0("Rolling ", rolling, " of ", ylab, " (", window,
                " samples)")
        }
        xlab <- paste0(time.col, if (!is.null(align.to))
            paste(" since", align.to), if (!is.null(period))
            paste(" within a period of", period))
        .plot_trend(df, time.col, layout, show.individuals, smooth, band,
            fit, group.by, facet.by, events, !is.null(align.to),
            ..., cycle = period, n.table = n.table) +
            .scale_period(period) + labs(x = xlab, y = ylab)
    }
)

# Room above the data for the labels of events at the top of the panel.
# Shared with plotProfiles.
#' @importFrom ggplot2 scale_y_continuous expansion
.label_room <- function(events) {
    if ("label" %in% names(events)) {
        scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))
    }
}

# Axis of one whole period, with breaks at its quarters. The limits grow
# with the boxes at its ends.
#' @importFrom ggplot2 scale_x_continuous
.scale_period <- function(period) {
    if (!is.null(period)) {
        scale_x_continuous(limits = function(l) range(l, 0, period),
            breaks = seq(0, period, length.out = 5L))
    }
}

# Errors on the arguments of plotTrend that its helpers do not check, and
# on the combinations it cannot draw.
#' @importFrom SummarizedExperiment colData
.check_trend_args <- function(x, time.col, group, type, layout,
        show.individuals, band, fit, baseline, rolling, window, detection,
        period, events, facet.by) {
    .check_flag(show.individuals)
    if (!is.null(band) && !(is.numeric(band) && length(band) == 2L &&
            all(band >= 0 & band <= 1) && band[1L] < band[2L])) {
        stop("'band' must be NULL or two increasing probabilities.",
            call. = FALSE)
    }
    if (!(is.null(fit) ||
            .is_one_name(fit) && is.numeric(colData(x)[[fit]]) ||
            is.data.frame(fit) &&
                all(c(time.col, "estimate") %in% names(fit)))) {
        stop("'fit' must be a numeric column of colData(x) or a data.frame ",
            "with the columns '", time.col, "' and estimate.", call. = FALSE)
    }
    if (!is.null(fit) && (baseline != "none" || rolling != "none")) {
        stop("'fit' cannot be combined with 'baseline' or 'rolling'.",
            call. = FALSE)
    }
    .check_number(window, 2)
    if (rolling == "acf1" && window < 10) {
        warning("The autocorrelation of windows of fewer than 10 samples is ",
            "imprecise and biased towards negative values; use a larger ",
            "'window'.", call. = FALSE)
    }
    .check_number(detection, null = TRUE)
    if (!is.null(detection) && (layout != "line" || baseline != "none" ||
            rolling != "none" || !is.null(fit))) {
        stop("'detection' needs layout = \"line\", without 'baseline', ",
            "'rolling' or 'fit'.", call. = FALSE)
    }
    .check_number(period, 0, open = TRUE, null = TRUE)
    if (!is.null(period) && type == "visit") {
        stop("'period' needs numeric, Date or POSIXct times.", call. = FALSE)
    }
    if (!is.null(period) && is.data.frame(fit)) {
        .check_cycle(fit[[time.col]], period, paste0("'fit$", time.col, "'"))
    }
    if (any(group %in% names(events)) && !identical(facet.by, group)) {
        stop("'events' of single subjects need facet.by = group; use ",
            "'align.to' for an event time per subject.", call. = FALSE)
    }
}

# Errors on n.table of plotTrend and what it cannot count.
#' @importFrom SummarizedExperiment colData
.check_n_table <- function(x, n.table, group, group.by, detection) {
    .check_flag(n.table)
    if (!n.table) {
        return(invisible())
    }
    if (is.null(group)) {
        stop("'n.table' needs 'group', to count the subjects.",
            call. = FALSE)
    }
    if (!is.null(detection)) {
        stop("'n.table' cannot be combined with 'detection': its two panels ",
            "have different subjects.", call. = FALSE)
    }
    v <- if (!is.null(group.by)) colData(x)[[group.by]]
    if (is.numeric(v) || inherits(v, c("Date", "POSIXct", "difftime"))) {
        stop("'n.table' needs groups in 'group.by', but '", group.by,
            "' has numbers or times; use a factor.", call. = FALSE)
    }
}

# Error unless the times v are numbers within one cycle, 0 to period.
.check_cycle <- function(v, period, what) {
    if (!(is.numeric(v) || is.logical(v) && all(is.na(v))) ||
            any(v < 0 | v > period, na.rm = TRUE)) {
        stop(what, " must hold numbers from 0 to ", period, ", the time ",
            "within one cycle, with 'period'.", call. = FALSE)
    }
}

# Checked events of plotTrend, in cycle time with period. In a facet.by
# column, they take the values of that column of x, with its levels, so that
# they neither reorder the panels nor add empty ones.
#' @importFrom SummarizedExperiment colData
.trend_events <- function(events, x, time.col, group, facet.by, period) {
    if (!is.null(period)) {
        events <- .cycle_events(events, period)
        x[[time.col]] <- .time_numeric(colData(x)[[time.col]])
    }
    panel <- if (!identical(facet.by, group)) facet.by
    events <- .check_events(events, x, time.col, panel)
    if (any(panel %in% names(events))) {
        v <- colData(x)[[panel]]
        events[[panel]] <- v[match(as.character(events[[panel]]),
            as.character(v))]
    }
    events
}

# Events in cycle time. An event whose end is before its start runs over the
# end of the cycle: it is split into two rows, and its label stays on the
# longer one. .check_events() stops on events without a start.
.cycle_events <- function(events, period) {
    if (!is.data.frame(events) || !"start" %in% names(events)) {
        return(events)
    }
    events <- as.data.frame(events)
    for (col in intersect(c("start", "end"), names(events))) {
        .check_cycle(events[[col]], period, paste0("'events$", col, "'"))
    }
    over <- which(events[["end"]] < events[["start"]])
    if (length(over) == 0L) {
        return(events)
    }
    # A start at the end of the cycle is a start at 0.
    events$start[over] <- events$start[over] %% period
    over <- over[events$end[over] < events$start[over]]
    # An end at 0 is an end at the end of the cycle, without a second part.
    split <- over[events$end[over] > 0]
    second <- events[split, , drop = FALSE]
    second$start <- rep(0, nrow(second))
    events$end[over] <- period
    if ("label" %in% names(events)) {
        events$label <- as.character(events$label)
        second$label <- as.character(second$label)
        longer <- second$end > period - events$start[split]
        events$label[split[longer]] <- ""
        second$label[!longer] <- ""
    }
    rbind(events, second)
}

# x with time.col made relative to the event time in the align.to column,
# which must have the type of time.col and be constant within subjects.
#' @importFrom SummarizedExperiment colData
.align_time <- function(x, time.col, group, align.to) {
    .check_column(x, align.to)
    if (is.null(align.to)) {
        return(x)
    }
    time <- colData(x)[[time.col]]
    event <- colData(x)[[align.to]]
    if (is.factor(time) || !(if (is.numeric(time)) is.numeric(event) else
            inherits(event, class(time)[1L]))) {
        stop("'align.to' must be a column with the type of 'time.col', ",
            "which must be numeric, Date or POSIXct.", call. = FALSE)
    }
    if (anyNA(event)) {
        stop("'align.to' must not contain NA values; remove the ",
            "subjects without the event.", call. = FALSE)
    }
    subject <- if (is.null(group)) "" else colData(x)[[group]]
    if (anyDuplicated(unique(data.frame(subject, event))$subject)) {
        stop("'align.to' must be constant within each subject.",
            call. = FALSE)
    }
    x[[time.col]] <- .time_numeric(time) - .time_numeric(event)
    x
}

# colData of x ordered by time, with the value .y (relative to the first
# sample with baseline, or a rolling statistic), the subject .id and one
# .line per subject, gap segment and period cycle.
#' @importFrom SummarizedExperiment colData
#' @importFrom stats ave
.trend_data <- function(x, y, time.col, group, assay.type, baseline,
        rolling, window, period, max.gap) {
    df <- as.data.frame(colData(x), optional = TRUE)
    df$.y <- unname(.resolve_y(x, y, assay.type))
    df <- .break_gaps(.order_time(df, time.col, group), time.col, group,
        max.gap)
    df$.id <- if (is.null(group)) 1L else df[[group]]
    if (baseline != "none") {
        .check_baseline(df, time.col, ratio = baseline != "difference")
        first <- ave(df$.y, df$.id, FUN = function(v) v[1L])
        df$.y <- switch(baseline, difference = df$.y - first,
            fold = df$.y / first, log2fold = log2(df$.y / first))
    }
    if (rolling != "none") {
        tnum <- .time_numeric(df[[time.col]])
        v <- df$.y
        for (i in split(seq_along(v), df$.id)) {
            df$.y[i] <- .rolling(v[i], rolling, as.integer(window), tnum[i])
        }
        # The first window - 1 samples of each subject have no value.
        df <- df[!is.na(df$.y), , drop = FALSE]
        if (nrow(df) == 0L) {
            stop("No subject has 'window' samples for 'rolling'.",
                call. = FALSE)
        }
    }
    cycle <- 0L
    if (!is.null(period)) {
        t <- .time_numeric(df[[time.col]])
        cycle <- t %/% period
        df[[time.col]] <- t %% period
    }
    df$.line <- interaction(df$.id, df$.segment, cycle, drop = TRUE)
    df
}

# Error on values without a ratio to the baseline, and a message on the
# subjects whose baseline is not at the first visit.
.check_baseline <- function(df, time.col, ratio) {
    low <- sum(df$.y <= 0, na.rm = TRUE)
    if (ratio && low > 0L) {
        stop("'baseline' ratios need positive values, but ", low, " of ",
            nrow(df), " are zero or negative; use an assay with a ",
            "pseudocount, or \"difference\".", call. = FALSE)
    }
    time <- df[[time.col]]
    if (is.factor(time)) {
        first <- .levels_of(time)[1L]
        n <- length(unique(df$.id))
        late <- n - length(unique(df$.id[time == first]))
        if (late > 0L) {
            message(late, " of ", n, " subjects have no sample at the first ",
                "visit, '", first, "'; their baseline is their first later ",
                "sample.")
        }
    }
}

# df twice, in the panels .part: presence of .y above detection as 1 or 0,
# and .y of the samples where it is present, with lines broken at absences.
.two_part <- function(df, detection) {
    presence <- df
    presence$.y <- as.numeric(.present(df$.y, detection))
    presence$.part <- "Prevalence"
    present <- presence$.y %in% 1
    df$.line <- interaction(df$.line, cumsum(!present), drop = TRUE)
    df$.part <- "When present"
    df <- rbind(presence, df[present, , drop = FALSE])
    df$.part <- factor(df$.part, c("Prevalence", "When present"))
    df
}

#' @importFrom utils modifyList
#' @importFrom ggplot2 ggplot aes .data geom_line geom_point geom_boxplot
#'   geom_violin geom_vline facet_wrap facet_grid vars labs
.plot_trend <- function(df, time.col, layout, show.individuals, smooth,
        band, fit, group.by, facet.by, events, aligned, ...,
        cycle = NULL, n.table = FALSE) {
    numbers <- NULL
    if (n.table) {
        numbers <- .subject_table(df, time.col, group.by, facet.by, fit,
            cycle, .label_room(events)$expand)
        df$.part <- .table_part("values")
        if (is.data.frame(fit)) {
            fit$.part <- .table_part("values")
        }
    }
    # After align.to, summaries and fits stop at the event: one curve
    # before it and one from time 0 on.
    df$.side <- if (aligned) df[[time.col]] >= 0 else TRUE
    # All layers of a group are drawn at the place of its boxes.
    x.col <- time.col
    # Times on the axis, a whole cycle with period: labels of events in the
    # right half end at their event.
    span <- if (is.null(cycle)) df[[time.col]] else c(0, cycle)
    visits <- if (is.factor(df[[time.col]])) levels(df[[time.col]])
    dots <- list(...)
    if (layout != "line" && .side_by_side(df, time.col, group.by,
            facet.by)) {
        x.col <- ".x"
        groups <- .dodge_levels(df[[group.by]])
        width <- dots[["width"]] %||% (.time_step(df[[time.col]]) *
            if (layout == "box") 0.75 else 0.9)
        # Boxes nearly fill the place of their group.
        dots$width <- 0.9 * width / length(groups)
        dots <- modifyList(list(position = "identity", orientation = "x"),
            dots)
        df$.x <- .dodge_x(df, time.col, group.by, groups, width, visits)
        if (is.data.frame(fit)) {
            fit$.x <- .dodge_x(fit, time.col, group.by, groups, width,
                visits)
        }
    }
    # group.by sets the fill of boxes, violins and bands too.
    p <- ggplot(df, aes(x = .data[[x.col]], y = .data$.y,
            colour = if (!is.null(group.by)) .data[[group.by]],
            fill = if (!is.null(group.by)) .data[[group.by]])) +
        .events_layer(events, "bands", text = TRUE, x = span)
    if (layout != "line") {
        # One box or violin per time and group.by group; individual points
        # replace the outlier points of boxes.
        geom <- if (layout == "box") geom_boxplot else geom_violin
        args <- c(if (layout == "box") list(outliers = !show.individuals),
            if (!is.null(group.by)) list(alpha = 0.4))
        p <- p + do.call(geom, c(list(aes(group = if (is.null(group.by))
                .data[[time.col]] else
                interaction(.data[[time.col]], addNA(.data[[group.by]])),
            colour = NULL)), modifyList(as.list(args), dots)))
    }
    # Individuals fade under a summary, and when there are many of them.
    summarised <- layout != "line" || smooth != "none" || !is.null(fit) ||
        !is.null(band)
    alpha <- if (summarised) 0.3 else min(1, 30 / nlevels(df$.line))
    fade <- if (alpha < 1) list(alpha = alpha) else list()
    if (show.individuals) {
        line_args <- if (layout == "line") modifyList(fade, dots) else fade
        p <- p + do.call(geom_line, c(list(aes(group = .data$.line)),
            line_args)) + do.call(geom_point, fade)
    }
    p + list(.trend_summaries(df, time.col, smooth, band, group.by),
        if (is.character(fit)) geom_line(aes(y = .data[[fit]],
            group = interaction(.data$.line, .data$.side)),
            linetype = "dashed", linewidth = 1),
        if (is.data.frame(fit)) .fit_layers(fit, time.col, group.by,
            split = aligned, x.col = x.col),
        .events_layer(events, "markers", text = TRUE, x = span),
        if (!n.table) .label_room(events),
        if (aligned) geom_vline(xintercept = 0, linetype = "dashed",
            colour = "grey40"),
        if (!is.null(df[[".part"]])) facet_grid(rows = vars(.data$.part),
            cols = if (!is.null(facet.by)) vars(.data[[facet.by]]),
            scales = "free_y") else if (!is.null(facet.by))
            facet_wrap(vars(.data[[facet.by]])),
        .visit_axis(visits, blank = x.col == ".x"),
        labs(colour = group.by, fill = group.by),
        .scale_by(df, group.by, c("colour", "fill")),
        .theme_tempoPlot(), numbers)
}

# The panels of a plot with n.table: "values" above "subjects".
.table_part <- function(part) factor(part, levels = c("values", "subjects"))

# The numbers of subjects below the values of df as a list of layers, with
# the scales and the theme that place them. cycle is the period, whose axis
# is that of .scale_period(), and expand that of the y scale.
#' @importFrom ggplot2 element_blank theme waiver
.subject_table <- function(df, time.col, group.by, facet.by, fit, cycle,
        expand) {
    # The table lies far below all values, so that the y scale can tell the
    # two panels apart.
    r <- c(df$.y, if (is.character(fit)) df[[fit]], if (is.data.frame(fit))
        unlist(fit[names(fit) %in% c("estimate", "lower", "upper")]))
    if (!any(is.finite(df$.y))) {
        stop("'n.table' has nothing to count: no sample has a value of 'y'.",
            call. = FALSE)
    }
    r <- range(r, finite = TRUE)
    by <- !is.null(group.by)
    columns <- .count_columns(df[[time.col]], cycle)
    cells <- !is.null(columns$breaks)
    numbers <- .count_subjects(df, columns, time.col, group.by, facet.by)
    numbers$.part <- .table_part("subjects")
    list(
        .number_table(numbers, by,
            if (by) paste(.dodge_levels(df[[group.by]])) else
                if (!cells) "subjects",
            heading = if (cells) "subjects per interval" else
                if (by) "number of subjects",
            top = NULL, check.overlap = TRUE,
            base = floor(r[1L] - 10 * diff(r)) - 1, lines = columns$breaks,
            expand = expand %||% waiver()),
        if (is.null(cycle)) .count_axis(columns),
        theme(strip.text.y = element_blank(),
            strip.background.y = element_blank()))
}

# Columns of the table of subjects: their places (at) on the axis of the
# values time, which are the visits or the sampled times. If most times have
# a single sample, or if the times are too close for a number each, or are
# within a cycle, the columns are the intervals between breaks (with their
# labels, if any).
#' @importFrom stats median
.count_columns <- function(time, cycle) {
    if (is.factor(time)) {
        return(list(at = factor(levels(time), levels = levels(time))))
    }
    if (is.null(cycle)) {
        at <- sort(unique(time))
        t <- .time_numeric(at)
        shared <- median(tabulate(match(time, at))) >= 2
        if (length(at) == 1L ||
                shared && min(diff(t)) >= diff(range(t)) / 15) {
            return(list(at = at))
        }
    }
    breaks <- if (is.null(cycle)) pretty(range(time)) else
        seq(0, cycle, length.out = 5L)
    labels <- attr(breaks, "labels")
    attr(breaks, "labels") <- NULL
    b <- .time_numeric(breaks)
    list(at = .time_restore((b[-1L] + b[-length(b)]) / 2, time),
        breaks = breaks, labels = labels)
}

# Number of subjects (.n) with a value in df at each of the columns (.x) of
# .count_columns(), per level of group.by (.by) and of facet.by. Samples
# without a level are counted too, as they are drawn.
.count_subjects <- function(df, columns, time.col, group.by, facet.by) {
    t <- .time_numeric(df[[time.col]])
    i <- if (is.null(columns$breaks)) {
        match(t, .time_numeric(columns$at))
    } else {
        findInterval(t, .time_numeric(columns$breaks),
            rightmost.closed = TRUE)
    }
    one <- rep("", nrow(df))
    by <- if (is.null(group.by)) one else as.character(df[[group.by]])
    groups <- if (is.null(group.by)) "" else .dodge_levels(df[[group.by]])
    panel <- if (is.null(facet.by)) one else df[[facet.by]]
    panels <- unique(panel)
    seen <- unique(data.frame(i = i, by = match(by, groups),
        panel = match(panel, panels),
        id = as.character(df$.id))[!is.na(df$.y), , drop = FALSE])
    # In the order of the cells.
    n <- table(factor(seen$i, seq_along(columns$at)),
        factor(seen$by, seq_along(groups)),
        factor(seen$panel, seq_along(panels)))
    cells <- expand.grid(i = seq_along(columns$at), by = seq_along(groups),
        panel = seq_along(panels))
    numbers <- data.frame(.x = columns$at[cells$i],
        .by = factor(groups[cells$by], levels = groups[!is.na(groups)]),
        .n = as.vector(n))
    if (!is.null(facet.by)) {
        numbers[[facet.by]] <- panels[cells$panel]
    }
    numbers
}

# Time axis with breaks at the sampled times or at the ends of the intervals
# of .count_columns(); visits have their own.
#' @importFrom ggplot2 guide_axis scale_x_continuous scale_x_date
#'   scale_x_datetime waiver
.count_axis <- function(columns) {
    breaks <- columns$breaks %||% columns$at
    if (is.factor(breaks)) {
        return(NULL)
    }
    scale <- if (inherits(breaks, "Date")) scale_x_date else
        if (inherits(breaks, "POSIXct")) scale_x_datetime else
        scale_x_continuous
    scale(breaks = breaks, labels = columns$labels %||% waiver(),
        guide = guide_axis(check.overlap = TRUE))
}

# Axis of the visits, at 1, 2, ... For layers drawn at numbers (.dodge_x),
# a blank layer gives the visits to the scale, so that a scale_x_discrete()
# added by the user has them too. Shared with plotTimeEffect.
#' @importFrom ggplot2 aes .data geom_blank scale_x_discrete
.visit_axis <- function(visits, blank) {
    if (is.null(visits)) {
        return(NULL)
    }
    list(if (blank) geom_blank(aes(x = .data$.visit),
            data = data.frame(.visit = factor(visits, visits)),
            inherit.aes = FALSE),
        scale_x_discrete(limits = visits))
}

# TRUE when at least two levels of the column by have samples at the same
# time in one panel, so that their boxes are drawn side by side.
.side_by_side <- function(df, time.col, by, facet.by) {
    if (is.null(by)) {
        return(FALSE)
    }
    cells <- unique(df[unique(c(time.col, facet.by, by))])
    anyDuplicated(cells[unique(c(time.col, facet.by))]) > 0L
}

# Levels of the column v drawn side by side; missing values come last.
.dodge_levels <- function(v) {
    c(.levels_of(v), if (anyNA(v)) NA)
}

# Smallest distance between the values of time on its axis.
.time_step <- function(time) {
    step <- if (!is.factor(time)) diff(sort(as.numeric(time)))
    # Times after rounding, as with period, are the same time.
    step <- step[step > 1e-8]
    if (length(step) == 0L) 1 else min(step)
}

# Times of df with the levels groups of its column by (may be NULL or not
# in df) side by side, over width in total. A level keeps its place at
# times without the others. visits gives the visits at 1, 2, ...
.dodge_x <- function(df, time.col, by, groups, width, visits = NULL) {
    x <- df[[time.col]]
    if (!is.null(visits)) {
        x <- match(as.character(x), visits)
    }
    if (!any(by %in% names(df))) {
        return(x)
    }
    n <- length(groups)
    shift <- (match(as.character(df[[by]]), groups) - (n + 1) / 2) *
        width / n
    x + ifelse(is.na(shift), 0, shift)
}

# Group summaries over the samples at each time: the band between two
# quantiles, and the mean, median or loess curve.
#' @importFrom ggplot2 aes .data stat_summary geom_smooth
#' @importFrom stats median quantile
.trend_summaries <- function(df, time.col, smooth, band, group.by) {
    if (smooth %in% c("mean", "median") || !is.null(band)) {
        .single_sample_means(df[[time.col]], df[[".part"]],
            "'smooth' and 'band'",
            "smooth = \"loess\" or a factor of visits")
    }
    by <- aes(group = interaction(if (is.null(group.by)) 1L else
        .data[[group.by]], .data$.side))
    # Quantiles of one or two values are no spread: the band ends there,
    # without a warning on the missing limits (na.rm).
    limit <- function(prob) {
        function(v) if (length(v) < 3L) NA_real_ else
            quantile(v, prob, names = FALSE)
    }
    list(if (!is.null(band)) stat_summary(by, fun.min = limit(band[1L]),
            fun.max = limit(band[2L]),
            fun = median, geom = "ribbon", alpha = 0.2, colour = NA,
            na.rm = TRUE),
        switch(smooth, none = NULL,
            loess = geom_smooth(by, method = "loess", formula = y ~ x,
                se = FALSE, linewidth = 1),
            stat_summary(by, fun = if (smooth == "mean") mean else median,
                geom = "line", linewidth = 1)))
}

# Line and interval of a results table, one per group.by group if the
# table has that column, split at time 0 with split and drawn at the column
# x.col. ... goes to the line. Shared with plotTimeEffect and
# plotIndividuality.
#' @importFrom utils modifyList
#' @importFrom ggplot2 aes .data geom_line geom_ribbon labs
.fit_layers <- function(fit, time.col, group.by, split = FALSE,
        x.col = time.col, ...) {
    by <- if (!is.null(group.by) && group.by %in% names(fit)) group.by
    fit$.curve <- interaction(if (is.null(by)) 1L else fit[[by]],
        if (split) fit[[time.col]] >= 0 else TRUE)
    line <- do.call(geom_line, c(list(aes(x = .data[[x.col]],
            y = .data$estimate, group = .data$.curve,
            colour = if (!is.null(by)) .data[[by]]),
        data = fit, inherit.aes = FALSE),
        modifyList(list(linewidth = 1), list(...))))
    if (!all(c("lower", "upper") %in% names(fit))) {
        return(list(line))
    }
    list(geom_ribbon(aes(x = .data[[x.col]], ymin = .data$lower,
            ymax = .data$upper, group = .data$.curve,
            fill = if (!is.null(by)) .data[[by]]),
        data = fit, inherit.aes = FALSE, alpha = 0.2), line, labs(fill = by))
}

# Statistic over the last window values; NA until the window is full.
# t gives the times, used by "slope", the least-squares slope over the
# values that are not NA.
#' @importFrom stats var cor cov
.rolling <- function(v, stat, window, t) {
    n <- length(v)
    out <- rep(NA_real_, n)
    for (i in seq_len(n)[seq_len(n) >= window]) {
        j <- (i - window + 1L):i
        w <- v[j]
        ok <- !is.na(w)
        out[i] <- switch(stat, mean = mean(w, na.rm = TRUE),
            variance = var(w, na.rm = TRUE),
            acf1 = .lag1_correlation(w),
            slope = if (sum(ok) < 2L) NA_real_ else
                cov(t[j][ok], w[ok]) / var(t[j][ok]))
    }
    out
}

# Correlation between consecutive values of w; NA for a window with fewer
# than two complete pairs or a constant side, like an incomplete window.
#' @importFrom stats cor sd
.lag1_correlation <- function(w) {
    a <- w[-1L]
    b <- w[-length(w)]
    ok <- !is.na(a) & !is.na(b)
    if (sum(ok) < 2L || sd(a[ok]) == 0 || sd(b[ok]) == 0) {
        return(NA_real_)
    }
    cor(a[ok], b[ok])
}
