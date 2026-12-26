#' Plot time to an event
#'
#' \code{plotSurvival()} draws Kaplan-Meier curves of the time from each
#' subject's first sample to an event: dropout, the arrival or loss of a
#' feature, leaving the first state, or a clinical outcome. When another event
#' can come first, such as death, \code{competing} gives the cumulative
#' incidence instead.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects.
#'
#' @param event \code{Character scalar}. The event: the last sample of a
#'   subject is before \code{end} (\code{"dropout"}); \code{feature} is
#'   present after being absent at the first sample (\code{"arrival"}) or
#'   absent after being present (\code{"loss"}); \code{state.col} differs
#'   from the first sample (\code{"state.exit"}); or \code{event.col} is
#'   \code{TRUE} (\code{"outcome"}). (Default: \code{"dropout"})
#'
#' @param group.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that splits the subjects into curves, taken from
#'   their first sample. (Default: \code{NULL})
#'
#' @param feature \code{Character scalar}. Specifies the feature for
#'   \code{event = "arrival"} and \code{"loss"}. A feature is present when
#'   its value in \code{assay.type} is above \code{detection}.
#'   (Default: \code{NULL})
#'
#' @param assay.type \code{Character scalar}. Specifies the assay for
#'   \code{feature}. (Default: \code{"counts"})
#'
#' @param detection \code{Numeric scalar}. Specifies the value above which
#'   \code{feature} is present. (Default: \code{0})
#'
#' @param state.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} with the state of each sample, for
#'   \code{event = "state.exit"}. (Default: \code{NULL})
#'
#' @param event.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)}, logical or of 0 and 1, that marks the samples where
#'   the outcome has occurred, for \code{event = "outcome"}.
#'   (Default: \code{NULL})
#'
#' @param end The planned end of sampling, for \code{event = "dropout"}: one
#'   time of the type of \code{time.col}, or the name of a column from
#'   \code{colData(x)} with such a time for each subject. If \code{NULL},
#'   the latest time in \code{x}. With \code{competing}, the time until which
#'   each subject was followed for both events; see Details.
#'   (Default: \code{NULL})
#'
#' @param tolerance \code{Numeric scalar}. For \code{event = "dropout"}, how
#'   long before \code{end} the last sample of a subject may be without
#'   counting as dropout, in \code{time.col} units. (Default: \code{0})
#'
#' @param risk.table \code{Logical scalar}. Should the number of subjects at
#'   risk be written below the curves, at the breaks of the time axis?
#'   (Default: \code{FALSE})
#'
#' @param competing \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} with the time of a competing event for each subject,
#'   such as death, relapse or discharge: of the type of \code{time.col}, the
#'   same in all samples of a subject, and NA for subjects without it. The
#'   curves then show the cumulative incidence of \code{event}, rising from
#'   0. Not available for \code{event = "dropout"}. (Default: \code{NULL})
#'
#' @param show.competing \code{Logical scalar}. Should the cumulative
#'   incidence of the competing event be drawn too, as a dashed line?
#'   (Default: \code{TRUE})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_step]{geom_step}}.
#'
#' @details
#' Follow-up starts at the first sample of each subject. A subject without
#' the event is censored at its last sample, marked with a cross. The band
#' is the 95% confidence interval of the Kaplan-Meier estimate. Events
#' are only seen at sampling times, so the event time is the first sample
#' at which the event is observed, an upper bound of the true time.
#'
#' A subject drops out when its last sample is more than \code{tolerance}
#' before \code{end}. A subject that joins late and is sampled until the end
#' is not a dropout. Without \code{end}, the latest time in \code{x} is the
#' end for every subject. This suits visits; with dates or other continuous
#' times, few subjects have a sample at exactly that time and nearly all
#' others count as dropouts, so a message gives their number.
#'
#' For \code{"arrival"} and \code{"loss"}, only subjects without and with
#' the feature at their first sample are at risk. The number at risk at a
#' time counts the subjects whose event or last sample is not before it. With
#' \code{competing}, a subject is at risk until \code{event}, the competing
#' event or \code{end} (without \code{end}, its last sample), whichever comes
#' first. Times are in \code{time.col} units: days for \code{Date}, hours for
#' \code{POSIXct} times and visit steps for visits.
#'
#' \strong{Competing events.} With \code{competing}, the curve gives, at each
#' time, the estimated share of all subjects at risk at the start who have had
#' \code{event} by then, before the competing event. It is the Aalen-Johansen
#' estimate of \code{\link[survival]{survfit}}. The solid and the dashed line
#' together are the share with either event. The band is the 95% confidence
#' interval of the solid line from the same fit, on the log-log scale; the
#' dashed line has none.
#'
#' One minus a Kaplan-Meier curve that treats the competing event as censoring
#' is too high. Censoring means that the event can still come later, so the
#' estimate gives subjects who died the same chance of the event as those who
#' are still followed (Austin et al. 2016). Latouche et al. (2013) advise to
#' report the incidence of all events, because a treatment may lower the
#' incidence of one event merely by making the other more frequent. No test is
#' drawn. A log-rank test compares rates among the subjects still without an
#' event, not these curves; for the curves, use Gray's test.
#'
#' The first of the two events counts, and \code{event} if both have the same
#' time. As \code{event} is only seen in samples, one that happened between
#' the last sample and the competing event is missed. Subjects whose competing
#' event is not after their first sample are left out with a message.
#'
#' A subject without either event is censored at its last sample, or at
#' \code{end} if given. The competing event often comes after the last sample.
#' If the others were censored at their last sample, only the subjects who die
#' would be left at risk, and the incidence of death would rise to 1. So
#' \code{end} is then needed: one time, or a column with the end of the study
#' or the last contact of each subject. Events after \code{end} are not
#' counted. From its last sample to \code{end}, a subject counts as without
#' \code{event}, so an \code{end} long after the last samples makes the curve
#' of \code{event} too low.
#'
#' With \code{risk.table = TRUE}, the scale of the y axis and the theme also
#' place the table. Titles and single settings of \code{theme()} can be
#' added as usual, but another y scale or a complete theme such as
#' \code{theme_bw()} breaks its layout.
#'
#' @references
#' Austin PC, Lee DS, Fine JP (2016). Introduction to the analysis of
#' survival data in the presence of competing risks. \emph{Circulation}
#' 133(6):601-609. doi:10.1161/CIRCULATIONAHA.115.017719
#'
#' Kaplan EL, Meier P (1958). Nonparametric estimation from incomplete
#' observations. \emph{Journal of the American Statistical Association}
#' 53(282):457-481.
#'
#' Latouche A, et al. (2013). A competing risks analysis should report results
#' on all cause-specific hazards and cumulative incidence functions.
#' \emph{Journal of Clinical Epidemiology} 66(6):648-653.
#' doi:10.1016/j.jclinepi.2012.09.017
#'
#' @return
#' A \code{ggplot} object.
#'
#' @name plotSurvival
#'
#' @examples
#' # Time until the dominant genus changes, by sex, with the subjects at risk
#' data("hitchip1006", package = "miaTime")
#' tse <- mia::addDominant(hitchip1006, name = "dominant")
#' tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 2))]
#' plotSurvival(tse, time.col = "time", group = "subject",
#'     event = "state.exit", state.col = "dominant", group.by = "sex",
#'     risk.table = TRUE) +
#'     ggplot2::labs(x = "Time from the first sample")
#'
#' # Dropout by visit: the last of the five visits is the end of sampling
#' tse$visit <- factor(ave(tse$time, tse$subject, FUN = rank))
#' plotSurvival(tse, time.col = "visit", group = "subject") +
#'     ggplot2::labs(x = "Visits after the first")
#'
#' # Simulated patients, no real data: samples every three days, the first day
#' # with a gut dominated by Enterococcus, and death as competing event.
#' # Patients were followed until a planned last day
#' set.seed(1)
#' n <- 100
#' patients <- data.frame(patient = paste0("P", seq_len(n)),
#'     antibiotic = rep(c("broad", "narrow"), each = n / 2),
#'     followed = sample(30:60, n, replace = TRUE))
#' first <- rexp(n, rep(c(1 / 40, 1 / 100), each = n / 2))
#' patients$death <- round(4 + rexp(n, 1 / 90))
#' patients$death[patients$death > patients$followed] <- NA
#' samples <- merge(patients, data.frame(day = seq(0, 60, by = 3)))
#' samples <- samples[samples$day <= pmin(samples$followed, samples$death,
#'     na.rm = TRUE), ]
#' samples$domination <- samples$day > first[match(samples$patient,
#'     patients$patient)]
#' tse <- SummarizedExperiment::SummarizedExperiment(
#'     colData = S4Vectors::DataFrame(samples))
#' plotSurvival(tse, time.col = "day", group = "patient",
#'     event = "outcome", event.col = "domination", competing = "death",
#'     end = "followed", group.by = "antibiotic", risk.table = TRUE) +
#'     ggplot2::labs(x = "Day", y = "Cumulative incidence",
#'         colour = "Antibiotics", fill = "Antibiotics", linetype = "Event",
#'         title = "Simulated patients")
NULL

#' @rdname plotSurvival
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotSurvival", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, group,
            event = c("dropout", "arrival", "loss", "state.exit",
                "outcome"),
            group.by = NULL, feature = NULL, assay.type = "counts",
            detection = 0, state.col = NULL, event.col = NULL, end = NULL,
            tolerance = 0, risk.table = FALSE, competing = NULL,
            show.competing = TRUE, ...) {
        event <- match.arg(event)
        .require_column(x, group)
        .check_longitudinal(x, time.col, group)
        .check_column(x, group.by)
        .check_number(tolerance, 0)
        .check_flag(risk.table)
        .check_column(x, competing)
        .check_flag(show.competing)
        if (!is.null(competing) && event == "dropout") {
            stop("'competing' cannot be combined with event = \"dropout\": ",
                "the last sample is before the competing event, so every ",
                "subject with it would count as a dropout.", call. = FALSE)
        }
        mark <- .event_marks(x, event, feature, assay.type, detection,
            state.col, event.col)

        time <- colData(x)[[time.col]]
        tnum <- .time_numeric(time)
        # The samples of each subject in time order.
        samples <- lapply(split(seq_len(ncol(x)),
            as.character(colData(x)[[group]])), function(i) i[order(tnum[i])])
        if (all(lengths(samples) == 1L)) {
            stop("No subject has a sample after its first. For one time and ",
                "one status per patient, use survival::survfit().",
                call. = FALSE)
        }
        if (event == "dropout") {
            last <- .dropout_end(x, time.col, end, samples) - tolerance
        }
        if (!is.null(competing)) {
            other <- .competing_times(x, competing, time.col, samples)
            followed <- if (!is.null(end)) .dropout_end(x, time.col, end,
                samples)
        }
        rows <- lapply(seq_along(samples), function(s) {
            i <- samples[[s]]
            t <- tnum[i] - tnum[i[1L]]
            if (event == "dropout") {
                hit <- if (tnum[i[length(i)]] < last[s]) length(i)
            } else {
                m <- mark(i)
                if (is.na(m$at.risk) || !m$at.risk) {
                    return(NULL)
                }
                hit <- which(m$hit)[1L]
                if (is.na(hit)) hit <- NULL
            }
            data.frame(.s = s, .first = i[1L],
                .time = if (is.null(hit)) t[length(t)] else t[hit],
                .status = as.integer(!is.null(hit)))
        })
        df <- do.call(rbind, rows)
        if (!is.null(df) && !is.null(group.by)) {
            none <- is.na(colData(x)[[group.by]][df$.first])
            if (any(none)) {
                message("Removed ", sum(none), " subjects with a missing '",
                    group.by, "' at their first sample.")
            }
            df <- df[!none, , drop = FALSE]
        }
        if (!is.null(competing) && NROW(df) > 0L) {
            start <- tnum[df$.first]
            df <- .first_event(df, other[df$.s] - start,
                if (!is.null(end)) followed[df$.s] - start)
        }
        if (NROW(df) == 0L) {
            stop("No subject is at risk of the event.", call. = FALSE)
        }
        df$.by <- if (is.null(group.by)) factor(rep("", nrow(df))) else
            .group_factor(x[, df$.first], group.by)
        if (event == "dropout" && is.null(end) && !is.factor(time) &&
                any(df$.status == 1L)) {
            message(sum(df$.status), " of ", nrow(df), " subjects counted ",
                "as dropouts, with the latest time in 'x' as the end of ",
                "sampling; set 'end' to change it.")
        }
        km <- if (is.null(competing)) .kaplan_meier(df) else
            .cumulative_incidence(df, make.unique(c(switch(event,
                state.exit = "state exit", outcome = event.col, event),
                competing)), show.competing)
        .plot_survival(km, group.by,
            x.title = paste(time.col, "from the first sample"),
            y.title = if (!is.null(competing)) "cumulative incidence" else
                switch(event, dropout = "share still sampled",
                arrival = "share before arrival",
                loss = "share before loss",
                state.exit = "share in the first state",
                outcome = "share without the outcome"), ...,
            whole = is.factor(time), risk.table = risk.table)
    }
)

# Planned end of sampling of each subject, as numeric time: end is one time,
# a column of colData(x) or NULL, the latest time in x. samples are the
# columns of x of each subject.
#' @importFrom SummarizedExperiment colData
.dropout_end <- function(x, time.col, end, samples) {
    time <- colData(x)[[time.col]]
    if (is.null(end)) {
        return(rep(max(.time_numeric(time)), length(samples)))
    }
    if (.is_one_name(end) && end %in% names(colData(x))) {
        end <- colData(x)[[end]]
    } else if (length(end) == 1L) {
        end <- rep(end, ncol(x))
    }
    if (is.factor(time)) {
        end <- factor(as.character(end), levels = levels(time))
        ok <- TRUE
    } else if (inherits(time, c("Date", "POSIXct"))) {
        ok <- inherits(end, class(time)[1L])
    } else {
        ok <- is.numeric(end)
    }
    if (!ok || length(end) != ncol(x) || anyNA(end)) {
        stop("'end' must be one time of the type of 'time.col' or one ",
            "column name of colData(x) with such times and no NA values.",
            call. = FALSE)
    }
    end <- lapply(samples, function(i) unique(.time_numeric(end[i])))
    if (any(lengths(end) > 1L)) {
        stop("'end' must have one time for each subject; '",
            names(samples)[lengths(end) > 1L][1L], "' has several.",
            call. = FALSE)
    }
    unlist(end, use.names = FALSE)
}

# Time of the competing event of each subject, as numeric time, from a column
# of colData(x); NA without it. samples are the columns of x of each subject.
#' @importFrom SummarizedExperiment colData
.competing_times <- function(x, competing, time.col, samples) {
    time <- colData(x)[[time.col]]
    v <- colData(x)[[competing]]
    # NA alone is logical, not of the type of time.col.
    ok <- all(is.na(v)) || if (is.factor(time)) {
        all(is.na(v) | as.character(v) %in% levels(time))
    } else if (inherits(time, c("Date", "POSIXct"))) {
        inherits(v, class(time)[1L])
    } else {
        is.numeric(v)
    }
    if (!ok) {
        stop("'competing' must have the type of 'time.col'",
            if (is.factor(time)) " and contain its levels", "; it is the ",
            "time of the competing event, NA for subjects without it.",
            call. = FALSE)
    }
    if (is.factor(time)) {
        v <- factor(as.character(v), levels = levels(time))
    }
    v <- .time_numeric(v)
    v <- lapply(samples, function(i) unique(v[i]))
    if (any(lengths(v) > 1L)) {
        stop("'competing' must have one time for each subject, or NA in all ",
            "its samples; '", names(samples)[lengths(v) > 1L][1L],
            "' has several.", call. = FALSE)
    }
    unlist(v, use.names = FALSE)
}

# df, with the time from the first sample to the event or the last sample
# (.time) and .status 1 or 0, cut at the competing event at the times other:
# .status is 2 where it came first. Subjects are followed until end, by
# default their last sample. All times are from the first sample.
.first_event <- function(df, other, end = NULL) {
    if (any(end < 0)) {
        stop("'end' is before the first sample of ", sum(end < 0),
            " subjects.", call. = FALSE)
    }
    late <- other <= 0
    late <- !is.na(late) & late
    if (any(late)) {
        message("Removed ", sum(late), " subjects whose competing event is ",
            "not after their first sample.")
        df <- df[!late, , drop = FALSE]
        other <- other[!late]
        end <- end[!late]
    }
    seen <- df$.status == 1L
    hit <- ifelse(seen, df$.time, Inf)
    other[is.na(other)] <- Inf
    if (is.null(end)) {
        end <- df$.time
        after <- !seen & is.finite(other) & other > end
        if (any(after)) {
            stop("The competing event of ", sum(after), " of ", nrow(df),
                " subjects is after their last sample. Set 'end' to the ",
                "time until which each subject was followed, so that ",
                "subjects without an event are followed as long.",
                call. = FALSE)
        }
    }
    first <- pmin(hit, other)
    not <- is.finite(first) & first > end
    if (any(not)) {
        message("Events after 'end', not counted: ", sum(not), ".")
    }
    df$.status <- ifelse(first > end, 0L, ifelse(hit <= other, 1L, 2L))
    df$.time <- pmin(first, end)
    df
}

# Function of the ordered sample indices of one subject, returning whether
# the subject is at risk (at.risk) and at which samples the event has
# occurred (hit, the first sample never counts).
.event_marks <- function(x, event, feature, assay.type, detection,
        state.col, event.col) {
    if (event == "dropout") {
        return(NULL)
    }
    if (event %in% c("arrival", "loss")) {
        if (!.is_one_name(feature) || !feature %in% rownames(x)) {
            stop("'feature' must be one row name of 'x'.", call. = FALSE)
        }
        present <- .present(.get_assay(x, assay.type)[feature, ], detection)
        # The event state: present for arrival, absent for loss.
        target <- if (event == "arrival") present else !present
        return(function(i) list(at.risk = !target[i[1L]],
            hit = c(FALSE, target[i[-1L]])))
    }
    if (event == "state.exit") {
        .require_column(x, state.col)
        state <- as.character(colData(x)[[state.col]])
        return(function(i) list(at.risk = !is.na(state[i[1L]]),
            hit = c(FALSE, !is.na(state[i[-1L]]) &
                state[i[-1L]] != state[i[1L]])))
    }
    .require_column(x, event.col)
    outcome <- colData(x)[[event.col]]
    if (!(is.logical(outcome) ||
            is.numeric(outcome) && all(outcome %in% c(0, 1, NA)))) {
        stop("'event.col' must be one logical column of colData(x), or one ",
            "of 0 and 1.", call. = FALSE)
    }
    outcome <- outcome %in% 1
    function(i) list(at.risk = !outcome[i[1L]],
        hit = c(FALSE, outcome[i[-1L]]))
}

# Kaplan-Meier estimate per .by: one row per step, with the share of
# subjects without the event (.surv), its confidence interval (.lower,
# .upper) until the next step (.next), censoring marks (.censored) and the
# number at risk (.risk). With a column .subject, whose subjects may have
# several rows, the interval is from the robust variance clustered by
# subject and is NA with fewer than five subjects.
#' @importFrom survival survfit Surv
.kaplan_meier <- function(df) {
    res <- lapply(split(df, df$.by, drop = TRUE), function(d) {
        subject <- d[[".subject"]]
        fit <- survfit(Surv(d$.time, d$.status) ~ 1, cluster = subject)
        time <- c(0, fit$time)
        few <- !is.null(subject) && length(unique(subject)) < 5L
        data.frame(.by = d$.by[1L], .time = time,
            .next = c(fit$time, time[length(time)]),
            .surv = c(1, fit$surv),
            .lower = if (few) NA_real_ else c(1, fit$lower),
            .upper = if (few) NA_real_ else c(1, fit$upper),
            .censored = c(0L, fit$n.censor),
            .risk = c(nrow(d), fit$n.risk))
    })
    do.call(rbind, res)
}

# Cumulative incidence per .by of the first of two events, .status 1 and 2,
# with 0 for censoring: rows as from .kaplan_meier(), with the share of
# subjects who have had the event as .surv, for the .event with the name
# names[1] and, with both, again for names[2], without interval and marks.
#' @importFrom survival survfit Surv
.cumulative_incidence <- function(df, names, both = TRUE) {
    res <- lapply(split(df, df$.by, drop = TRUE), function(d) {
        # The steps, the marks and the numbers at risk are those of the time
        # to either event.
        either <- d
        either$.status <- as.integer(d$.status > 0L)
        km <- .kaplan_meier(either)
        km$.event <- factor(names[1L], levels = names)
        km$.surv <- km$.lower <- km$.upper <- 0
        if (any(d$.status > 0L)) {
            fit <- survfit(Surv(d$.time, factor(d$.status, levels = 0:2)) ~ 1,
                conf.type = "log-log")
            # A column per state, also of a fit with a single time.
            column <- function(v, state) c(0, matrix(v,
                ncol = length(fit$states))[, match(state, fit$states)])
            km$.surv <- column(fit$pstate, "1")
            km$.lower <- column(fit$lower, "1")
            km$.upper <- column(fit$upper, "1")
        }
        if (!both) {
            return(km)
        }
        other <- km
        other$.event <- factor(names[2L], levels = names)
        if (any(d$.status > 0L)) {
            other$.surv <- column(fit$pstate, "2")
        }
        other$.lower <- other$.upper <- NA_real_
        other$.censored <- 0L
        rbind(km, other)
    })
    res <- do.call(rbind, res)
    res$.event <- droplevels(res$.event)
    res
}

# Kaplan-Meier curves from .kaplan_meier(), with bands and censoring
# marks; also used by plotRuns(). Curves from .cumulative_incidence() have a
# line type per .event if there are two. whole sets time breaks at whole
# numbers, for visits; risk.table adds the numbers at risk.
#' @importFrom ggplot2 ggplot aes .data geom_step geom_point geom_rect labs
#'   scale_linetype_discrete ylim scale_x_continuous
.plot_survival <- function(df, group.by, x.title, y.title, ...,
        whole = FALSE, risk.table = FALSE) {
    by <- !is.null(group.by)
    events <- levels(df[[".event"]])
    df$.part <- "curve"
    p <- ggplot(df, aes(x = .data$.time, y = .data$.surv,
            colour = if (by) .data$.by)) +
        geom_rect(aes(xmin = .data$.time, xmax = .data$.next,
            ymin = .data$.lower, ymax = .data$.upper,
            fill = if (by) .data$.by), colour = NA, alpha = 0.2,
            na.rm = TRUE) +
        (if (length(events) > 1L) geom_step(aes(linetype = .data$.event),
            ...) else geom_step(...)) +
        geom_point(data = df[df$.censored > 0L, , drop = FALSE],
            shape = 3) +
        labs(x = x.title, y = y.title, colour = group.by,
            fill = group.by) +
        .scale_categorical(c("colour", "fill")) + .theme_tempoPlot()
    if (length(events) > 1L) {
        p <- p + labs(linetype = "event") + scale_linetype_discrete(
            limits = events, guide = .guide_names())
        # The numbers at risk are the same for both events.
        df <- df[df$.event == events[1L], , drop = FALSE]
    }
    if (risk.table) {
        return(p + .risk_table(df, by, whole))
    }
    p + ylim(0, 1) +
        if (whole) scale_x_continuous(breaks = .whole_breaks)
}

# The numbers at risk as a second panel: a row of numbers per curve at the
# breaks of the time axis, below a heading if there are groups.
#' @importFrom ggplot2 facet_grid vars theme element_blank
#'   scale_x_continuous
.risk_table <- function(df, by, whole) {
    limits <- c(0, max(df$.time))
    x <- if (whole) .whole_breaks(limits) else pretty(limits)
    x <- x[x >= 0 & x <= limits[2L]]
    curves <- split(df, df$.by, drop = TRUE)
    risk <- data.frame(.part = "risk",
        .by = factor(rep(names(curves), each = length(x)),
            levels = levels(df$.by)),
        .x = rep(x, times = length(curves)),
        .n = unlist(lapply(curves, .at_risk, x), use.names = FALSE))
    list(
        .number_table(risk, by, if (by) names(curves) else "at risk",
            heading = if (by) "number at risk"),
        scale_x_continuous(breaks = x),
        facet_grid(rows = vars(.data$.part), scales = "free_y"),
        theme(strip.text.y = element_blank(),
            strip.background = element_blank()))
}

# A table of numbers as the last panel of a plot, so that the plot stays one
# ggplot with one time axis; also used by plotExposure() and plotTrend().
# numbers has a row per number .n at the time .x of the curve .by, in the
# panel .part. Each curve is one row of the table, coloured with by, and
# row.names, if any, are written on the y axis. The other panels show the
# shares from 0 to top, with breaks at at, or with top = NULL any values, on
# the default scale of ggplot2 with the given expand. The rows lie at base - 1
# and below, which must be far below these values. lines are times at which
# the table is divided into columns. Facets and the time axis are left to the
# caller.
#' @importFrom ggplot2 aes .data geom_rect geom_segment geom_text
#'   scale_y_continuous theme unit waiver
.number_table <- function(numbers, by, row.names, heading = NULL, top = 1,
        at = seq(0, 1, 0.25), label = function(b) format(b, trim = TRUE),
        panels = 1L, check.overlap = FALSE, base = 0, lines = NULL,
        expand = waiver()) {
    curve <- as.character(numbers$.by)
    row <- seq_along(unique(curve)) + !is.null(heading)
    n <- max(row)
    row <- base - row
    numbers$.y <- row[match(curve, unique(curve))]
    # Both ends of the panel, in the class of the times; the axis of visits
    # has no infinite positions and ends 0.6 from the first and last.
    ends <- if (is.factor(numbers$.x)) c(0.4, nlevels(numbers$.x) + 0.6) else
        .time_restore(c(-Inf, Inf), numbers$.x)
    # In columns, as ggplot2 warns of constants when facets repeat the row.
    part <- data.frame(.part = numbers$.part[1L], .xmin = ends[1L],
        .xmax = ends[2L], .y = base - 1)
    size <- .base_size()
    if (is.null(top)) {
        default <- scale_y_continuous()$get_transformation()
        at <- default$breaks
        label <- default$format
    }
    # Limits are widened before breaks are asked for, so those of the shares
    # are a little below zero.
    in_table <- function(l) min(l) <= base - 0.5
    list(
        # Covers the grid lines behind the numbers.
        geom_rect(aes(xmin = .data$.xmin, xmax = .data$.xmax, ymin = -Inf,
            ymax = Inf), data = part, inherit.aes = FALSE, fill = "white"),
        # The lines end below the heading.
        if (!is.null(lines)) geom_segment(aes(x = .data$.x, xend = .data$.x,
            y = max(row) + 0.5, yend = -Inf), data = data.frame(
                .part = part$.part, .x = lines), inherit.aes = FALSE,
            colour = "grey80"),
        geom_text(aes(x = .data$.x, y = .data$.y, label = .data$.n,
            colour = if (by) .data$.by), data = numbers,
            inherit.aes = FALSE, size = .text_size(), show.legend = FALSE,
            check_overlap = check.overlap),
        if (!is.null(heading)) geom_text(aes(x = .data$.xmin, y = .data$.y,
            label = heading), data = part, inherit.aes = FALSE,
            hjust = -0.05, size = .text_size(), colour = "grey30"),
        scale_y_continuous(expand = expand,
            limits = function(l) if (in_table(l)) base - c(n + 0.5, 0.5) else
                if (is.null(top)) l else c(0, top),
            breaks = function(l) if (!in_table(l))
                if (is.function(at)) at(l) else at else
                if (is.null(row.names)) numeric() else row,
            labels = function(b) ifelse(b %in% row,
                row.names[match(b, row)], label(b))),
        theme(panel.spacing.y = unit(0.4 * size, "pt"),
            panel.heights = unit(c(rep(1, panels), 1.4 * size * n),
                rep(c("null", "pt"), c(panels, 1L)))))
}

# Number at risk at the times t from the rows of one curve of
# .kaplan_meier(): that of the first step not before t, give or take
# rounding, and zero after the last.
.at_risk <- function(km, t) {
    vapply(t, function(b) {
        i <- which(km$.time >= b - 1e-8 * max(km$.time))
        if (length(i) > 0L) km$.risk[i[1L]] else 0
    }, numeric(1L))
}
