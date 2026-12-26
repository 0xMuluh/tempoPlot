#' Plot the share of subjects exposed to a drug or diet over time
#'
#' \code{plotExposure()} draws, at each time, the share of the subjects then
#' under observation who were on each drug or diet, from a table of courses.
#' The number of subjects under observation is written below the curves.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object. Only its \code{colData} is used.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects.
#'
#' @param events \code{data.frame}. The courses, one per row, as in
#'   \code{\link{plotSwimmer}}: the \code{group} column with the subject,
#'   \code{start}, and optionally \code{end} and \code{label}, the drug or
#'   diet. \code{start} and \code{end} have the type of \code{time.col}; for
#'   visits, they are visit levels. Both belong to the course: one from day
#'   3 to day 5 covers three days. A course without an \code{end} counts at
#'   its \code{start} only, so give a course that is still going on the last
#'   time under observation as its \code{end}. The levels of a factor
#'   \code{label} set the order of the curves.
#'
#' @param observed \code{Character vector} of length 2. Specifies two columns
#'   from \code{colData(x)} with the first and the last time that each
#'   subject was under observation, such as admission and discharge or
#'   death, of the type of \code{time.col} and constant within each subject.
#'   Both times count. If \code{NULL}, the times of the first and the last
#'   sample of the subject. (Default: \code{NULL})
#'
#' @param align.to \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} with the time of an event for each subject, such as a
#'   transplant, in the units of \code{time.col}. Time is then drawn relative
#'   to the event, marked by a dashed line at 0. The samples, the courses in
#'   \code{events} and the times in \code{observed} are all given in
#'   \code{time.col} units and moved together. So give the courses as they
#'   were recorded, not relative to the event as the \code{events} of
#'   \code{\link{plotTrend}}. The column must not contain \code{NA} values,
#'   so remove subjects without the event first. Not available for visits.
#'   (Default: \code{NULL})
#'
#' @param group.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that splits the subjects into curves, taken from
#'   their first sample. Each share is then of the subjects of that group.
#'   (Default: \code{NULL})
#'
#' @param layout \code{Character scalar}. Draws one panel per \code{label}
#'   (\code{"panel"}) or all of them in one panel, in different colours
#'   (\code{"overlay"}), which cannot be combined with \code{group.by}.
#'   (Default: \code{"panel"})
#'
#' @param step \code{Numeric scalar}. The spacing of the times at which the
#'   share is taken, in \code{time.col} units: days for \code{Date} and hours
#'   for \code{POSIXct} times. The times start at the first time under
#'   observation or, with \code{align.to}, are counted from the event in both
#'   directions. Not used for visits. (Default: \code{1})
#'
#' @param min.n \code{Integer scalar}. Times with fewer subjects under
#'   observation than this, in the \code{group.by} group, are not drawn. The
#'   curve breaks there, and a caption says so. The default is a choice, not
#'   a published rule. (Default: \code{5})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_step]{geom_step}}, or for visits to
#'   \code{\link[ggplot2:geom_line]{geom_line}}.
#'
#' @details
#' The share at a time is the number of subjects with at least one course of
#' the \code{label} at that time, divided by the number of all subjects under
#' observation at that time, sampled then or not. Overlapping courses of one
#' subject with the same \code{label} count once. A subject can be on several
#' drugs at once, so the shares do not add up to 100%. Each step of a curve
#' is centred on its time, and the number written below a step is the one its
#' share is divided by. All panels have the same axes. The time axis ends at
#' the first and the last time that is drawn; for visits, it has all levels.
#'
#' A subject leaves the count after its last time under observation. A share
#' can therefore rise only because subjects without the drug were
#' discharged, so read the curve together with the numbers below it.
#' Courses are cut at the first and last time under observation, with a
#' message.
#'
#' A subject without a row in \code{events} counts as not exposed, and a
#' message gives the number of such subjects. The plot cannot tell this from
#' unknown exposure, so remove subjects whose exposure is not known. Subjects
#' without any sample are not in \code{x} and are not counted.
#'
#' The curve describes the cohort. It has no interval and shows neither who
#' was exposed nor for how long; \code{\link{plotSwimmer}} draws the courses
#' of each subject. Drugs are given for a reason, so a loss of diversity at
#' the same time does not prove an effect of the drug.
#'
#' If the exposure is known only at the samples, as a column of 0 and 1,
#' \code{\link{plotTrend}} with \code{smooth = "mean"} and
#' \code{show.individuals = FALSE} gives the share of the sampled subjects.
#' That share is too high when exposed subjects are sampled more often.
#'
#' The plot follows Siranosian et al. (2022, Fig. 2a), with one panel per
#' drug and the percentage of patients on each day from the transplant.
#' Rashidi et al. (2021, Fig. 2a) draw the probability of exposure to each
#' class of antibiotics, and van den Berg et al. (2026, Fig. 1A) compare two
#' groups and write the number of admitted patients above the curves. Dai et
#' al. (2026, Extended Data Fig. 2c) give the percentage of samples, not of
#' patients.
#'
#' The scale of the y axis, the panels and the theme also place the numbers
#' below the curves. Titles and single settings of \code{theme()} can be
#' added as usual, but another y scale, other facets or a complete theme such
#' as \code{theme_bw()} break the layout, and other breaks on the time axis
#' do not move the numbers.
#'
#' @references
#' Dai A, et al. (2026). Sugar-rich foods exacerbate antibiotic-induced
#' microbiome disruption. \emph{Nature} 658(8136):757-764.
#' doi:10.1038/s41586-026-11077-3
#'
#' Rashidi A, et al. (2021). Gut microbiota response to antibiotics is
#' personalized and depends on baseline microbiota. \emph{Microbiome} 9:211.
#' doi:10.1186/s40168-021-01170-2
#'
#' Siranosian BA, et al. (2022). Rare transmission of commensal and
#' pathogenic bacteria in the gut microbiome of hospitalized adults.
#' \emph{Nature Communications} 13:586. doi:10.1038/s41467-022-28048-7
#'
#' van den Berg FF, et al. (2026). Antibiotic-associated
#' \emph{Enterococcus} expansion in the gastrointestinal tract precedes
#' infected necrosis in acute necrotizing pancreatitis. \emph{Gut Microbes}
#' 18(1):2670039. doi:10.1080/19490976.2026.2670039
#'
#' @return
#' A \code{ggplot} object.
#'
#' @seealso \code{\link{plotSwimmer}} for the courses of each subject,
#'   \code{\link{plotTrend}} for values of the samples over the same time.
#'
#' @name plotExposure
#'
#' @examples
#' # Real sampling days of 20 women, but INVENTED courses: they are not from
#' # the study and only show how the function is used
#' data("temporalMicrobiome20", package = "miaTime")
#' tse <- temporalMicrobiome20[, !is.na(temporalMicrobiome20$day)]
#' women <- unique(tse$person_id)
#' start <- c(8 + 0:11 %/% 2, 5, 12, 20, 21, 23, 26)
#' courses <- data.frame(person_id = women[c(1:12, 10:15)], start = start,
#'     end = start + rep(c(13, 6), c(12, 6)),
#'     label = rep(c("fibre supplement", "antibiotic"), c(12, 6)))
#' plotExposure(tse, time.col = "day", group = "person_id",
#'     events = courses, layout = "overlay") +
#'     ggplot2::labs(x = "Day", y = "Share of the women", colour = NULL,
#'         title = "Invented courses, not data")
#'
#' # Simulated patients, no real data: drugs relative to a transplant, among
#' # the patients in hospital on each day
#' set.seed(1)
#' n <- 40
#' patients <- data.frame(patient = paste0("P", seq_len(n)),
#'     conditioning = rep(c("full", "reduced"), each = n / 2),
#'     transplant = as.Date("2024-01-01") + sample(0:60, n))
#' patients$admission <- patients$transplant - sample(5:9, n, TRUE)
#' patients$discharge <- patients$transplant + sample(12:32, n, TRUE)
#' # One sample at admission and one ten days after the transplant
#' samples <- rbind(patients, patients)
#' samples$date <- c(patients$admission, patients$transplant + 10)
#' tse <- SummarizedExperiment::SummarizedExperiment(
#'     colData = S4Vectors::DataFrame(samples))
#' course <- function(i, from, days, label) {
#'     start <- patients$transplant[i] + sample(from, length(i), TRUE)
#'     data.frame(patient = patients$patient[i], start = start,
#'         end = start + sample(days, length(i), TRUE), label = label)
#' }
#' drugs <- rbind(course(1:34, -2:0, 6:10, "fluoroquinolone"),
#'     course(c(1:16, 21:27), 5:9, 5:9, "piperacillin-tazobactam"),
#'     course(c(3:9, 30:32), 4:14, 7:10, "vancomycin (oral)"))
#' plotExposure(tse, time.col = "date", group = "patient", events = drugs,
#'     observed = c("admission", "discharge"), align.to = "transplant") +
#'     ggplot2::labs(x = "Days from the transplant",
#'         y = "Share of patients in hospital", title = "Simulated patients")
#'
#' # The same by conditioning; each share is of the patients of that group
#' plotExposure(tse, time.col = "date", group = "patient", events = drugs,
#'     observed = c("admission", "discharge"), align.to = "transplant",
#'     group.by = "conditioning") +
#'     ggplot2::labs(x = "Days from the transplant",
#'         y = "Share of patients in hospital", colour = "Conditioning",
#'         title = "Simulated patients")
#'
#' # The same patients by date, all drugs in one panel: the share of those in
#' # hospital on the day
#' plotExposure(tse, time.col = "date", group = "patient", events = drugs,
#'     observed = c("admission", "discharge"), layout = "overlay") +
#'     ggplot2::labs(x = "Date", y = "Share of patients in hospital",
#'         colour = "Drug", title = "Simulated patients")
#'
#' # Simulated visits: a diet from visit 2 to visit 4 and an antibiotic at
#' # visit 3 only. Two people leave after visit 3, so the share on the diet
#' # rises at visit 4, although nobody has started it
#' n <- rep(c(5, 4, 3), c(10, 4, 2))
#' people <- data.frame(person = rep(paste0("P", 1:16), n),
#'     visit = factor(sequence(n)))
#' tse <- SummarizedExperiment::SummarizedExperiment(
#'     colData = S4Vectors::DataFrame(people))
#' courses <- data.frame(person = paste0("P", c(1:9, 5, 10:12)),
#'     start = rep(c("2", "3"), c(9, 4)), end = rep(c("4", NA), c(9, 4)),
#'     label = rep(c("fibre diet", "antibiotic"), c(9, 4)))
#' plotExposure(tse, time.col = "visit", group = "person",
#'     events = courses) +
#'     ggplot2::labs(x = "Visit", y = "Share of people",
#'         title = "Simulated people")
NULL

#' @rdname plotExposure
#' @importFrom SummarizedExperiment colData
#' @importFrom ggplot2 labs
#' @importFrom methods setMethod
#' @export
setMethod("plotExposure", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, group, events, observed = NULL, align.to = NULL,
            group.by = NULL, layout = c("panel", "overlay"), step = 1,
            min.n = 5, ...) {
        layout <- match.arg(layout)
        .require_column(x, group)
        visit <- .check_longitudinal(x, time.col, group) == "visit"
        .check_column(x, group.by)
        if (layout == "overlay" && !is.null(group.by)) {
            stop("layout = \"overlay\" cannot be combined with 'group.by': ",
                "both set the colours.", call. = FALSE)
        }
        .check_number(step, 0, open = TRUE)
        if (visit && step != 1) {
            warning("'step' is not used with visits.", call. = FALSE)
            step <- 1
        }
        .check_number(min.n, 1)
        # Only to check align.to; the shift is taken from its column.
        .align_time(x, time.col, group, align.to)
        subjects <- .observed_subjects(x, time.col, group, observed,
            align.to, group.by)
        courses <- .subject_courses(events, x, time.col, group, subjects)
        if (layout == "panel") {
            .check_panels(nlevels(courses$.label),
                "layout = \"overlay\" or fewer labels")
        }

        time <- colData(x)[[time.col]]
        aligned <- !is.null(align.to)
        t <- if (visit) seq_along(levels(time)) else
            .exposure_times(subjects, step, aligned)
        df <- .exposure_shares(subjects, courses, t, step)
        drawn <- df$.n >= min.n
        if (!any(drawn)) {
            stop("No time has at least 'min.n' = ", min.n, " subjects under ",
                "observation", if (!is.null(group.by)) " in one group", ".",
                call. = FALSE)
        }
        caption <- if (!all(drawn) && min.n > 1) paste0("Not drawn: times ",
            "with fewer than ", min.n, " subjects under observation",
            if (!is.null(group.by)) " in a group")
        df <- df[drawn, , drop = FALSE]
        # Numbers t in the class of the time axis: with align.to, they are
        # days or hours from the event.
        restore <- function(t) {
            if (visit) factor(levels(time)[t], levels = levels(time)) else
                if (aligned) t else .time_restore(t, time)
        }
        axis <- if (visit) list(at = restore(t)) else
            .exposure_axis(restore(range(df$.t)), t)
        # The number at a break is that of the time whose step covers it, so
        # that it is the one the share above it is divided by.
        k <- if (visit) t else .time_numeric(axis$at)
        i <- findInterval(k, t - step / 2 - 1e-6 * step)
        numbers <- data.frame(
            .x = rep(axis$at, times = nlevels(subjects$.by)),
            .by = factor(rep(levels(subjects$.by), each = length(k)),
                levels = levels(subjects$.by)),
            .n = as.vector(.under_observation(subjects, t[i], step)))
        .plot_exposure(df, numbers, axis, group.by, layout, step, restore,
            aligned, ...) +
            labs(x = paste0(time.col, if (aligned) paste(" since", align.to)),
                y = "share exposed", caption = caption)
    }
)

# One row per subject: the first (.start) and last (.end) time under
# observation, as numbers less .shift, the time of the event with align.to,
# and the group .by of its first sample.
#' @importFrom SummarizedExperiment colData
.observed_subjects <- function(x, time.col, group, observed, align.to,
        group.by) {
    subject <- as.character(colData(x)[[group]])
    time <- .time_numeric(colData(x)[[time.col]])
    if (is.null(observed)) {
        message("'observed' is NULL: each subject counts as under ",
            "observation from its first to its last sample.")
        from <- to <- time
    } else {
        if (!is.character(observed) || length(observed) != 2L ||
                !all(observed %in% names(colData(x)))) {
            stop("'observed' must be NULL or two column names of ",
                "colData(x), the first and last time under observation.",
                call. = FALSE)
        }
        from <- .observed_time(x, observed[1L], time.col, subject)
        to <- .observed_time(x, observed[2L], time.col, subject)
        wrong <- which(from > to)
        if (length(wrong) > 0L) {
            stop("The last time under observation of '",
                subject[wrong[1L]], "' is before its first.", call. = FALSE)
        }
    }
    samples <- split(seq_along(time), subject)
    first <- vapply(samples, function(i) i[which.min(time[i])], integer(1L))
    last <- vapply(samples, function(i) i[which.max(time[i])], integer(1L))
    shift <- if (is.null(align.to)) 0 else
        .time_numeric(colData(x)[[align.to]])[first]
    df <- data.frame(.subject = names(samples), .shift = shift,
        .start = from[first] - shift, .end = to[last] - shift)
    if (is.null(group.by)) {
        df$.by <- factor(rep("", nrow(df)))
        return(df)
    }
    none <- is.na(colData(x)[[group.by]][first])
    if (any(none)) {
        message("Removed ", sum(none), " subjects with a missing '",
            group.by, "' at their first sample.")
    }
    if (all(none)) {
        stop("No subject has a value of 'group.by'.", call. = FALSE)
    }
    df <- df[!none, , drop = FALSE]
    df$.by <- .group_factor(x[, first[!none]], group.by)
    df
}

# Column col of colData(x), one of observed, as numeric time.
#' @importFrom SummarizedExperiment colData
.observed_time <- function(x, col, time.col, subject) {
    time <- colData(x)[[time.col]]
    v <- colData(x)[[col]]
    if (is.factor(time)) {
        ok <- all(is.na(v) | as.character(v) %in% levels(time))
        v <- factor(as.character(v), levels = levels(time))
    } else if (inherits(time, c("Date", "POSIXct"))) {
        ok <- inherits(v, class(time)[1L])
    } else {
        ok <- is.numeric(v)
    }
    if (!ok) {
        stop("The 'observed' column '", col, "' must have the type of ",
            "'time.col'", if (is.factor(time)) " and contain its levels",
            ".", call. = FALSE)
    }
    if (anyNA(v)) {
        stop("The 'observed' column '", col, "' must not contain NA values.",
            call. = FALSE)
    }
    v <- .time_numeric(v)
    several <- lengths(lapply(split(v, subject), unique)) > 1L
    if (any(several)) {
        stop("The 'observed' column '", col, "' must be constant within ",
            "each subject; '", names(several)[several][1L],
            "' has several values.", call. = FALSE)
    }
    v
}

# Courses of the subjects, cut at their first and last time under
# observation: the row of subjects (.subject), .by, .label (a factor), and
# .start and .end on the time scale of subjects.
.subject_courses <- function(events, x, time.col, group, subjects) {
    if (is.data.frame(events) && !group %in% names(events)) {
        stop("'events' must have the column '", group, "' with the subject ",
            "of each course; with one schedule for all subjects, a share is ",
            "only 0 or 1.", call. = FALSE)
    }
    if (is.null(events)) {
        stop("'events' must be a data.frame with a column 'start'.",
            call. = FALSE)
    }
    # The order of a factor, which .check_events() makes a character.
    order <- if ("label" %in% names(events)) .levels_of(events[["label"]])
    events <- .check_events(events, x, time.col, group)
    s <- match(as.character(events[[group]]), subjects$.subject)
    events <- events[!is.na(s), , drop = FALSE]
    s <- s[!is.na(s)]
    if (length(s) == 0L) {
        stop("'events' has no course of a subject in the plot.",
            call. = FALSE)
    }
    none <- length(setdiff(seq_len(nrow(subjects)), s))
    if (none > 0L) {
        message("Subjects without a row in 'events', counted as not ",
            "exposed: ", none, " of ", nrow(subjects), ".")
    }

    label <- if (is.null(order)) rep("", length(s)) else events$label
    order <- c(if (is.null(order)) "" else order[order %in% label],
        if (anyNA(label)) "no label")
    label[is.na(label)] <- "no label"
    start <- .time_numeric(events$start)
    end <- if ("end" %in% names(events)) .time_numeric(events$end) else
        rep(NA_real_, length(s))
    if (anyNA(end)) {
        message("Courses without an 'end', counted at their start only: ",
            sum(is.na(end)), ".")
        end[is.na(end)] <- start[is.na(end)]
    }
    start <- start - subjects$.shift[s]
    end <- end - subjects$.shift[s]
    from <- pmax(start, subjects$.start[s])
    to <- pmin(end, subjects$.end[s])
    inside <- from <= to
    cut <- inside & (from > start | to < end)
    if (any(cut)) {
        message("Courses cut at the first or last time under observation: ",
            sum(cut), ".")
    }
    if (!all(inside)) {
        message("Courses outside the time under observation, not counted: ",
            sum(!inside), ".")
    }
    data.frame(.subject = s, .by = subjects$.by[s],
        .label = factor(label, levels = unique(order)), .start = from,
        .end = to)[inside, , drop = FALSE]
}

# Times at which the shares are taken, every step from the first to the last
# time under observation, or counted from the event at 0.
.exposure_times <- function(subjects, step, aligned) {
    from <- min(subjects$.start)
    to <- max(subjects$.end)
    if ((to - from) / step > 1e5) {
        stop("'step' = ", step, " gives more than 100000 times; use a ",
            "larger 'step'.", call. = FALSE)
    }
    if (aligned) {
        from <- step * ceiling(from / step - 1e-6)
    }
    if (from > to) {
        stop("No subject is under observation at a multiple of 'step' = ",
            step, " from the event; use a smaller 'step'.", call. = FALSE)
    }
    seq(from, to + 1e-6 * step, by = step)
}

# Number of subjects under observation at the times t: a matrix of times by
# groups. Times equal to a limit up to rounding count as within it.
.under_observation <- function(subjects, t, step) {
    n <- vapply(split(subjects, subjects$.by), function(d) {
        findInterval(t + 1e-6 * step, sort(d$.start)) -
            findInterval(t - 1e-6 * step, sort(d$.end), left.open = TRUE)
    }, integer(length(t)))
    matrix(n, nrow = length(t))
}

# Shares at the times t for each .by and .label: the subjects with a course
# (.exposed) of those under observation (.n). .i is the index of the time.
.exposure_shares <- function(subjects, courses, t, step) {
    # Times from the i-th on, n of them, lie in each course.
    i <- findInterval(courses$.start - 1e-6 * step, t, left.open = TRUE) + 1L
    n <- pmax(findInterval(courses$.end + 1e-6 * step, t) - i + 1L, 0L)
    if (any(n == 0L)) {
        message("Courses between two times of the curve, not counted: ",
            sum(n == 0L), "; use a smaller 'step'.")
    }
    on <- data.frame(.i = factor(sequence(n, i), levels = seq_along(t)),
        courses[rep(seq_along(n), n), c(".by", ".label", ".subject")])
    # A subject with two courses of a label at a time counts once.
    on <- unique(on)
    df <- expand.grid(.i = seq_along(t), .by = levels(courses$.by),
        .label = levels(courses$.label))
    df$.t <- t[df$.i]
    df$.exposed <- as.vector(table(on$.i, on$.by, on$.label))
    df$.n <- rep(as.vector(.under_observation(subjects, t, step)),
        times = nlevels(courses$.label))
    df$.share <- df$.exposed / df$.n
    df
}

# Breaks (at) and labels of the time axis between the two limits: whole
# numbers if the times t are, more than on other axes as each has a number
# below it, else those of ggplot2.
.exposure_axis <- function(limits, t) {
    if (limits[1L] == limits[2L]) {
        return(list(at = limits[1L]))
    }
    whole <- !inherits(limits, c("Date", "POSIXct")) &&
        all(abs(t - round(t)) < 1e-6)
    at <- if (whole) unique(round(pretty(limits, 7))) else pretty(limits)
    if (whole && limits[1L] == 1) {
        at <- union(1, at)
    }
    labels <- attr(at, "labels")
    keep <- at >= limits[1L] & at <= limits[2L]
    list(at = at[keep], labels = labels[keep])
}

# Curves of the shares in df, one panel per .label or, with layout
# "overlay", one for all, above the table of the numbers under observation.
#' @importFrom ggplot2 ggplot aes .data element_blank element_text
#'   facet_wrap geom_line geom_point geom_step geom_vline guide_axis labs
#'   margin scale_x_continuous scale_x_date scale_x_datetime
#'   scale_x_discrete theme vars waiver
.plot_exposure <- function(df, numbers, axis, group.by, layout, step,
        restore, aligned, ...) {
    by <- !is.null(group.by)
    overlay <- layout == "overlay"
    heading <- "number under observation"
    panels <- if (overlay) "" else levels(df$.label)
    df$.part <- factor(if (overlay) "" else as.character(df$.label),
        levels = c(panels, heading))
    numbers$.part <- factor(heading, levels = c(panels, heading))
    df$.time <- restore(df$.t)
    # A curve breaks where a time is not drawn.
    df$.line <- interaction(df$.label, df$.by,
        cumsum(c(TRUE, diff(df$.i) != 1L)), drop = TRUE)
    args <- list(...)
    if (!by && !overlay && !any(c("colour", "color") %in% names(args))) {
        args$colour <- .okabe_ito[[1L]]
    }
    p <- ggplot(df, aes(x = .data$.time, y = .data$.share,
        group = .data$.line, colour = if (by) .data$.by else
            if (overlay) .data$.label))
    if (aligned) {
        event <- data.frame(.x = 0,
            .part = factor(panels, levels = c(panels, heading)))
        p <- p + geom_vline(aes(xintercept = .data$.x), data = event,
            linetype = "dashed", colour = "grey40")
    }
    p <- p + if (is.factor(df$.time)) {
        look <- intersect(names(args), c("colour", "color", "alpha"))
        list(do.call(geom_line, args), do.call(geom_point, args[look]))
    } else {
        do.call(geom_step, c(list(data = .step_ends(df, step, restore)),
            args))
    }
    # A scale from 0 to the first break that is not below the largest share.
    top <- max(df$.share)
    at <- pretty(c(0, if (top > 0) top else 1), 2L)
    labels <- axis$labels %||% waiver()
    size <- .base_size()
    scale <- if (is.factor(df$.time)) {
        scale_x_discrete(limits = levels(df$.time),
            guide = guide_axis(check.overlap = TRUE))
    } else if (inherits(df$.time, "Date")) {
        scale_x_date(breaks = axis$at, labels = labels)
    } else if (inherits(df$.time, "POSIXct")) {
        scale_x_datetime(breaks = axis$at, labels = labels)
    } else {
        scale_x_continuous(breaks = axis$at)
    }
    p <- p + scale +
        facet_wrap(vars(.data$.part), ncol = 1L, scales = "free_y") +
        .theme_tempoPlot() +
        .number_table(numbers, by, if (by) levels(numbers$.by),
            top = max(top, at), at = at,
            label = function(b) paste0(round(100 * b, 6), "%"),
            panels = length(panels), check.overlap = is.factor(df$.time)) +
        # The names of the drugs as titles of their panels.
        theme(strip.background = element_blank(),
            strip.text = element_text(hjust = 0,
                margin = margin(t = 0.1 * size, b = 0.25 * size)))
    if (by || overlay) {
        p <- p + labs(colour = if (by) group.by else "event") +
            .scale_categorical("colour",
                limits = levels(if (by) df$.by else df$.label))
    }
    p
}

# Each time as a step of its own, from half a step before it to half a step
# after: rows at the starts of the steps and at the end of each curve.
.step_ends <- function(df, step, restore) {
    last <- df[!duplicated(df$.line, fromLast = TRUE), , drop = FALSE]
    df$.t <- df$.t - step / 2
    last$.t <- last$.t + step / 2
    df <- rbind(df, last)
    df$.time <- restore(df$.t)
    df
}
