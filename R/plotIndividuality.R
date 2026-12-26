#' Plot within- against between-subject dissimilarities
#'
#' \code{plotIndividuality()} compares the dissimilarities between samples
#' of the same subject with those between samples of different subjects.
#' The further apart the two distributions, the more individual the
#' communities. With \code{state.col}, it asks whether the communities of a
#' subject differ more when its state differs, and with
#' \code{level = "subject"}, which subjects are stable and which vary.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param dissimilarity \code{Character scalar}. Specifies the
#'   sample by sample dissimilarity in \code{metadata(x)}, as stored by
#'   \code{\link[mia:getDissimilarity]{mia::addDissimilarity()}}.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects.
#'
#' @param layout \code{Character scalar}. Draws density curves
#'   (\code{"density"}), box plots (\code{"box"}), violins
#'   (\code{"violin"}) or the median and interquartile range in each time
#'   window (\code{"time"}). With \code{state.col} or
#'   \code{level = "subject"}, only boxes and violins are available, which
#'   then lie on their side. (Default: \code{"density"}, or \code{"box"}
#'   with \code{state.col} or \code{level = "subject"})
#'
#' @param group.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that splits the between-subject pairs into pairs of
#'   the same and of different groups, such as the study centre.
#'   (Default: \code{NULL})
#'
#' @param time.col \code{Character scalar}. For \code{layout = "time"},
#'   specifies the column from \code{colData(x)} holding the time window
#'   of each sample: a factor, or numeric, \code{Date} or \code{POSIXct}
#'   values of which each is one window. With \code{state.col} or
#'   \code{level = "subject"}, it holds the sampling times, and of the pairs
#'   within subjects only those of consecutive samples are kept; if
#'   \code{NULL}, all are. The samples before and after one without a state
#'   are not consecutive. (Default: \code{NULL})
#'
#' @param facet.by \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that splits the pairs into panels. Only pairs of
#'   samples from the same group are kept. (Default: \code{NULL})
#'
#' @param state.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains the state of each sample, such as
#'   remission or flare. It splits the within-subject pairs by the states of
#'   their two samples. (Default: \code{NULL})
#'
#' @param level \code{Character scalar}. Draws the pairs of all subjects
#'   together (\code{"all"}) or the within-subject pairs of each subject in
#'   a row of its own (\code{"subject"}). (Default: \code{"all"})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_density]{geom_density}},
#'   \code{\link[ggplot2:geom_boxplot]{geom_boxplot}},
#'   \code{\link[ggplot2:geom_violin]{geom_violin}} or, for
#'   \code{layout = "time"}, \code{\link[ggplot2:geom_line]{geom_line}}.
#'
#' @details
#' Each pair of samples is counted once. A subject with \eqn{k} samples
#' gives \eqn{k(k-1)/2} within-subject pairs, so subjects sampled often
#' weigh most in the within distribution.
#'
#' With \code{layout = "time"}, only pairs of samples from the same window
#' are kept, and each line is the median dissimilarity of a kind of pair
#' across the windows, as in Vatanen et al. (2018,
#' doi:10.1038/s41586-018-0620-2, Fig. 2b). Make windows from times with
#' \code{\link[base:cut]{cut()}}.
#'
#' With \code{state.col}, each row is a kind of pair, with its numbers of
#' pairs and of subjects. For two or three states, a kind is a pair of
#' states, in either order in time; for more, it is the same state or
#' different states. Pairs of samples of different subjects stay as a
#' reference. Kiely et al. (2018, doi:10.1080/19490976.2018.1448742, Fig. 2)
#' compare pairs of samples of a patient by the inflammation at both visits,
#' and also tell the two directions of a change apart. Samples without a
#' state are left out of all pairs, with a message. Three things limit what
#' the figure shows:
#' \itemize{
#'   \item The pairs of one subject are not independent, and a subject with
#'   many samples gives most of them. Compare the numbers of subjects, not of
#'   pairs, and do not test the pairs as if each were a subject. The plot has
#'   no test, and notches (\code{notch = TRUE}) would be too narrow.
#'   \item Samples further apart in time are often less alike and more often
#'   in different states. Give \code{time.col} to keep only consecutive
#'   samples; the time between them can still differ.
#'   \item A state made from the same abundances, such as an enterotype,
#'   changes only if the community does. Larger dissimilarities between
#'   different states are then no finding.
#' }
#'
#' With \code{level = "subject"}, the subjects are sorted by the median of
#' their pairs, the most stable at the top, in each panel, as in Flores et
#' al. (2014, doi:10.1186/s13059-014-0531-y, Fig. 2). The number of samples
#' of each subject is in brackets. Subjects without two samples to compare
#' are left out; a message and the caption give their number. The order
#' depends on the sampling: a subject followed for longer, or with longer
#' steps between samples, can look more variable. Names that would overlap are
#' left out.
#'
#' In both of these plots, a row with fewer than five pairs has a point for
#' each pair, not a box or violin. The points are half transparent, so that
#' equal values look darker.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @name plotIndividuality
#'
#' @examples
#' data("hitchip1006", package = "miaTime")
#' tse <- hitchip1006
#' tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 2))]
#' tse <- mia::addDissimilarity(tse, method = "bray", assay.type = "counts")
#' plotIndividuality(tse, dissimilarity = "bray", group = "subject") +
#'     ggplot2::labs(x = "Bray-Curtis dissimilarity", colour = "Subjects")
#'
#' # By sex
#' plotIndividuality(tse, dissimilarity = "bray", group = "subject",
#'     layout = "box", facet.by = "sex") +
#'     ggplot2::labs(x = "Subjects", y = "Bray-Curtis dissimilarity")
#'
#' # Across age windows, with pairs of subjects of the same and of
#' # different sex
#' tse$age.window <- cut(tse$age, c(18, 30, 40, 50, 60, 80),
#'     include.lowest = TRUE)
#' plotIndividuality(tse, dissimilarity = "bray", group = "subject",
#'     layout = "time", time.col = "age.window", group.by = "sex") +
#'     ggplot2::labs(x = "Age (years)", y = "Bray-Curtis dissimilarity",
#'         colour = "Subjects", fill = "Subjects")
#'
#' # Do two consecutive samples of a person differ more when the BMI group
#' # changed in between?
#' plotIndividuality(tse, dissimilarity = "bray", group = "subject",
#'     state.col = "bmi_group", time.col = "time", facet.by = "sex") +
#'     ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Subjects")
#'
#' # With three groups, each pair of groups has a row. The few underweight
#' # samples count as lean.
#' tse$bmi <- tse$bmi_group
#' levels(tse$bmi) <- list(lean = c("underweight", "lean"),
#'     overweight = "overweight",
#'     obese = c("obese", "severeobese", "morbidobese"))
#' plotIndividuality(tse, dissimilarity = "bray", group = "subject",
#'     layout = "violin", state.col = "bmi", time.col = "time") +
#'     ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Subjects")
#'
#' # Do the communities of a person differ more when only one of two
#' # consecutive samples is from a time with chicken in the diet?
#' data("Kumaraswamy2024", package = "miaTime")
#' tse <- Kumaraswamy2024
#' tse$chicken <- factor(tse$chicken, 0:1, c("no chicken", "chicken"))
#' tse <- mia::addDissimilarity(tse, method = "bray", assay.type = "signal")
#' plotIndividuality(tse, dissimilarity = "bray", group = "subject",
#'     state.col = "chicken", time.col = "timepoint") +
#'     ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Subjects")
#'
#' # Which of 20 women have a stable community?
#' data("temporalMicrobiome20", package = "miaTime")
#' tse <- temporalMicrobiome20
#' # Samples without a profile
#' empty <- is.na(colSums(SummarizedExperiment::assay(tse, "counts")))
#' tse <- mia::transformAssay(tse[, !empty], method = "relabundance")
#' tse <- mia::addDissimilarity(tse, method = "bray",
#'     assay.type = "relabundance")
#' plotIndividuality(tse, dissimilarity = "bray", group = "person_id",
#'     level = "subject") +
#'     ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Woman (samples)")
#'
#' # One sample a week: women with few pairs have points, not a box
#' tse <- tse[, tse$day %in% seq(1, 36, by = 7)]
#' tse <- mia::addDissimilarity(tse, method = "bray",
#'     assay.type = "relabundance", name = "weekly")
#' plotIndividuality(tse, dissimilarity = "weekly", group = "person_id",
#'     level = "subject") +
#'     ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Woman (samples)")
#'
#' # At most three samples per person: each pair is a point
#' tse <- Kumaraswamy2024[, Kumaraswamy2024$group == "D"]
#' tse <- mia::addDissimilarity(tse, method = "bray", assay.type = "signal")
#' plotIndividuality(tse, dissimilarity = "bray", group = "subject",
#'     level = "subject") +
#'     ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Person (samples)")
NULL

#' @rdname plotIndividuality
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotIndividuality", signature = c(x = "SummarizedExperiment"),
    function(x, dissimilarity, group,
            layout = c("density", "box", "violin", "time"), group.by = NULL,
            time.col = NULL, facet.by = NULL, state.col = NULL,
            level = c("all", "subject"), ...) {
        level <- match.arg(level)
        .check_column(x, state.col)
        rows <- !is.null(state.col) || level == "subject"
        layout <- if (missing(layout) && rows) "box" else match.arg(layout)
        .require_column(x, group)
        .check_column(x, group.by)
        .check_column(x, facet.by)
        if (rows) {
            .check_pair_rows(x, layout, group, group.by, time.col,
                state.col, level)
        } else if (layout == "time") {
            .require_column(x, time.col)
            .time_type(colData(x)[[time.col]])
        }
        d <- .get_dissimilarity(x, dissimilarity)

        pairs <- which(lower.tri(d), arr.ind = TRUE)
        df <- data.frame(dissimilarity = d[pairs],
            pair = .pair_type(colData(x), pairs, group, group.by))
        # Keep pairs whose two samples share the window and the panel.
        keep <- !is.na(df$dissimilarity) & !is.na(df$pair)
        for (col in c(if (layout == "time") time.col, facet.by)) {
            v <- colData(x)[[col]]
            same <- v[pairs[, 1L]] == v[pairs[, 2L]]
            keep <- keep & !is.na(same) & same
            df[[col]] <- v[pairs[, 1L]]
        }
        if (rows) {
            df[c(".i", ".j")] <- list(pairs[, 1L], pairs[, 2L])
            return(.plot_pair_rows(df[keep, , drop = FALSE], colData(x),
                dissimilarity, layout, group, time.col, facet.by,
                if (level == "all") .group_factor(x, state.col, "state.col"),
                state.col, ...))
        }
        df <- df[keep, , drop = FALSE]
        if (!any(df$pair == "within")) {
            stop("No subject has more than one sample.", call. = FALSE)
        }
        .plot_individuality(df, dissimilarity, layout, time.col, facet.by,
            ...)
    }
)

# Checks for the plots with a row per kind of pair or per subject.
.check_pair_rows <- function(x, layout, group, group.by, time.col,
        state.col, level) {
    if (!layout %in% c("box", "violin")) {
        stop("'state.col' and level = \"subject\" need layout = \"box\" or ",
            "\"violin\".", call. = FALSE)
    }
    if (!is.null(time.col)) {
        .check_state_times(x, time.col, group)
    }
    unused <- c("group.by", "state.col")[
        !c(is.null(group.by), is.null(state.col))]
    if (level == "subject" && length(unused) > 0L) {
        warning("Not used with level = \"subject\": ",
            paste0("'", unused, "'", collapse = ", "), ".", call. = FALSE)
    }
}

# Kind of each pair of samples (rows of pairs): within a subject, or
# between subjects, split by whether they share group.by. NA when
# group.by is missing for a between-subject pair.
.pair_type <- function(cd, pairs, group, group.by) {
    same <- function(col) {
        v <- cd[[col]]
        v[pairs[, 1L]] == v[pairs[, 2L]]
    }
    within <- same(group)
    if (is.null(group.by)) {
        return(factor(ifelse(within, "within", "between"),
            levels = c("within", "between")))
    }
    levels <- c("within", paste(c("between, same", "between, different"),
        group.by))
    factor(ifelse(within, levels[[1L]],
        ifelse(same(group.by), levels[[2L]], levels[[3L]])), levels = levels)
}

#' @importFrom ggplot2 ggplot aes .data geom_density geom_boxplot
#'   geom_violin labs facet_wrap vars
#' @importFrom utils modifyList
.plot_individuality <- function(df, dissimilarity, layout, time.col,
        facet.by, ...) {
    if (layout == "density") {
        p <- ggplot(df, aes(x = .data$dissimilarity,
                colour = .data$pair)) +
            # The keys are lines, as the curves are.
            do.call(geom_density, modifyList(list(key_glyph = "path"),
                list(...))) +
            .scale_categorical("colour") +
            labs(x = dissimilarity, colour = "pair")
    } else if (layout == "time") {
        p <- ggplot() +
            .fit_layers(.pair_quartiles(df, time.col, facet.by), time.col,
                "pair", ...) +
            .scale_categorical(c("colour", "fill")) +
            labs(x = time.col, y = dissimilarity, colour = "pair",
                fill = "pair")
    } else {
        geom <- if (layout == "box") geom_boxplot else geom_violin
        p <- ggplot(df, aes(x = .data$pair, y = .data$dissimilarity)) +
            geom(...) +
            labs(x = "pair", y = dissimilarity)
    }
    if (!is.null(facet.by)) {
        p <- p + facet_wrap(vars(.data[[facet.by]]))
    }
    p + .theme_tempoPlot()
}

# Median (estimate) and quartiles (lower, upper) of the dissimilarities
# of each kind of pair in each window and panel.
#' @importFrom stats aggregate quantile
.pair_quartiles <- function(df, time.col, facet.by) {
    q <- aggregate(df["dissimilarity"], df[c(time.col, "pair", facet.by)],
        quantile, probs = c(0.25, 0.5, 0.75), names = FALSE)
    q[c("lower", "estimate", "upper")] <- as.data.frame(q$dissimilarity)
    q$dissimilarity <- NULL
    q
}

# Plot with a row per kind of pair, split by the factor state of the
# samples, or without state per subject. df has the pairs as from
# plotIndividuality() and the numbers of their samples, .i and .j; cd has
# the samples. time.col, if given, keeps the pairs of consecutive samples.
#' @importFrom ggplot2 labs
#' @importFrom stats ave
.plot_pair_rows <- function(df, cd, dissimilarity, layout, group, time.col,
        facet.by, state, state.col, ...) {
    subject <- as.character(cd[[group]])
    within <- df$pair == "within"
    keep <- if (is.null(state)) within else
        !is.na(state[df$.i]) & !is.na(state[df$.j])
    if (!is.null(time.col)) {
        # Place of each sample among those of its subject.
        place <- ave(.time_numeric(cd[[time.col]]), subject, FUN = rank)
        keep <- keep & (!within | abs(place[df$.i] - place[df$.j]) == 1)
    }
    if (!any(within & keep)) {
        stop("No subject has more than one sample",
            if (!is.null(state)) paste0(" with a '", state.col, "'"),
            if (!is.null(time.col)) " in a row", ".", call. = FALSE)
    }
    if (!is.null(state)) {
        df$pair <- .state_pairs(df, state, state.col)
    }
    df <- df[keep, , drop = FALSE]
    df$.panel <- if (is.null(facet.by)) 1L else
        match(df[[facet.by]], unique(df[[facet.by]]))
    numbers <- if (!is.null(state)) .pair_numbers(df, subject, facet.by)
    caption <- if (!is.null(time.col))
        "Pairs within subjects: consecutive samples only"
    if (is.null(state)) {
        none <- setdiff(subject[!is.na(subject)], subject[df$.i])
        if (length(none) > 0L) {
            message("Removed ", length(none), " subjects without two ",
                "samples to compare.")
            caption <- c(caption, .not_shown(length(none),
                "without two samples to compare"))
        }
        df <- .subject_rows(df, subject)
        labels <- function(b) df$.label[match(b, df$.row)]
        title <- paste(group, "(samples)")
    } else {
        # The first kind is at the top.
        df$.row <- factor(df$pair, levels = rev(levels(df$pair)))
        labels <- function(b) sub(", ", ",\n", b, fixed = TRUE)
        title <- "pair"
    }
    # A box or violin needs five pairs.
    df$.few <- ave(df$.i, df$.row, df$.panel, FUN = length) < 5
    .pair_boxes(df, layout, numbers, facet.by, labels, ...) +
        labs(x = dissimilarity, y = title, caption = if (!is.null(caption))
            paste(caption, collapse = "\n"))
}

# Kind of each pair in df, whose within-subject pairs are split by state,
# the state of each sample: into pairs of up to three states, those of the
# same state first, else into the same and different states.
.state_pairs <- function(df, state, state.col) {
    s <- cbind(as.integer(state)[df$.i], as.integer(state)[df$.j])
    if (nlevels(state) <= 3L) {
        k <- which(upper.tri(diag(nlevels(state)), diag = TRUE),
            arr.ind = TRUE)
        k <- k[order(k[, 1L] != k[, 2L], k[, 1L]), , drop = FALSE]
        # No sign between the states that could be read as a direction.
        a <- levels(state)[k[, 1L]]
        b <- levels(state)[k[, 2L]]
        kinds <- ifelse(a == b, paste("both", a), paste(a, "and", b))
        kind <- match(paste(pmin(s[, 1L], s[, 2L]), pmax(s[, 1L], s[, 2L])),
            paste(k[, 1L], k[, 2L]))
    } else {
        kinds <- paste(c("same", "different"), state.col)
        kind <- 1L + (s[, 1L] != s[, 2L])
    }
    kinds <- paste("within,", kinds)
    pair <- as.character(df$pair)
    within <- pair == "within"
    pair[within] <- kinds[kind[within]]
    factor(pair, levels = c(kinds, setdiff(levels(df$pair), "within")))
}

# Label with the number of pairs and of their subjects for each kind of
# pair (.row) in each panel, also for kinds without a pair.
.pair_numbers <- function(df, subject, facet.by) {
    cells <- split(seq_len(nrow(df)), list(df$pair, df$.panel))
    n <- lengths(cells)
    subjects <- vapply(cells, function(k)
        length(unique(subject[c(df$.i[k], df$.j[k])])), integer(1))
    numbers <- expand.grid(.row = levels(df$pair),
        .panel = seq_len(max(df$.panel)))
    # In the order of the rows from the bottom.
    numbers$.row <- factor(numbers$.row, levels = rev(levels(df$pair)))
    numbers$.pairs <- unname(n)
    numbers$.subjects <- unname(subjects)
    numbers$.label <- paste0(n, ifelse(n == 1, " pair, ", " pairs, "),
        subjects, ifelse(subjects == 1, " subject", " subjects"))
    if (!is.null(facet.by)) {
        numbers[[facet.by]] <- unique(df[[facet.by]])[numbers$.panel]
    }
    numbers
}

# df with a row (.row) for each subject in each panel, the smallest median
# at the top, and its label: the subject with its number of samples.
#' @importFrom stats median
.subject_rows <- function(df, subject) {
    row <- paste(df$.panel, subject[df$.i])
    medians <- vapply(split(df$dissimilarity, row), median, numeric(1))
    df$.row <- factor(row, levels = names(medians)[order(-medians)])
    samples <- vapply(split(c(df$.i, df$.j), c(row, row)),
        function(i) length(unique(i)), integer(1))
    df$.label <- paste0(subject[df$.i], " (", samples[row], ")")
    df
}

# Horizontal boxes or violins in the rows of df, and points for the pairs of
# rows with few of them (.few). numbers, if given, are written above the
# boxes, and all their rows are drawn.
#' @importFrom ggplot2 ggplot aes .data geom_boxplot geom_violin geom_point
#'   geom_text scale_y_discrete guide_axis facet_wrap vars theme margin
#' @importFrom utils modifyList
.pair_boxes <- function(df, layout, numbers, facet.by, labels, ...) {
    geom <- if (layout == "box") geom_boxplot else geom_violin
    kinds <- !is.null(numbers)
    size <- .base_size()
    p <- ggplot(df, aes(x = .data$dissimilarity, y = .data$.row))
    if (!all(df$.few)) {
        p <- p + do.call(geom, modifyList(c(list(
            data = df[!df$.few, , drop = FALSE],
            width = if (kinds) 0.45 else 0.7),
            # Rows can have hundreds of outliers.
            if (layout == "box") list(outlier.size = 0.08 * size,
                outlier.alpha = 0.4)), list(...)))
    }
    if (any(df$.few)) {
        # Pairs with nearly equal values can be told from one pair.
        p <- p + geom_point(data = df[df$.few, , drop = FALSE], alpha = 0.5)
    }
    if (kinds) {
        p <- p + geom_text(aes(x = -Inf, y = .data$.row,
            label = .data$.label), data = numbers, inherit.aes = FALSE,
            hjust = -0.05, nudge_y = 0.38, size = .text_size(),
            colour = "grey30")
    }
    if (!is.null(facet.by)) {
        p <- p + facet_wrap(vars(.data[[facet.by]]),
            scales = if (kinds) "fixed" else "free_y")
    }
    # Boxes and points are two layers, which alone would each add their rows
    # at the end of the axis.
    p + scale_y_discrete(labels = labels, drop = !kinds,
            limits = function(rows) intersect(levels(df$.row), rows),
            guide = guide_axis(check.overlap = TRUE)) +
        .theme_tempoPlot() +
        # Room for half of a number at the right end of the axis.
        theme(plot.margin = margin(size / 2, 1.2 * size, size / 2, size / 2))
}
