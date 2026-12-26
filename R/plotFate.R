#' Plot which features each subject kept, regained, lost and gained
#'
#' \code{plotFate()} draws one stacked bar per subject: how many of the
#' features present before a perturbation, such as a course of antibiotics,
#' were kept, regained or lost, and how many features are new. A black line
#' marks the number of features present before.
#'
#' @param x a \code{data.frame} or
#'   \code{\link[S4Vectors:DataFrame-class]{DataFrame}} with one row per
#'   subject and feature, or a
#'   \code{\link[SummarizedExperiment]{SummarizedExperiment}} object with
#'   such a table in \code{metadata(x)}. The section Details describes its
#'   columns.
#'
#' @param name \code{Character scalar}. Specifies the entry of
#'   \code{metadata(x)} holding the table. (Default: \code{"fate"})
#'
#' @param group \code{Character scalar}. Specifies the column of the table
#'   that identifies subjects. If \code{NULL}, all rows are from one
#'   subject. (Default: \code{NULL})
#'
#' @param value \code{Character scalar}. Stacks the numbers of features
#'   (\code{"count"}), these numbers divided by the number of features the
#'   subject had before (\code{"share"}), or the shares of the abundance
#'   before (\code{"abundance"}). (Default: \code{"count"})
#'
#' @param level \code{Character scalar}. Plots each subject
#'   (\code{"subject"}) or the mean of the subjects of each \code{group.by}
#'   group (\code{"group"}). (Default: \code{"subject"})
#'
#' @param group.by \code{Character scalar}. Specifies the column with the
#'   groups of subjects, one bar each, when \code{level = "group"}; it is
#'   not used, with a warning, when \code{level = "subject"}. If
#'   \code{NULL}, all subjects form one group. A column of the table or, for
#'   a \code{SummarizedExperiment}, of \code{colData(x)}; constant within
#'   subjects. (Default: \code{NULL})
#'
#' @param facet.by \code{Character scalar}. Specifies the column that splits
#'   the subjects into panels, such as the treatment. Found and checked as
#'   \code{group.by}. (Default: \code{NULL})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_bar]{geom_col}}.
#'
#' @details
#' tempoPlot does not compute the fates. They come from the presence of each
#' feature in windows of time before, during and after the perturbation,
#' where present usually means above a detection limit in at least one sample
#' of the window:
#' \itemize{
#'   \item \code{kept}: present before, during and after,
#'   \item \code{regained}: present before and after, but not during,
#'   \item \code{lost}: present before, but not after,
#'   \item \code{new}: present after, but not before,
#'   \item \code{transient}: present only during.
#' }
#' The table has these names in the column \code{fate} and the names of the
#' features in \code{FeatureID}, with at most one row per subject and
#' feature. Leave out features that a subject never had. The column
#' \code{mean_before}, the mean abundance in the window before, is needed for
#' \code{value = "abundance"}. If the table has the numbers of samples in the
#' windows, \code{n_before}, \code{n_during} and \code{n_after}, a warning
#' tells when they are not all equal. Strains or genes can take the place of
#' taxa.
#'
#' Without a window during the perturbation, a feature that was gone for a
#' while cannot be told from one that stayed. Both are then \code{kept}, and
#' the plot has no \code{regained}.
#'
#' Kept, regained and lost features add up to those present before, the black
#' line, and only new features are above it. Transient features are not
#' drawn; a message gives their number. The denominators are
#' \itemize{
#'   \item \code{"count"}: none, the bars are numbers of features.
#'   \item \code{"share"}: the number of features the subject had before. The
#'     line is at 1, and new features go above it.
#'   \item \code{"abundance"}: the sum of \code{mean_before} over the
#'     features the subject had before, so kept, regained and lost add up to
#'     1, and there are no new features. The shares are of the abundance
#'     before the perturbation, not after. They are in the units of the assay
#'     that \code{mean_before} was computed from: with counts, samples with
#'     more reads weigh more, so relative abundances are the better choice.
#'     Log ratios have no shares.
#' }
#' Subjects without any feature before have no shares and are left out with a
#' message.
#'
#' Subjects are ordered by the share of their features that was kept,
#' largest first, whatever the \code{value}. With \code{level = "group"}, a bar
#' is the mean over subjects, each of which counts the same; it does not show
#' how much the subjects differ, nor any test.
#'
#' Absent means not detected, not gone. A rare feature is missed in some
#' samples by chance, so part of the features look lost, regained or new
#' without any perturbation. \strong{Without control subjects who have the
#' same windows, loss cannot be told from sampling.} More samples or more
#' reads in a window find more features: with more of them before than after,
#' more features look lost. Use the same number of samples in every window and
#' rarefied counts, or a higher detection limit. When a few taxa bloom, others
#' can fall below the limit although their cells are still there.
#' \code{value = "abundance"} helps to judge this: if the lost features held
#' little of the abundance before, they were rare and easily missed.
#'
#' A subject without samples in one of the windows has no fates. It should not
#' be in the table, and the plot cannot tell that it is missing.
#'
#' The plot follows Xue et al. (2023), who stack the numbers of species that
#' were maintained, disrupted and recovered, disrupted and not recovered, and
#' new in each subject after an antibiotic. Taur et al. (2018, Fig. 4B) show
#' the taxa of the first sample of each patient as lost, restored or never
#' lost. Stewart et al. (2017, Fig. 2) count the taxa kept, lost, regained and
#' new from each sample to the next, which is another question:
#' \code{\link{plotTurnover}} draws gains and losses between samples.
#'
#' @references
#' Stewart CJ, et al. (2017). Cesarean or vaginal birth does not impact the
#' longitudinal development of the gut microbiome in a cohort of exclusively
#' preterm infants. \emph{Frontiers in Microbiology} 8:1008.
#' doi:10.3389/fmicb.2017.01008
#'
#' Taur Y, et al. (2018). Reconstitution of the gut microbiota of
#' antibiotic-treated patients by autologous fecal microbiota transplant.
#' \emph{Science Translational Medicine} 10(460):eaap9489.
#' doi:10.1126/scitranslmed.aap9489
#'
#' Xue KS, et al. (2023). Prolonged delays in human microbiota transmission
#' after a controlled antibiotic perturbation. \emph{bioRxiv} (preprint).
#' doi:10.1101/2023.09.26.559480
#'
#' @return
#' A \code{ggplot} object.
#'
#' @seealso \code{\link{plotTurnover}} for gains and losses from sample to
#'   sample, \code{\link{plotTBI}} for two times, \code{\link{plotOrigin}} for
#'   the features shared with a partner.
#'
#' @name plotFate
#'
#' @examples
#' # INVENTED fates, no real data: 70 to 110 species in each of five controls
#' # and eight subjects on antibiotics. The chance of each fate is set by hand
#' set.seed(1)
#' fates <- c("kept", "regained", "lost", "new", "transient")
#' chance <- list(control = c(62, 8, 11, 11, 3),
#'     antibiotics = c(38, 18, 22, 17, 8))
#' invent <- function(subject, arm) {
#'     n <- sample(70:110, 1)
#'     fate <- factor(sample(fates, n, TRUE, chance[[arm]]), levels = fates)
#'     # Species that are lost or regained were rarer before
#'     before <- rlnorm(n, sdlog = 1.5) * c(1, 0.4, 0.2, 0, 0)[fate]
#'     data.frame(FeatureID = paste("species", sample(200, n)),
#'         subject = subject, arm = factor(arm, levels = names(chance)),
#'         fate = fate, mean_before = before / sum(before))
#' }
#' df <- do.call(rbind, Map(invent, c(paste0("C", 1:5), paste0("A", 1:8)),
#'     rep(names(chance), c(5, 8))))
#' plotFate(df, group = "subject", facet.by = "arm") +
#'     ggplot2::labs(x = "Subject", y = "Species", fill = "Fate",
#'         title = "Invented data",
#'         caption = "Black line: species present before")
#'
#' # Mean shares of the species before, by arm
#' plotFate(df, group = "subject", value = "share", level = "group",
#'     group.by = "arm") +
#'     ggplot2::labs(x = NULL, y = "Mean share of the species before",
#'         fill = "Fate", title = "Invented data",
#'         caption = "Black line: species present before")
#'
#' # How much of the abundance before did the lost species hold? The subjects
#' # are in the same order as in the first figure, by the share of the species
#' # that was kept, not by the abundance drawn here
#' plotFate(df, group = "subject", value = "abundance", facet.by = "arm") +
#'     ggplot2::labs(x = "Subject", y = "Share of the abundance before",
#'         fill = "Fate", title = "Invented data")
#'
#' # The same subjects without a window during the course: regained species
#' # count as kept, and transient ones are never seen. The table is in
#' # metadata(tse), and the arms are in colData(tse)
#' two <- df[df$fate != "transient", c("FeatureID", "subject", "fate")]
#' two$fate[two$fate == "regained"] <- "kept"
#' two$fate <- droplevels(two$fate)
#' tse <- SummarizedExperiment::SummarizedExperiment(
#'     colData = S4Vectors::DataFrame(unique(df[, c("subject", "arm")])))
#' S4Vectors::metadata(tse)$fate <- two
#' plotFate(tse, group = "subject", value = "share", facet.by = "arm") +
#'     ggplot2::labs(x = "Subject", y = "Share of the species before",
#'         fill = "Fate", title = "Invented data, two windows",
#'         caption = "Black line: species present before")
NULL

#' @rdname plotFate
#' @importFrom S4Vectors metadata
#' @importFrom methods setMethod
#' @export
setMethod("plotFate", signature = c(x = "SummarizedExperiment"),
    function(x, name = "fate", group = NULL,
            value = c("count", "share", "abundance"),
            level = c("subject", "group"), group.by = NULL, facet.by = NULL,
            ...) {
        df <- if (.is_one_name(name)) metadata(x)[[name]]
        if (!is.data.frame(df) && !inherits(df, "DataFrame")) {
            stop("'name' must name a table in metadata(x).", call. = FALSE)
        }
        df <- as.data.frame(df, optional = TRUE)
        if (!is.null(group) && !(.is_one_name(group) &&
                group %in% names(df))) {
            stop("'group' must be NULL or one column name of the table '",
                name, "' in metadata(x).", call. = FALSE)
        }
        level <- match.arg(level)
        if (level == "group") {
            df <- .add_subject_column(df, x, group, group.by, "group.by")
        } else if (!(.is_one_name(group.by) && group.by %in% names(df))) {
            # Not drawn, so its values are neither read nor checked.
            .check_column(x, group.by)
            .check_composition_level(level, group.by)
            group.by <- NULL
        }
        df <- .add_subject_column(df, x, group, facet.by, "facet.by")
        plotFate(df, group = group, value = value, level = level,
            group.by = group.by, facet.by = facet.by, ...)
    }
)

#' @rdname plotFate
#' @importFrom methods setMethod
#' @export
setMethod("plotFate", signature = c(x = "data.frame"),
    function(x, group = NULL, value = c("count", "share", "abundance"),
            level = c("subject", "group"), group.by = NULL, facet.by = NULL,
            ...) {
        value <- match.arg(value)
        level <- match.arg(level)
        .check_table_columns(x, group = group, group.by = group.by,
            facet.by = facet.by)
        .check_composition_level(level, group.by)
        if (level == "subject") {
            group.by <- NULL
        }
        x <- .check_fates(as.data.frame(x), group, value)
        subjects <- data.frame(.subject = levels(x$.subject),
            .by = .subject_factor(x, group.by, "group.by"),
            .facet = .subject_factor(x, facet.by, "facet.by"))
        bars <- .fate_bars(x, subjects, value, level, !is.null(group.by),
            !is.null(facet.by))
        .plot_fate(bars, value, level, xlab = if (level == "subject")
            group else group.by, ...)
    }
)

#' @rdname plotFate
#' @importClassesFrom S4Vectors DataFrame
#' @importFrom methods setMethod
#' @export
setMethod("plotFate", signature = c(x = "DataFrame"),
    function(x, ...) {
        plotFate(as.data.frame(x, optional = TRUE), ...)
    }
)

# The fates that are drawn, from the bottom of the stack to its top.
.fate_levels <- c("kept", "regained", "lost", "new")

# The table df with the column col of colData(x), one value per subject,
# unless col is NULL or a column of df. arg names the argument.
#' @importFrom SummarizedExperiment colData
.add_subject_column <- function(df, x, group, col, arg) {
    if (is.null(col) || .is_one_name(col) && col %in% names(df)) {
        return(df)
    }
    .check_column(x, col, arg)
    if (is.null(group)) {
        stop("'", arg, "' needs the subject column in 'group'.",
            call. = FALSE)
    }
    .check_column(x, group)
    cd <- colData(x)[c(group, col)]
    subject <- as.character(df[[group]])
    cd <- cd[as.character(cd[[group]]) %in% subject, , drop = FALSE]
    v <- .constant_value(cd[[col]], as.character(cd[[group]]), arg)
    df[[col]] <- v[match(subject, names(v))]
    df
}

# The value of v for each subject as a factor named by subject, in the order
# of .levels_of(). Missing values are left out, so that one known value is
# enough; several are an error.
#' @importFrom stats setNames
.constant_value <- function(v, subject, arg) {
    known <- !is.na(v)
    lv <- .levels_of(v)
    pairs <- unique(data.frame(subject = subject[known],
        value = as.character(v[known])))
    several <- pairs$subject[duplicated(pairs$subject)]
    if (length(several) > 0L) {
        stop("'", arg, "' must be constant within each subject; '",
            several[1L], "' has several values.", call. = FALSE)
    }
    setNames(factor(pairs$value, levels = lv), pairs$subject)
}

# The table x with .subject, a factor of the subjects in the order of
# .levels_of(), and .fate, a factor of the fates that are drawn, NA for
# transient features. Without a window during the perturbation, .fate has no
# level "regained".
.check_fates <- function(x, group, value) {
    none <- setdiff(c("FeatureID", "fate",
        if (value == "abundance") "mean_before"), names(x))
    if (length(none) > 0L) {
        stop("The table of fates has no column ", toString(none), ".",
            call. = FALSE)
    }
    subject <- if (is.null(group)) rep("", nrow(x)) else x[[group]]
    if (anyNA(subject)) {
        stop("'group' must not contain NA values.", call. = FALSE)
    }
    dup <- which(duplicated(data.frame(as.character(subject),
        as.character(x[["FeatureID"]]))))
    if (length(dup) > 0L) {
        stop("The table of fates has several rows for the feature '",
            x[["FeatureID"]][dup[1L]], "'", if (is.null(group))
            paste0("; if they are from several subjects, give the ",
                "subject column in 'group'")
            else paste0(" of '", subject[dup[1L]], "'"), ".", call. = FALSE)
    }
    fate <- as.character(x[["fate"]])
    unknown <- setdiff(fate, c(.fate_levels, "transient", NA))
    if (length(unknown) > 0L) {
        stop("The column 'fate' must contain kept, regained, lost, new or ",
            "transient, not ", toString(unknown), ".", call. = FALSE)
    }
    during <- "n_during" %in% names(x) || any(c("regained", "transient") %in%
        c(fate, levels(x[["fate"]])))
    .check_sample_numbers(x)
    if (anyNA(fate)) {
        message("Removed ", sum(is.na(fate)), " rows with a missing fate.")
    }
    transient <- fate %in% "transient"
    if (any(transient)) {
        message("Transient features, present only during, are not drawn: ",
            sum(transient), " in ", length(unique(subject[transient])),
            " subjects.")
    }
    if (!any(fate %in% .fate_levels)) {
        stop("The table of fates has no feature that is kept, regained, ",
            "lost or new.", call. = FALSE)
    }
    x$.subject <- factor(as.character(subject), levels = .levels_of(subject))
    x$.fate <- factor(fate,
        levels = if (during) .fate_levels else .fate_levels[-2L])
    x <- x[!is.na(fate), , drop = FALSE]
    x$.subject <- droplevels(x$.subject)
    if (value == "abundance") {
        before <- x[["mean_before"]][x$.fate %in% .fate_levels[1:3]]
        if (!is.numeric(before) || anyNA(before)) {
            stop("The column 'mean_before' must be numeric, without NA ",
                "values for features present before.", call. = FALSE)
        }
        .check_nonnegative(before, "value = \"abundance\"")
    }
    x
}

# Warn when the numbers of samples in the windows, if the table x has them,
# differ between windows or subjects.
.check_sample_numbers <- function(x) {
    cols <- intersect(c("n_before", "n_during", "n_after"), names(x))
    n <- unique(unlist(x[cols], use.names = FALSE))
    n <- n[!is.na(n)]
    if (length(n) > 1L) {
        warning("The windows or subjects have ", min(n), " to ", max(n),
            " samples. More samples find more features, so the fates are ",
            "not comparable; use the same number in every window.",
            call. = FALSE)
    }
}

# The value of col for each level of x$.subject; one empty level without col.
.subject_factor <- function(x, col, arg) {
    subjects <- levels(x$.subject)
    if (is.null(col)) {
        return(factor(rep("", length(subjects))))
    }
    v <- .constant_value(x[[col]], as.character(x$.subject), arg)
    v <- v[match(subjects, names(v))]
    if (all(is.na(v))) {
        stop("No subject has a value of '", arg, "'.", call. = FALSE)
    }
    if (anyNA(v)) {
        message("Removed ", sum(is.na(v)), " subjects with a missing '", col,
            "'.")
    }
    unname(v)
}

# One row per bar and fate: .x, the name of the bar, .facet, its panel, .fate,
# .value, the height, and .before, the height of the line. subjects has one
# row per level of x$.subject. by and facet tell if there are groups and
# panels, whose names get their number of subjects.
.fate_bars <- function(x, subjects, value, level, by, facet) {
    total <- function(w) {
        tapply(w, list(x$.subject, x$.fate), sum, default = 0)
    }
    n <- total(rep(1, nrow(x)))
    old <- setdiff(colnames(n), "new")
    subjects$.before <- rowSums(n[, old, drop = FALSE])
    subjects$.kept <- n[, "kept"] / subjects$.before
    if (value == "abundance") {
        n <- total(x[["mean_before"]])[, old, drop = FALSE]
        n <- n / rowSums(n)
        subjects$.before <- 1
    } else if (value == "share") {
        n <- n / subjects$.before
        subjects$.before <- 1
    }
    placed <- !is.na(subjects$.by) & !is.na(subjects$.facet)
    known <- is.finite(rowSums(n))
    if (any(placed & !known)) {
        message("Removed ", sum(placed & !known), " subjects without any ",
            "feature before, who have no shares.")
    }
    if (!any(placed & known)) {
        stop("No subject has a feature before", if (by || facet)
            " and a value of 'group.by' and 'facet.by'", ".", call. = FALSE)
    }
    # The largest share kept first; subjects without features before are last.
    i <- order(subjects$.facet, -subjects$.kept)
    i <- i[(placed & known)[i]]
    bars <- subjects[i, , drop = FALSE]
    n <- n[i, , drop = FALSE]
    if (facet) {
        bars$.facet <- .name_with_n(bars$.facet)
    }
    if (level == "subject") {
        bars$.x <- factor(bars$.subject, levels = bars$.subject)
    } else {
        cell <- as.integer(interaction(bars$.by, bars$.facet, drop = TRUE))
        size <- tabulate(cell)
        n <- rowsum(n, cell) / size
        before <- as.vector(rowsum(bars$.before, cell)) / size
        bars <- bars[match(seq_along(size), cell), , drop = FALSE]
        bars$.before <- before
        names <- if (by) paste0(bars$.by, "\n(n = ", size, ")") else
            paste("n =", size)
        bars$.x <- factor(names,
            levels = unique(names[order(bars$.by, size)]))
    }
    fates <- colnames(n)
    df <- bars[rep(seq_len(nrow(bars)), times = length(fates)),
        c(".x", ".facet", ".before")]
    df$.fate <- factor(rep(fates, each = nrow(bars)), levels = fates)
    df$.value <- as.vector(n)
    rownames(df) <- NULL
    df
}

# The factor v with the number of its values below the name of each level.
.name_with_n <- function(v) {
    v <- droplevels(v)
    levels(v) <- paste0(levels(v), "\n(n = ", tabulate(v, nlevels(v)), ")")
    v
}

#' @importFrom ggplot2 ggplot aes .data element_blank expansion facet_grid
#'   geom_col geom_errorbar guide_axis labs position_stack scale_x_discrete
#'   scale_y_continuous theme vars waiver
#' @importFrom utils modifyList
.plot_fate <- function(df, value, level, xlab, ...) {
    line <- value != "abundance"
    means <- level == "group"
    ylab <- switch(value,
        count = if (means) "features per subject" else "features",
        share = "share of the features before",
        abundance = "share of the abundance before")
    before <- if (means && value == "count") "mean number of features before"
        else "features present before"
    # Means over subjects need not be whole.
    whole <- value == "count" && all(df$.value == round(df$.value))
    # Names that do not fit side by side are turned.
    names <- strsplit(levels(df$.x), "\n", fixed = TRUE)
    wide <- sum(vapply(names, function(v) max(nchar(v, "width"), 0L),
        integer(1L)) + 1L) > 60L
    p <- ggplot(df, aes(x = .data$.x, y = .data$.value,
            fill = .data$.fate)) +
        do.call(geom_col, modifyList(list(width = 0.85,
            position = position_stack(reverse = TRUE)), list(...))) +
        # All fates are in the limits, so that each keeps its colour. Lost is
        # red-orange, as green would look like a good outcome.
        .scale_categorical("fill", grey = c(lost = .okabe_ito[[6L]],
            new = .state_greys()[["Other"]]),
            limits = .fate_levels, breaks = levels(df$.fate)) +
        scale_x_discrete(guide = guide_axis(check.overlap = TRUE,
            angle = if (wide) 90)) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.05)),
            breaks = if (whole) .whole_breaks else waiver()) +
        labs(x = xlab, y = paste0(if (means) "mean ", ylab), fill = "fate",
            caption = if (line) paste("Black line:", before)) +
        .theme_tempoPlot() +
        theme(panel.grid.major.x = element_blank())
    if (line) {
        # An error bar without height is a horizontal line across the bar.
        p <- p + geom_errorbar(aes(x = .data$.x, ymin = .data$.before,
            ymax = .data$.before),
            data = df[!duplicated(df[c(".x", ".facet")]), , drop = FALSE],
            inherit.aes = FALSE, width = 0.97, colour = "black")
    }
    if (nlevels(df$.facet) > 1L || nzchar(levels(df$.facet))[1L]) {
        p <- p + facet_grid(cols = vars(.data$.facet), scales = "free_x",
            space = "free_x")
    }
    p
}
