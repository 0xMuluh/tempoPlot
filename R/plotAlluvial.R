#' Plot flows of subjects or features between states over time
#'
#' \code{plotAlluvial()} draws the state of each subject at each time
#' point as stacked strata and the subjects moving between states as flows.
#' From a table of features, it draws the features moving between classes,
#' such as increased, decreased and unchanged.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object, or a \code{data.frame} or \code{DataFrame} with one row per
#'   feature and time point.
#'
#' @param state.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains the state of each sample, such as a
#'   community type or the dominant taxon. For a table \code{x}, the column
#'   with the class of each feature at each time point, such as its direction
#'   of change or its network module.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)}, or of a table \code{x}, that contains the time points
#'   shared by the subjects or features: numeric, \code{Date},
#'   \code{POSIXct} or, best, a factor of visits. Each distinct time is one
#'   axis.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects.
#'
#' @param min.flow \code{Integer scalar}. Hides the paths through all time
#'   points followed by fewer subjects, or features, than this.
#'   (Default: \code{1})
#'
#' @param missing \code{Character scalar}. Draws time points without a
#'   sample or a state as a \code{"missing"} stratum (\code{"show"}) or
#'   removes the subjects, or features, that have them (\code{"drop"}).
#'   (Default: \code{"show"})
#'
#' @param feature.col \code{Character scalar}. For a table \code{x}, the
#'   column of feature names. (Default: \code{"feature"})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggalluvial:geom_flow]{ggalluvial::geom_flow}}.
#'
#' @details
#' Requires the ggalluvial package. Subjects that follow the same states
#' through all time points form one flow. The state \code{"Other"} comes
#' after the named states and before \code{"missing"}; both are grey.
#'
#' To see which moves between two visits are common, whatever the rest of
#' the path, use \code{\link{plotTransitionMatrix}} with
#' \code{layout = "visits"}.
#'
#' @section Flows of features:
#' With a table, the unit is the feature: the height of a stratum is the
#' number of features in a class at that time, and that of a flow the number
#' of features on the same path. Every feature counts the same, whether it is
#' abundant or rare. The total is the features in the table, and each of them
#' is drawn at every time point. A feature without a row, or with a missing
#' class, at a time point is \code{"missing"} there. A table of significant
#' results only therefore shows the others as missing: give them a class of
#' their own, such as \code{"unchanged"}. Rows can also be another unit, such
#' as genes; then change the axis title with \code{labs(y = )}. Messages
#' always say "features".
#'
#' The classes are drawn as they are given, and nothing is tested. Features
#' near a threshold change class by chance, so moves between classes also
#' occur when nothing happens. "Unchanged" often means that no change was
#' detected, and more features change class when there are more samples or
#' reads. Classes against the first time point say whether a change lasts;
#' classes against the time before say whether it goes on. Modules found
#' separately at each time have arbitrary names: match them between the times
#' first, or members that stay together look as if they had moved. Which
#' features are in a class is not shown; \code{\link{plotTiles}} names them
#' when its \code{effect} is a column of classes.
#'
#' Mansfeld et al. (2020, Fig. 5b) draw genes that are up-regulated,
#' down-regulated or not changed at each time after an infection. Rebollar et
#' al. (2017, Fig. 4) draw bacterial taxa of soil that move between network
#' modules over a season.
#'
#' @references
#' Mansfeld BN, et al. (2020). Developmentally regulated activation of defense
#' allows for rapid inhibition of infection in age-related resistance to
#' Phytophthora capsici in cucumber fruit. \emph{BMC Genomics} 21:628.
#' doi:10.1186/s12864-020-07040-9
#'
#' Rebollar EA, et al. (2017). Seasonal changes in a maize-based polyculture of
#' central Mexico reshape the co-occurrence networks of soil bacterial
#' communities. \emph{Frontiers in Microbiology} 8:2478.
#' doi:10.3389/fmicb.2017.02478
#'
#' @return
#' A \code{ggplot} object.
#'
#' @name plotAlluvial
#'
#' @examples
#' # Dominant genus at the first three samples of each subject
#' data("hitchip1006", package = "miaTime")
#' tse <- mia::addDominant(hitchip1006, name = "dominant", n = 4)
#' tse$visit <- ave(tse$time, tse$subject, FUN = rank)
#' tse <- tse[, tse$visit <= 3 &
#'     tse$subject %in% names(which(table(tse$subject) >= 2))]
#' tse$visit <- factor(tse$visit)
#' plotAlluvial(tse, state.col = "dominant", time.col = "visit",
#'     group = "subject") +
#'     ggplot2::labs(x = "Sample", y = "Subjects", fill = "Dominant genus")
#'
#' # Do common genera stay common? Share of 20 women with each genus in their
#' # first sample of each week
#' data("temporalMicrobiome20", package = "miaTime")
#' tse <- temporalMicrobiome20
#' profiled <- !is.na(colSums(SummarizedExperiment::assay(tse)))
#' tse <- tse[, profiled & tse$day %in% 1:28]
#' tse$week <- (tse$day - 1) %/% 7 + 1
#' tse <- tse[, order(tse$day)]
#' tse <- tse[, !duplicated(paste(tse$person_id, tse$week))]
#' found <- t(SummarizedExperiment::assay(tse) > 0)
#' found <- found[, colSums(found) > 0]
#' share <- apply(found, 2, function(v) tapply(v, tse$week, mean))
#' df <- data.frame(feature = rep(colnames(share), each = nrow(share)),
#'     week = factor(rep(rownames(share), ncol(share))),
#'     found = cut(share, c(0, 1e-9, 0.5, 1, Inf), right = FALSE,
#'         labels = c("no woman", "less than half", "half or more",
#'             "all women")))
#' df$found <- factor(df$found, levels = rev(levels(df$found)))
#' plotAlluvial(df, state.col = "found", time.col = "week") +
#'     ggplot2::labs(x = "Week", y = "Genera", fill = "Found in")
#'
#' # INVENTED classes, no real data: change of 150 genera against the day
#' # before an antibiotic. Twelve have no result on the last day
#' set.seed(1)
#' classes <- c("increased", "unchanged", "decreased")
#' day3 <- sample(classes, 150, TRUE, c(0.2, 0.3, 0.5))
#' back <- function(class, chance) {
#'     ifelse(runif(150) < chance, "unchanged", class)
#' }
#' day14 <- back(day3, 0.4)
#' day60 <- back(day14, 0.5)
#' day60[1:12] <- NA
#' df <- data.frame(feature = paste("genus", 1:150),
#'     day = rep(c(3, 14, 60), each = 150),
#'     change = factor(c(day3, day14, day60), levels = classes))
#' plotAlluvial(df, state.col = "change", time.col = "day") +
#'     ggplot2::labs(x = "Days after the antibiotic", y = "Genera",
#'         fill = "Change from baseline", title = "Invented data")
NULL

#' @rdname plotAlluvial
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotAlluvial", signature = c(x = "SummarizedExperiment"),
    function(x, state.col, time.col, group, min.flow = 1,
            missing = c("show", "drop"), ...) {
        missing <- match.arg(missing)
        if (!requireNamespace("ggalluvial", quietly = TRUE)) {
            stop("plotAlluvial() requires the ggalluvial package.",
                call. = FALSE)
        }
        .require_column(x, group)
        .check_longitudinal(x, time.col, group)
        .require_column(x, state.col)
        .check_number(min.flow, 1)

        time <- colData(x)[[time.col]]
        state <- colData(x)[[state.col]]
        wide <- .state_table(colData(x)[[group]], time, state)
        df <- .alluvial_flows(wide, .state_levels(state), missing, min.flow)
        .plot_alluvial(df, state.col, time.col, ...)
    }
)

#' @rdname plotAlluvial
#' @importFrom methods setMethod
#' @export
setMethod("plotAlluvial", signature = c(x = "data.frame"),
    function(x, state.col, time.col, feature.col = "feature", min.flow = 1,
            missing = c("show", "drop"), ...) {
        missing <- match.arg(missing)
        if (!requireNamespace("ggalluvial", quietly = TRUE)) {
            stop("plotAlluvial() requires the ggalluvial package.",
                call. = FALSE)
        }
        # Else it would go to the geom, and another column could be counted.
        if ("group" %in% ...names()) {
            stop("'group' is for a SummarizedExperiment; in a table, ",
                "'feature.col' names the column of features.",
                call. = FALSE)
        }
        .check_table_columns(x, state.col = state.col, time.col = time.col,
            feature.col = feature.col, null = FALSE)
        .check_number(min.flow, 1)
        time <- x[[time.col]]
        state <- x[[state.col]]
        .check_feature_times(x[[feature.col]], time)
        wide <- .state_table(x[[feature.col]], time, state)
        df <- .alluvial_flows(wide, .state_levels(state), missing, min.flow,
            unit = "features")
        .plot_alluvial(df, state.col, time.col, unit = "features", ...)
    }
)

#' @rdname plotAlluvial
#' @importClassesFrom S4Vectors DataFrame
#' @importFrom methods setMethod
#' @export
setMethod("plotAlluvial", signature = c(x = "DataFrame"),
    function(x, ...) {
        plotAlluvial(as.data.frame(x, optional = TRUE), ...)
    }
)

# Error unless a table has one row for each feature and time, of a class
# of time, and at least two times.
.check_feature_times <- function(feature, time) {
    if (anyNA(feature)) {
        stop("'feature.col' must not contain NA values.", call. = FALSE)
    }
    if (anyNA(time)) {
        stop("'time.col' must not contain NA values; ", sum(is.na(time)),
            " of ", length(time), " rows have none.", call. = FALSE)
    }
    .time_type(time)
    dup <- which(duplicated(data.frame(as.character(feature), time)))
    if (length(dup) > 0L) {
        stop("'x' must have one row per feature and time point; '",
            feature[dup[1L]], "' has several at ",
            as.character(time[dup[1L]]), ". Classes of several subjects or ",
            "groups need one plot for each.", call. = FALSE)
    }
    if (length(unique(time)) < 2L) {
        stop("'time.col' must have at least two time points.",
            call. = FALSE)
    }
}

# The state of each unit (rows) at each time (columns), NA without one.
.state_table <- function(unit, time, state) {
    unit <- as.character(unit)
    axes <- .levels_of(time)
    wide <- matrix(NA_character_, length(unique(unit)), length(axes),
        dimnames = list(unique(unit), axes))
    wide[cbind(unit, as.character(time))] <- as.character(state)
    wide
}

# One row per distinct path of states through the time points (columns of
# wide, one row per subject or other unit) and time point, weighted by its
# number of units. Gaps become the state "missing" or drop their unit.
.alluvial_flows <- function(wide, states, missing, min.flow,
        unit = "subjects") {
    if (missing == "drop") {
        gapped <- rowSums(is.na(wide)) > 0
        if (all(gapped)) {
            stop("All ", unit, " have missing time points.", call. = FALSE)
        }
        if (any(gapped)) {
            message("Removed ", sum(gapped),
                " ", unit, " with missing time points.")
        }
        wide <- wide[!gapped, , drop = FALSE]
    } else if (anyNA(wide)) {
        wide[is.na(wide)] <- "missing"
        states <- c(setdiff(states, "missing"), "missing")
    }
    path <- apply(wide, 1L, paste, collapse = "\r")
    n <- table(path)
    keep <- names(n)[n >= min.flow]
    if (length(keep) == 0L) {
        stop("No path is followed by 'min.flow' ", unit, ".",
            call. = FALSE)
    }
    if (length(keep) < length(n)) {
        message("Hid ", sum(n[n < min.flow]), " ", unit, " on paths ",
            "followed by fewer than ", min.flow, " ", unit, ".")
    }
    first <- wide[match(keep, path), , drop = FALSE]
    axes <- colnames(wide)
    data.frame(
        .flow = rep(seq_along(keep), times = length(axes)),
        .time = factor(rep(axes, each = length(keep)), levels = axes),
        .state = factor(as.vector(first), levels = states),
        .n = rep(as.vector(n[keep]), times = length(axes)))
}

#' @importFrom ggplot2 ggplot aes .data labs scale_y_continuous
.plot_alluvial <- function(df, state.col, time.col, ...,
        unit = "subjects") {
    ggplot(df, aes(x = .data$.time, stratum = .data$.state,
            alluvium = .data$.flow, y = .data$.n, fill = .data$.state)) +
        ggalluvial::geom_flow(...) +
        ggalluvial::geom_stratum(colour = "white", linewidth = 0.3) +
        .scale_categorical("fill", grey = .state_greys()) +
        scale_y_continuous(breaks = .whole_breaks) +
        labs(x = time.col, y = unit, fill = state.col) +
        .theme_tempoPlot()
}
