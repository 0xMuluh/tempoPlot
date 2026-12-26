#' Plot whether subjects keep, change or regain the strain of a species
#'
#' \code{plotStrains()} draws one panel per species and one row per subject
#' with time on the x axis. Each strain of a subject has its own lane in the
#' row, so a change of strain is a step down to a new lane and a return is a
#' step back up. Samples in which the strain was not typed and samples in
#' which the species was not detected have their own marks.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object with species as rows.
#'
#' @param time.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that contains sampling times: numeric, \code{Date},
#'   \code{POSIXct} or a factor of visits.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects.
#'
#' @param features \code{Character vector}. The species to draw, row names
#'   of \code{x}, one panel each in this order. A species without a strain
#'   call in any subject drawn has no panel, with a message.
#'
#' @param strain.type \code{Character scalar}. Specifies the assay with the
#'   name of the strain of each species in each sample, a character matrix.
#'   \code{NA} or \code{""} is a sample without a strain call. A name must
#'   mean the same strain in all samples. (Default: \code{"strain"})
#'
#' @param assay.type \code{Character scalar}. Specifies the assay with the
#'   abundances, which tell a species that is present but not typed from one
#'   that was not detected. If \code{NULL}, the two have one common mark.
#'   A sample whose abundance is \code{NA} counts as not typed.
#'   (Default: \code{"counts"})
#'
#' @param detection \code{Numeric scalar}. A species is detected in a sample
#'   when its abundance is above this value. Zero is no detection limit for
#'   log ratios. (Default: \code{0})
#'
#' @param partner.col \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that gives the partner of each subject, such as the
#'   mother or the donor, a value of the \code{group} column, on all its
#'   samples, and \code{NA} on the samples of partners and of subjects
#'   without one. Strains are then coloured by whether the partner has them.
#'   Only subjects with a partner have a row, and samples of partners do not
#'   need times. (Default: \code{NULL})
#'
#' @param max.gap \code{Numeric scalar}. Breaks the lines where consecutive
#'   samples of a subject are further apart than this, in \code{time.col}
#'   units: days for \code{Date} and hours for \code{POSIXct} times. For
#'   visits, \code{NULL} breaks lines at visits without a sample; otherwise
#'   \code{NULL} never breaks lines. (Default: \code{NULL})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_point]{geom_point}} for the strains.
#'
#' @details
#' A filled point is a sample in which the strain is known. The colours and
#' the lanes, from the top, give the order in which the strains were first
#' seen in the subject: the first strains of two subjects need not be the
#' same strain. A subject can have at most 12 strains of a species.
#'
#' An open circle is a sample with the species but without a strain name (not
#' typed), and a cross is a sample without the species (not detected). In
#' subjects with several strains they are between the lanes, on none of them.
#' At low coverage a strain cannot be typed, so an open circle never means
#' that a strain was lost, and a species that was not detected may still be
#' there. Where nothing is drawn, there is no sample.
#'
#' Subjects are ordered by their first sample, the earliest on top. Of subjects
#' with the same first sample, the one followed longest is on top. All samples
#' count, with or without a strain call, so the order is the same in all panels.
#'
#' A thick solid line joins the same strain in consecutive samples of a
#' subject. A thin dashed line joins it to the next sample that shows it
#' again when the samples between them do not: they have another strain, are
#' not typed or lack the species. No line crosses a gap longer than
#' \code{max.gap}.
#'
#' The title of a panel gives the number of strain changes: strain calls that
#' differ from the previous call of the same subject, so that a change and a
#' return are two. Calls on both sides of a gap or of samples without a call
#' are compared too: the change is known, only its time is not. The number of
#' subjects is that of the rows, the subjects with at least one strain call
#' of the species; one with a single call cannot show a change. Subjects
#' without any call are left out of the panel, with a message.
#'
#' With \code{partner.col}, a strain is the partner's when any sample of the
#' partner has a strain of that name, whatever its time. This does not prove
#' a transmission or its direction. \code{"partner: no strain call"} means
#' that no sample of the partner has a strain name for the species, whether
#' it was not typed or not detected.
#'
#' The plot does not decide what the same strain is. This is done before, by
#' clustering all samples together or by sequence typing, and the cut-off
#' should be given with the figure: Olm et al. (2021) find that the identity
#' at which two genomes can be called the same strain differs between tools,
#' from 99.92% to 99.99996%. The assay holds one name per species and
#' sample, usually that of the dominant strain. Two strains that live in a
#' subject together and take turns as the dominant one therefore look like
#' changes and returns.
#'
#' There is no common way to draw strains over time, so give the meaning of
#' the lines with the figure. Ferretti et al. (2018, Fig. 4A) colour the
#' first, second and third strain of each infant, draw species that could not
#' be typed as empty circles and give the number of replacements per species.
#' Snaith et al. (2024, Fig. 2) have one line per sequence type, dashed where
#' another type comes between. Shao et al. (2019, Fig. 3b, c) fill the
#' circles of strains that are the mother's.
#'
#' @references
#' Ferretti P, et al. (2018). Mother-to-infant microbial transmission from
#' different body sites shapes the developing infant gut microbiome.
#' \emph{Cell Host & Microbe} 24(1):133-145.e5.
#' doi:10.1016/j.chom.2018.06.005
#'
#' Olm MR, et al. (2021). inStrain profiles population microdiversity from
#' metagenomic data and sensitively detects shared microbial strains.
#' \emph{Nature Biotechnology} 39(6):727-736. doi:10.1038/s41587-020-00797-0
#'
#' Shao Y, et al. (2019). Stunted microbiota and opportunistic pathogen
#' colonization in caesarean-section birth. \emph{Nature} 574(7776):117-121.
#' doi:10.1038/s41586-019-1560-1
#'
#' Snaith AE, et al. (2024). Longitudinal genomic surveillance of a UK
#' intensive care unit shows a lack of patient colonisation by
#' multi-drug-resistant Gram-negative bacterial pathogens. \emph{Microbial
#' Genomics} 10(11). doi:10.1099/mgen.0.001314
#'
#' @return
#' A \code{ggplot} object.
#'
#' @seealso \code{\link{plotSwimmer}} for the samples of each subject,
#'   \code{\link{plotOrigin}} for the species shared with the partner.
#'
#' @name plotStrains
#'
#' @examples
#' # INVENTED strains of two species in six infants, not data. One character
#' # per day: a letter is a strain, "?" is present but not typed, "-" is not
#' # detected and a space is a day without a sample
#' day <- c(1, 3, 7, 14, 30, 60, 90)
#' longum <- c("AAAAAAA", "-BBB?BB", "CC DDD ", "?EEF-EE", "--GG GG",
#'     "HI?HJJ ")
#' coli <- c("KK?LLLL", "MMMMM-M", "NN NNN ", "KKP-PQQ", "?R-R RR",
#'     "ST?T-T ")
#' code <- rbind("B. longum" = unlist(strsplit(longum, "")),
#'     "E. coli" = unlist(strsplit(coli, "")))
#' strain <- code
#' strain[code %in% c("?", "-", " ")] <- NA
#' infants <- data.frame(subject = rep(paste("infant", 1:6), each = 7),
#'     day = rep(day, 6), mother = rep(paste("mother", 1:6), each = 7))
#' counts <- ifelse(code == "-", 0, 100)
#' sampled <- code[1, ] != " "
#' se <- SummarizedExperiment::SummarizedExperiment(
#'     list(counts = counts[, sampled], strain = strain[, sampled]),
#'     colData = infants[sampled, ])
#' plotStrains(se, time.col = "day", group = "subject",
#'     features = c("B. longum", "E. coli"), max.gap = 31) +
#'     ggplot2::scale_x_sqrt(breaks = day) +
#'     ggplot2::labs(x = "Day (square-root axis)", y = NULL,
#'         colour = "Strain of the infant", shape = "No strain",
#'         title = "Invented strains, not data")
#'
#' # Which of these strains does the mother have? One invented sample of each
#' # mother; that of mother 5 has no strain call of B. longum
#' mothers <- data.frame(subject = paste("mother", 1:6), day = NA,
#'     mother = NA)
#' maternal <- rbind(c("A", "B", "C", "F", NA, "I"),
#'     c("L", "M", "O", "K", "R", NA))
#' pairs <- SummarizedExperiment::SummarizedExperiment(
#'     list(counts = cbind(counts[, sampled], matrix(100, 2, 6)),
#'         strain = cbind(strain[, sampled], maternal)),
#'     colData = rbind(infants[sampled, ], mothers))
#' plotStrains(pairs, time.col = "day", group = "subject",
#'     features = c("B. longum", "E. coli"), partner.col = "mother",
#'     max.gap = 31) +
#'     ggplot2::scale_x_sqrt(breaks = day) +
#'     ggplot2::labs(x = "Day (square-root axis)", y = NULL,
#'         colour = "Strain of the infant", shape = "No strain",
#'         title = "Invented strains, not data")
#'
#' # The same samples by visit, one species, and no table of abundances
#' se$visit <- factor(match(se$day, day))
#' plotStrains(se, time.col = "visit", group = "subject",
#'     features = "E. coli", assay.type = NULL) +
#'     ggplot2::labs(x = "Visit", y = NULL, colour = "Strain of the infant",
#'         shape = "No strain",
#'         title = "Invented strains, not data")
NULL

#' @rdname plotStrains
#' @importFrom SummarizedExperiment colData
#' @importFrom ggplot2 labs
#' @importFrom methods setMethod
#' @export
setMethod("plotStrains", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, group, features, strain.type = "strain",
            assay.type = "counts", detection = 0, partner.col = NULL,
            max.gap = NULL, ...) {
        .require_column(x, group)
        partner <- if (!is.null(partner.col))
            .get_partner(x, group, partner.col)
        rows <- if (is.null(partner)) rep(TRUE, ncol(x)) else
            !is.na(partner)
        .check_longitudinal(x[, rows], time.col, group)
        if (missing(features) || is.null(features)) {
            stop("'features' must name the species to draw, row names of ",
                "'x'.", call. = FALSE)
        }
        strain <- .get_strains(x, strain.type, features)
        features <- rownames(strain)
        if (length(features) > 6L) {
            warning(length(features), " species are too many to read; use ",
                "fewer 'features'.", call. = FALSE)
        }
        present <- .strain_presence(x, assay.type, features, detection)
        doubtful <- sum(!is.na(strain[, rows]) & !present[, rows],
            na.rm = TRUE)
        if (doubtful > 0L) {
            message("Strains of species that are not above 'detection', ",
                "drawn as strains: ", doubtful, ".")
        }
        subject <- as.character(colData(x)[[group]])
        if (!is.null(partner)) {
            single <- setdiff(subject[!rows], partner)
            if (length(single) > 0L) {
                message("Subjects without a partner, left out: ",
                    length(single), ".")
            }
        }

        df <- as.data.frame(colData(x)[, unique(c(time.col, group)),
            drop = FALSE], optional = TRUE)
        df$.i <- seq_len(ncol(x))
        df <- .order_time(df[rows, , drop = FALSE], time.col, group)
        df <- .break_gaps(df, time.col, group, max.gap)
        df$.subject <- as.character(df[[group]])
        marks <- lapply(features, function(f) {
            d <- df
            d$.feature <- rep(f, nrow(d))
            d$.strain <- unname(strain[f, d$.i])
            d$.mark <- .strain_marks(d$.strain, present[f, d$.i],
                is.null(assay.type))
            from <- if (!is.null(partner)) split(strain[f, ], subject)
            .strain_lanes(d, f, from[partner[d$.i]])
        })
        .check_strain_calls(marks)
        .plot_strains(marks, .subject_order(df, time.col), time.col,
            .line_rule(df, time.col, max.gap), !is.null(partner), ...) +
            labs(x = time.col, y = group)
    }
)

# Strain names of the species features (rows) in the samples of x, NA without
# a call.
#' @importFrom SummarizedExperiment assay assayNames
.get_strains <- function(x, strain.type, features) {
    if (!.is_one_name(strain.type) || !strain.type %in% assayNames(x)) {
        stop("'strain.type' must be one of assayNames(x).", call. = FALSE)
    }
    strain <- assay(x, strain.type)
    features <- .select_features(strain, features)
    if (length(features) == 0L) {
        stop("'features' must name at least one row of 'x'.", call. = FALSE)
    }
    strain <- as.matrix(strain[features, , drop = FALSE])
    if (!is.character(strain)) {
        stop("The assay '", strain.type, "' in 'strain.type' must be ",
            "character, the name of the strain or NA.", call. = FALSE)
    }
    strain[!nzchar(strain)] <- NA
    strain
}

# Whether each species is above detection in each sample of x; NA where this
# is not known, which is everywhere without an assay.type.
.strain_presence <- function(x, assay.type, features, detection) {
    if (is.null(assay.type)) {
        return(matrix(NA, length(features), ncol(x),
            dimnames = list(features, NULL)))
    }
    mat <- .get_assay(x, assay.type, rows = features)
    if (!is.numeric(mat)) {
        stop("The assay '", assay.type, "' in 'assay.type' must be numeric; ",
            "use assay.type = NULL if there are no abundances.",
            call. = FALSE)
    }
    .present(mat, detection)
}

# What each sample shows of a species, given its strain and whether it is
# present, NA if unknown. The names are those of the legend.
.strain_marks <- function(strain, present, unknown) {
    none <- if (unknown) "not typed or not detected" else "not typed"
    ifelse(!is.na(strain), "typed",
        ifelse(!is.na(present) & !present, "not detected", none))
}

# The samples df of one species f, sorted by subject and time, without the
# subjects that have no strain call, with a message. For the calls, .lane
# numbers the strains of the subject by first appearance. .offset is the
# height in the row, of the lane or, without a call, between the lanes.
# partner is a list with the strains of the partner of each sample, or NULL;
# .colour is the lane, or whether the partner has the strain.
#' @importFrom stats ave
.strain_lanes <- function(df, f, partner = NULL) {
    call <- !is.na(df$.strain)
    keep <- df$.subject %in% df$.subject[call]
    if (!any(call)) {
        message("No strain of '", f, "' in the subjects drawn: no panel.")
    } else if (!all(keep)) {
        message("Subjects without a strain of '", f, "', left out of its ",
            "panel: ", length(unique(df$.subject[!keep])), ".")
    }
    df$.lane <- rep(NA_integer_, nrow(df))
    df$.offset <- rep(0, nrow(df))
    df$.colour <- rep(NA_character_, nrow(df))
    if (!any(call)) {
        return(df[keep, , drop = FALSE])
    }
    lane <- ave(match(df$.strain, unique(df$.strain))[call],
        df$.subject[call], FUN = function(v) match(v, unique(v)))
    df$.lane[call] <- as.integer(lane)
    n <- ave(ifelse(call, df$.lane, 0L), df$.subject, FUN = max)
    if (any(n > 12L)) {
        i <- which(n > 12L)[1L]
        stop("'", df$.subject[i], "' has ", n[i], " strains of '", f,
            "'; at most 12 can be told apart by colour.", call. = FALSE)
    }
    df$.offset <- .lane_offset(df$.lane, n)
    df$.colour[call] <- if (is.null(partner)) .ordinal(lane) else
        mapply(function(s, own) {
            if (all(is.na(own))) "partner: no strain call" else
                if (s %in% own) "partner's strain" else "other strain"
        }, df$.strain[call], partner[call], USE.NAMES = FALSE)
    df[keep, , drop = FALSE]
}

# Height in the row of the lanes of a subject with n strains, from 0.3 to
# -0.3. The lanes leave one line free, after the first half of them, for the
# samples without a call, whose lane is NA. A single strain and these samples
# share the middle of the row.
.lane_offset <- function(lane, n) {
    half <- ceiling(n / 2)
    line <- ifelse(is.na(lane), half + 1, lane + (lane > half))
    ifelse(n > 1, 0.3 - 0.6 * (line - 1) / n, 0)
}

# 1st, 2nd, 3rd, 4th to 12th.
.ordinal <- function(n) {
    paste0(n, c("st", "nd", "rd", rep("th", 9L))[n])
}

# Error without any strain call, and a warning when no strain is found twice
# in a subject although subjects have several calls.
.check_strain_calls <- function(marks) {
    calls <- do.call(rbind, lapply(marks, function(d)
        d[!is.na(d$.strain), c(".feature", ".subject", ".strain")]))
    if (nrow(calls) == 0L) {
        stop("No sample has a strain of the 'features'.", call. = FALSE)
    }
    if (anyDuplicated(calls[c(".feature", ".subject")]) &&
            !anyDuplicated(calls)) {
        warning("No subject has the same strain twice; check that a strain ",
            "has the same name in all samples.", call. = FALSE)
    }
}

# Subjects from top to bottom, in the default order of plotSwimmer().
.subject_order <- function(df, time.col) {
    t <- .time_numeric(df[[time.col]])
    subject <- factor(df$.subject, levels = unique(df$.subject))
    first <- as.vector(tapply(t, subject, min))
    last <- as.vector(tapply(t, subject, max))
    levels(subject)[.swimmer_rows(first, last, NULL, "first")]
}

# The gaps that lines do not cross, for the caption, or NULL.
.line_rule <- function(df, time.col, max.gap) {
    time <- df[[time.col]]
    if (is.factor(time) && (is.null(max.gap) || max.gap < 2)) {
        return("No line crosses a visit without a sample.")
    }
    if (is.null(max.gap)) {
        return(NULL)
    }
    # The unit of numbers is not known, so the column is named.
    apart <- if (is.factor(time)) " visits apart." else
        if (inherits(time, "Date")) " days apart." else
        if (inherits(time, "POSIXct")) " hours apart." else
        paste0(" apart in '", time.col, "'.")
    paste0("No line where samples are more than ", format(max.gap), apart)
}

# Lines between the samples of df with the same strain, in the next sample
# of the subject (.solid) or later: the times .from and .to.
.strain_lines <- function(df, time.col) {
    df$.k <- seq_len(nrow(df))
    calls <- df[!is.na(df$.lane), , drop = FALSE]
    calls <- calls[order(match(calls$.subject, unique(calls$.subject)),
        calls$.lane), , drop = FALSE]
    i <- .next_in_subject(paste(calls$.lane, calls$.subject),
        segment = calls$.segment)
    res <- calls[i, c(".feature", ".y", ".colour"), drop = FALSE]
    res$.from <- calls[[time.col]][i]
    res$.to <- calls[[time.col]][i + 1L]
    res$.solid <- calls$.k[i + 1L] == calls$.k[i] + 1L
    res
}

# Title of the panel of the samples df: the species, and the calls that
# differ from the previous call of the subject.
.strain_title <- function(df) {
    calls <- df[!is.na(df$.strain), , drop = FALSE]
    i <- .next_in_subject(calls$.subject)
    changes <- sum(calls$.strain[i] != calls$.strain[i + 1L])
    n <- length(unique(calls$.subject))
    paste0(df$.feature[1L], "\n", changes, " strain change",
        if (changes != 1L) "s", " in ", n, " subject", if (n != 1L) "s")
}

# marks has the samples of each species, of the subjects in its panel, and
# subjects all of them from top to bottom.
#' @importFrom ggplot2 ggplot aes .data element_blank element_text expansion
#'   facet_wrap geom_blank geom_hline geom_point geom_segment guide_axis labs
#'   scale_shape_manual scale_x_discrete scale_y_continuous theme unit vars
#' @importFrom utils modifyList
.plot_strains <- function(marks, subjects, time.col, rule, partner, ...) {
    marks <- Filter(nrow, marks)
    shown <- lapply(marks, function(d) subjects[subjects %in% d$.subject])
    if (max(lengths(shown)) > 40L) {
        warning(max(lengths(shown)), " subjects are too many to read; use ",
            "fewer subjects.", call. = FALSE)
    }
    # Panels with the same subjects share their rows. Else each panel has
    # rows of its own, numbered on from those of the panels before it.
    same <- length(unique(shown)) == 1L
    base <- if (same) 0 * lengths(shown) else
        cumsum(c(0, lengths(shown)[-length(shown)]))
    marks <- Map(function(d, s, b) {
        d$.row <- b + length(s) + 1 - match(d$.subject, s)
        d$.y <- d$.row + d$.offset
        d
    }, marks, shown, base)
    lines <- do.call(rbind, lapply(marks, .strain_lines, time.col))
    titles <- vapply(marks, .strain_title, character(1L))
    df <- do.call(rbind, marks)
    names(titles) <- vapply(marks, function(d) d$.feature[1L], character(1L))
    panel <- function(d) {
        d$.panel <- factor(titles[d$.feature], levels = titles)
        d
    }
    df <- panel(df)
    lines <- panel(lines)
    rows <- unique(df[c(".panel", ".row", ".subject")])
    edges <- data.frame(.panel = rep(rows$.panel, 2L),
        .edge = c(rows$.row - 0.5, rows$.row + 0.5))
    # The edges that two rows of a panel share.
    between <- edges[duplicated(edges), , drop = FALSE]
    calls <- df[!is.na(df$.lane), , drop = FALSE]
    others <- df[is.na(df$.lane), , drop = FALSE]

    colours <- if (!partner) .ordinal(seq_len(max(calls$.lane))) else
        c("partner's strain", "other strain",
            intersect("partner: no strain call", calls$.colour))
    # The colour legend has the points only, and all of its levels.
    points <- modifyList(list(size = 2,
        show.legend = c(colour = TRUE, shape = FALSE)), list(...))
    segments <- function(solid, ...) {
        d <- lines[lines$.solid == solid, , drop = FALSE]
        if (nrow(d) > 0L) {
            geom_segment(aes(x = .data$.from, xend = .data$.to,
                yend = .data$.y), data = d, show.legend = FALSE, ...)
        }
    }
    p <- ggplot(calls, aes(x = .data[[time.col]], y = .data$.y,
            colour = .data$.colour)) +
        geom_blank(aes(y = .data$.edge), data = edges,
            inherit.aes = FALSE) +
        (if (nrow(between) > 0L) geom_hline(aes(yintercept = .data$.edge),
            data = between, colour = "grey85", linewidth = 0.3)) +
        segments(FALSE, linewidth = 0.4, linetype = "22") +
        segments(TRUE, linewidth = 1.1)
    if (nrow(others) > 0L) {
        p <- p + .no_strain(others, time.col)
    }
    p <- p + do.call(geom_point, points) +
        scale_y_continuous(breaks = rows$.row[!duplicated(rows$.row)],
            labels = function(b) rows$.subject[match(b, rows$.row)],
            guide = guide_axis(check.overlap = TRUE),
            expand = expansion(add = 0.1)) +
        .scale_categorical("colour", grey = "partner: no strain call",
            limits = colours, guide = .guide_names(order = 1)) +
        facet_wrap(vars(.data$.panel),
            scales = if (same) "fixed" else "free_y") +
        labs(colour = if (partner) "strain" else "strain of the subject",
            caption = paste(c(paste("Lines join the same strain: solid if in",
                "consecutive samples, dashed if later."), rule,
                if (!partner) paste("Colours give the order within a",
                    "subject; two 1st strains may differ."),
                if (nrow(others) == 0L) "Blank: no sample."),
                collapse = "\n")) +
        .theme_tempoPlot() +
        theme(panel.grid.major.y = element_blank(),
            plot.caption = element_text(hjust = 0),
            plot.caption.position = "plot")
    if (is.factor(df[[time.col]])) {
        p <- p + scale_x_discrete(drop = FALSE)
    }
    if (partner || length(colours) > 3L) {
        # Side by side, the two legends are wider than a narrow plot.
        p <- p + theme(legend.box = "vertical",
            legend.spacing.y = unit(0, "pt"))
    }
    p
}

# Samples without a strain call, on a line without a strain, and their
# legend, whose last key is empty (shape 32, a space): no sample.
#' @importFrom ggplot2 aes .data geom_point labs scale_shape_manual
.no_strain <- function(others, time.col) {
    shapes <- c("not typed" = 21, "not typed or not detected" = 21,
        "not detected" = 4, "blank: no sample" = 32)
    shapes <- shapes[names(shapes) %in% c(others$.mark, "blank: no sample")]
    list(geom_point(aes(x = .data[[time.col]], y = .data$.y,
            shape = .data$.mark), data = others, inherit.aes = FALSE,
            size = 2, stroke = 0.7, colour = "grey40", fill = "white",
            show.legend = c(shape = TRUE, colour = FALSE)),
        scale_shape_manual(values = shapes, limits = names(shapes),
            guide = .guide_names(order = 2)),
        labs(shape = "no strain"))
}
