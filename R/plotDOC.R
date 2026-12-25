#' Plot dissimilarity against overlap of sample pairs
#'
#' \code{plotDOC()} draws the dissimilarity of each pair of samples
#' against their overlap, with a smooth: the dissimilarity-overlap curve
#' (DOC). A falling curve at high overlap suggests that the same taxa
#' behave alike in different communities.
#'
#' @param x a \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   object.
#'
#' @param overlap,dissimilarity \code{Character scalar}. Specify the
#'   sample by sample matrices in \code{metadata(x)}: the overlap on the x
#'   axis, a similarity that is 1 when two samples share all their taxa, and
#'   the dissimilarity on the y axis. See the details for matrices from
#'   \code{\link[mia:getDissimilarity]{mia::addDissimilarity()}}.
#'
#' @param group \code{Character scalar}. Specifies the column from
#'   \code{colData(x)} that identifies subjects, needed for
#'   \code{pairs = "within"} and \code{"between"}. (Default: \code{NULL})
#'
#' @param pairs \code{Character scalar}. Draws all pairs of samples
#'   (\code{"all"}), pairs from the same subject (\code{"within"}) or from
#'   different subjects (\code{"between"}). (Default: \code{"all"})
#'
#' @param span \code{Numeric scalar}. The share of the pairs that sets each
#'   point of the curve, passed as \code{f} to
#'   \code{\link[stats:lowess]{lowess}}; a larger share gives a smoother
#'   curve. (Default: \code{0.2})
#'
#' @param ... additional arguments passed to
#'   \code{\link[ggplot2:geom_point]{geom_point}}, or to
#'   \code{\link[ggplot2:geom_bin_2d]{geom_bin_2d}} above 20,000 pairs.
#'
#' @details
#' Each pair of samples is drawn once, with the robust LOWESS curve of
#' Bashan et al. (2016) and their span of 0.2. Above 1000 pairs, points are
#' drawn with transparency; above 20,000 pairs, the number of pairs in each
#' tile of a grid is drawn instead.
#'
#' In Bashan et al. (2016), the overlap of two samples is the mean of the
#' total relative abundances of their shared taxa, and the dissimilarity is
#' the root Jensen-Shannon divergence of the shared taxa alone, renormalised
#' to a sum of one in both samples. The renormalisation makes the two
#' measures mathematically independent. A dissimilarity of all taxa, such as
#' mia's \code{"jsd"} or \code{"bray"}, counts the taxa that are not shared,
#' so it falls as the overlap rises whatever the dynamics are, and its curve
#' is no evidence about them. The examples compute both measures.
#'
#' From version 1.22, mia's \code{method = "overlap"} returns 1 - overlap,
#' which would reverse the x axis; store 1 minus that matrix to use it here.
#'
#' @return
#' A \code{ggplot} object.
#'
#' @references
#' Bashan A, et al. (2016). Universality of human microbial dynamics.
#' \emph{Nature} 534(7606):259-262.
#'
#' @name plotDOC
#'
#' @examples
#' # Overlap, and root Jensen-Shannon divergence of the shared taxa after
#' # renormalisation, of each pair of samples
#' addDOC <- function(tse) {
#'     tse <- mia::transformAssay(tse, method = "relabundance")
#'     p <- SummarizedExperiment::assay(tse, "relabundance")
#'     n <- ncol(p)
#'     overlap <- rjsd <- matrix(0, n, n)
#'     for (i in seq_len(n)) {
#'         # Sample i and each other sample, the taxa they share
#'         a <- p[, i] * (p > 0)
#'         b <- p * (p[, i] > 0)
#'         overlap[i, ] <- colSums(a + b) / 2
#'         a <- prop.table(a, 2)
#'         b <- prop.table(b, 2)
#'         m <- (a + b) / 2
#'         kl <- a * log(a / m) + b * log(b / m)
#'         rjsd[i, ] <- sqrt(colSums(kl, na.rm = TRUE) / 2)
#'     }
#'     S4Vectors::metadata(tse)$overlap <- overlap
#'     S4Vectors::metadata(tse)$rjsd <- rjsd
#'     tse
#' }
#'
#' # Daily samples of four artificial guts, pairs from different guts. Leave
#' # out samples with few reads: a pair that shares a single taxon has a
#' # dissimilarity of zero
#' data("SilvermanAGutData", package = "miaTime")
#' tse <- SilvermanAGutData
#' tse <- tse[, tse$SampleType == "Daily" &
#'     colSums(SummarizedExperiment::assay(tse)) > 1000]
#' plotDOC(addDOC(tse), overlap = "overlap", dissimilarity = "rjsd",
#'     group = "Vessel", pairs = "between") +
#'     ggplot2::labs(y = "root JSD of shared taxa")
#'
#' # Samples of 77 adults, about 22,000 pairs from different subjects. Almost
#' # all overlaps are above 0.99, too narrow a range for a conclusion
#' data("hitchip1006", package = "miaTime")
#' tse <- hitchip1006
#' # Some profiles are stored twice; keep the first copy
#' tse <- tse[, !duplicated(t(SummarizedExperiment::assay(tse, "counts")))]
#' tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 2))]
#' plotDOC(addDOC(tse), overlap = "overlap", dissimilarity = "rjsd",
#'     group = "subject", pairs = "between") +
#'     ggplot2::labs(y = "root JSD of shared taxa")
NULL

#' @rdname plotDOC
#' @importFrom SummarizedExperiment colData
#' @importFrom methods setMethod
#' @export
setMethod("plotDOC", signature = c(x = "SummarizedExperiment"),
    function(x, overlap, dissimilarity, group = NULL,
            pairs = c("all", "within", "between"), span = 0.2, ...) {
        pairs <- match.arg(pairs)
        .check_number(span, 0, 1, open = TRUE)
        .check_column(x, group)
        if (pairs != "all" && is.null(group)) {
            stop("pairs = \"", pairs, "\" needs 'group'.", call. = FALSE)
        }
        o <- .get_dissimilarity(x, overlap, "overlap")
        d <- .get_dissimilarity(x, dissimilarity)
        ij <- which(lower.tri(o), arr.ind = TRUE)
        if (pairs != "all") {
            subject <- as.character(colData(x)[[group]])
            same <- subject[ij[, 1L]] == subject[ij[, 2L]]
            ij <- ij[if (pairs == "within") same else !same, ,
                drop = FALSE]
        }
        df <- data.frame(.overlap = o[ij], .dissimilarity = d[ij])
        df <- df[!is.na(df$.overlap) & !is.na(df$.dissimilarity), ,
            drop = FALSE]
        if (nrow(df) == 0L) {
            stop("No pairs of samples to draw.", call. = FALSE)
        }
        .plot_doc(df, overlap, dissimilarity, span, ...)
    }
)

# Points, or above 20,000 pairs the number of pairs per tile, dark for many
# pairs, with the curve in a colour that stands out from the tiles.
#' @importFrom ggplot2 ggplot aes .data geom_point geom_line geom_bin_2d
#'   labs
#' @importFrom stats approx lowess
#' @importFrom utils modifyList
.plot_doc <- function(df, overlap, dissimilarity, span = 0.2, ...) {
    n <- nrow(df)
    tiles <- n > 20000L
    p <- ggplot(df, aes(x = .data$.overlap, y = .data$.dissimilarity)) +
        if (tiles) {
            list(do.call(geom_bin_2d, modifyList(list(bins = 60),
                list(...))),
                .scale_sequential("fill", transform = "log10",
                    direction = -1),
                labs(fill = "pairs"))
        } else {
            alpha <- max(0.05, min(1, 1000 / n))
            do.call(geom_point, modifyList(list(alpha = alpha), list(...)))
        }
    if (n >= 10L) {
        # Fits at up to 1000 overlaps; the default of 100 is too coarse when
        # most overlaps are close to 1.
        curve <- lowess(df$.overlap, df$.dissimilarity, f = span,
            delta = 0.001 * diff(range(df$.overlap)))
        # The curve has a point per pair; 1000 draw the same line.
        if (tiles) {
            curve <- approx(curve, n = 1000L, ties = "ordered")
        }
        p <- p + geom_line(aes(x = .data$x, y = .data$y),
            data = as.data.frame(curve), linewidth = 1,
            colour = .okabe_ito[if (tiles) 6L else 1L])
    }
    p + labs(x = overlap, y = dissimilarity) + .theme_tempoPlot()
}
