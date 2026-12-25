# Plot dissimilarity against overlap of sample pairs

`plotDOC()` draws the dissimilarity of each pair of samples against
their overlap, with a smooth: the dissimilarity-overlap curve (DOC). A
falling curve at high overlap suggests that the same taxa behave alike
in different communities.

## Usage

``` r
plotDOC(x, ...)

# S4 method for class 'SummarizedExperiment'
plotDOC(
  x,
  overlap,
  dissimilarity,
  group = NULL,
  pairs = c("all", "within", "between"),
  span = 0.2,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotDOC(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html),
  or to
  [`geom_bin_2d`](https://ggplot2.tidyverse.org/reference/geom_bin_2d.html)
  above 20,000 pairs.

- overlap, dissimilarity:

  `Character scalar`. Specify the sample by sample matrices in
  `metadata(x)`: the overlap on the x axis, a similarity that is 1 when
  two samples share all their taxa, and the dissimilarity on the y axis.
  See the details for matrices from
  [`mia::addDissimilarity()`](https://microbiome.github.io/mia/reference/getDissimilarity.html).

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects, needed for `pairs = "within"` and `"between"`.
  (Default: `NULL`)

- pairs:

  `Character scalar`. Draws all pairs of samples (`"all"`), pairs from
  the same subject (`"within"`) or from different subjects
  (`"between"`). (Default: `"all"`)

- span:

  `Numeric scalar`. The share of the pairs that sets each point of the
  curve, passed as `f` to
  [`lowess`](https://rdrr.io/r/stats/lowess.html); a larger share gives
  a smoother curve. (Default: `0.2`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Each pair of samples is drawn once, with the robust LOWESS curve of
Bashan et al. (2016) and their span of 0.2. Above 1000 pairs, points are
drawn with transparency; above 20,000 pairs, the number of pairs in each
tile of a grid is drawn instead.

In Bashan et al. (2016), the overlap of two samples is the mean of the
total relative abundances of their shared taxa, and the dissimilarity is
the root Jensen-Shannon divergence of the shared taxa alone,
renormalised to a sum of one in both samples. The renormalisation makes
the two measures mathematically independent. A dissimilarity of all
taxa, such as mia's `"jsd"` or `"bray"`, counts the taxa that are not
shared, so it falls as the overlap rises whatever the dynamics are, and
its curve is no evidence about them. The examples compute both measures.

From version 1.22, mia's `method = "overlap"` returns 1 - overlap, which
would reverse the x axis; store 1 minus that matrix to use it here.

## References

Bashan A, et al. (2016). Universality of human microbial dynamics.
*Nature* 534(7606):259-262.

## Examples

``` r
# Overlap, and root Jensen-Shannon divergence of the shared taxa after
# renormalisation, of each pair of samples
addDOC <- function(tse) {
    tse <- mia::transformAssay(tse, method = "relabundance")
    p <- SummarizedExperiment::assay(tse, "relabundance")
    n <- ncol(p)
    overlap <- rjsd <- matrix(0, n, n)
    for (i in seq_len(n)) {
        # Sample i and each other sample, the taxa they share
        a <- p[, i] * (p > 0)
        b <- p * (p[, i] > 0)
        overlap[i, ] <- colSums(a + b) / 2
        a <- prop.table(a, 2)
        b <- prop.table(b, 2)
        m <- (a + b) / 2
        kl <- a * log(a / m) + b * log(b / m)
        rjsd[i, ] <- sqrt(colSums(kl, na.rm = TRUE) / 2)
    }
    S4Vectors::metadata(tse)$overlap <- overlap
    S4Vectors::metadata(tse)$rjsd <- rjsd
    tse
}

# Daily samples of four artificial guts, pairs from different guts. Leave
# out samples with few reads: a pair that shares a single taxon has a
# dissimilarity of zero
data("SilvermanAGutData", package = "miaTime")
tse <- SilvermanAGutData
tse <- tse[, tse$SampleType == "Daily" &
    colSums(SummarizedExperiment::assay(tse)) > 1000]
plotDOC(addDOC(tse), overlap = "overlap", dissimilarity = "rjsd",
    group = "Vessel", pairs = "between") +
    ggplot2::labs(y = "root JSD of shared taxa")


# Samples of 77 adults, about 22,000 pairs from different subjects. Almost
# all overlaps are above 0.99, too narrow a range for a conclusion
data("hitchip1006", package = "miaTime")
tse <- hitchip1006
# Some profiles are stored twice; keep the first copy
tse <- tse[, !duplicated(t(SummarizedExperiment::assay(tse, "counts")))]
tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 2))]
plotDOC(addDOC(tse), overlap = "overlap", dissimilarity = "rjsd",
    group = "subject", pairs = "between") +
    ggplot2::labs(y = "root JSD of shared taxa")
```
