# Plot at what time of a cycle features peak

`plotPhase()` draws the peak times of rhythmic features, such as taxa,
around a clock: one day, one year or a cycle of any other length. The
peak times come from a rhythm analysis done before; the plot neither
fits nor tests a rhythm.

## Usage

``` r
plotPhase(x, ...)

# S4 method for class 'SummarizedExperiment'
plotPhase(
  x,
  peak,
  period,
  p.col = NULL,
  threshold = 0.05,
  strength = NULL,
  colour.by = NULL,
  facet.by = NULL,
  bins = 12,
  night = NULL,
  sampled = NULL,
  feature.col = NULL,
  ...
)

# S4 method for class 'data.frame'
plotPhase(
  x,
  peak,
  period,
  p.col = NULL,
  threshold = 0.05,
  strength = NULL,
  colour.by = NULL,
  facet.by = NULL,
  bins = 12,
  night = NULL,
  sampled = NULL,
  feature.col = NULL,
  ...
)

# S4 method for class 'DataFrame'
plotPhase(x, ...)

# S4 method for class 'MultiAssayExperiment'
plotPhase(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object, with the results of a rhythm analysis in `rowData(x)`, or a
  `data.frame` or
  [`DataFrame`](https://rdrr.io/pkg/S4Vectors/man/DataFrame-class.html)
  of results from any tool, with one row per feature or, with
  `facet.by`, per feature and group.

- ...:

  additional arguments passed to
  [`geom_rect`](https://ggplot2.tidyverse.org/reference/geom_tile.html),
  or with `strength` to
  [`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html).
  In both, `fill` is the main colour and `color` the outline; `colour`
  would be read as `colour.by`.

- peak:

  `Character scalar`. Specifies the column holding the peak time of each
  feature: numbers from 0 to `period`, counted from the start of the
  cycle, such as midnight, lights on or 1 January. Other numbers are
  wrapped into the cycle, with a message.

- period:

  `Numeric scalar`. The length of the cycle, in the units of `peak`: 24
  for hours of the day, 12 for months of the year.

- p.col:

  `Character scalar`. Specifies the column holding the p-values or,
  better, the adjusted p-values of the rhythm. If `NULL`, all features
  with a peak time are drawn, with a warning. (Default: `NULL`)

- threshold:

  `Numeric scalar`. Only features with `p.col` below this are drawn.
  (Default: `0.05`)

- strength:

  `Character scalar`. Specifies a column with the strength of the
  rhythm, such as its amplitude: numbers of at least 0. If given, each
  feature is a point, and its distance from the centre is `strength`. If
  `NULL`, sectors show the number of features. (Default: `NULL`)

- colour.by:

  `Character scalar`. Specifies the column that colours the features,
  such as their phylum: categories for sectors, categories or numbers
  for points. The legend title is set with `labs(fill = )`. (Default:
  `NULL`)

- facet.by:

  `Character scalar`. Specifies the column that splits the features into
  panels, such as the group of subjects in which the rhythm was tested.
  (Default: `NULL`)

- bins:

  `Integer scalar`. Number of sectors of equal width. The first is
  centred on time 0 or, with `sampled`, on the first sampled time of the
  cycle. A peak time on the edge of two sectors counts in the later one.
  Not used with `strength`. (Default: `12`)

- night:

  `Numeric vector` of length 2. The start and the end of darkness, from
  0 to `period`, drawn in grey. A night from 18 to 6 runs over the end
  of the cycle. (Default: `NULL`)

- sampled:

  `Numeric vector`. The times at which samples were taken, drawn as
  ticks at the rim. The times of all samples can be given: they are
  wrapped into the cycle, and repeated ones count once. (Default:
  `NULL`)

- feature.col:

  `Character scalar`. Specifies the column of feature names, only used
  to warn about a feature that is more than once in a panel. (Default:
  `NULL`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Time runs clockwise, with 0 at the top. The radius of the sectors is on
a square-root scale, so that the area follows the number of features,
also for each colour within a sector. The outer colours of a sector
therefore look thinner than an inner one of the same number: compare
areas, not widths. The distance of points from the centre is on a linear
scale. The centre is 0 in both, without a label. All panels have the
same scale.

A fit gives every feature a peak time, also those without a rhythm. So
only features with `p.col` below `threshold` are drawn, and the caption
gives their number and the number of features tested, those with a value
in `p.col`. With `facet.by`, both numbers are above each panel, and a
panel can be empty. If `x` was filtered by p-value before, the second
number is too small.

A peak time is no better known than the time between samples, and some
methods return only sampled times as peaks. Give the `sampled` times and
use no more `bins` than there are; a warning says so. For daily rhythms,
Hughes et al. (2017) recommend samples at least every 2 hours over two
full cycles.

The plot does not show how uncertain a peak time is, and it does not
test whether taxa or groups peak at different times. A feature that is
drawn in one group only need not differ between the groups. If the
subjects peak at different times, a peak fitted to all of them may be
that of none.

Relative abundances sum to one, so a strong rhythm of one taxon gives
others a peak at the opposite time. Fit the rhythm to absolute
abundances or log ratios (Gloor et al. 2017). In mice, the absolute
amount of faecal bacteria itself had a daily rhythm (Liang et al. 2015),
which relative abundances cannot show.

Munyoki et al. (2023, Fig. 1F) draw the peak times of gut taxa in female
and male mice as sectors. Ellison et al. (2021, Fig. 5A) draw genera of
fish skin as points, with the significance as the distance from the
centre. The distance differs between papers, so name it in the axis
title. For the significance, add a column with \\(-\log\_{10}\\) of the
p-values: `strength` cannot be `p.col` itself, which would put the
clearest rhythms at the centre.

Titles and single settings of `theme()` can be added as usual, but other
scales of the axes or other coordinates break the layout.

## References

Ellison AR, et al. (2021). Circadian dynamics of the teleost skin
immune-microbiome interface. *Microbiome* 9:222.
doi:10.1186/s40168-021-01160-4

Gloor GB, et al. (2017). Microbiome datasets are compositional: and this
is not optional. *Frontiers in Microbiology* 8:2224.
doi:10.3389/fmicb.2017.02224

Hughes ME, et al. (2017). Guidelines for genome-scale analysis of
biological rhythms. *Journal of Biological Rhythms* 32(5):380-393.
doi:10.1177/0748730417728663

Liang X, et al. (2015). Rhythmicity of the intestinal microbiota is
regulated by gender and the host circadian clock. *PNAS*
112(33):10479-10484. doi:10.1073/pnas.1501305112

Munyoki SK, et al. (2023). Intestinal microbial circadian rhythms drive
sex differences in host immunity and metabolism. *iScience*
26(10):107999. doi:10.1016/j.isci.2023.107999

## See also

[`plotTrend`](https://0xmuluh.github.io/tempoPlot/reference/plotTrend.md)
with `period` for the values of one feature over the cycle,
[`plotSpectrum`](https://0xmuluh.github.io/tempoPlot/reference/plotSpectrum.md)
to look for the length of a cycle.

## Examples

``` r
# INVENTED results, not data: peak times (h after lights on), amplitudes
# and adjusted p-values of 140 taxa, as from samples every four hours
set.seed(1)
phylum <- sample(c("Bacillota", "Bacteroidota", "Pseudomonadota"), 140,
    replace = TRUE, prob = c(0.5, 0.3, 0.2))
usual <- c(Bacillota = 21, Bacteroidota = 8, Pseudomonadota = 15)
res <- data.frame(taxon = paste("taxon", 1:140), phylum = phylum,
    peak_time = (usual[phylum] + rnorm(140, sd = 3)) %% 24,
    amplitude = runif(140, 0.1, 1.6))
res$q <- 10^(-3 * res$amplitude * runif(140))
plotPhase(res, peak = "peak_time", period = 24, p.col = "q",
    colour.by = "phylum", bins = 6, night = c(12, 24),
    sampled = seq(0, 20, by = 4)) +
    ggplot2::labs(x = "Peak time (h after lights on)", y = "Taxa",
        fill = "Phylum", title = "Invented results, not data")


# One point per taxon, at the distance of its amplitude
plotPhase(res, peak = "peak_time", period = 24, p.col = "q",
    strength = "amplitude", colour.by = "phylum", night = c(12, 24),
    sampled = seq(0, 20, by = 4)) +
    ggplot2::labs(x = "Peak time (h after lights on)",
        y = "Amplitude (clr)", fill = "Phylum",
        title = "Invented results, not data")


# Invented results of two groups of mice, with one row per taxon and group
groups <- rbind(cbind(res, feeding = "fed at any time"),
    cbind(res, feeding = "fed at night only"))
second <- groups$feeding == "fed at night only"
groups$peak_time[second] <- (15 + rnorm(140, sd = 2)) %% 24
groups$q[second] <- 10^(-3 * runif(140))
plotPhase(groups, peak = "peak_time", period = 24, p.col = "q",
    colour.by = "phylum", facet.by = "feeding", bins = 6,
    night = c(12, 24), sampled = seq(0, 20, by = 4),
    feature.col = "taxon") +
    ggplot2::labs(x = "Peak time (h after lights on)", y = "Taxa",
        fill = "Phylum", title = "Invented results, not data")


# Results in rowData: invented months of the peak in the year, counted
# from 1 January, of 60 marine taxa
tse <- SummarizedExperiment::SummarizedExperiment(
    list(counts = matrix(1, 60, 2)), rowData = S4Vectors::DataFrame(
        peak_month = c(rnorm(35, 3.5, 1), rnorm(25, 8, 1.5)) %% 12,
        q = rep(c(0.001, 0.01, 0.2), 20)))
plotPhase(tse, peak = "peak_month", period = 12, p.col = "q") +
    ggplot2::labs(x = "Months from 1 January", y = "Taxa",
        title = "Invented results, not data")
```
