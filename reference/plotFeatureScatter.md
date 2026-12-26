# Plot two statistics of each feature with a fit

`plotFeatureScatter()` draws one point per feature from two statistics,
computed from an assay or read from `rowData(x)`, and optionally a
fitted curve: Taylor's power law of mean and variance, or the neutral
model of occupancy and mean relative abundance. With `time.point`, it
draws one statistic at two times instead, the first time on x and the
second on y.

## Usage

``` r
plotFeatureScatter(x, ...)

# S4 method for class 'SummarizedExperiment'
plotFeatureScatter(
  x,
  x.stat,
  y.stat,
  assay.type = "counts",
  fit = c("none", "power", "neutral"),
  group.by = NULL,
  label = NULL,
  time.point = NULL,
  time.col = NULL,
  group = NULL,
  icc = NULL,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotFeatureScatter(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html).

- x.stat, y.stat:

  `Character scalar`. Statistics on the axes: `"mean"`, `"variance"`,
  `"cv"` (coefficient of variation) or `"occupancy"` (share of samples
  with a value above zero) of `assay.type`, or a numeric column of
  `rowData(x)`. With `time.point`, `x.stat` is one of the four computed
  statistics and is used for both axes; `y.stat` can be left out.

- assay.type:

  `Character scalar`. Specifies the assay the statistics are computed
  from. (Default: `"counts"`)

- fit:

  `Character scalar`. Draws no fit (`"none"`), a straight line on
  log-log axes (`"power"`, Taylor's law), or the neutral model
  (`"neutral"`), which needs `x.stat = "mean"` and
  `y.stat = "occupancy"` of counts. (Default: `"none"`)

- group.by:

  `Character scalar`. Specifies the column from `colData(x)` that splits
  the samples; statistics and fits are computed within each group.
  (Default: `NULL`)

- label:

  `Character vector` or `Logical scalar`. Features to name in the plot,
  or `TRUE` for all. (Default: `NULL`)

- time.point:

  `Vector` of two values of `time.col`. Draws `x.stat` of the samples at
  the first time on x and of those at the second time on y. (Default:
  `NULL`)

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits. Needed with `time.point`. (Default: `NULL`)

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects. With `time.point`, only subjects sampled at both
  times are kept, and a message says how many were left out. (Default:
  `NULL`, all samples at each time)

- icc:

  `Numeric vector`. Intraclass correlations, between 0 and 1, at which
  to draw labelled guide lines, such as `c(0.5, 0.75)`. Needs two
  numeric columns of `rowData(x)`: in `x.stat` the variance between
  subjects and in `y.stat` the variance within subjects. (Default:
  `NULL`, no lines)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

With `fit = "power"`, both axes are log10 and the slope is given. With
`fit = "neutral"`, the mean is of relative abundances and the curve is
\\(1 - F(1/N; Nmp, Nm(1-p))\\), with \\(F\\) the beta distribution
function, \\(N\\) the mean sample total, \\(p\\) the mean relative
abundance and the migration rate \\(m\\), at most 1, fitted by least
squares; \\(m\\) is given. Samples with a total of zero are removed
first.

With `group.by`, each group has its own curve in its colour and its
estimate is in the legend; otherwise the estimate is in the subtitle.
With a fit, points are drawn with transparency, and features with a zero
statistic on a log axis are not drawn and are left out of the fit.

## One statistic at two times

With `time.point`, each point is a feature. Both axes have the same
range, and features on the dashed line have the same value at both
times. The statistic is computed over the samples at each time, whose
number `n` is in the axis titles; with `group`, these are the same
subjects at both times. With `group.by`, it is computed within each
group, whose `n` is in the legend (two numbers if they differ between
the times); with `group`, a subject has the group of its first time, and
subjects without a group at that time are left out.

The mean and the variance have log10 axes. Features with a value of zero
at one time are in the grey margin marked 0: at the left those with zero
at the first time, at the bottom those with zero at the second. A mean
of zero is a feature that was not detected; a variance of zero is a
feature with the same value in all samples. The other statistics, and
the mean of an assay with negative values such as log ratios, have
linear axes without a margin. Many features can have the same occupancy,
so its points are sized by their number.

A message gives the number of features that are not drawn: those with an
occupancy or, on log axes, a mean or variance of zero at both times, and
those whose statistic cannot be computed at one or both times, such as
the coefficient of variation of a feature that is absent. With
`group.by`, it gives the number left out in every group and the number
left out in some groups, which are drawn in the others if they have a
value there.

Features that are extreme at the first time move towards the mean at the
second time by chance alone (regression to the mean). Abundant features
below the line and rare features above it are therefore no proof of a
change; compare with subjects or times without an intervention. The plot
shows statistics over subjects, not the change of each subject, and it
tests nothing. Whether a rare feature is detected depends on sequencing
depth, and means of raw counts also differ when the depth differs
between the times: use relative or absolute abundances. No fit is drawn.

## Lines of intraclass correlation

The intraclass correlation (ICC) of a feature is the share of its
variance that is between subjects, between / (between + within). With
`icc`, the features on a line have that ICC: \\(y = x (1 - icc) /
icc\\). Features below a line have a higher ICC: subjects differ, and
each keeps its own level. Features above it vary more within subjects
over time. `icc = 0.5` is the line of equal variances. The lines meet at
zero, so axes that can show zero start there. A line that does not cross
the range of the points is not drawn. On log axes, added with
`scale_x_log10()` and `scale_y_log10()`, the lines are parallel. There,
a feature with a variance of zero has no place and is at the edge of the
plot.

The two variances are computed before, for example by a one-way analysis
of variance or a mixed model with a random effect of the subject. They
must be variances in the same units, not standard deviations. Whether
the two columns are such variances, and the right way round, cannot be
seen from the numbers: with the columns swapped, the labels would be
wrong. Negative values are an error; an estimate below zero of the
variance between subjects is usually set to zero. The computed
statistics, such as `"variance"`, mix both variances and cannot be used.

The lines are guides, not tests. The ICC of few subjects or few samples
is uncertain, and the plot does not show how uncertain. The variance
within subjects includes measurement error, and that of rare features is
mostly counting noise and zeros, so a low ICC is no proof of real change
over time. The ICC depends on the scale (log, clr or raw), on the time
between the samples and on how different the subjects are; compare it
only within one design. Zou et al. (2026, Fig. 4B) draw genera with
lines at 0.5 and 0.75, Lee et al. (2025, Fig. 3a) with lines at 0.25 and
0.75.

## References

Lee MJ, et al. (2025). Longitudinal gut microbiota dynamics in Antarctic
research mission crews. *Frontiers in Microbiology* 16:1593617.
doi:10.3389/fmicb.2025.1593617

Taylor LR (1961). Aggregation, variance and the mean. *Nature*
189:732-735.

Sloan WT, et al. (2006). Quantifying the roles of immigration and chance
in shaping prokaryote community structure. *Environmental Microbiology*
8(4):732-740.

Zou B, et al. (2026). Characteristics and longitudinal stability of gut
microbiota in healthy individuals across different age groups. *Current
Research in Microbial Sciences* 10:100512.
doi:10.1016/j.crmicr.2025.100512

## Examples

``` r
data("hitchip1006", package = "miaTime")
tse <- hitchip1006[, hitchip1006$time == 0]

# Taylor's law of the genera
plotFeatureScatter(tse, x.stat = "mean", y.stat = "variance",
    fit = "power")


# Occupancy against mean relative abundance in four artificial guts
data("SilvermanAGutData", package = "miaTime")
plotFeatureScatter(SilvermanAGutData, x.stat = "mean",
    y.stat = "occupancy", fit = "neutral", group.by = "Vessel")
#> Removed 5 samples with a total of zero or NA.


# Stability against bimodality of each species in one bioreactor, both
# computed by miaTime
data("minimalgut", package = "miaTime")
tse <- minimalgut[, minimalgut$StudyIdentifier == "Bioreactor A"]
tse <- mia::transformAssay(tse, method = "clr", pseudocount = 1)
tse <- miaTime::addStability(tse, time.col = "Time.hr",
    assay.type = "clr")
tse <- miaTime::addBimodality(tse, assay.type = "clr")
plotFeatureScatter(tse, x.stat = "stability", y.stat = "bimodality",
    label = TRUE)


# Mean relative abundance of each species before (T0) and after (T1)
# treatment in 19 subjects with inflammatory bowel disease
data("HMP_2019_ibdmdb", package = "miaTime")
tse <- HMP_2019_ibdmdb
tse$visit <- factor(tse$time_point, levels = c("T0", "T1"))
plotFeatureScatter(tse, x.stat = "mean", assay.type = "relabundance",
    time.point = c("T0", "T1"), time.col = "visit", group = "subject_id")
#> Left out 324 features whose mean is zero at both times.


# The same within each type of the disease
plotFeatureScatter(tse, x.stat = "mean", assay.type = "relabundance",
    time.point = c("T0", "T1"), time.col = "visit", group = "subject_id",
    group.by = "disease_subtype") +
    ggplot2::labs(colour = "Disease")
#> Left out 324 features whose mean is zero at both times in every group, and 119 in some groups.


# Share of the subjects with each species
plotFeatureScatter(tse, x.stat = "occupancy",
    assay.type = "relabundance", time.point = c("T0", "T1"),
    time.col = "visit", group = "subject_id")
#> Left out 324 features whose occupancy is zero at both times.


# The same within each type of the disease
plotFeatureScatter(tse, x.stat = "occupancy",
    assay.type = "relabundance", time.point = c("T0", "T1"),
    time.col = "visit", group = "subject_id",
    group.by = "disease_subtype") +
    ggplot2::labs(colour = "Disease")
#> Left out 324 features whose occupancy is zero at both times in every group, and 119 in some groups.


# Which genera are personal and stable? Variances of clr values between and
# within subjects, from the first two samples of each subject (one-way
# analysis of variance). Genera with the same signal in all these samples
# are left out
tse <- mia::transformAssay(hitchip1006, method = "clr", pseudocount = 1)
visit <- ave(tse$time, tse$subject, FUN = rank)
first <- tse[, visit == 1]
second <- tse[, visit == 2]
first <- first[, match(second$subject, first$subject)]
a <- SummarizedExperiment::assay(first, "clr")
b <- SummarizedExperiment::assay(second, "clr")
within <- rowMeans((a - b)^2) / 2
between <- apply((a + b) / 2, 1, var) - within / 2
SummarizedExperiment::rowData(tse)$between <- pmax(between, 0)
SummarizedExperiment::rowData(tse)$within <- within
signal <- cbind(SummarizedExperiment::assay(first, "counts"),
    SummarizedExperiment::assay(second, "counts"))
tse <- tse[apply(signal, 1, var) > 0, ]
p <- plotFeatureScatter(tse, x.stat = "between", y.stat = "within",
    icc = c(0.25, 0.5, 0.75), alpha = 0.5) +
    ggplot2::labs(x = "Variance between subjects",
        y = "Variance within subjects")
p


# The same on log axes, where the lines are parallel
p + ggplot2::scale_x_log10() + ggplot2::scale_y_log10()
```
