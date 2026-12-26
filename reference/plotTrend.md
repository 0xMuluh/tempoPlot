# Plot longitudinal trends

`plotTrend()` plots a feature, colData column or ordination component
over time: one line per subject or boxes per time point, with optional
group summaries, model fits, and values relative to each subject's first
sample or to an event.

## Usage

``` r
plotTrend(x, ...)

# S4 method for class 'SummarizedExperiment'
plotTrend(
  x,
  y,
  time.col,
  group = NULL,
  assay.type = "counts",
  layout = c("line", "box", "violin"),
  show.individuals = TRUE,
  smooth = c("none", "mean", "median", "loess"),
  band = NULL,
  fit = NULL,
  baseline = c("none", "difference", "fold", "log2fold"),
  rolling = c("none", "mean", "variance", "acf1", "slope"),
  window = 5,
  detection = NULL,
  period = NULL,
  events = NULL,
  align.to = NULL,
  group.by = NULL,
  facet.by = NULL,
  max.gap = NULL,
  n.table = FALSE,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotTrend(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to the main layer
  ([`geom_line`](https://ggplot2.tidyverse.org/reference/geom_path.html)
  for `layout = "line"`,
  [`geom_boxplot`](https://ggplot2.tidyverse.org/reference/geom_boxplot.html)
  for `layout = "box"` or
  [`geom_violin`](https://ggplot2.tidyverse.org/reference/geom_violin.html)
  for `layout = "violin"`).

- y:

  `Character scalar`. Specifies the feature, column or ordination
  component to plot: a column of `colData(x)`, a row of
  `assay(x, assay.type)`, or `"<dimred>:<component>"`.

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits. Time differences, as in `max.gap` and `period`, are in days
  for `Date` and hours for `POSIXct` times.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects. (Default: `NULL`)

- assay.type:

  `Character scalar`. Specifies the assay to retrieve `y` from when `y`
  is a feature name. (Default: `"counts"`)

- layout:

  `Character scalar`. Specifies the plot layout: `"line"` draws one line
  per subject; `"box"` and `"violin"` draw boxes or violins of `y` per
  time point, one per `group.by` group side by side, with the subject
  lines and points of each group on its own boxes. Each group keeps its
  place at every time. (Default: `"line"`)

- show.individuals:

  `Logical scalar`. When `TRUE`, draws subject lines and points. When
  `FALSE`, hides subject lines and points, leaving only boxes or the
  smooth curve. (Default: `TRUE`)

- smooth:

  `Character scalar`. Specifies a group summary on top: `"none"`,
  `"mean"` or `"median"` (over the samples at each distinct time), or
  `"loess"` (loess curve). With irregular times, where most times have
  one sample, use `"loess"` or a factor of visits. (Default: `"none"`)

- band:

  `Numeric vector` of length 2. Draws the range between these quantiles
  of `y` at each distinct time, such as `c(0.25, 0.75)` for the
  interquartile range, per `group.by` group. The band ends where a group
  has fewer than three values at a time, so it needs at least two
  neighbouring times with three values each. (Default: `NULL`)

- fit:

  Model results on the scale of `y`, drawn over the data: a
  `character scalar` naming a numeric `colData(x)` column of fitted
  values per sample, drawn as a dashed line per subject, or a
  `data.frame` with the columns `time.col` and `estimate`, optionally
  `lower` and `upper` for an interval and the `group.by` column for one
  curve per group. Without the `group.by` column, the table draws one
  curve, such as a microbiota-for-age reference. Not combined with
  `baseline` or `rolling`. For effects, such as differences between
  groups, use
  [`plotTimeEffect`](https://0xmuluh.github.io/tempoPlot/reference/plotTimeEffect.md).
  (Default: `NULL`)

- baseline:

  `Character scalar`. Expresses `y` relative to each subject's first
  sample: unchanged (`"none"`), as the difference (`"difference"`), the
  ratio (`"fold"`) or its log2 (`"log2fold"`). Ratios need positive
  values, such as an assay with a pseudocount. For visits, a message
  gives the number of subjects without a sample at the first visit,
  whose first sample is a later one. (Default: `"none"`)

- rolling:

  `Character scalar`. Replaces `y` by a rolling statistic over the last
  `window` samples of each subject: `"mean"`, `"variance"`, `"acf1"`
  (lag-1 autocorrelation) or `"slope"` (change of `y` per `time.col`
  unit, from a least-squares line; per visit step for visits). Rising
  variance and autocorrelation are early warning signals of a
  transition. Windows count samples, also across breaks of the line;
  subjects with fewer than `window` samples are dropped. (Default:
  `"none"`)

- window:

  `Integer scalar`. Number of samples in the rolling window. (Default:
  `5`)

- detection:

  `Numeric scalar`. Splits `y` into two panels, as in two-part models of
  zero-inflated data: its presence, a value above `detection`, as 1 or 0
  (`"Prevalence"`), and its values in the samples where it is present
  (`"When present"`). Subject lines of the values break at absences, and
  `smooth = "mean"` gives the prevalence at each time. Not combined with
  `baseline`, `rolling`, `fit` or boxes and violins. (Default: `NULL`)

- period:

  `Numeric scalar`. Wraps time into cycles of this length, in `time.col`
  units, to show daily or seasonal patterns; each cycle is drawn as its
  own line. Cycles start at time 0, which for `Date` and `POSIXct` times
  is 1970-01-01 (UTC), a Thursday. The times of `events` and of a `fit`
  table are then numbers from 0 to `period`, the time within one cycle.
  For `POSIXct` times and `period = 24`, these are the hours of the day
  in UTC. (Default: `NULL`)

- events:

  `data.frame`. Events or intervals to mark, one per row, with columns
  `start` and optionally `end` and `label`, in the units of `time.col`
  (visit levels for visits), relative to the event with `align.to`:
  interventions such as antibiotic courses, or the time intervals where
  groups differ, as estimated by MetaLonDA or SplinectomeR. Rows with an
  `end` are drawn as grey bands, the others as dashed vertical lines,
  with their label at the top. Events apply to all panels, unless they
  have the `facet.by` column: then each event is drawn in the panel of
  its value, such as the treatments of each sequence of a crossover
  trial, or of its subject where `facet.by` is `group`. Events of values
  that are not in the data are removed with a message; events of unknown
  subjects are kept, in panels without data. With `period`, an event
  with its `end` before its `start` runs over the end of the cycle, such
  as a night from 22 to 6. It is drawn as two bands, with the label on
  the longer one. To draw time relative to an event of each subject, use
  `align.to`. (Default: `NULL`)

- align.to:

  `Character scalar`. Specifies the column from `colData(x)` with the
  time of an event for each subject, such as the start of a treatment,
  in the units of `time.col`. Time is then drawn relative to the event,
  marked by a dashed line at 0, and `smooth`, `band` and `fit` are drawn
  separately before the event and from time 0 on. The column must not
  contain NA values, so remove subjects without the event first. Not
  available for visits. (Default: `NULL`)

- group.by:

  `Character scalar`. Specifies the column from `colData(x)` that
  colours subjects, smooth curves and fits and splits boxes and violins.
  (Default: `NULL`)

- facet.by:

  `Character scalar`. Specifies the column from `colData(x)` to facet
  by. (Default: `NULL`)

- max.gap:

  `Numeric scalar`. Breaks a subject's line where consecutive samples
  are further apart than this, in `time.col` units. For visits, `NULL`
  breaks lines at visits without a sample; otherwise `NULL` never breaks
  lines. (Default: `NULL`)

- n.table:

  `Logical scalar`. Should the number of subjects with a value of `y` be
  written below the panel, per `group.by` group and visit? For other
  times, see Details. Needs `group`, and a `group.by` with groups, not
  numbers. Not combined with `detection`. (Default: `FALSE`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Numeric and `Date` times are drawn on a continuous axis. Visits are
drawn in level order, including levels without samples. With `align.to`,
the times of `fit` tables and `events` are relative to the event as
well; for `Date` times they are in days. The plot data hold all columns
of `colData(x)`, so further layers can use them.

Rename visits with the `labels` of
[`scale_x_discrete`](https://ggplot2.tidyverse.org/reference/scale_discrete.html),
and order them with the levels of the factor.

Labelled `events` set the y scale, for room above the data, and `period`
sets the x scale. A scale added to the plot replaces them, so give that
scale an `expand` or `limits`.

Bands and curves on wrapped time come from `events` and `fit` as they
are given: `plotTrend()` neither fits a rhythm nor tests it. All cycles
are drawn over each other, so a change from cycle to cycle is hard to
see; draw it without `period`. To look for the length of a cycle, use
[`plotSpectrum`](https://0xmuluh.github.io/tempoPlot/reference/plotSpectrum.md).

Panels per sequence of a crossover trial show the values under each
treatment and whether they return to the start in the washout. They do
not estimate the effect of the treatment, which needs a model with
treatment, period and sequence. The mean at each time is over the
samples at that time, so subjects who drop out change it.

**Numbers below the panel.** `n.table = TRUE` counts subjects, not
samples, among the values that are drawn: after `align.to`, `baseline`
and `rolling`, and without missing values of `y`. With visits, there is
a column for each visit. With numbers or dates as time, there is a
column for each sampled time if most times have several samples and all
are at least 1/15 of the time axis apart. Else, where nearly every
sample has its own time, lines divide the table at the breaks of the
time axis. Each number is then the subjects with at least one sample
from the line on its left up to, but not at, the line on its right; the
last column also includes the line on its right. With `period`, the
columns are always the four quarters of the cycle. A number per interval
is not the number of subjects at one time, nor the number behind a point
of a curve. A subject counts once per column, but in several columns if
it is sampled again, so the columns do not add up to the number of
subjects. A subject whose group changes counts in each of its groups.
The numbers do not tell why subjects are missing. Numbers that would
overlap are left out; 0 is written as 0.

The table is placed by the scale of the y axis and the theme. Titles and
single settings of `theme()` can be added as usual, but another y scale
or a complete theme such as `theme_bw()` breaks its layout. A layer
added to the plot is also drawn in the table unless its data have a
column `.part` with the value `"values"`.

A trend of `y` within a window raises the rolling variance and
autocorrelation by itself. Dakos et al. (2012) therefore remove slow
trends, by subtracting a Gaussian smooth of the series, before they
compute both; here `y` is used as it is, so give a detrended column to
read them as early warning signals. The autocorrelation of a short
window is imprecise and biased towards negative values, so `"acf1"`
warns when `window` is below 10.

Fits that stop at an aligned event follow DiGiulio et al. (2015,
doi:10.1073/pnas.1502875112, Fig. 5). The prevalence and non-zero panels
of `detection` follow MaAsLin 3 (Nickols et al. 2026,
doi:10.1038/s41592-025-02923-9, Fig. 1b). Cycles of varying length, such
as menstrual cycles, are compared by rescaling each cycle to a common
length in a time column, then wrapping it with `period` (Gajer et al.
2012, doi:10.1126/scitranslmed.3003605).

## References

Bokulich NA, et al. (2018). q2-longitudinal: longitudinal and
paired-sample analyses of microbiome data. *mSystems* 3(6):e00219-18.

Dakos V, et al. (2012). Methods for detecting early warnings of critical
transitions in time series illustrated using simulated ecological data.
*PLoS One* 7(7):e41010.

DiGiulio DB, et al. (2015). Temporal and spatial variation of the human
microbiota during pregnancy. *PNAS* 112(35):11060-11065.

Gajer P, et al. (2012). Temporal dynamics of the human vaginal
microbiota. *Sci Transl Med* 4(132):132ra52.

Nickols WA, et al. (2026). MaAsLin 3: refining and extending generalized
multivariable linear models for meta-omic association discovery. *Nat
Methods* 23(3):554-564.

Subramanian S, et al. (2014). Persistent gut microbiota immaturity in
malnourished Bangladeshi children. *Nature* 510(7505):417-421.

## See also

[`plotTimeEffect`](https://0xmuluh.github.io/tempoPlot/reference/plotTimeEffect.md)
for effects over time.

## Examples

``` r
data("hitchip1006", package = "miaTime")
tse <- hitchip1006
# Some profiles are stored twice; keep the first copy
counts <- SummarizedExperiment::assay(tse, "counts")
tse <- tse[, !duplicated(t(counts))]
tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 3))]

# Divergence from each subject's first sample, computed by miaTime,
# per visit (the order of each subject's samples), by sex
tse <- miaTime::addBaselineDivergence(tse, group = "subject",
    time.col = "time", assay.type = "counts")
tse$visit <- factor(ave(tse$time, tse$subject, FUN = rank))
plotTrend(tse, y = "divergence", time.col = "visit", group = "subject",
    group.by = "sex", layout = "box") +
    ggplot2::labs(x = "Visit", y = "Divergence from first sample")


# Divergence from each subject's previous sample, computed by miaTime
tse <- miaTime::addStepwiseDivergence(tse, group = "subject",
    time.col = "time", assay.type = "counts",
    name = c("stepwise", "step_time", "step_ref"))
plotTrend(tse, y = "stepwise", time.col = "visit", group = "subject",
    group.by = "sex", layout = "box") +
    ggplot2::labs(x = "Visit", y = "Divergence from previous sample")
#> Warning: Removed 38 rows containing non-finite outside the scale range
#> (`stat_boxplot()`).
#> Warning: Removed 38 rows containing missing values or values outside the scale range
#> (`geom_line()`).
#> Warning: Removed 38 rows containing missing values or values outside the scale range
#> (`geom_point()`).


# Change in diversity from the first visit, mean by sex
plotTrend(tse, y = "diversity", time.col = "visit", group = "subject",
    group.by = "sex", baseline = "difference", smooth = "mean") +
    ggplot2::labs(x = "Visit")


# Median diversity with the interquartile range, by sex
plotTrend(tse, y = "diversity", time.col = "visit", group = "subject",
    group.by = "sex", smooth = "median", band = c(0.25, 0.75),
    show.individuals = FALSE) +
    ggplot2::labs(x = "Visit", y = "Diversity")


# The same with the number of subjects at each visit
plotTrend(tse, y = "diversity", time.col = "visit", group = "subject",
    group.by = "sex", smooth = "median", band = c(0.25, 0.75),
    show.individuals = FALSE, n.table = TRUE) +
    ggplot2::labs(x = "Visit", y = "Diversity", colour = "Sex",
        fill = "Sex")


# By the time of each sample in the first year, with the subjects sampled
# in each interval: nobody was sampled between 4 and 6 months, so the curves
# rest on no data there
plotTrend(tse[, tse$time < 12], y = "diversity", time.col = "time",
    group = "subject", group.by = "sex", smooth = "loess",
    n.table = TRUE) +
    ggplot2::labs(x = "Time from the first sample (months)",
        y = "Diversity", colour = "Sex", fill = "Sex")
#> Warning: 'group' has 1 subjects with a single sample.


# Mean diversity per visit and sex from a linear model, with 95%
# confidence intervals; each subject has one sample per visit
cd <- as.data.frame(SummarizedExperiment::colData(tse))
model <- lm(diversity ~ visit * sex, data = cd)
means <- expand.grid(visit = levels(tse$visit), sex = levels(tse$sex))
means <- cbind(means, predict(model, means, interval = "confidence"))
names(means)[3:5] <- c("estimate", "lower", "upper")
plotTrend(tse, y = "diversity", time.col = "visit", group = "subject",
    group.by = "sex", fit = means) +
    ggplot2::labs(x = "Visit", y = "Diversity")


# Acetate in three replicate bioreactors sampled every few hours
data("minimalgut", package = "miaTime")
tse <- minimalgut
plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
    group = "StudyIdentifier", group.by = "StudyIdentifier") +
    ggplot2::labs(x = "Time (h)", colour = NULL, fill = NULL)


# Fitted acetate of each bioreactor from a cubic time trend per reactor
cd <- as.data.frame(SummarizedExperiment::colData(tse))
model <- lm(Acetate ~ poly(Time_hr_num, 3) * StudyIdentifier, data = cd)
tse$fitted <- fitted(model)
plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
    group = "StudyIdentifier", group.by = "StudyIdentifier",
    fit = "fitted") +
    ggplot2::labs(x = "Time (h)", colour = NULL, fill = NULL)


# Hours since Blautia hydrogenotrophica was added at 152 h, against the
# range of acetate before it was added, with loess curves fitted
# separately before and after
tse$added <- 152
before <- range(tse$Acetate[tse$Time_hr_num < 152])
plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
    group = "StudyIdentifier", group.by = "StudyIdentifier",
    align.to = "added", smooth = "loess") +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf,
        ymin = before[1L], ymax = before[2L], alpha = 0.2) +
    ggplot2::labs(x = "Time since Blautia was added (h)",
        colour = NULL, fill = NULL)


# Share of bioreactors where Blautia was detected, and its counts when
# detected
plotTrend(tse, y = "Blautia_hydrogenotrophica", time.col = "Time_hr_num",
    group = "StudyIdentifier", align.to = "added", detection = 0,
    smooth = "mean") +
    ggplot2::labs(x = "Time since Blautia was added (h)",
        y = "Blautia hydrogenotrophica")


# Acetate over the day, one line per day and bioreactor
plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
    group = "StudyIdentifier", group.by = "StudyIdentifier",
    period = 24) +
    ggplot2::labs(x = "Time (h) within a period of 24 h",
        colour = NULL, fill = NULL)


# Rolling variance of acetate over 10 samples
plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
    group = "StudyIdentifier", group.by = "StudyIdentifier",
    rolling = "variance", window = 10) +
    ggplot2::labs(x = "Time (h)", colour = NULL, fill = NULL)


# Acetate with the batch phase and the addition of Blautia marked
events <- data.frame(start = c(0, 152), end = c(24, NA),
    label = c("batch", "Blautia added"))
plotTrend(tse, y = "Acetate", time.col = "Time_hr_num",
    group = "StudyIdentifier", group.by = "StudyIdentifier",
    events = events) +
    ggplot2::labs(x = "Time (h)", colour = NULL, fill = NULL)


# Simulated daily rhythm: six people sampled every three hours for two
# days, with the night from 22 to 6 and a cosinor curve with its 95%
# confidence interval, both in hours of the day. The people do not differ
# here; with real data, use a mixed model with an effect of each person
set.seed(1)
cd <- expand.grid(hour = seq(0, 45, by = 3), person = paste0("P", 1:6))
cd$diversity <- 3 + 0.4 * cos(2 * pi * (cd$hour - 15) / 24) +
    rnorm(nrow(cd), sd = 0.2)
tse <- SummarizedExperiment::SummarizedExperiment(
    colData = S4Vectors::DataFrame(cd))
model <- lm(diversity ~ cos(2 * pi * hour / 24) + sin(2 * pi * hour / 24),
    data = cd)
curve <- data.frame(hour = seq(0, 24, by = 0.5))
curve <- cbind(curve, predict(model, curve, interval = "confidence"))
names(curve)[2:4] <- c("estimate", "lower", "upper")
plotTrend(tse, y = "diversity", time.col = "hour", group = "person",
    period = 24, fit = curve,
    events = data.frame(start = 22, end = 6, label = "night")) +
    ggplot2::labs(x = "Hour of the day", y = "Diversity")


# Simulated crossover trial: each sequence of treatments has its own
# panel and its own bands
cd <- expand.grid(week = seq(0, 14, by = 2), person = paste0("P", 1:12))
cd$sequence <- ifelse(cd$person %in% paste0("P", 1:6), "Inulin first",
    "Placebo first")
start <- ifelse(cd$sequence == "Inulin first", 2, 10)
cd$butyrate <- 10 + rnorm(nrow(cd)) +
    4 * (cd$week > start & cd$week <= start + 4)
tse <- SummarizedExperiment::SummarizedExperiment(
    colData = S4Vectors::DataFrame(cd))
events <- data.frame(
    sequence = c("Inulin first", "Inulin first", "Placebo first",
        "Placebo first"),
    start = c(2, 10, 2, 10), end = c(6, 14, 6, 14),
    label = c("inulin", "placebo", "placebo", "inulin"))
plotTrend(tse, y = "butyrate", time.col = "week", group = "person",
    facet.by = "sequence", smooth = "mean", events = events) +
    ggplot2::labs(x = "Week", y = "Butyrate (mM)")
```
