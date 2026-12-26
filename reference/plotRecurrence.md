# Plot dissimilarities between the samples of each subject

`plotRecurrence()` draws, for each subject, a time by time matrix of the
dissimilarities between its samples. With `threshold`, it draws a
recurrence plot: the pairs of samples closer than the threshold. With
`level = "group"`, it draws one matrix with the mean of the subjects for
each pair of visits.

## Usage

``` r
plotRecurrence(x, ...)

# S4 method for class 'SummarizedExperiment'
plotRecurrence(
  x,
  dissimilarity,
  time.col,
  group,
  subjects = NULL,
  threshold = NULL,
  level = c("subject", "group"),
  min.n = 5,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotRecurrence(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_rect`](https://ggplot2.tidyverse.org/reference/geom_tile.html).

- dissimilarity:

  `Character scalar`. Specifies the sample by sample dissimilarity in
  `metadata(x)`, as stored by
  [`mia::addDissimilarity()`](https://microbiome.github.io/mia/reference/getDissimilarity.html).

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- subjects:

  `Character vector`. Subjects to draw, one panel each, or with
  `level = "group"` the subjects to average, such as those of one study
  arm. If `NULL`, draws all. (Default: `NULL`)

- threshold:

  `Numeric scalar`. Marks the pairs of samples with a dissimilarity of
  at most this. If `NULL`, colours by dissimilarity. With
  `level = "group"`, it is compared with the mean. (Default: `NULL`)

- level:

  `Character scalar`. Draws one matrix per subject (`"subject"`) or the
  mean over the subjects (`"group"`). (Default: `"subject"`)

- min.n:

  `Integer scalar`. With `level = "group"`, pairs of visits with fewer
  subjects are not drawn, and a caption says so. The default is a
  choice, not a rule. (Default: `5`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Each sample covers the time from halfway to its previous sample to
halfway to its next one, so the axes keep the spacing of the sampling
times. Visits are evenly spaced. The pairs of a sample with itself are
grey: their dissimilarity is zero by definition, so they are neither
recurrences nor part of the colour scale.

With `level = "group"`, the value of two visits is the mean, over the
subjects with a sample at both, of the dissimilarity between the two
samples of the same subject. Samples of different subjects are never
compared, and each subject has the same weight. The matrix of ages in
Dong et al. (2023, doi:10.1128/spectrum.01722-23, Fig. 3E-F) looks alike
but shows something else: standardised mean similarities between samples
of pigs at two ages, which are not said to be of the same pig.

The number of subjects is written in the tiles for a factor of up to ten
visits; else the caption gives its range, and column `n` of the `data`
of the plot all numbers.

Each distinct value of `time.col` is one visit, and nothing is
interpolated. Uneven steps between visits are kept on numeric or date
axes. If the times differ between subjects, such as day 27 for one and
day 29 for another, they do not meet in a tile: first make a factor of
visits with one sample per subject and visit, such as with
[`cut()`](https://rdrr.io/r/base/cut.html). When subjects miss visits,
the means are over different subjects, so a small difference between two
tiles can come from who was sampled. The colours run from the smallest
to the largest mean, so read the numbers of the legend before calling
two tiles different. The mean does not show how much the subjects
differ, and it is not a test; draw them with `level = "subject"`.

## Examples

``` r
# Three bioreactors under the same perturbations
data("minimalgut", package = "miaTime")
tse <- mia::addDissimilarity(minimalgut, method = "bray",
    assay.type = "counts")
plotRecurrence(tse, dissimilarity = "bray", time.col = "Time.hr",
    group = "StudyIdentifier") +
    ggplot2::labs(x = "Time (h)", y = "Time (h)", fill = "Bray-Curtis")


# Pairs of samples within a Bray-Curtis dissimilarity of 0.2
plotRecurrence(tse, dissimilarity = "bray", time.col = "Time.hr",
    group = "StudyIdentifier", subjects = "Bioreactor A",
    threshold = 0.2) +
    ggplot2::labs(x = "Time (h)", y = "Time (h)",
        fill = "Bray-Curtis dissimilarity of at most 0.2")


# Mean of the three bioreactors
plotRecurrence(tse, dissimilarity = "bray", time.col = "Time.hr",
    group = "StudyIdentifier", level = "group", min.n = 3) +
    ggplot2::labs(x = "Time (h)", y = "Time (h)",
        fill = "Mean Bray-Curtis dissimilarity")


# The pairs of times with a mean of at most 0.2
plotRecurrence(tse, dissimilarity = "bray", time.col = "Time.hr",
    group = "StudyIdentifier", threshold = 0.2, level = "group",
    min.n = 3) +
    ggplot2::labs(x = "Time (h)", y = "Time (h)",
        fill = "Mean Bray-Curtis dissimilarity of at most 0.2")


# How far women are from their own earlier samples, week by week. Pairs of
# weeks with fewer than 12 women are not drawn.
data("temporalMicrobiome20", package = "miaTime")
tse <- temporalMicrobiome20
tse <- tse[, tse$day %in% seq(1, 36, by = 7)]
# Samples without a profile
empty <- is.na(colSums(SummarizedExperiment::assay(tse, "counts")))
tse <- mia::transformAssay(tse[, !empty], method = "relabundance")
tse <- mia::addDissimilarity(tse, method = "bray",
    assay.type = "relabundance")
tse$visit <- factor(tse$day)
plotRecurrence(tse, dissimilarity = "bray", time.col = "visit",
    group = "person_id", level = "group", min.n = 12) +
    ggplot2::labs(x = "Day", y = "Day",
        fill = "Mean Bray-Curtis dissimilarity")
```
