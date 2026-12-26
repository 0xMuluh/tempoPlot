# Plot within- against between-subject dissimilarities

`plotIndividuality()` compares the dissimilarities between samples of
the same subject with those between samples of different subjects. The
further apart the two distributions, the more individual the
communities. With `state.col`, it asks whether the communities of a
subject differ more when its state differs, and with
`level = "subject"`, which subjects are stable and which vary.

## Usage

``` r
plotIndividuality(x, ...)

# S4 method for class 'SummarizedExperiment'
plotIndividuality(
  x,
  dissimilarity,
  group,
  layout = c("density", "box", "violin", "time"),
  group.by = NULL,
  time.col = NULL,
  facet.by = NULL,
  state.col = NULL,
  level = c("all", "subject"),
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotIndividuality(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_density`](https://ggplot2.tidyverse.org/reference/geom_density.html),
  [`geom_boxplot`](https://ggplot2.tidyverse.org/reference/geom_boxplot.html),
  [`geom_violin`](https://ggplot2.tidyverse.org/reference/geom_violin.html)
  or, for `layout = "time"`,
  [`geom_line`](https://ggplot2.tidyverse.org/reference/geom_path.html).

- dissimilarity:

  `Character scalar`. Specifies the sample by sample dissimilarity in
  `metadata(x)`, as stored by
  [`mia::addDissimilarity()`](https://microbiome.github.io/mia/reference/getDissimilarity.html).

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- layout:

  `Character scalar`. Draws density curves (`"density"`), box plots
  (`"box"`), violins (`"violin"`) or the median and interquartile range
  in each time window (`"time"`). With `state.col` or
  `level = "subject"`, only boxes and violins are available, which then
  lie on their side. (Default: `"density"`, or `"box"` with `state.col`
  or `level = "subject"`)

- group.by:

  `Character scalar`. Specifies the column from `colData(x)` that splits
  the between-subject pairs into pairs of the same and of different
  groups, such as the study centre. (Default: `NULL`)

- time.col:

  `Character scalar`. For `layout = "time"`, specifies the column from
  `colData(x)` holding the time window of each sample: a factor, or
  numeric, `Date` or `POSIXct` values of which each is one window. With
  `state.col` or `level = "subject"`, it holds the sampling times, and
  of the pairs within subjects only those of consecutive samples are
  kept; if `NULL`, all are. The samples before and after one without a
  state are not consecutive. (Default: `NULL`)

- facet.by:

  `Character scalar`. Specifies the column from `colData(x)` that splits
  the pairs into panels. Only pairs of samples from the same group are
  kept. (Default: `NULL`)

- state.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains the state of each sample, such as remission or flare. It
  splits the within-subject pairs by the states of their two samples.
  (Default: `NULL`)

- level:

  `Character scalar`. Draws the pairs of all subjects together (`"all"`)
  or the within-subject pairs of each subject in a row of its own
  (`"subject"`). (Default: `"all"`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Each pair of samples is counted once. A subject with \\(k\\) samples
gives \\(k(k-1)/2\\) within-subject pairs, so subjects sampled often
weigh most in the within distribution.

With `layout = "time"`, only pairs of samples from the same window are
kept, and each line is the median dissimilarity of a kind of pair across
the windows, as in Vatanen et al. (2018, doi:10.1038/s41586-018-0620-2,
Fig. 2b). Make windows from times with
[`cut()`](https://rdrr.io/r/base/cut.html).

With `state.col`, each row is a kind of pair, with its numbers of pairs
and of subjects. For two or three states, a kind is a pair of states, in
either order in time; for more, it is the same state or different
states. Pairs of samples of different subjects stay as a reference.
Kiely et al. (2018, doi:10.1080/19490976.2018.1448742, Fig. 2) compare
pairs of samples of a patient by the inflammation at both visits, and
also tell the two directions of a change apart. Samples without a state
are left out of all pairs, with a message. Three things limit what the
figure shows:

- The pairs of one subject are not independent, and a subject with many
  samples gives most of them. Compare the numbers of subjects, not of
  pairs, and do not test the pairs as if each were a subject. The plot
  has no test, and notches (`notch = TRUE`) would be too narrow.

- Samples further apart in time are often less alike and more often in
  different states. Give `time.col` to keep only consecutive samples;
  the time between them can still differ.

- A state made from the same abundances, such as an enterotype, changes
  only if the community does. Larger dissimilarities between different
  states are then no finding.

With `level = "subject"`, the subjects are sorted by the median of their
pairs, the most stable at the top, in each panel, as in Flores et al.
(2014, doi:10.1186/s13059-014-0531-y, Fig. 2). The number of samples of
each subject is in brackets. Subjects without two samples to compare are
left out; a message and the caption give their number. The order depends
on the sampling: a subject followed for longer, or with longer steps
between samples, can look more variable. Names that would overlap are
left out.

In both of these plots, a row with fewer than five pairs has a point for
each pair, not a box or violin. The points are half transparent, so that
equal values look darker.

## Examples

``` r
data("hitchip1006", package = "miaTime")
tse <- hitchip1006
tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 2))]
tse <- mia::addDissimilarity(tse, method = "bray", assay.type = "counts")
plotIndividuality(tse, dissimilarity = "bray", group = "subject") +
    ggplot2::labs(x = "Bray-Curtis dissimilarity", colour = "Subjects")


# By sex
plotIndividuality(tse, dissimilarity = "bray", group = "subject",
    layout = "box", facet.by = "sex") +
    ggplot2::labs(x = "Subjects", y = "Bray-Curtis dissimilarity")


# Across age windows, with pairs of subjects of the same and of
# different sex
tse$age.window <- cut(tse$age, c(18, 30, 40, 50, 60, 80),
    include.lowest = TRUE)
plotIndividuality(tse, dissimilarity = "bray", group = "subject",
    layout = "time", time.col = "age.window", group.by = "sex") +
    ggplot2::labs(x = "Age (years)", y = "Bray-Curtis dissimilarity",
        colour = "Subjects", fill = "Subjects")


# Do two consecutive samples of a person differ more when the BMI group
# changed in between?
plotIndividuality(tse, dissimilarity = "bray", group = "subject",
    state.col = "bmi_group", time.col = "time", facet.by = "sex") +
    ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Subjects")


# With three groups, each pair of groups has a row. The few underweight
# samples count as lean.
tse$bmi <- tse$bmi_group
levels(tse$bmi) <- list(lean = c("underweight", "lean"),
    overweight = "overweight",
    obese = c("obese", "severeobese", "morbidobese"))
plotIndividuality(tse, dissimilarity = "bray", group = "subject",
    layout = "violin", state.col = "bmi", time.col = "time") +
    ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Subjects")


# Do the communities of a person differ more when only one of two
# consecutive samples is from a time with chicken in the diet?
data("Kumaraswamy2024", package = "miaTime")
tse <- Kumaraswamy2024
tse$chicken <- factor(tse$chicken, 0:1, c("no chicken", "chicken"))
tse <- mia::addDissimilarity(tse, method = "bray", assay.type = "signal")
plotIndividuality(tse, dissimilarity = "bray", group = "subject",
    state.col = "chicken", time.col = "timepoint") +
    ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Subjects")
#> Removed 12 samples with a missing 'chicken'.


# Which of 20 women have a stable community?
data("temporalMicrobiome20", package = "miaTime")
tse <- temporalMicrobiome20
# Samples without a profile
empty <- is.na(colSums(SummarizedExperiment::assay(tse, "counts")))
tse <- mia::transformAssay(tse[, !empty], method = "relabundance")
tse <- mia::addDissimilarity(tse, method = "bray",
    assay.type = "relabundance")
plotIndividuality(tse, dissimilarity = "bray", group = "person_id",
    level = "subject") +
    ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Woman (samples)")


# One sample a week: women with few pairs have points, not a box
tse <- tse[, tse$day %in% seq(1, 36, by = 7)]
tse <- mia::addDissimilarity(tse, method = "bray",
    assay.type = "relabundance", name = "weekly")
plotIndividuality(tse, dissimilarity = "weekly", group = "person_id",
    level = "subject") +
    ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Woman (samples)")


# At most three samples per person: each pair is a point
tse <- Kumaraswamy2024[, Kumaraswamy2024$group == "D"]
tse <- mia::addDissimilarity(tse, method = "bray", assay.type = "signal")
plotIndividuality(tse, dissimilarity = "bray", group = "subject",
    level = "subject") +
    ggplot2::labs(x = "Bray-Curtis dissimilarity", y = "Person (samples)")
#> Removed 2 subjects without two samples to compare.
```
