# Plot features over time as tiles

`plotTiles()` draws a features by time heatmap of an assay, one panel
per subject or per group of subjects.

## Usage

``` r
plotTiles(x, ...)

# S4 method for class 'SummarizedExperiment'
plotTiles(
  x,
  time.col,
  group = NULL,
  assay.type = "counts",
  features = NULL,
  top = 20,
  value = c("raw", "change", "occupancy"),
  detection = 0,
  order.by = c("mean", "cluster", "peak"),
  level = c("subject", "group"),
  group.by = NULL,
  max.gap = NULL,
  ...
)

# S4 method for class 'data.frame'
plotTiles(
  x,
  time.col,
  effect,
  p.col = NULL,
  threshold = 0.05,
  features = NULL,
  top = 20,
  order.by = c("mean", "cluster", "peak"),
  feature.col = "feature",
  group = NULL,
  max.gap = NULL,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotTiles(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object, or a `data.frame` of results with one row per feature and time
  point, such as differential abundance at each visit.

- ...:

  additional arguments passed to
  [`geom_tile`](https://ggplot2.tidyverse.org/reference/geom_tile.html).

- time.col:

  `Character scalar`. Specifies the column from `colData(x)`, or of a
  `data.frame` `x`, that contains times: numeric, `Date`, `POSIXct` or a
  factor of visits. Time differences, as in `max.gap`, are in days for
  `Date` and hours for `POSIXct` times.

- group:

  `Character scalar`. Specifies the column from `colData(x)`, or of a
  `data.frame` `x`, that identifies subjects. If `NULL`, all samples, or
  all rows, form one series. (Default: `NULL`)

- assay.type:

  `Character scalar`. Specifies the assay to plot. (Default: `"counts"`)

- features:

  `Character vector`. Features to plot. If `NULL`, plots the `top`
  features with the largest mean, or for a `data.frame` the largest mean
  absolute effect or, for a categorical effect, the most cells with a
  value. (Default: `NULL`)

- top:

  `Integer scalar`. Number of features to plot when `features` is
  `NULL`. (Default: `20`)

- value:

  `Character scalar`. Plots the assay values (`"raw"`), their change
  from the first sample of each subject (`"change"`), or presence, a
  value above `detection` (`"occupancy"`). Effects from a results table
  are drawn by the `data.frame` method. (Default: `"raw"`)

- detection:

  `Numeric scalar`. With `value = "occupancy"`, a feature is present in
  a sample when its value is above this. (Default: `0`)

- order.by:

  `Character scalar`. Orders features by their mean plotted value,
  largest at the top (`"mean"`), or by hierarchical clustering of their
  profiles (`"cluster"`), with the branches of larger means towards the
  top. For a categorical effect, `"mean"` puts the features with the
  most cells with a value at the top, and clustering counts the cells
  where two features differ. `"peak"` puts the features that peak first
  at the top: they are sorted by the time of their largest plotted value
  in the first panel, and all panels keep this order. It needs numeric
  values. (Default: `"mean"`)

- level:

  `Character scalar`. Draws one panel per subject (`"subject"`) or
  averages the subjects of each `group.by` group at each time
  (`"group"`); occupancy then becomes the share of subjects with the
  feature. (Default: `"subject"`)

- group.by:

  `Character scalar`. Specifies the column from `colData(x)` that groups
  subjects when `level = "group"`. If `NULL`, all subjects form one
  group. Not used, with a warning, when `level = "subject"`. (Default:
  `NULL`)

- max.gap:

  `Numeric scalar`. Leaves blank the gaps between consecutive times that
  are further apart than this, in `time.col` units: a tile reaches at
  most `max.gap / 2` from its time. `NULL` never leaves gaps. (Default:
  `NULL`)

- effect:

  `Character scalar`. For a `data.frame`, the column of effects:
  numbers, such as log fold changes at each time point, or categories
  (character, factor or logical), such as the strain or origin of a
  feature in each sample.

- p.col:

  `Character scalar`. For a `data.frame`, the numeric column of p-values
  or adjusted p-values; cells below `threshold` are marked with a dot.
  (Default: `NULL`)

- threshold:

  `Numeric scalar`. Significance level for `p.col`. (Default: `0.05`)

- feature.col:

  `Character scalar`. For a `data.frame`, the column of feature names.
  (Default: `"feature"`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Each sample covers the time from halfway to its previous sample to
halfway to its next one, so the time axis keeps the spacing of the
sampling times. Visits are evenly spaced. Missing values are drawn grey,
times without a sample blank.

With `value = "raw"`, values without negative numbers are coloured on a
square-root scale, so that rare features can be told from absent ones.
Values on both sides of zero, such as standardised or clr values, are
blue below zero, light grey at zero and red above it, equally strong at
the same distance from zero. The strongest colour is that of the value
furthest from zero in all panels, so a single extreme value makes the
others pale. Add
[`ggplot2::scale_fill_viridis_c()`](https://ggplot2.tidyverse.org/reference/scale_viridis.html)
for a linear scale without a middle, for example for logarithms, whose
zero has no special meaning.

With `value = "occupancy"`, a sample with more reads shows more of the
rare features. Compare presence between samples of similar sequencing
depth, for example after
[`mia::rarefyAssay()`](https://microbiome.github.io/mia/reference/rarefyAssay.html).

With `order.by = "peak"`, a feature that reaches its largest value at
several times counts at the first of them. Features that peak at the
same time are sorted by their mean plotted value, larger ones higher.
Features whose values in the first panel are all equal or missing have
no peak and come last.

With one panel per subject, also for a `data.frame`, the first panel is
the first subject in alphabetical order, even if `group` is a factor. To
choose the panel that sets the order, use `level = "group"` with a
factor `group.by`: its first level is the first panel, and the values
are the means of the groups.

Sorting by peak gives a diagonal even from noise, because every feature
is largest at some time. The panel that sets the order is therefore no
evidence that features follow each other; only the other panels can show
whether the order holds. To compare the timing of rare and common
features, plot an assay in which each feature is standardised, as in the
last example. All features then have a mean of zero, so give `features`,
such as the most abundant ones: `top` cannot choose them, and features
that peak at the same time are in no meaningful order.

Say how the values were standardised. Within each subject, zero is the
mean of the feature in that subject: the panels show when a feature is
high for that subject, but not in which subject it is more abundant.
Over all samples together, zero is the mean of all subjects, and a
subject with a high level can be above zero at all times.

A categorical effect draws maps such as the strain of each species in
the samples of mother-infant pairs (Ferretti et al. 2018, Fig. 4A,
[doi:10.1016/j.chom.2018.06.005](https://doi.org/10.1016/j.chom.2018.06.005)
).

## Examples

``` r
# 16 species in three bioreactors
data("minimalgut", package = "miaTime")
tse <- mia::transformAssay(minimalgut, method = "relabundance")
plotTiles(tse, time.col = "Time.hr", group = "StudyIdentifier",
    assay.type = "relabundance") +
    ggplot2::labs(x = "Time (h)", fill = "Relative abundance")


# Change from the start, clustered, averaged over the bioreactors
plotTiles(tse, time.col = "Time.hr", group = "StudyIdentifier",
    assay.type = "relabundance", value = "change",
    order.by = "cluster", level = "group") +
    ggplot2::labs(x = "Time (h)", fill = "Change in relative abundance")


# Clr difference between men and women at each visit, with Wilcoxon
# q-values below 0.05 marked
data("hitchip1006", package = "miaTime")
tse <- hitchip1006[, !is.na(hitchip1006$sex)]
tse$visit <- ave(tse$time, tse$subject, FUN = rank)
tse <- mia::transformAssay(tse, method = "clr", pseudocount = 1)
mat <- SummarizedExperiment::assay(tse, "clr")
res <- do.call(rbind, lapply(1:3, function(v) {
    m <- mat[, tse$visit == v]
    male <- tse$sex[tse$visit == v] == "male"
    data.frame(feature = rownames(m), visit = v,
        difference = rowMeans(m[, male]) - rowMeans(m[, !male]),
        p = apply(m, 1, function(f) wilcox.test(f[male],
            f[!male])$p.value))
}))
res$q <- p.adjust(res$p, method = "fdr")
plotTiles(res, time.col = "visit", effect = "difference", p.col = "q",
    top = 15) +
    ggplot2::labs(x = "Visit", fill = "Men - women (clr)")


# Rate of change of each species in each bioreactor, from miaTime
tse <- mia::transformAssay(minimalgut, method = "relabundance")
change <- miaTime::getShortTermChange(tse, assay.type = "relabundance",
    time.col = "Time.hr", group = "StudyIdentifier")
plotTiles(as.data.frame(change), time.col = "Time.hr",
    effect = "rate_of_change", feature.col = "FeatureID",
    group = "StudyIdentifier", top = 8) +
    ggplot2::labs(x = "Time (h)", fill = "Rate of change")


# Origin of the strain of each species in two infants (illustrative
# values, not data)
strains <- data.frame(infant = rep(c("A", "B"), each = 12),
    species = rep(rep(c("B. longum", "B. bifidum", "E. coli"),
        each = 4), 2),
    day = factor(rep(c(1, 3, 7, 30), 6)),
    origin = c("mother", "mother", "mother", "mother",
        NA, "mother", "mother", "other",
        "other", "other", "other", NA,
        "other", "mother", "mother", "mother",
        NA, NA, "other", "other",
        "mother", "mother", "other", "other"))
plotTiles(strains, time.col = "day", effect = "origin",
    feature.col = "species", group = "infant") +
    ggplot2::labs(x = "Day", fill = "Origin of the strain")


# The ten most abundant species in the order of their peaks in the first
# bioreactor, every second day after the first day. Do the other two
# bioreactors keep the order? Each species is standardised within each
# bioreactor: 0 is its mean there, and 1 is one standard deviation above.
tse <- mia::transformAssay(minimalgut, method = "relabundance")
tse$day <- tse$Time.hr / 24
tse <- tse[, tse$day %in% seq(1, 19, by = 2)]
mat <- SummarizedExperiment::assay(tse, "relabundance")
SummarizedExperiment::assay(tse, "z") <- t(apply(mat, 1, function(v)
    ave(v, tse$StudyIdentifier, FUN = scale)))
plotTiles(tse, time.col = "day", group = "StudyIdentifier",
    assay.type = "z", order.by = "peak",
    features = mia::getTop(tse, top = 10, assay.type = "relabundance")) +
    ggplot2::labs(x = "Time (days)",
        fill = "Abundance, standardised within each bioreactor")
```
