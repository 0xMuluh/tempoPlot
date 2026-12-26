# Plot clusters of feature trajectories

`plotProfiles()` draws one panel per cluster of features. Each feature
is a faint line of its mean value over the samples at each time, and the
mean of these lines in the cluster is a bold line. With `highlight`, the
features named are coloured over all others in grey, in one panel per
cluster or per subject.

## Usage

``` r
plotProfiles(x, ...)

# S4 method for class 'SummarizedExperiment'
plotProfiles(
  x,
  time.col,
  group = NULL,
  assay.type = "counts",
  clust.col = "cluster",
  features = NULL,
  top = NULL,
  scale = TRUE,
  max.gap = NULL,
  events = NULL,
  highlight = NULL,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotProfiles(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_line`](https://ggplot2.tidyverse.org/reference/geom_path.html)
  for the feature lines; with `highlight`, for the grey lines of the
  other features.

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits. Time differences, as in `max.gap`, are in days for `Date` and
  hours for `POSIXct` times.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects; it is checked for duplicated subject-time pairs,
  and gives the panels when `clust.col` is `NULL`. (Default: `NULL`)

- assay.type:

  `Character scalar`. Specifies the assay to plot. (Default: `"counts"`)

- clust.col:

  `Character scalar`. Specifies the column from `rowData(x)` with the
  cluster of each feature, as written by
  [`mia::addCluster()`](https://microbiome.github.io/mia/reference/addCluster.html).
  Features without a cluster (`NA`) are left out. With `highlight`,
  `NULL` draws one panel per subject instead, with the values of its
  samples. (Default: `"cluster"`)

- features:

  `Character vector`. Features to plot. If `NULL`, plots the `top`
  features with the largest mean. (Default: `NULL`)

- top:

  `Integer scalar`. Number of features to plot when `features` is
  `NULL`. If `NULL`, plots all features. (Default: `NULL`)

- scale:

  `Logical scalar`. Should the mean trajectory of each feature be scaled
  to mean 0 and standard deviation 1, so that features of different
  abundance are compared by their shape? (Default: `TRUE`)

- max.gap:

  `Numeric scalar`. Breaks the lines where consecutive times are further
  apart than this, in `time.col` units. For visits, `NULL` breaks lines
  at visits without a sample; otherwise `NULL` never breaks lines.
  (Default: `NULL`)

- events:

  `data.frame`. Events or intervals to mark in every panel, one per row,
  with columns `start` and optionally `end` and `label`, in the units of
  `time.col` (visit levels for visits). Rows with an `end` are drawn as
  grey bands, the others as dashed vertical lines, with their label at
  the top. (Default: `NULL`)

- highlight:

  `Character vector`. Up to 12 features to colour, in the order of the
  legend. They are always drawn, also when they are not among `features`
  or the `top` ones; all other features are thin grey lines behind them.
  (Default: `NULL`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

The value of a feature at a time is its mean over all samples at that
time, over subjects and groups alike; with irregular sampling, where
most times have a single sample, give the times as a factor of visits.
The clusters come from upstream, such as a clustering of the features by
[`mia::addCluster()`](https://microbiome.github.io/mia/reference/addCluster.html)
on a scaled assay; they are drawn in the order of the levels of
`clust.col`, or sorted. The panel titles give each cluster and its
number of plotted features. Labelled `events` set the y scale, for room
above the lines; a y scale added to the plot replaces it, so give that
scale an `expand`.

With `highlight` and `clust.col = NULL`, a line is the series of one
feature in one subject, and nothing is averaged. `scale = FALSE` shows
the values of the assay, such as relative abundances, and with them
which features took over; `scale = TRUE` scales each line in its own
panel, which shows shapes only. With clusters, the mean of each cluster
is a black line. A value without a neighbour to join is a point. The
legend gives the number of grey features drawn; lines at the same
height, such as those at zero, cover each other. The colours only point
out the features named: features chosen because they changed in the same
data are no evidence that they changed more than others.

Coloured series over grey ones are used for mutations in evolving
bacterial populations: those of one clade per panel, all in the same
population, in Good et al. (2017, doi:10.1038/nature24287, Fig 3a), and
those that rose above a frequency of 95%, with one panel per mouse, in
Frazão et al. (2022, doi:10.1038/s41467-022-33412-8, Figs 2 and 3).

The panels of clusters follow the trajectory clusters of Bodein et al.
(2019, doi:10.3389/fgene.2019.00963, Figs 6 and 7), where each line is
the scaled profile of a feature, and the clusters of taxa responding to
a diet in David et al. (2014, doi:10.1186/gb-2014-15-7-r89, Fig 3).

## References

Bodein A, et al. (2019). A generic multivariate framework for the
integration of microbiome longitudinal studies with other data types.
*Frontiers in Genetics* 10:963.

David LA, et al. (2014). Host lifestyle affects human microbiota on
daily timescales. *Genome Biology* 15(7):R89.

Frazão N, et al. (2022). Two modes of evolution shape bacterial strain
diversity in the mammalian gut for thousands of generations. *Nature
Communications* 13:5604.

Good BH, et al. (2017). The dynamics of molecular evolution over 60,000
generations. *Nature* 551:45-50.

## Examples

``` r
# 16 species in three bioreactors, clustered by the shape of their
# profiles: hierarchical clustering of the abundances scaled per
# species, cut into four clusters
data("minimalgut", package = "miaTime")
tse <- mia::transformAssay(minimalgut, method = "relabundance")
z <- t(scale(t(SummarizedExperiment::assay(tse, "relabundance"))))
SummarizedExperiment::rowData(tse)$cluster <- factor(
    cutree(hclust(dist(z), method = "ward.D2"), k = 4))
plotProfiles(tse, time.col = "Time_hr_num", group = "StudyIdentifier",
    assay.type = "relabundance") +
    ggplot2::labs(x = "Time (h)", y = "Scaled mean relative abundance")


# Unscaled relative abundances, with the batch phase and the addition
# of Blautia hydrogenotrophica at 152 h marked
events <- data.frame(start = c(0, 152), end = c(24, NA),
    label = c("batch", "Blautia added"))
plotProfiles(tse, time.col = "Time_hr_num", group = "StudyIdentifier",
    assay.type = "relabundance", scale = FALSE, events = events) +
    ggplot2::labs(x = "Time (h)", y = "Mean relative abundance")


# Four species among all 16, in each bioreactor
rownames(tse) <- gsub("_", " ", rownames(tse))
plotProfiles(tse, time.col = "Time_hr_num", group = "StudyIdentifier",
    assay.type = "relabundance", clust.col = NULL, scale = FALSE,
    highlight = c("Bacteroides xylanisolvens", "Eubacterium siraeum",
        "Akkermansia muciniphila", "Blautia hydrogenotrophica")) +
    ggplot2::labs(x = "Time (h)", y = "Relative abundance",
        colour = "Species")


# Two of them in the clusters of the first figure
plotProfiles(tse, time.col = "Time_hr_num", group = "StudyIdentifier",
    assay.type = "relabundance",
    highlight = c("Bacteroides xylanisolvens",
        "Blautia hydrogenotrophica")) +
    ggplot2::labs(x = "Time (h)", y = "Scaled mean relative abundance",
        colour = "Species")
```
