# Plot trajectories of subjects in two dimensions

`plotPath()` joins each subject's samples in time order in a
two-dimensional space: two components of an ordination, or two variables
such as features or colData columns.

## Usage

``` r
plotPath(x, ...)

# S4 method for class 'SummarizedExperiment'
plotPath(
  x,
  time.col,
  group = NULL,
  dimred = NULL,
  ncomponents = 2,
  x.var = NULL,
  y.var = NULL,
  assay.type = "counts",
  origin = c("none", "baseline"),
  arrows = TRUE,
  colour.by = NULL,
  group.by = NULL,
  centroids = FALSE,
  field = NULL,
  lag = NULL,
  animate = FALSE,
  max.gap = NULL,
  reference = NULL,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotPath(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_path`](https://ggplot2.tidyverse.org/reference/geom_path.html).

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits. Time differences, as in `max.gap`, are in days for `Date` and
  hours for `POSIXct` times.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects. If `NULL`, all samples form one path. (Default:
  `NULL`)

- dimred:

  `Character scalar`. Specifies the `reducedDim(x)` to plot. (Default:
  `NULL`)

- ncomponents:

  `Numeric scalar` or `vector`. The two components of `dimred` to plot:
  `2` for the first two, or two components by index or name. (Default:
  `2`)

- x.var, y.var:

  `Character scalar`. Variables to plot instead of `dimred`: a column of
  `colData(x)` or a feature of `assay.type`. (Default: `NULL`)

- assay.type:

  `Character scalar`. Specifies the assay that holds features named in
  `x.var` or `y.var`. (Default: `"counts"`)

- origin:

  `Character scalar`. Whether paths start where the first sample lies
  (`"none"`) or at zero, by subtracting each subject's first sample
  (`"baseline"`). (Default: `"none"`)

- arrows:

  `Logical scalar`. Whether paths end in an arrow pointing forward in
  time. (Default: `TRUE`)

- colour.by:

  `Character scalar`. Specifies the column from `colData(x)` that
  colours the paths. If `NULL`, paths with `centroids` have the colours
  of `group.by`. (Default: `NULL`)

- group.by:

  `Character scalar`. Specifies the column from `colData(x)` that groups
  subjects for `centroids`, which it requires. The mean paths have the
  colours of the groups, or are black with a line type per group when
  `colour.by` is another column. Samples without a group are left out of
  all paths, with a message. (Default: `NULL`)

- centroids:

  `Logical scalar`. Draws the mean path of each `group.by` group, or of
  all subjects: the mean position at each time. Best with times shared
  by the subjects, such as visits. (Default: `FALSE`)

- field:

  `Integer scalar`. Draws the mean movement to the next sample from each
  cell of a `field` by `field` grid as an arrow, which starts at the
  mean position of the samples that move. If `NULL`, draws no field.
  (Default: `NULL`)

- lag:

  `Integer scalar`. Instead of paths, draws the value of `x.var`, or the
  first component of `dimred`, against its value `lag` samples later in
  the same path, with the identity line. (Default: `NULL`)

- animate:

  `Logical scalar`. Reveals the paths over time with
  [`gganimate::transition_reveal()`](https://gganimate.com/reference/transition_reveal.html);
  requires gganimate. (Default: `FALSE`)

- max.gap:

  `Numeric scalar`. Breaks a path where consecutive samples of a subject
  are further apart than this, in `time.col` units. For visits, `NULL`
  breaks paths at visits without a sample; otherwise `NULL` never breaks
  paths. The movement field and lag plots pair samples within paths
  only. (Default: `NULL`)

- reference:

  `Character scalar`. Specifies a column of `TRUE` and `FALSE` in
  `colData(x)` that marks reference samples, such as healthy donors, the
  rest of a cohort or the samples before a treatment. They belong to no
  path and are drawn behind the paths, as grey points and the region
  that holds 90% of them. The column must not have missing values.
  Cannot be combined with `lag` or `origin = "baseline"`. (Default:
  `NULL`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Give either `dimred` or both `x.var` and `y.var`; with `lag`, `x.var`
alone is enough. Points near the identity line of a lag plot change
little over `lag` samples. Ordinations and lag plots have equal axis
scales.

The axis titles of an ordination give the percentage of variance of each
component when `reducedDim(x, dimred)` has an attribute `percentVar`, as
from
[`scater::runPCA()`](https://rdrr.io/pkg/BiocSingular/man/runPCA.html),
or `eig`, as from
[`mia::addMDS()`](https://microbiome.github.io/mia/reference/addMDS.html):
the eigenvalue as a share of the sum of the positive eigenvalues. The
attributes are lost when samples are selected after the ordination.

The arrows of a `field` tend to point to the middle of the samples even
when subjects only vary at random around a stable state: an extreme
sample is usually followed by a less extreme one (regression to the
mean). Arrows to the middle alone are therefore no sign of attraction,
and an arrow from few samples may show the path of one subject.

The region of the `reference` samples is where a Gaussian kernel
estimate of their density is highest, cut at the level that leaves at
least 90% of them inside. The kernel is narrower where the samples are
dense. The region can have several parts. With `x.var` and `y.var` it
ends at the smallest and largest values of the reference samples, so
that it covers no impossible values such as negative abundances; samples
at these values lie on its edge. The legend gives the number of samples
and of their subjects; each sample counts once, so subjects with more
samples weigh more. With fewer than 20 reference samples only the points
are drawn, with a message.

The time of a reference sample is used only to break the path of its
subject there; at the time of another sample of the subject, the path
breaks before that sample. Without `group`, it is not known whose the
reference samples are, and they break no path.

The region describes the reference samples and is no test. One reference
sample in ten lies outside it, so a path that leaves it is not unusual
by that alone. It is drawn in two axes only: a sample inside it can be
far from all reference samples on the other axes. Nor does `plotPath()`
compute the ordination again: the positions depend on which samples made
it, so compute it from the reference samples and the followed samples
together, and expect other positions with other samples. Density
contours of samples before treatment, with paths over them, are in
Anthony et al. (2022, doi:10.1016/j.celrep.2022.110649, Fig 5A).

## References

Anthony WE, et al. (2022). Acute and persistent effects of commonly used
antibiotics on the gut microbiome and resistome in healthy adults. *Cell
Reports* 39(2):110649.

## Examples

``` r
data("hitchip1006", package = "miaTime")
cohort <- mia::transformAssay(hitchip1006, method = "relabundance")
# Some profiles are stored twice; keep the first copy
counts <- SummarizedExperiment::assay(cohort, "counts")
cohort <- cohort[, !duplicated(t(counts))]
samples <- table(cohort$subject)

# Paths of the subjects sampled five times in a PCoA of Bray-Curtis
# dissimilarities
tse <- cohort[, cohort$subject %in% names(which(samples == 5))]
tse <- mia::addMDS(tse, assay.type = "relabundance", method = "bray",
    name = "PCoA")
plotPath(tse, time.col = "time", group = "subject", dimred = "PCoA",
    colour.by = "subject")


# The same paths, all starting at zero, to compare their directions
plotPath(tse, time.col = "time", group = "subject", dimred = "PCoA",
    origin = "baseline", colour.by = "subject")


# Two genera against each other
plotPath(tse, time.col = "time", group = "subject",
    x.var = "Bacteroides vulgatus et rel.",
    y.var = "Prevotella melaninogenica et rel.",
    assay.type = "relabundance", colour.by = "subject")


# Mean path per visit and sex; only one of the five subjects is male, so
# that mean path is his own
tse$visit <- factor(ave(tse$time, tse$subject, FUN = rank))
plotPath(tse, time.col = "visit", group = "subject", dimred = "PCoA",
    group.by = "sex", centroids = TRUE)


# Diversity against diversity at the next sample
plotPath(tse, time.col = "time", group = "subject", x.var = "diversity",
    lag = 1)


# Mean movement over a 6 x 6 grid of the PCoA, from all subjects sampled
# at least twice, with fainter paths behind the arrows
tse <- cohort[, cohort$subject %in% names(which(samples > 1))]
tse <- mia::addMDS(tse, assay.type = "relabundance", method = "bray",
    name = "PCoA")
plotPath(tse, time.col = "time", group = "subject", dimred = "PCoA",
    field = 6, arrows = FALSE, alpha = 0.1)


# The subjects sampled five times, among all other subjects of the cohort
cohort$others <- !cohort$subject %in% names(which(samples == 5))
tse <- mia::addMDS(cohort, assay.type = "relabundance", method = "bray",
    name = "PCoA")
plotPath(tse, time.col = "time", group = "subject", dimred = "PCoA",
    colour.by = "subject", reference = "others") +
    ggplot2::labs(colour = "Subject", fill = "Other subjects")
```
