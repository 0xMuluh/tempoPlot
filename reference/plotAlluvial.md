# Plot flows of subjects or features between states over time

`plotAlluvial()` draws the state of each subject at each time point as
stacked strata and the subjects moving between states as flows. From a
table of features, it draws the features moving between classes, such as
increased, decreased and unchanged.

## Usage

``` r
plotAlluvial(x, ...)

# S4 method for class 'SummarizedExperiment'
plotAlluvial(
  x,
  state.col,
  time.col,
  group,
  min.flow = 1,
  missing = c("show", "drop"),
  ...
)

# S4 method for class 'data.frame'
plotAlluvial(
  x,
  state.col,
  time.col,
  feature.col = "feature",
  min.flow = 1,
  missing = c("show", "drop"),
  ...
)

# S4 method for class 'DataFrame'
plotAlluvial(x, ...)

# S4 method for class 'MultiAssayExperiment'
plotAlluvial(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object, or a `data.frame` or `DataFrame` with one row per feature and
  time point.

- ...:

  additional arguments passed to
  [`ggalluvial::geom_flow`](http://corybrunson.github.io/ggalluvial/reference/geom_flow.md).

- state.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains the state of each sample, such as a community type or the
  dominant taxon. For a table `x`, the column with the class of each
  feature at each time point, such as its direction of change or its
  network module.

- time.col:

  `Character scalar`. Specifies the column from `colData(x)`, or of a
  table `x`, that contains the time points shared by the subjects or
  features: numeric, `Date`, `POSIXct` or, best, a factor of visits.
  Each distinct time is one axis.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- min.flow:

  `Integer scalar`. Hides the paths through all time points followed by
  fewer subjects, or features, than this. (Default: `1`)

- missing:

  `Character scalar`. Draws time points without a sample or a state as a
  `"missing"` stratum (`"show"`) or removes the subjects, or features,
  that have them (`"drop"`). (Default: `"show"`)

- feature.col:

  `Character scalar`. For a table `x`, the column of feature names.
  (Default: `"feature"`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Requires the ggalluvial package. Subjects that follow the same states
through all time points form one flow. The state `"Other"` comes after
the named states and before `"missing"`; both are grey.

To see which moves between two visits are common, whatever the rest of
the path, use
[`plotTransitionMatrix`](https://0xmuluh.github.io/tempoPlot/reference/plotTransitionMatrix.md)
with `layout = "visits"`.

## Flows of features

With a table, the unit is the feature: the height of a stratum is the
number of features in a class at that time, and that of a flow the
number of features on the same path. Every feature counts the same,
whether it is abundant or rare. The total is the features in the table,
and each of them is drawn at every time point. A feature without a row,
or with a missing class, at a time point is `"missing"` there. A table
of significant results only therefore shows the others as missing: give
them a class of their own, such as `"unchanged"`. Rows can also be
another unit, such as genes; then change the axis title with
`labs(y = )`. Messages always say "features".

The classes are drawn as they are given, and nothing is tested. Features
near a threshold change class by chance, so moves between classes also
occur when nothing happens. "Unchanged" often means that no change was
detected, and more features change class when there are more samples or
reads. Classes against the first time point say whether a change lasts;
classes against the time before say whether it goes on. Modules found
separately at each time have arbitrary names: match them between the
times first, or members that stay together look as if they had moved.
Which features are in a class is not shown;
[`plotTiles`](https://0xmuluh.github.io/tempoPlot/reference/plotTiles.md)
names them when its `effect` is a column of classes.

Mansfeld et al. (2020, Fig. 5b) draw genes that are up-regulated,
down-regulated or not changed at each time after an infection. Rebollar
et al. (2017, Fig. 4) draw bacterial taxa of soil that move between
network modules over a season.

## References

Mansfeld BN, et al. (2020). Developmentally regulated activation of
defense allows for rapid inhibition of infection in age-related
resistance to Phytophthora capsici in cucumber fruit. *BMC Genomics*
21:628. doi:10.1186/s12864-020-07040-9

Rebollar EA, et al. (2017). Seasonal changes in a maize-based
polyculture of central Mexico reshape the co-occurrence networks of soil
bacterial communities. *Frontiers in Microbiology* 8:2478.
doi:10.3389/fmicb.2017.02478

## Examples

``` r
# Dominant genus at the first three samples of each subject
data("hitchip1006", package = "miaTime")
tse <- mia::addDominant(hitchip1006, name = "dominant", n = 4)
tse$visit <- ave(tse$time, tse$subject, FUN = rank)
tse <- tse[, tse$visit <= 3 &
    tse$subject %in% names(which(table(tse$subject) >= 2))]
tse$visit <- factor(tse$visit)
plotAlluvial(tse, state.col = "dominant", time.col = "visit",
    group = "subject") +
    ggplot2::labs(x = "Sample", y = "Subjects", fill = "Dominant genus")


# Do common genera stay common? Share of 20 women with each genus in their
# first sample of each week
data("temporalMicrobiome20", package = "miaTime")
tse <- temporalMicrobiome20
profiled <- !is.na(colSums(SummarizedExperiment::assay(tse)))
tse <- tse[, profiled & tse$day %in% 1:28]
tse$week <- (tse$day - 1) %/% 7 + 1
tse <- tse[, order(tse$day)]
tse <- tse[, !duplicated(paste(tse$person_id, tse$week))]
found <- t(SummarizedExperiment::assay(tse) > 0)
found <- found[, colSums(found) > 0]
share <- apply(found, 2, function(v) tapply(v, tse$week, mean))
df <- data.frame(feature = rep(colnames(share), each = nrow(share)),
    week = factor(rep(rownames(share), ncol(share))),
    found = cut(share, c(0, 1e-9, 0.5, 1, Inf), right = FALSE,
        labels = c("no woman", "less than half", "half or more",
            "all women")))
df$found <- factor(df$found, levels = rev(levels(df$found)))
plotAlluvial(df, state.col = "found", time.col = "week") +
    ggplot2::labs(x = "Week", y = "Genera", fill = "Found in")


# INVENTED classes, no real data: change of 150 genera against the day
# before an antibiotic. Twelve have no result on the last day
set.seed(1)
classes <- c("increased", "unchanged", "decreased")
day3 <- sample(classes, 150, TRUE, c(0.2, 0.3, 0.5))
back <- function(class, chance) {
    ifelse(runif(150) < chance, "unchanged", class)
}
day14 <- back(day3, 0.4)
day60 <- back(day14, 0.5)
day60[1:12] <- NA
df <- data.frame(feature = paste("genus", 1:150),
    day = rep(c(3, 14, 60), each = 150),
    change = factor(c(day3, day14, day60), levels = classes))
plotAlluvial(df, state.col = "change", time.col = "day") +
    ggplot2::labs(x = "Days after the antibiotic", y = "Genera",
        fill = "Change from baseline", title = "Invented data")
```
