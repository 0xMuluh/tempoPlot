# Plot the share of samples in each state, by subject or over time

`plotStates()` draws, for each subject, the share of its samples in each
state, such as a community state type, as a subject by state heatmap or
as stacked bars. With `time.col`, it draws the share of the subjects in
each state at each time.

## Usage

``` r
plotStates(x, ...)

# S4 method for class 'SummarizedExperiment'
plotStates(
  x,
  state.col,
  group,
  facet.by = NULL,
  layout = c("heatmap", "bar"),
  order.by = c("dominant", "cluster"),
  time.col = NULL,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotStates(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_tile`](https://ggplot2.tidyverse.org/reference/geom_tile.html)
  or
  [`geom_col`](https://ggplot2.tidyverse.org/reference/geom_bar.html).

- state.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains the state of each sample, such as a community type or the
  dominant taxon.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- facet.by:

  `Character scalar`. Specifies the column from `colData(x)`, constant
  within subjects, that splits the subjects into panels. (Default:
  `NULL`)

- layout:

  `Character scalar`. Draws a subject by state heatmap (`"heatmap"`) or
  one stacked bar per subject (`"bar"`). (Default: `"heatmap"`)

- order.by:

  `Character scalar`. Orders subjects by their most common state, then
  by its share (`"dominant"`), or by hierarchical clustering of their
  shares (`"cluster"`). (Default: `"dominant"`)

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains times: numeric, `Date`, `POSIXct` or, best, a factor of
  visits. If given, draws one stacked bar of state shares per time, in
  time order, instead of one row per subject; `layout` and `order.by`
  are then not used, with a warning. Each subject has at most one sample
  per time. (Default: `NULL`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Shares are of the samples with a state: samples without one are left
out, and states that a subject was never in are blank in the heatmap.
The state `"Other"` comes last. Each sample counts once, whatever the
time to the next sample, so subjects should be sampled at regular times.
The heatmap follows the community state type frequencies of Gajer et al.
(2012), clustered into community classes, and the bars those of DiGiulio
et al. (2015), split by pregnancy outcome.

With `time.col`, a bar shows the subjects with a state at that time: its
share is their number in the state divided by the number written above
it, at the time. Numbers that would overlap are left out. With
`facet.by`, each panel has its own bars and numbers. Subjects with a
single sample count at the time of that sample.

With a factor of visits, a visit without any state stays blank. Bars at
numeric times or dates reach halfway to the neighbouring times of their
panel that have a state, so they leave no blanks. The states were seen
only at the times themselves, not over the width of a bar. With uneven
times, the middle of a bar is not always its time, so ticks above the
bars mark the times. The first bar starts before its time, and the last
one ends after it, by half of the shortest step between two times of the
panel. The only bar of a panel is as wide as a typical bar of the
others. With `width` in `...`, all bars have this width and are centred
on their times.

The bars do not show who changed state. When subjects drop out or miss
visits, the bars describe different subjects, and a share can change
although nobody changed state.
[`plotAlluvial`](https://0xmuluh.github.io/tempoPlot/reference/plotAlluvial.md)
follows the subjects from visit to visit.

## References

Gajer P, et al. (2012). Temporal dynamics of the human vaginal
microbiota. *Science Translational Medicine* 4(132):132ra52.
doi:10.1126/scitranslmed.3003605

DiGiulio DB, et al. (2015). Temporal and spatial variation of the human
microbiota during pregnancy. *PNAS* 112(35):11060-11065.
doi:10.1073/pnas.1502875112

## Examples

``` r
# Share of daily samples of each subject in each enterotype. Samples
# without a cell count have the enterotype "NA".
data("temporalMicrobiome20", package = "miaTime")
tse <- temporalMicrobiome20
tse$enterotype[tse$enterotype == "NA"] <- NA
plotStates(tse, state.col = "enterotype", group = "person_id") +
    ggplot2::labs(x = "Enterotype", y = "Subject",
        fill = "Share of samples")


# Dominant genus of the subjects with at least five samples, by sex
data("hitchip1006", package = "miaTime")
tse <- mia::addDominant(hitchip1006, name = "dominant", n = 4)
tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 5))]
plotStates(tse, state.col = "dominant", group = "subject",
    facet.by = "sex", layout = "bar", order.by = "cluster") +
    ggplot2::labs(x = "Share of samples", y = "Subject",
        fill = "Dominant genus")


# Share of the subjects in each enterotype on one day of each week
tse <- temporalMicrobiome20
tse$enterotype[tse$enterotype == "NA"] <- NA
weekly <- tse[, tse$day %in% seq(1, 36, by = 7)]
weekly$visit <- factor(weekly$day)
plotStates(weekly, state.col = "enterotype", group = "person_id",
    time.col = "visit") +
    ggplot2::labs(x = "Day", y = "Share of subjects",
        fill = "Enterotype")


# Uneven days as numbers: each bar reaches halfway to the next days, and
# ticks mark the sampled days
uneven <- tse[, tse$day %in% c(1, 3, 7, 14, 28)]
plotStates(uneven, state.col = "enterotype", group = "person_id",
    time.col = "day") +
    ggplot2::scale_x_continuous(breaks = c(1, 3, 7, 14, 28)) +
    ggplot2::labs(x = "Day", y = "Share of subjects",
        fill = "Enterotype")


# Dominant genus at the first three samples of each subject, by sex. Most
# subjects have only one sample, so the first bars describe many more
# subjects than the others.
tse <- mia::addDominant(hitchip1006, name = "dominant", n = 4)
tse$visit <- ave(tse$time, tse$subject, FUN = rank)
tse <- tse[, tse$visit <= 3 & !is.na(tse$sex)]
tse$visit <- factor(tse$visit)
plotStates(tse, state.col = "dominant", group = "subject",
    facet.by = "sex", time.col = "visit") +
    ggplot2::labs(x = "Sample", y = "Share of subjects",
        fill = "Dominant genus")
```
