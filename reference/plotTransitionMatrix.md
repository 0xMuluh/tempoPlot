# Plot transitions between states, pooled or visit by visit

`plotTransitionMatrix()` counts the transitions between the states of
consecutive samples of each subject and draws them as a state by state
matrix, as a graph of states joined by arrows, or as the states at each
visit joined by lines to those at the next visit.

## Usage

``` r
plotTransitionMatrix(x, ...)

# S4 method for class 'SummarizedExperiment'
plotTransitionMatrix(
  x,
  state.col,
  time.col,
  group,
  as.relative = TRUE,
  layout = c("matrix", "graph", "visits"),
  facet.by = NULL,
  max.gap = NULL,
  min.flow = 1,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotTransitionMatrix(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_tile`](https://ggplot2.tidyverse.org/reference/geom_tile.html),
  or to
  [`geom_curve`](https://ggplot2.tidyverse.org/reference/geom_segment.html)
  for the arrows of `layout = "graph"`, or to
  [`geom_segment`](https://ggplot2.tidyverse.org/reference/geom_segment.html)
  for the lines of `layout = "visits"`.

- state.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains the state of each sample, such as a community type or the
  dominant taxon.

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits. Time differences, as in `max.gap`, are in days for `Date` and
  hours for `POSIXct` times. `layout = "visits"` needs a factor of
  visits, with one sample per subject and visit.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- as.relative:

  `Logical scalar`. Shows the share of transitions from each state
  (`TRUE`) or the counts (`FALSE`). With `layout = "visits"`, the width
  of a line is always the count, and `TRUE` adds the share as its grey.
  (Default: `TRUE`)

- layout:

  `Character scalar`. Draws a state by state matrix (`"matrix"`), the
  states on a circle joined by arrows (`"graph"`), or the states at each
  visit joined by lines (`"visits"`). (Default: `"matrix"`)

- facet.by:

  `Character scalar`. Specifies the column from `colData(x)` that splits
  the transitions into panels. Each transition takes the value of its
  later sample; a transition to a sample without a value is left out.
  With `layout = "visits"`, it must be the same for all samples of a
  subject, and samples without a value are left out. (Default: `NULL`)

- max.gap:

  `Numeric scalar`. Skips the transitions between consecutive samples of
  a subject that are further apart than this, in `time.col` units. For
  visits, `NULL` skips transitions across visits without a sample;
  otherwise `NULL` counts all of them. `layout = "visits"` joins
  neighbouring visits only and takes no value above 1. (Default: `NULL`)

- min.flow:

  `Integer scalar`. Hides the lines of `layout = "visits"` followed by
  fewer subjects than this. Circles and shares still count all subjects.
  (Default: `1`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Rows are the state before a transition and columns the state after it;
the diagonal holds the samples that stayed in their state. Samples with
a missing state break the chain: no transition is counted to or from
them. With `as.relative = TRUE`, the names of the rows give the number
of transitions from each state (n), in the order of the panels with
`facet.by`.

In the graph, as in the state diagrams of Gajer et al. (2012,
doi:10.1126/scitranslmed.3003605, Fig. 5), the width of an arrow is the
share (or count) of transitions from one state to another. An arrow
starts and ends at the edge of the states it joins, and the two arrows
between a pair of states bend to opposite sides. The size of a state is
the number of transitions from it, and its fill the share that stayed in
it.

With `layout = "visits"`, as in Stewart et al. (2018,
doi:10.1038/s41586-018-0617-x, Fig. 1c), a circle is a state at a visit
and its area the number of subjects in it. The row n gives the subjects
with a state at each visit. When subjects leave the study, circles
shrink although no state fades, so compare them with n. The width of a
line is the number of subjects who go from one state to another, or
stay, between two visits. Lines too thin to be seen are drawn a little
wider, so lines of very few subjects can look alike. The grey of a line
is the share of these subjects in all transitions from the same state at
the same visit, in the same panel. Subjects without a state at the next
visit are not in this denominator. Some papers divide by all transitions
between the two visits instead. The caption gives the number of lines
and transitions hidden by `min.flow`. Circles and lines are smaller with
more states, visits or panels.

Lines that meet at a circle are not the path of any one subject; for
paths, use
[`plotAlluvial`](https://0xmuluh.github.io/tempoPlot/reference/plotAlluvial.md).
The order of the states, which is that of the factor levels with
`"Other"` last, decides which lines cross. Visits are evenly spaced,
whatever the time between them. States depend on sequencing depth and on
the method that assigned them, so some transitions may be errors of
assignment.

## Examples

``` r
# Dominant genus of each sample: the four most common and "Other"
data("hitchip1006", package = "miaTime")
tse <- mia::addDominant(hitchip1006, name = "dominant", n = 4)
plotTransitionMatrix(tse, state.col = "dominant", time.col = "time",
    group = "subject") +
    ggplot2::labs(x = "dominant genus after", y = "dominant genus before")
#> Warning: 'group' has 929 subjects with a single sample.


# Counts by sex
plotTransitionMatrix(tse, state.col = "dominant", time.col = "time",
    group = "subject", as.relative = FALSE, facet.by = "sex") +
    ggplot2::labs(x = "dominant genus after", y = "dominant genus before")
#> Warning: 'group' has 929 subjects with a single sample.
#> Removed 37 samples with a missing 'sex'.


# The same transitions as a graph
plotTransitionMatrix(tse, state.col = "dominant", time.col = "time",
    group = "subject", layout = "graph") +
    ggplot2::labs(title = "Dominant genus")
#> Warning: 'group' has 929 subjects with a single sample.


# Visit by visit, in the order in which each subject was sampled
data("Kumaraswamy2024", package = "miaTime")
tse <- mia::addDominant(Kumaraswamy2024, assay.type = "signal",
    name = "dominant", n = 4)
tse$visit <- factor(tse$timepoint)
plotTransitionMatrix(tse, state.col = "dominant", time.col = "visit",
    group = "subject", layout = "visits") +
    ggplot2::labs(x = "sampling round", y = "dominant genus")
#> Warning: 'group' has 6 subjects with a single sample.


# Lines followed by one subject are hidden
plotTransitionMatrix(tse, state.col = "dominant", time.col = "visit",
    group = "subject", layout = "visits", min.flow = 2) +
    ggplot2::labs(x = "sampling round", y = "dominant genus")
#> Warning: 'group' has 6 subjects with a single sample.
#> Hid 7 of 30 lines, followed by fewer than 2 subjects (7 of 134 transitions).


# Community types by diet group
plotTransitionMatrix(tse, state.col = "cluster", time.col = "visit",
    group = "subject", layout = "visits", facet.by = "group") +
    ggplot2::labs(x = "sampling round", y = "community type")
#> Warning: 'group' has 6 subjects with a single sample.
```
