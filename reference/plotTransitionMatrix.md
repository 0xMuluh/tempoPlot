# Plot transitions between states

`plotTransitionMatrix()` counts the transitions between the states of
consecutive samples of each subject and draws them as a state by state
matrix or as a graph of states joined by arrows.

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
  layout = c("matrix", "graph"),
  facet.by = NULL,
  max.gap = NULL,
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
  for the arrows of `layout = "graph"`.

- state.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains the state of each sample, such as a community type or the
  dominant taxon.

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits. Time differences, as in `max.gap`, are in days for `Date` and
  hours for `POSIXct` times.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- as.relative:

  `Logical scalar`. Shows the share of transitions from each state
  (`TRUE`) or the counts (`FALSE`). (Default: `TRUE`)

- layout:

  `Character scalar`. Draws a state by state matrix (`"matrix"`) or the
  states on a circle joined by arrows (`"graph"`). (Default: `"matrix"`)

- facet.by:

  `Character scalar`. Specifies the column from `colData(x)` that splits
  the transitions into panels. Each transition takes the value of its
  later sample; a transition to a sample without a value is left out.
  (Default: `NULL`)

- max.gap:

  `Numeric scalar`. Skips the transitions between consecutive samples of
  a subject that are further apart than this, in `time.col` units. For
  visits, `NULL` skips transitions across visits without a sample;
  otherwise `NULL` counts all of them. (Default: `NULL`)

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
```
