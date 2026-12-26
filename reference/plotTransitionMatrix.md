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
  expected = FALSE,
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

- expected:

  `Logical scalar`. Colours the cells of `layout = "matrix"` by the
  number of observed transitions divided by the number expected from the
  row and column totals, instead of the share or count. The ratio is the
  same for shares and counts, so `as.relative` has no effect. (Default:
  `FALSE`)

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
them. In the matrix of shares, the names of the rows give the number of
transitions from each state (n), in the order of the panels with
`facet.by`.

With `expected = TRUE`, the colour of a cell is the number of observed
transitions divided by the expected number, on a log scale centred on 1.
Expected is the number if the state after did not depend on the state
before: the total of the row times the total of the column, divided by
all transitions in the panel. Each cell gives the observed number and,
in brackets, the expected one. If none was observed although some were
expected, the ratio is 0, which has no place on a log scale; the cell is
white with a blue edge. White is not the middle of the scale here: these
ratios are the lowest of all, below the darkest blue. Where less than
one transition was expected, a single one makes the ratio large and a 0
means little, so these cells are pale, their numbers are grey, and the
colour scale does not stretch to their ratios. If the row or the column
has no transitions at all, there is no ratio, and the cell is dark grey
without a number. With `facet.by`, the title of a panel gives its number
of transitions (n). Hou et al. (2022, doi:10.1128/spectrum.00129-22,
Fig. 4A) also give observed and expected frequencies of staying in a
state, but expect the square of the share of the state before.

The numbers in the cells do not shrink. In a plot 89 mm wide with text
of 7 points, there is room for about ten columns, counted over the
panels side by side, and for about eight if an expected number is below
0.1. With more states or panels the numbers overlap; make the plot
larger.

This ratio describes the table; it is not a test. The totals know
nothing of the subjects, and the transitions of one subject are not
independent. A subject who stays in one state adds to the diagonal with
every sample. The diagonal is therefore above 1 as soon as subjects
differ from each other for good, although nothing else is going on, and
a few subjects with many samples can make up most of it. Read each ratio
with its numbers: one transition where 0.1 was expected is a ratio of
10. A ratio cannot be larger than all transitions divided by the total
of its row, or of its column. For a state that holds half of them the
limit is 2, so do not compare the ratios of common and rare states.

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


# Observed transitions against those expected from the totals
tse <- mia::addDominant(hitchip1006, name = "dominant", n = 4)
plotTransitionMatrix(tse, state.col = "dominant", time.col = "time",
    group = "subject", expected = TRUE) +
    ggplot2::labs(x = "dominant genus after", y = "dominant genus before")
#> Warning: 'group' has 929 subjects with a single sample.


# The same by sex, with expected numbers from the totals of each panel
plotTransitionMatrix(tse, state.col = "dominant", time.col = "time",
    group = "subject", expected = TRUE, facet.by = "sex") +
    ggplot2::labs(x = "dominant genus after", y = "dominant genus before")
#> Warning: 'group' has 929 subjects with a single sample.
#> Removed 37 samples with a missing 'sex'.
```
