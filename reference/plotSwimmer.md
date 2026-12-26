# Plot sampling timelines of subjects

`plotSwimmer()` draws one row per subject with time on the x axis and
one point per sample. A lane joins the samples of each subject. With
`layout = "tile"`, the row of each subject is filled instead with one
tile per sample, coloured by its state or value.

## Usage

``` r
plotSwimmer(x, ...)

# S4 method for class 'SummarizedExperiment'
plotSwimmer(
  x,
  time.col,
  group,
  colour.by = NULL,
  order.by = c("first", "n"),
  max.gap = NULL,
  missing = c("break", "show", "drop"),
  events = NULL,
  layout = c("lane", "tile"),
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotSwimmer(x, time.col, group, order.by = c("first", "n"), ...)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  or
  [`MultiAssayExperiment`](https://github.com/waldronlab/MultiAssayExperiment/reference/MultiAssayExperiment.html)
  object. For a `MultiAssayExperiment`, `time.col` and `group` are
  columns of its `colData`, and each subject row has one band per
  experiment that marks the samples it contains.

- ...:

  additional arguments passed to
  [`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html),
  or with `layout = "tile"` to
  [`geom_tile`](https://ggplot2.tidyverse.org/reference/geom_tile.html).

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits. Time differences, as in `max.gap`, are in days for `Date` and
  hours for `POSIXct` times.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- colour.by:

  `Character scalar`. Specifies the column from `colData(x)` that
  colours the points, or fills the tiles with `layout = "tile"`, which
  requires it. (Default: `NULL`)

- order.by:

  `Character scalar`. Orders subjects by their first sampling time
  (`"first"`) or by number of samples, most first (`"n"`). Ties are
  broken by the time from the first to the last sample, longest first,
  then keep the order of `group`. The first subject is at the top.
  (Default: `"first"`)

- max.gap:

  `Numeric scalar`. Breaks a lane where consecutive samples of a subject
  are further apart than this, in `time.col` units. For visits, `NULL`
  breaks lanes at visits without a sample; otherwise `NULL` never breaks
  lanes. (Default: `NULL`)

- missing:

  `Character scalar`. How to draw missing samples: break the lane
  (`"break"`), join the samples around them with a dashed line and mark
  missed visits with open circles (`"show"`), or remove subjects with
  any missing sample (`"drop"`). (Default: `"break"`)

- events:

  `data.frame`. Events to draw, one per row, with columns `start`, and
  optionally `end`, `label` and the `group` column. `start` and `end`
  have the type of `time.col`; for visits, they are visit levels. Events
  with an `end` are drawn as bands, the others as markers. Events with a
  subject in the `group` column are drawn on the row of that subject;
  the others span all subjects. `label` sets the fill of bands and
  markers on a row and the line type of markers that span all subjects.
  With `layout = "tile"`, `label` sets the line type of bands and lines
  and the shape of markers on a row. Events without a label (`NA` or
  `""`) are called `"no label"` in the legend if others have one. If no
  event has a label, there is no legend for the events. (Default:
  `NULL`)

- layout:

  `Character scalar`. Draws a lane that joins the samples of each
  subject (`"lane"`) or fills the row of each subject with one tile per
  sample, coloured by `colour.by` (`"tile"`). Not available for a
  `MultiAssayExperiment`. (Default: `"lane"`)

## Value

A `ggplot` object.

## Details

Numeric and `Date` times are drawn on a continuous axis. Visits are
drawn in level order, including levels without samples. Subject labels
that would overlap are left out.

For visits, a sample is missing when a subject has no sample at a visit
after its first one, including visits after its last sample (dropout).
For numeric and `Date` times, a gap longer than `max.gap` is missing;
`missing = "show"` and `"drop"` then require `max.gap`.

With `layout = "tile"`, a tile reaches halfway to the neighbouring
samples of its subject, at most `max.gap / 2` from its own time, so
longer gaps stay blank in the middle. The row of a subject starts at its
first sample and ends at its last one. A subject with a single sample
gets a tile centred on its time, as wide as the median tile of the other
subjects before their rows are cut at the first and last sample, and at
most `max.gap`. If no subject has samples at two times, tiles are one
unit of time wide, such as a day for `Date` times. A visit fills its own
place on the axis, and a visit without a sample stays blank, whatever
`max.gap` is; a band of `events` then covers its first and last visit
completely. A tick below the tile marks the time of its sample. Samples
without a value of `colour.by` are grey.

`events` of all subjects are drawn behind the tiles, so that they hide
no sample: bands in grey with black edges, and black lines. They are
seen above, between and below the rows, and where a row is blank. Lines
at the time of a sample could hide its tick, so lines are broken at the
height of the ticks; only the edges of a band of visits, which lie
between visits, are not. Events of single subjects are drawn over the
tiles of their row, as boxes and markers.

Between two samples, a tile shows the value of the nearest one, not a
measurement: the place where the colour changes is not the time of the
change. Each row is one subject, so the plot has no summary over
subjects.

## Examples

``` r
data("hitchip1006", package = "miaTime")
tse <- hitchip1006
tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 3))]
plotSwimmer(tse, time.col = "time", group = "subject",
    colour.by = "bmi_group") +
    ggplot2::labs(x = "Time from the first sample (months)", y = "Subject",
        colour = "BMI group")


# Mark gaps longer than a month
plotSwimmer(tse, time.col = "time", group = "subject", max.gap = 1,
    missing = "show") +
    ggplot2::labs(x = "Time from the first sample (months)", y = "Subject")


# Perturbations of three bioreactors run on the same schedule
data("minimalgut", package = "miaTime")
tse <- minimalgut
events <- data.frame(
    start = c(0, 152, 432),
    end = c(24, NA, 436),
    label = c("batch", "Blautia added", "double dilution rate"))
plotSwimmer(tse, time.col = "Time.hr", group = "StudyIdentifier",
    events = events) +
    ggplot2::labs(x = "Time (h)", y = NULL)


# Butyrate over the same schedule, each tile coloured by its sample
plotSwimmer(tse, time.col = "Time.hr", group = "StudyIdentifier",
    colour.by = "Butyrate", events = events, layout = "tile") +
    ggplot2::labs(x = "Time (h)", y = NULL)


# Which samples have species counts, short-chain fatty acids and
# optical density
cd <- SummarizedExperiment::colData(tse)
od <- !is.na(cd$OpticalDensity)
mae <- MultiAssayExperiment::MultiAssayExperiment(
    experiments = list(
        species = tse,
        SCFA = SummarizedExperiment::SummarizedExperiment(
            t(as.matrix(cd[, c("Acetate", "Butyrate", "Propionate")]))),
        density = SummarizedExperiment::SummarizedExperiment(
            t(as.matrix(cd[od, "OpticalDensity", drop = FALSE])))),
    colData = cd)
plotSwimmer(mae, time.col = "Time.hr", group = "StudyIdentifier") +
    ggplot2::labs(x = "Time (h)", y = NULL, colour = "Measured")


# Enterotype of 20 women on each day. With max.gap = 1, days without a
# profile, whose enterotype is "NA", stay blank
data("temporalMicrobiome20", package = "miaTime")
tse <- temporalMicrobiome20
tse <- tse[, !is.na(tse$day) & tse$enterotype != "NA"]
plotSwimmer(tse, time.col = "day", group = "person_id",
    colour.by = "enterotype", max.gap = 1, layout = "tile") +
    ggplot2::labs(x = "Day", y = "Person", fill = "Enterotype")


# Events of single subjects, and gaps of more than five weeks
# (illustrative values, not data)
infants <- data.frame(infant = rep(c("A", "B", "C"), c(6, 5, 4)),
    week = c(0, 2, 4, 8, 12, 16, 0, 3, 6, 9, 20, 2, 5, 10, 14),
    type = c("1", "1", "2", "2", "3", "3", "1", "1", "2", "3", "3",
        "2", "2", "2", "3"))
se <- SummarizedExperiment::SummarizedExperiment(
    matrix(0, 1, nrow(infants)), colData = infants)
events <- data.frame(infant = c("A", "C", "A", "B", "C"),
    start = c(3, 6, 10, 8, 12), end = c(5, 8, NA, NA, NA),
    label = rep(c("antibiotics", "weaned"), c(2, 3)))
plotSwimmer(se, time.col = "week", group = "infant",
    colour.by = "type", max.gap = 5, missing = "show",
    events = events, layout = "tile") +
    ggplot2::labs(x = "Week", y = "Infant", fill = "Community type")


# The same samples by visit. The band covers visits 2 and 3 of all infants
se$visit <- factor(paste0("V", c(1:6, 1:4, 6, 1:3, 5)))
events <- data.frame(start = c("V2", "V1"), end = c("V3", NA),
    label = c("antibiotics", "vaccine"))
plotSwimmer(se, time.col = "visit", group = "infant",
    colour.by = "type", missing = "show", events = events,
    layout = "tile") +
    ggplot2::labs(x = "Visit", y = "Infant", fill = "Community type")


# Events of all infants in lanes. The one without a label has its own key
events <- data.frame(start = c(1, 7, 13),
    label = c("vaccine", NA, "vaccine"))
plotSwimmer(se, time.col = "week", group = "infant",
    colour.by = "type", events = events) +
    ggplot2::labs(x = "Week", y = "Infant", colour = "Community type",
        linetype = "Event")
```
