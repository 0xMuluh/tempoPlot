# Plot the share of subjects exposed to a drug or diet over time

`plotExposure()` draws, at each time, the share of the subjects then
under observation who were on each drug or diet, from a table of
courses. The number of subjects under observation is written below the
curves.

## Usage

``` r
plotExposure(x, ...)

# S4 method for class 'SummarizedExperiment'
plotExposure(
  x,
  time.col,
  group,
  events,
  observed = NULL,
  align.to = NULL,
  group.by = NULL,
  layout = c("panel", "overlay"),
  step = 1,
  min.n = 5,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotExposure(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object. Only its `colData` is used.

- ...:

  additional arguments passed to
  [`geom_step`](https://ggplot2.tidyverse.org/reference/geom_path.html),
  or for visits to
  [`geom_line`](https://ggplot2.tidyverse.org/reference/geom_path.html).

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- events:

  `data.frame`. The courses, one per row, as in
  [`plotSwimmer`](https://0xmuluh.github.io/tempoPlot/reference/plotSwimmer.md):
  the `group` column with the subject, `start`, and optionally `end` and
  `label`, the drug or diet. `start` and `end` have the type of
  `time.col`; for visits, they are visit levels. Both belong to the
  course: one from day 3 to day 5 covers three days. A course without an
  `end` counts at its `start` only, so give a course that is still going
  on the last time under observation as its `end`. The levels of a
  factor `label` set the order of the curves.

- observed:

  `Character vector` of length 2. Specifies two columns from
  `colData(x)` with the first and the last time that each subject was
  under observation, such as admission and discharge or death, of the
  type of `time.col` and constant within each subject. Both times count.
  If `NULL`, the times of the first and the last sample of the subject.
  (Default: `NULL`)

- align.to:

  `Character scalar`. Specifies the column from `colData(x)` with the
  time of an event for each subject, such as a transplant, in the units
  of `time.col`. Time is then drawn relative to the event, marked by a
  dashed line at 0. The samples, the courses in `events` and the times
  in `observed` are all given in `time.col` units and moved together. So
  give the courses as they were recorded, not relative to the event as
  the `events` of
  [`plotTrend`](https://0xmuluh.github.io/tempoPlot/reference/plotTrend.md).
  The column must not contain `NA` values, so remove subjects without
  the event first. Not available for visits. (Default: `NULL`)

- group.by:

  `Character scalar`. Specifies the column from `colData(x)` that splits
  the subjects into curves, taken from their first sample. Each share is
  then of the subjects of that group. (Default: `NULL`)

- layout:

  `Character scalar`. Draws one panel per `label` (`"panel"`) or all of
  them in one panel, in different colours (`"overlay"`), which cannot be
  combined with `group.by`. (Default: `"panel"`)

- step:

  `Numeric scalar`. The spacing of the times at which the share is
  taken, in `time.col` units: days for `Date` and hours for `POSIXct`
  times. The times start at the first time under observation or, with
  `align.to`, are counted from the event in both directions. Not used
  for visits. (Default: `1`)

- min.n:

  `Integer scalar`. Times with fewer subjects under observation than
  this, in the `group.by` group, are not drawn. The curve breaks there,
  and a caption says so. The default is a choice, not a published rule.
  (Default: `5`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

The share at a time is the number of subjects with at least one course
of the `label` at that time, divided by the number of all subjects under
observation at that time, sampled then or not. Overlapping courses of
one subject with the same `label` count once. A subject can be on
several drugs at once, so the shares do not add up to 100%. Each step of
a curve is centred on its time, and the number written below a step is
the one its share is divided by. All panels have the same axes. The time
axis ends at the first and the last time that is drawn; for visits, it
has all levels.

A subject leaves the count after its last time under observation. A
share can therefore rise only because subjects without the drug were
discharged, so read the curve together with the numbers below it.
Courses are cut at the first and last time under observation, with a
message.

A subject without a row in `events` counts as not exposed, and a message
gives the number of such subjects. The plot cannot tell this from
unknown exposure, so remove subjects whose exposure is not known.
Subjects without any sample are not in `x` and are not counted.

The curve describes the cohort. It has no interval and shows neither who
was exposed nor for how long;
[`plotSwimmer`](https://0xmuluh.github.io/tempoPlot/reference/plotSwimmer.md)
draws the courses of each subject. Drugs are given for a reason, so a
loss of diversity at the same time does not prove an effect of the drug.

If the exposure is known only at the samples, as a column of 0 and 1,
[`plotTrend`](https://0xmuluh.github.io/tempoPlot/reference/plotTrend.md)
with `smooth = "mean"` and `show.individuals = FALSE` gives the share of
the sampled subjects. That share is too high when exposed subjects are
sampled more often.

The plot follows Siranosian et al. (2022, Fig. 2a), with one panel per
drug and the percentage of patients on each day from the transplant.
Rashidi et al. (2021, Fig. 2a) draw the probability of exposure to each
class of antibiotics, and van den Berg et al. (2026, Fig. 1A) compare
two groups and write the number of admitted patients above the curves.
Dai et al. (2026, Extended Data Fig. 2c) give the percentage of samples,
not of patients.

The scale of the y axis, the panels and the theme also place the numbers
below the curves. Titles and single settings of `theme()` can be added
as usual, but another y scale, other facets or a complete theme such as
`theme_bw()` break the layout, and other breaks on the time axis do not
move the numbers.

## References

Dai A, et al. (2026). Sugar-rich foods exacerbate antibiotic-induced
microbiome disruption. *Nature* 658(8136):757-764.
doi:10.1038/s41586-026-11077-3

Rashidi A, et al. (2021). Gut microbiota response to antibiotics is
personalized and depends on baseline microbiota. *Microbiome* 9:211.
doi:10.1186/s40168-021-01170-2

Siranosian BA, et al. (2022). Rare transmission of commensal and
pathogenic bacteria in the gut microbiome of hospitalized adults.
*Nature Communications* 13:586. doi:10.1038/s41467-022-28048-7

van den Berg FF, et al. (2026). Antibiotic-associated *Enterococcus*
expansion in the gastrointestinal tract precedes infected necrosis in
acute necrotizing pancreatitis. *Gut Microbes* 18(1):2670039.
doi:10.1080/19490976.2026.2670039

## See also

[`plotSwimmer`](https://0xmuluh.github.io/tempoPlot/reference/plotSwimmer.md)
for the courses of each subject,
[`plotTrend`](https://0xmuluh.github.io/tempoPlot/reference/plotTrend.md)
for values of the samples over the same time.

## Examples

``` r
# Real sampling days of 20 women, but INVENTED courses: they are not from
# the study and only show how the function is used
data("temporalMicrobiome20", package = "miaTime")
tse <- temporalMicrobiome20[, !is.na(temporalMicrobiome20$day)]
women <- unique(tse$person_id)
start <- c(8 + 0:11 %/% 2, 5, 12, 20, 21, 23, 26)
courses <- data.frame(person_id = women[c(1:12, 10:15)], start = start,
    end = start + rep(c(13, 6), c(12, 6)),
    label = rep(c("fibre supplement", "antibiotic"), c(12, 6)))
plotExposure(tse, time.col = "day", group = "person_id",
    events = courses, layout = "overlay") +
    ggplot2::labs(x = "Day", y = "Share of the women", colour = NULL,
        title = "Invented courses, not data")
#> 'observed' is NULL: each subject counts as under observation from its first to its last sample.
#> Subjects without a row in 'events', counted as not exposed: 5 of 20.


# Simulated patients, no real data: drugs relative to a transplant, among
# the patients in hospital on each day
set.seed(1)
n <- 40
patients <- data.frame(patient = paste0("P", seq_len(n)),
    conditioning = rep(c("full", "reduced"), each = n / 2),
    transplant = as.Date("2024-01-01") + sample(0:60, n))
patients$admission <- patients$transplant - sample(5:9, n, TRUE)
patients$discharge <- patients$transplant + sample(12:32, n, TRUE)
# One sample at admission and one ten days after the transplant
samples <- rbind(patients, patients)
samples$date <- c(patients$admission, patients$transplant + 10)
tse <- SummarizedExperiment::SummarizedExperiment(
    colData = S4Vectors::DataFrame(samples))
course <- function(i, from, days, label) {
    start <- patients$transplant[i] + sample(from, length(i), TRUE)
    data.frame(patient = patients$patient[i], start = start,
        end = start + sample(days, length(i), TRUE), label = label)
}
drugs <- rbind(course(1:34, -2:0, 6:10, "fluoroquinolone"),
    course(c(1:16, 21:27), 5:9, 5:9, "piperacillin-tazobactam"),
    course(c(3:9, 30:32), 4:14, 7:10, "vancomycin (oral)"))
plotExposure(tse, time.col = "date", group = "patient", events = drugs,
    observed = c("admission", "discharge"), align.to = "transplant") +
    ggplot2::labs(x = "Days from the transplant",
        y = "Share of patients in hospital", title = "Simulated patients")
#> Subjects without a row in 'events', counted as not exposed: 6 of 40.
#> Courses cut at the first or last time under observation: 6.


# The same by conditioning; each share is of the patients of that group
plotExposure(tse, time.col = "date", group = "patient", events = drugs,
    observed = c("admission", "discharge"), align.to = "transplant",
    group.by = "conditioning") +
    ggplot2::labs(x = "Days from the transplant",
        y = "Share of patients in hospital", colour = "Conditioning",
        title = "Simulated patients")
#> Subjects without a row in 'events', counted as not exposed: 6 of 40.
#> Courses cut at the first or last time under observation: 6.


# The same patients by date, all drugs in one panel: the share of those in
# hospital on the day
plotExposure(tse, time.col = "date", group = "patient", events = drugs,
    observed = c("admission", "discharge"), layout = "overlay") +
    ggplot2::labs(x = "Date", y = "Share of patients in hospital",
        colour = "Drug", title = "Simulated patients")
#> Subjects without a row in 'events', counted as not exposed: 6 of 40.
#> Courses cut at the first or last time under observation: 6.


# Simulated visits: a diet from visit 2 to visit 4 and an antibiotic at
# visit 3 only. Two people leave after visit 3, so the share on the diet
# rises at visit 4, although nobody has started it
n <- rep(c(5, 4, 3), c(10, 4, 2))
people <- data.frame(person = rep(paste0("P", 1:16), n),
    visit = factor(sequence(n)))
tse <- SummarizedExperiment::SummarizedExperiment(
    colData = S4Vectors::DataFrame(people))
courses <- data.frame(person = paste0("P", c(1:9, 5, 10:12)),
    start = rep(c("2", "3"), c(9, 4)), end = rep(c("4", NA), c(9, 4)),
    label = rep(c("fibre diet", "antibiotic"), c(9, 4)))
plotExposure(tse, time.col = "visit", group = "person",
    events = courses) +
    ggplot2::labs(x = "Visit", y = "Share of people",
        title = "Simulated people")
#> 'observed' is NULL: each subject counts as under observation from its first to its last sample.
#> Subjects without a row in 'events', counted as not exposed: 4 of 16.
#> Courses without an 'end', counted at their start only: 4.
```
