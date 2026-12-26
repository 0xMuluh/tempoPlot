# Plot time to an event

`plotSurvival()` draws Kaplan-Meier curves of the time from each
subject's first sample to an event: dropout, the arrival or loss of a
feature, leaving the first state, or a clinical outcome. When another
event can come first, such as death, `competing` gives the cumulative
incidence instead.

## Usage

``` r
plotSurvival(x, ...)

# S4 method for class 'SummarizedExperiment'
plotSurvival(
  x,
  time.col,
  group,
  event = c("dropout", "arrival", "loss", "state.exit", "outcome"),
  group.by = NULL,
  feature = NULL,
  assay.type = "counts",
  detection = 0,
  state.col = NULL,
  event.col = NULL,
  end = NULL,
  tolerance = 0,
  risk.table = FALSE,
  competing = NULL,
  show.competing = TRUE,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotSurvival(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_step`](https://ggplot2.tidyverse.org/reference/geom_path.html).

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- event:

  `Character scalar`. The event: the last sample of a subject is before
  `end` (`"dropout"`); `feature` is present after being absent at the
  first sample (`"arrival"`) or absent after being present (`"loss"`);
  `state.col` differs from the first sample (`"state.exit"`); or
  `event.col` is `TRUE` (`"outcome"`). (Default: `"dropout"`)

- group.by:

  `Character scalar`. Specifies the column from `colData(x)` that splits
  the subjects into curves, taken from their first sample. (Default:
  `NULL`)

- feature:

  `Character scalar`. Specifies the feature for `event = "arrival"` and
  `"loss"`. A feature is present when its value in `assay.type` is above
  `detection`. (Default: `NULL`)

- assay.type:

  `Character scalar`. Specifies the assay for `feature`. (Default:
  `"counts"`)

- detection:

  `Numeric scalar`. Specifies the value above which `feature` is
  present. (Default: `0`)

- state.col:

  `Character scalar`. Specifies the column from `colData(x)` with the
  state of each sample, for `event = "state.exit"`. (Default: `NULL`)

- event.col:

  `Character scalar`. Specifies the column from `colData(x)`, logical or
  of 0 and 1, that marks the samples where the outcome has occurred, for
  `event = "outcome"`. (Default: `NULL`)

- end:

  The planned end of sampling, for `event = "dropout"`: one time of the
  type of `time.col`, or the name of a column from `colData(x)` with
  such a time for each subject. If `NULL`, the latest time in `x`. With
  `competing`, the time until which each subject was followed for both
  events; see Details. (Default: `NULL`)

- tolerance:

  `Numeric scalar`. For `event = "dropout"`, how long before `end` the
  last sample of a subject may be without counting as dropout, in
  `time.col` units. (Default: `0`)

- risk.table:

  `Logical scalar`. Should the number of subjects at risk be written
  below the curves, at the breaks of the time axis? (Default: `FALSE`)

- competing:

  `Character scalar`. Specifies the column from `colData(x)` with the
  time of a competing event for each subject, such as death, relapse or
  discharge: of the type of `time.col`, the same in all samples of a
  subject, and NA for subjects without it. The curves then show the
  cumulative incidence of `event`, rising from 0. Not available for
  `event = "dropout"`. (Default: `NULL`)

- show.competing:

  `Logical scalar`. Should the cumulative incidence of the competing
  event be drawn too, as a dashed line? (Default: `TRUE`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Follow-up starts at the first sample of each subject. A subject without
the event is censored at its last sample, marked with a cross. The band
is the 95% confidence interval of the Kaplan-Meier estimate. Events are
only seen at sampling times, so the event time is the first sample at
which the event is observed, an upper bound of the true time.

A subject drops out when its last sample is more than `tolerance` before
`end`. A subject that joins late and is sampled until the end is not a
dropout. Without `end`, the latest time in `x` is the end for every
subject. This suits visits; with dates or other continuous times, few
subjects have a sample at exactly that time and nearly all others count
as dropouts, so a message gives their number.

For `"arrival"` and `"loss"`, only subjects without and with the feature
at their first sample are at risk. The number at risk at a time counts
the subjects whose event or last sample is not before it. With
`competing`, a subject is at risk until `event`, the competing event or
`end` (without `end`, its last sample), whichever comes first. Times are
in `time.col` units: days for `Date`, hours for `POSIXct` times and
visit steps for visits.

**Competing events.** With `competing`, the curve gives, at each time,
the estimated share of all subjects at risk at the start who have had
`event` by then, before the competing event. It is the Aalen-Johansen
estimate of [`survfit`](https://rdrr.io/pkg/survival/man/survfit.html).
The solid and the dashed line together are the share with either event.
The band is the 95% confidence interval of the solid line from the same
fit, on the log-log scale; the dashed line has none.

One minus a Kaplan-Meier curve that treats the competing event as
censoring is too high. Censoring means that the event can still come
later, so the estimate gives subjects who died the same chance of the
event as those who are still followed (Austin et al. 2016). Latouche et
al. (2013) advise to report the incidence of all events, because a
treatment may lower the incidence of one event merely by making the
other more frequent. No test is drawn. A log-rank test compares rates
among the subjects still without an event, not these curves; for the
curves, use Gray's test.

The first of the two events counts, and `event` if both have the same
time. As `event` is only seen in samples, one that happened between the
last sample and the competing event is missed. Subjects whose competing
event is not after their first sample are left out with a message.

A subject without either event is censored at its last sample, or at
`end` if given. The competing event often comes after the last sample.
If the others were censored at their last sample, only the subjects who
die would be left at risk, and the incidence of death would rise to 1.
So `end` is then needed: one time, or a column with the end of the study
or the last contact of each subject. Events after `end` are not counted.
From its last sample to `end`, a subject counts as without `event`, so
an `end` long after the last samples makes the curve of `event` too low.

With `risk.table = TRUE`, the scale of the y axis and the theme also
place the table. Titles and single settings of `theme()` can be added as
usual, but another y scale or a complete theme such as `theme_bw()`
breaks its layout.

## References

Austin PC, Lee DS, Fine JP (2016). Introduction to the analysis of
survival data in the presence of competing risks. *Circulation*
133(6):601-609. doi:10.1161/CIRCULATIONAHA.115.017719

Kaplan EL, Meier P (1958). Nonparametric estimation from incomplete
observations. *Journal of the American Statistical Association*
53(282):457-481.

Latouche A, et al. (2013). A competing risks analysis should report
results on all cause-specific hazards and cumulative incidence
functions. *Journal of Clinical Epidemiology* 66(6):648-653.
doi:10.1016/j.jclinepi.2012.09.017

## Examples

``` r
# Time until the dominant genus changes, by sex, with the subjects at risk
data("hitchip1006", package = "miaTime")
tse <- mia::addDominant(hitchip1006, name = "dominant")
tse <- tse[, tse$subject %in% names(which(table(tse$subject) >= 2))]
plotSurvival(tse, time.col = "time", group = "subject",
    event = "state.exit", state.col = "dominant", group.by = "sex",
    risk.table = TRUE) +
    ggplot2::labs(x = "Time from the first sample")


# Dropout by visit: the last of the five visits is the end of sampling
tse$visit <- factor(ave(tse$time, tse$subject, FUN = rank))
plotSurvival(tse, time.col = "visit", group = "subject") +
    ggplot2::labs(x = "Visits after the first")


# Simulated patients, no real data: samples every three days, the first day
# with a gut dominated by Enterococcus, and death as competing event.
# Patients were followed until a planned last day
set.seed(1)
n <- 100
patients <- data.frame(patient = paste0("P", seq_len(n)),
    antibiotic = rep(c("broad", "narrow"), each = n / 2),
    followed = sample(30:60, n, replace = TRUE))
first <- rexp(n, rep(c(1 / 40, 1 / 100), each = n / 2))
patients$death <- round(4 + rexp(n, 1 / 90))
patients$death[patients$death > patients$followed] <- NA
samples <- merge(patients, data.frame(day = seq(0, 60, by = 3)))
samples <- samples[samples$day <= pmin(samples$followed, samples$death,
    na.rm = TRUE), ]
samples$domination <- samples$day > first[match(samples$patient,
    patients$patient)]
tse <- SummarizedExperiment::SummarizedExperiment(
    colData = S4Vectors::DataFrame(samples))
plotSurvival(tse, time.col = "day", group = "patient",
    event = "outcome", event.col = "domination", competing = "death",
    end = "followed", group.by = "antibiotic", risk.table = TRUE) +
    ggplot2::labs(x = "Day", y = "Cumulative incidence",
        colour = "Antibiotics", fill = "Antibiotics", linetype = "Event",
        title = "Simulated patients")
```
