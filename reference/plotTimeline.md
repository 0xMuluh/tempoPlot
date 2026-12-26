# Plot the timeline of one subject

`plotTimeline()` stacks tracks of one subject on a shared time axis: the
composition of the most abundant features, numeric variables as lines, a
strip of states and a strip of events.

## Usage

``` r
plotTimeline(x, ...)

# S4 method for class 'SummarizedExperiment'
plotTimeline(
  x,
  time.col,
  group = NULL,
  subject = NULL,
  assay.type = "counts",
  y = NULL,
  state.col = NULL,
  events = NULL,
  max.gap = NULL,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotTimeline(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`plotComposition`](https://0xmuluh.github.io/tempoPlot/reference/plotComposition.md),
  such as `features`, `top`, `as.relative`, `layout` or `parent.col`,
  the column of `rowData(x)` with the parent of each feature, such as
  its phylum. Features of one parent then have shades of one hue.

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits. Time differences, as in `max.gap`, are in days for `Date` and
  hours for `POSIXct` times.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects. If `NULL`, all samples belong to one subject.
  (Default: `NULL`)

- subject:

  `Character scalar`. The subject to draw, a value of the `group`
  column. (Default: `NULL`)

- assay.type:

  `Character scalar`. Specifies the assay of abundances, also read for
  `y` that are features. (Default: `"counts"`)

- y:

  `Character vector`. Specifies the variables drawn as lines, one track
  each, as in
  [`plotTrend`](https://0xmuluh.github.io/tempoPlot/reference/plotTrend.md):
  columns of `colData(x)`, rows of `assay(x, assay.type)` or
  `"<dimred>:<component>"`. (Default: `NULL`)

- state.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains the state of each sample, such as a community type, drawn as
  a strip of tiles that reach halfway to the neighbouring samples.
  States that are features of `x`, such as the dominant taxon, have the
  colours of the composition, those not drawn there the grey of "Other".
  (Default: `NULL`)

- events:

  `data.frame`. Events to draw in a strip at the bottom, one per row,
  with columns `start`, and optionally `end`, `label` and the `group`
  column. `start` and `end` have the type of `time.col`; for visits,
  they are visit levels. Events with an `end` are drawn as bands, the
  others as vertical lines, with their `label` beside them. Events with
  a `group` column are drawn for their subject only. A column `track`,
  such as the drug or the type of event, gives each of its values a row
  of its own; see Details. (Default: `NULL`)

- max.gap:

  `Numeric scalar`. Breaks lines, and areas of the composition, where
  consecutive samples are further apart than this, in `time.col` units,
  and leaves such gaps blank between bars and states. For visits, `NULL`
  breaks them at visits without a sample; otherwise `NULL` never breaks
  them. (Default: `NULL`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `patchwork` object, not a single `ggplot`: the tracks from top to
bottom.

## Details

The tracks share the x axis: the same limits, from half the spacing of
samples before the first to half after the last, widened to include the
events, and the same breaks. Only the bottom track shows the time axis,
and the legends of all tracks are collected on the right. The layout
follows the subject timelines of Gajer et al. (2012), Figs 3 and 5, Zhou
et al. (2019), Fig. 6b, and David et al. (2014), Fig. 1.

Without a column `track` in `events`, bands that overlap in time are
drawn over each other. With it, each track is a row with its name on the
axis, as the antibiotics above the composition in Morjaria et al.
(2019), Fig. 4. The rows are in the order of the factor levels, or
sorted, from top to bottom. Events of one track that overlap or touch,
or whose labels would meet, are drawn below each other within its row,
so the height of a row says nothing about the dose. A `label` that
repeats the name of its track is not written. Events whose `track` is
`NA` are in a last row, "other". An event without an `end` is a line at
its `start`, also if it is a course whose end is not known.

Draws with the patchwork package. A single track is changed with
`p[[i]] <- p[[i]] + ...`, all of them with `p & ...`.

## References

David LA, et al. (2014). Host lifestyle affects human microbiota on
daily timescales. *Genome Biology* 15(7):R89.
doi:10.1186/gb-2014-15-7-r89

Gajer P, et al. (2012). Temporal dynamics of the human vaginal
microbiota. *Science Translational Medicine* 4(132):132ra52.
doi:10.1126/scitranslmed.3003605

Morjaria S, et al. (2019). Antibiotic-induced shifts in fecal microbiota
density and composition during hematopoietic stem cell transplantation.
*Infection and Immunity* 87(9):e00206-19. doi:10.1128/IAI.00206-19

Zhou W, et al. (2019). Longitudinal multi-omics of host-microbe dynamics
in prediabetes. *Nature* 569(7758):663-671.
doi:10.1038/s41586-019-1236-x

## Examples

``` r
# Daily samples of one woman over six weeks: genera, cell count per
# gram of stool and enterotype
data("temporalMicrobiome20", package = "miaTime")
tse <- temporalMicrobiome20
# Samples without a profile have the enterotype "NA"
tse <- tse[, tse$enterotype != "NA"]
p <- plotTimeline(tse, time.col = "day", group = "person_id",
    subject = 820, y = "cell_count_per_gram", state.col = "enterotype",
    top = 6, max.gap = 1)
p[[1]] <- p[[1]] + ggplot2::labs(fill = "Genus")
p[[2]] <- p[[2]] + ggplot2::labs(y = "Cells per gram")
p[[3]] <- p[[3]] + ggplot2::labs(fill = "Enterotype")
p & ggplot2::labs(x = "Day")


# A bioreactor of a defined community: species, butyrate, the dominant
# species of each sample and the perturbations of its schedule
data("minimalgut", package = "miaTime")
tse <- mia::addDominant(minimalgut, name = "dominant")
events <- data.frame(
    start = c(0, 152, 432),
    end = c(24, NA, 436),
    label = c("batch", "Blautia added", "double dilution rate"))
p <- plotTimeline(tse, time.col = "Time.hr", group = "StudyIdentifier",
    subject = "Bioreactor A", y = "Butyrate", state.col = "dominant",
    events = events, top = 8, layout = "area")
p[[1]] <- p[[1]] + ggplot2::labs(fill = "Species")
p & ggplot2::labs(x = "Time (h)")


# Drugs given at the same time, one row per drug. The patient, the counts
# and the courses are invented
day <- 0:28
counts <- round(1000 * rbind(
    Blautia = plogis(10 - day) + 0.1,
    Bacteroides = plogis((14 - day) / 2) + 0.2,
    Enterococcus = 2 * plogis(day - 14) * plogis(24 - day) + 0.01,
    Akkermansia = 0.3 * plogis(day - 20) + 0.05))
colnames(counts) <- paste0("day", day)
se <- SummarizedExperiment::SummarizedExperiment(
    list(counts = counts), colData = S4Vectors::DataFrame(day = day),
    rowData = S4Vectors::DataFrame(phylum = c("Bacillota",
        "Bacteroidota", "Bacillota", "Verrucomicrobiota")))
events <- data.frame(
    track = c("ciprofloxacin", "meropenem", "vancomycin", "vancomycin",
        "fever", "fever", NA),
    start = c(1, 10, 11, 14, 10, 13, 7),
    end = c(11, 18, 15, 21, NA, NA, NA),
    label = c(NA, NA, "IV", "oral", NA, NA, "infusion"))
events$track <- factor(events$track, levels = c("ciprofloxacin",
    "meropenem", "vancomycin", "fever"))
p <- plotTimeline(se, time.col = "day", events = events,
    parent.col = "phylum")
p[[1]] <- p[[1]] + ggplot2::labs(fill = "Genus by phylum")
p + patchwork::plot_annotation(title = "An invented patient") &
    ggplot2::labs(x = "Day")
```
