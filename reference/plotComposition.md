# Plot composition over time

`plotComposition()` stacks the relative abundances of the most abundant
features over time, for each subject or averaged over groups of
subjects.

## Usage

``` r
plotComposition(x, ...)

# S4 method for class 'SummarizedExperiment'
plotComposition(
  x,
  time.col,
  group = NULL,
  assay.type = "counts",
  features = NULL,
  top = 5,
  as.relative = TRUE,
  layout = c("bar", "area", "stream"),
  level = c("subject", "group"),
  group.by = NULL,
  max.gap = NULL,
  parent.col = NULL,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotComposition(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_col`](https://ggplot2.tidyverse.org/reference/geom_bar.html) or
  [`geom_ribbon`](https://ggplot2.tidyverse.org/reference/geom_ribbon.html).

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects. Each subject gets its own panel. (Default:
  `NULL`)

- assay.type:

  `Character scalar`. Specifies the assay of abundances. To plot
  taxonomic ranks, agglomerate `x` first with
  [`mia::agglomerateByRank()`](https://microbiome.github.io/mia/reference/agglomerate-methods.html).
  (Default: `"counts"`)

- features:

  `Character vector`. Features to plot. If `NULL`, plots the `top`
  features with the largest mean plotted value: proportion, or assay
  value with `as.relative = FALSE`. The rest, and a feature already
  named "Other", are summed into "Other". (Default: `NULL`)

- top:

  `Integer scalar`. Number of features to plot when `features` is
  `NULL`. (Default: `5`)

- as.relative:

  `Logical scalar`. Turns the assay into proportions of each sample
  (`TRUE`) or stacks its values as they are (`FALSE`), for absolute
  abundances such as relative abundances times a qPCR or flow cytometry
  load. (Default: `TRUE`)

- layout:

  `Character scalar`. Draws stacked bars (`"bar"`), stacked areas
  (`"area"`) or areas stacked around zero (`"stream"`), which shows
  changes of the total with `as.relative = FALSE`. (Default: `"bar"`)

- level:

  `Character scalar`. Plots each subject (`"subject"`) or the mean
  composition of each `group.by` group at each time (`"group"`).
  (Default: `"subject"`)

- group.by:

  `Character scalar`. Specifies the column from `colData(x)` that groups
  subjects when `level = "group"`; it is not used, with a warning, when
  `level = "subject"`. If `NULL`, all subjects form one group. (Default:
  `NULL`)

- max.gap:

  `Numeric scalar`. Breaks areas and streams where consecutive times of
  a panel are further apart than this, in `time.col` units, and leaves
  such gaps blank between bars. For visits, `NULL` breaks them at visits
  without a sample; otherwise `NULL` never breaks them. A time between
  two breaks draws no area; bars show it. (Default: `NULL`)

- parent.col:

  `Character scalar`. Specifies the column from `rowData(x)` that
  contains the parent of each feature, such as the phylum of a genus.
  Each parent has its own hue and its features are shades of it, stacked
  next to each other. If `NULL`, each feature has its own hue. (Default:
  `NULL`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

At numeric, `Date` and `POSIXct` times, a bar reaches halfway to the
neighbouring samples of its panel, at most `max.gap / 2` from its own
time, so its width shows the spacing of the samples. With `width`,
passed to `geom_col()`, all bars have that width and are centred on
their times.

Samples whose total is `NA`, or zero with `as.relative = TRUE`, have no
composition and are left out with a message.

With `parent.col`, the parents are stacked, and listed in the legend, in
the order of their first feature in the selection, so the parent of the
most abundant feature is on top. Features without a parent form the
group "unknown", below the others. Within a parent, the features keep
the order of the selection, from dark to light.

"Other" is grey and holds the remaining features of all parents, so the
height of a hue is the sum of the features drawn, not the total of the
parent. For totals, agglomerate `x` to the parents. The colours follow
the order and number of the features drawn, so a feature can have
another colour in another plot. One hue per phylum with shades for its
genera follows Dahl et al. (2022), with other colours.

At most five parents of five features each are drawn, because more
shades cannot be told apart; "unknown" counts as one of the five. Beyond
that, an error asks for fewer features. Readers with red-green colour
blindness can tell the first three hues apart (blue, gold and magenta),
but to them the fourth (green) can look like the gold or the magenta,
and the fifth (violet) like the blue or the magenta. With blue-yellow
colour blindness, which is rare, gold and magenta can already look
alike. The parents are then told only by their order, which is that of
the legend.

## References

Dahl EM, et al. (2022). microshades: an R package for improving color
accessibility and organization of microbiome data. *Microbiology
Resource Announcements* 11(11):e00795-22. doi:10.1128/mra.00795-22

## Examples

``` r
# A defined community of 16 species in three replicate bioreactors
data("minimalgut", package = "miaTime")
tse <- minimalgut
plotComposition(tse, time.col = "Time_hr_num",
    group = "StudyIdentifier", top = 8, layout = "area") +
    ggplot2::labs(x = "Time (h)", fill = "Species")


# The same species in the colours of their phyla
plotComposition(tse, time.col = "Time_hr_num",
    group = "StudyIdentifier", top = 8, layout = "area",
    parent.col = "Phylum") +
    ggplot2::labs(x = "Time (h)", fill = "Species by phylum")


# Biomass of each species, relative abundance times optical density,
# as a stream
tse <- tse[, !is.na(tse$OpticalDensity)]
tse <- mia::transformAssay(tse, method = "relabundance")
SummarizedExperiment::assay(tse, "biomass") <-
    t(t(SummarizedExperiment::assay(tse, "relabundance")) *
    tse$OpticalDensity)
plotComposition(tse, time.col = "Time_hr_num",
    group = "StudyIdentifier", assay.type = "biomass", top = 8,
    as.relative = FALSE, layout = "stream") +
    ggplot2::labs(x = "Time (h)", y = "Biomass", fill = "Species")


# Phyla of five subjects over their visits
data("hitchip1006", package = "miaTime")
tse <- hitchip1006
# Some profiles are stored twice; keep the first copy
tse <- tse[, !duplicated(t(SummarizedExperiment::assay(tse, "counts")))]
tse <- tse[, tse$subject %in% names(which(table(tse$subject) == 5))]
tse$visit <- factor(ave(tse$time, tse$subject, FUN = rank))
tse <- mia::agglomerateByRank(tse, rank = "Phylum")
plotComposition(tse, time.col = "visit", group = "subject") +
    ggplot2::labs(x = "Visit", fill = "Phylum")


# Mean phylum composition by sex at each visit
plotComposition(tse, time.col = "visit", group = "subject",
    level = "group", group.by = "sex") +
    ggplot2::labs(x = "Visit", fill = "Phylum")


# Bars at the sampling times: with max.gap = 1, each bar covers its own
# day, and days without a sample stay blank
data("temporalMicrobiome20", package = "miaTime")
tse <- temporalMicrobiome20
tse <- tse[, tse$person_id %in% c("800", "820")]
plotComposition(tse, time.col = "day", group = "person_id",
    max.gap = 1) +
    ggplot2::labs(x = "Day", fill = "Genus")
#> Removed 43 samples with a total of zero or NA.
```
