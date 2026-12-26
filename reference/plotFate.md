# Plot which features each subject kept, regained, lost and gained

`plotFate()` draws one stacked bar per subject: how many of the features
present before a perturbation, such as a course of antibiotics, were
kept, regained or lost, and how many features are new. A black line
marks the number of features present before.

## Usage

``` r
plotFate(x, ...)

# S4 method for class 'SummarizedExperiment'
plotFate(
  x,
  name = "fate",
  group = NULL,
  value = c("count", "share", "abundance"),
  level = c("subject", "group"),
  group.by = NULL,
  facet.by = NULL,
  ...
)

# S4 method for class 'data.frame'
plotFate(
  x,
  group = NULL,
  value = c("count", "share", "abundance"),
  level = c("subject", "group"),
  group.by = NULL,
  facet.by = NULL,
  ...
)

# S4 method for class 'DataFrame'
plotFate(x, ...)

# S4 method for class 'MultiAssayExperiment'
plotFate(x, ..., experiment = 1L)
```

## Arguments

- x:

  a `data.frame` or
  [`DataFrame`](https://rdrr.io/pkg/S4Vectors/man/DataFrame-class.html)
  with one row per subject and feature, or a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object with such a table in `metadata(x)`. The section Details
  describes its columns.

- ...:

  additional arguments passed to
  [`geom_col`](https://ggplot2.tidyverse.org/reference/geom_bar.html).

- name:

  `Character scalar`. Specifies the entry of `metadata(x)` holding the
  table. (Default: `"fate"`)

- group:

  `Character scalar`. Specifies the column of the table that identifies
  subjects. If `NULL`, all rows are from one subject. (Default: `NULL`)

- value:

  `Character scalar`. Stacks the numbers of features (`"count"`), these
  numbers divided by the number of features the subject had before
  (`"share"`), or the shares of the abundance before (`"abundance"`).
  (Default: `"count"`)

- level:

  `Character scalar`. Plots each subject (`"subject"`) or the mean of
  the subjects of each `group.by` group (`"group"`). (Default:
  `"subject"`)

- group.by:

  `Character scalar`. Specifies the column with the groups of subjects,
  one bar each, when `level = "group"`; it is not used, with a warning,
  when `level = "subject"`. If `NULL`, all subjects form one group. A
  column of the table or, for a `SummarizedExperiment`, of `colData(x)`;
  constant within subjects. (Default: `NULL`)

- facet.by:

  `Character scalar`. Specifies the column that splits the subjects into
  panels, such as the treatment. Found and checked as `group.by`.
  (Default: `NULL`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

tempoPlot does not compute the fates. They come from the presence of
each feature in windows of time before, during and after the
perturbation, where present usually means above a detection limit in at
least one sample of the window:

- `kept`: present before, during and after,

- `regained`: present before and after, but not during,

- `lost`: present before, but not after,

- `new`: present after, but not before,

- `transient`: present only during.

The table has these names in the column `fate` and the names of the
features in `FeatureID`, with at most one row per subject and feature.
Leave out features that a subject never had. The column `mean_before`,
the mean abundance in the window before, is needed for
`value = "abundance"`. If the table has the numbers of samples in the
windows, `n_before`, `n_during` and `n_after`, a warning tells when they
are not all equal. Strains or genes can take the place of taxa.

Without a window during the perturbation, a feature that was gone for a
while cannot be told from one that stayed. Both are then `kept`, and the
plot has no `regained`.

Kept, regained and lost features add up to those present before, the
black line, and only new features are above it. Transient features are
not drawn; a message gives their number. The denominators are

- `"count"`: none, the bars are numbers of features.

- `"share"`: the number of features the subject had before. The line is
  at 1, and new features go above it.

- `"abundance"`: the sum of `mean_before` over the features the subject
  had before, so kept, regained and lost add up to 1, and there are no
  new features. The shares are of the abundance before the perturbation,
  not after. They are in the units of the assay that `mean_before` was
  computed from: with counts, samples with more reads weigh more, so
  relative abundances are the better choice. Log ratios have no shares.

Subjects without any feature before have no shares and are left out with
a message.

Subjects are ordered by the share of their features that was kept,
largest first, whatever the `value`. With `level = "group"`, a bar is
the mean over subjects, each of which counts the same; it does not show
how much the subjects differ, nor any test.

Absent means not detected, not gone. A rare feature is missed in some
samples by chance, so part of the features look lost, regained or new
without any perturbation. **Without control subjects who have the same
windows, loss cannot be told from sampling.** More samples or more reads
in a window find more features: with more of them before than after,
more features look lost. Use the same number of samples in every window
and rarefied counts, or a higher detection limit. When a few taxa bloom,
others can fall below the limit although their cells are still there.
`value = "abundance"` helps to judge this: if the lost features held
little of the abundance before, they were rare and easily missed.

A subject without samples in one of the windows has no fates. It should
not be in the table, and the plot cannot tell that it is missing.

The plot follows Xue et al. (2023), who stack the numbers of species
that were maintained, disrupted and recovered, disrupted and not
recovered, and new in each subject after an antibiotic. Taur et al.
(2018, Fig. 4B) show the taxa of the first sample of each patient as
lost, restored or never lost. Stewart et al. (2017, Fig. 2) count the
taxa kept, lost, regained and new from each sample to the next, which is
another question:
[`plotTurnover`](https://0xmuluh.github.io/tempoPlot/reference/plotTurnover.md)
draws gains and losses between samples.

## References

Stewart CJ, et al. (2017). Cesarean or vaginal birth does not impact the
longitudinal development of the gut microbiome in a cohort of
exclusively preterm infants. *Frontiers in Microbiology* 8:1008.
doi:10.3389/fmicb.2017.01008

Taur Y, et al. (2018). Reconstitution of the gut microbiota of
antibiotic-treated patients by autologous fecal microbiota transplant.
*Science Translational Medicine* 10(460):eaap9489.
doi:10.1126/scitranslmed.aap9489

Xue KS, et al. (2023). Prolonged delays in human microbiota transmission
after a controlled antibiotic perturbation. *bioRxiv* (preprint).
doi:10.1101/2023.09.26.559480

## See also

[`plotTurnover`](https://0xmuluh.github.io/tempoPlot/reference/plotTurnover.md)
for gains and losses from sample to sample,
[`plotTBI`](https://0xmuluh.github.io/tempoPlot/reference/plotTBI.md)
for two times,
[`plotOrigin`](https://0xmuluh.github.io/tempoPlot/reference/plotOrigin.md)
for the features shared with a partner.

## Examples

``` r
# INVENTED fates, no real data: 70 to 110 species in each of five controls
# and eight subjects on antibiotics. The chance of each fate is set by hand
set.seed(1)
fates <- c("kept", "regained", "lost", "new", "transient")
chance <- list(control = c(62, 8, 11, 11, 3),
    antibiotics = c(38, 18, 22, 17, 8))
invent <- function(subject, arm) {
    n <- sample(70:110, 1)
    fate <- factor(sample(fates, n, TRUE, chance[[arm]]), levels = fates)
    # Species that are lost or regained were rarer before
    before <- rlnorm(n, sdlog = 1.5) * c(1, 0.4, 0.2, 0, 0)[fate]
    data.frame(FeatureID = paste("species", sample(200, n)),
        subject = subject, arm = factor(arm, levels = names(chance)),
        fate = fate, mean_before = before / sum(before))
}
df <- do.call(rbind, Map(invent, c(paste0("C", 1:5), paste0("A", 1:8)),
    rep(names(chance), c(5, 8))))
plotFate(df, group = "subject", facet.by = "arm") +
    ggplot2::labs(x = "Subject", y = "Species", fill = "Fate",
        title = "Invented data",
        caption = "Black line: species present before")
#> Transient features, present only during, are not drawn: 80 in 13 subjects.


# Mean shares of the species before, by arm
plotFate(df, group = "subject", value = "share", level = "group",
    group.by = "arm") +
    ggplot2::labs(x = NULL, y = "Mean share of the species before",
        fill = "Fate", title = "Invented data",
        caption = "Black line: species present before")
#> Transient features, present only during, are not drawn: 80 in 13 subjects.


# How much of the abundance before did the lost species hold? The subjects
# are in the same order as in the first figure, by the share of the species
# that was kept, not by the abundance drawn here
plotFate(df, group = "subject", value = "abundance", facet.by = "arm") +
    ggplot2::labs(x = "Subject", y = "Share of the abundance before",
        fill = "Fate", title = "Invented data")
#> Transient features, present only during, are not drawn: 80 in 13 subjects.


# The same subjects without a window during the course: regained species
# count as kept, and transient ones are never seen. The table is in
# metadata(tse), and the arms are in colData(tse)
two <- df[df$fate != "transient", c("FeatureID", "subject", "fate")]
two$fate[two$fate == "regained"] <- "kept"
two$fate <- droplevels(two$fate)
tse <- SummarizedExperiment::SummarizedExperiment(
    colData = S4Vectors::DataFrame(unique(df[, c("subject", "arm")])))
S4Vectors::metadata(tse)$fate <- two
plotFate(tse, group = "subject", value = "share", facet.by = "arm") +
    ggplot2::labs(x = "Subject", y = "Share of the species before",
        fill = "Fate", title = "Invented data, two windows",
        caption = "Black line: species present before")
```
