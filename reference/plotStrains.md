# Plot whether subjects keep, change or regain the strain of a species

`plotStrains()` draws one panel per species and one row per subject with
time on the x axis. Each strain of a subject has its own lane in the
row, so a change of strain is a step down to a new lane and a return is
a step back up. Samples in which the strain was not typed and samples in
which the species was not detected have their own marks.

## Usage

``` r
plotStrains(x, ...)

# S4 method for class 'SummarizedExperiment'
plotStrains(
  x,
  time.col,
  group,
  features,
  strain.type = "strain",
  assay.type = "counts",
  detection = 0,
  partner.col = NULL,
  max.gap = NULL,
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotStrains(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object with species as rows.

- ...:

  additional arguments passed to
  [`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html)
  for the strains.

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date`, `POSIXct` or a factor of
  visits.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- features:

  `Character vector`. The species to draw, row names of `x`, one panel
  each in this order. A species without a strain call in any subject
  drawn has no panel, with a message.

- strain.type:

  `Character scalar`. Specifies the assay with the name of the strain of
  each species in each sample, a character matrix. `NA` or `""` is a
  sample without a strain call. A name must mean the same strain in all
  samples. (Default: `"strain"`)

- assay.type:

  `Character scalar`. Specifies the assay with the abundances, which
  tell a species that is present but not typed from one that was not
  detected. If `NULL`, the two have one common mark. A sample whose
  abundance is `NA` counts as not typed. (Default: `"counts"`)

- detection:

  `Numeric scalar`. A species is detected in a sample when its abundance
  is above this value. Zero is no detection limit for log ratios.
  (Default: `0`)

- partner.col:

  `Character scalar`. Specifies the column from `colData(x)` that gives
  the partner of each subject, such as the mother or the donor, a value
  of the `group` column, on all its samples, and `NA` on the samples of
  partners and of subjects without one. Strains are then coloured by
  whether the partner has them. Only subjects with a partner have a row,
  and samples of partners do not need times. (Default: `NULL`)

- max.gap:

  `Numeric scalar`. Breaks the lines where consecutive samples of a
  subject are further apart than this, in `time.col` units: days for
  `Date` and hours for `POSIXct` times. For visits, `NULL` breaks lines
  at visits without a sample; otherwise `NULL` never breaks lines.
  (Default: `NULL`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

A filled point is a sample in which the strain is known. The colours and
the lanes, from the top, give the order in which the strains were first
seen in the subject: the first strains of two subjects need not be the
same strain. A subject can have at most 12 strains of a species.

An open circle is a sample with the species but without a strain name
(not typed), and a cross is a sample without the species (not detected).
In subjects with several strains they are between the lanes, on none of
them. At low coverage a strain cannot be typed, so an open circle never
means that a strain was lost, and a species that was not detected may
still be there. Where nothing is drawn, there is no sample.

Subjects are ordered by their first sample, the earliest on top. Of
subjects with the same first sample, the one followed longest is on top.
All samples count, with or without a strain call, so the order is the
same in all panels.

A thick solid line joins the same strain in consecutive samples of a
subject. A thin dashed line joins it to the next sample that shows it
again when the samples between them do not: they have another strain,
are not typed or lack the species. No line crosses a gap longer than
`max.gap`.

The title of a panel gives the number of strain changes: strain calls
that differ from the previous call of the same subject, so that a change
and a return are two. Calls on both sides of a gap or of samples without
a call are compared too: the change is known, only its time is not. The
number of subjects is that of the rows, the subjects with at least one
strain call of the species; one with a single call cannot show a change.
Subjects without any call are left out of the panel, with a message.

With `partner.col`, a strain is the partner's when any sample of the
partner has a strain of that name, whatever its time. This does not
prove a transmission or its direction. `"partner: no strain call"` means
that no sample of the partner has a strain name for the species, whether
it was not typed or not detected.

The plot does not decide what the same strain is. This is done before,
by clustering all samples together or by sequence typing, and the
cut-off should be given with the figure: Olm et al. (2021) find that the
identity at which two genomes can be called the same strain differs
between tools, from 99.92% to 99.99996%. The assay holds one name per
species and sample, usually that of the dominant strain. Two strains
that live in a subject together and take turns as the dominant one
therefore look like changes and returns.

There is no common way to draw strains over time, so give the meaning of
the lines with the figure. Ferretti et al. (2018, Fig. 4A) colour the
first, second and third strain of each infant, draw species that could
not be typed as empty circles and give the number of replacements per
species. Snaith et al. (2024, Fig. 2) have one line per sequence type,
dashed where another type comes between. Shao et al. (2019, Fig. 3b, c)
fill the circles of strains that are the mother's.

## References

Ferretti P, et al. (2018). Mother-to-infant microbial transmission from
different body sites shapes the developing infant gut microbiome. *Cell
Host & Microbe* 24(1):133-145.e5. doi:10.1016/j.chom.2018.06.005

Olm MR, et al. (2021). inStrain profiles population microdiversity from
metagenomic data and sensitively detects shared microbial strains.
*Nature Biotechnology* 39(6):727-736. doi:10.1038/s41587-020-00797-0

Shao Y, et al. (2019). Stunted microbiota and opportunistic pathogen
colonization in caesarean-section birth. *Nature* 574(7776):117-121.
doi:10.1038/s41586-019-1560-1

Snaith AE, et al. (2024). Longitudinal genomic surveillance of a UK
intensive care unit shows a lack of patient colonisation by
multi-drug-resistant Gram-negative bacterial pathogens. *Microbial
Genomics* 10(11). doi:10.1099/mgen.0.001314

## See also

[`plotSwimmer`](https://0xmuluh.github.io/tempoPlot/reference/plotSwimmer.md)
for the samples of each subject,
[`plotOrigin`](https://0xmuluh.github.io/tempoPlot/reference/plotOrigin.md)
for the species shared with the partner.

## Examples

``` r
# INVENTED strains of two species in six infants, not data. One character
# per day: a letter is a strain, "?" is present but not typed, "-" is not
# detected and a space is a day without a sample
day <- c(1, 3, 7, 14, 30, 60, 90)
longum <- c("AAAAAAA", "-BBB?BB", "CC DDD ", "?EEF-EE", "--GG GG",
    "HI?HJJ ")
coli <- c("KK?LLLL", "MMMMM-M", "NN NNN ", "KKP-PQQ", "?R-R RR",
    "ST?T-T ")
code <- rbind("B. longum" = unlist(strsplit(longum, "")),
    "E. coli" = unlist(strsplit(coli, "")))
strain <- code
strain[code %in% c("?", "-", " ")] <- NA
infants <- data.frame(subject = rep(paste("infant", 1:6), each = 7),
    day = rep(day, 6), mother = rep(paste("mother", 1:6), each = 7))
counts <- ifelse(code == "-", 0, 100)
sampled <- code[1, ] != " "
se <- SummarizedExperiment::SummarizedExperiment(
    list(counts = counts[, sampled], strain = strain[, sampled]),
    colData = infants[sampled, ])
plotStrains(se, time.col = "day", group = "subject",
    features = c("B. longum", "E. coli"), max.gap = 31) +
    ggplot2::scale_x_sqrt(breaks = day) +
    ggplot2::labs(x = "Day (square-root axis)", y = NULL,
        colour = "Strain of the infant", shape = "No strain",
        title = "Invented strains, not data")


# Which of these strains does the mother have? One invented sample of each
# mother; that of mother 5 has no strain call of B. longum
mothers <- data.frame(subject = paste("mother", 1:6), day = NA,
    mother = NA)
maternal <- rbind(c("A", "B", "C", "F", NA, "I"),
    c("L", "M", "O", "K", "R", NA))
pairs <- SummarizedExperiment::SummarizedExperiment(
    list(counts = cbind(counts[, sampled], matrix(100, 2, 6)),
        strain = cbind(strain[, sampled], maternal)),
    colData = rbind(infants[sampled, ], mothers))
plotStrains(pairs, time.col = "day", group = "subject",
    features = c("B. longum", "E. coli"), partner.col = "mother",
    max.gap = 31) +
    ggplot2::scale_x_sqrt(breaks = day) +
    ggplot2::labs(x = "Day (square-root axis)", y = NULL,
        colour = "Strain of the infant", shape = "No strain",
        title = "Invented strains, not data")


# The same samples by visit, one species, and no table of abundances
se$visit <- factor(match(se$day, day))
plotStrains(se, time.col = "visit", group = "subject",
    features = "E. coli", assay.type = NULL) +
    ggplot2::labs(x = "Visit", y = NULL, colour = "Strain of the infant",
        shape = "No strain",
        title = "Invented strains, not data")
```
