# Plot the power spectrum of a series

`plotSpectrum()` draws the Lomb-Scargle periodogram of a variable, one
curve per subject. Peaks show periodic changes, such as daily rhythms.

## Usage

``` r
plotSpectrum(x, ...)

# S4 method for class 'SummarizedExperiment'
plotSpectrum(
  x,
  y,
  time.col,
  group = NULL,
  assay.type = "counts",
  fit = c("none", "power"),
  ...
)

# S4 method for class 'MultiAssayExperiment'
plotSpectrum(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_line`](https://ggplot2.tidyverse.org/reference/geom_path.html).

- y:

  `Character scalar`. Specifies the variable: a column of `colData(x)`,
  a row of `assay(x, assay.type)`, or `"<dimred>:<component>"`.

- time.col:

  `Character scalar`. Specifies the column from `colData(x)` that
  contains sampling times: numeric, `Date` or `POSIXct`.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects. If `NULL`, all samples form one series. (Default:
  `NULL`)

- assay.type:

  `Character scalar`. Specifies the assay to retrieve `y` from when `y`
  is a feature name. (Default: `"counts"`)

- fit:

  `Character scalar`. Draws no fit (`"none"`) or a straight line on
  log-log axes (`"power"`) for each subject; the subtitle gives its
  slope, or the median and range of the slopes of more than six
  subjects. With a fit the spectra are drawn pale, with `alpha = 0.3`
  unless `alpha` is given. (Default: `"none"`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

Frequencies are in cycles per `time.col` unit (per day for `Date`, per
hour for `POSIXct` times), from one cycle over the series to just below
half the median sampling rate. A linear trend is removed first, and the
first and last tenth of the samples are tapered with a cosine bell, as
[`spectrum`](https://rdrr.io/r/stats/spectrum.html) does by default; the
taper reduces the leakage of power from low to high frequencies. Series
of fewer than ten samples are not tapered. The power is normalised by
the variance of the series. The periodogram allows uneven sampling; for
even sampling it equals the classical periodogram. Subjects with fewer
than four samples, or with the same value in all samples, are left out
with a message.

The slope of the log-log fit gives the noise colour of the series: about
0 for white noise, -1 for pink, -2 for brown and below for black noise
(Faust et al. 2018, doi:10.1186/s40168-018-0496-2).
[`plotNoise`](https://0xmuluh.github.io/tempoPlot/reference/plotNoise.md)
classifies the features of each subject by this slope.

The colour legend is shown for up to six subjects; with more it is
dropped, which leaves its space to the panel.

## References

Lomb NR (1976). Least-squares frequency analysis of unequally spaced
data. *Astrophysics and Space Science* 39:447-462.

Scargle JD (1982). Studies in astronomical time series analysis. II.
*The Astrophysical Journal* 263:835-853.

## Examples

``` r
# Acetate in three bioreactors fasted once a day: two peaks on either
# side of 1/24 per hour (dashed); the lowest frequencies carry the slow
# rise and fall of acetate
data("minimalgut", package = "miaTime")
plotSpectrum(minimalgut, y = "Acetate", time.col = "Time_hr_num",
    group = "StudyIdentifier") +
    ggplot2::geom_vline(xintercept = 1 / 24, linetype = "dashed") +
    ggplot2::labs(x = "frequency (cycles per hour)",
        colour = "bioreactor")


# Hourly samples with reads of four vessels of an artificial gut, hours
# 476 to 592, one sample per hour: the slope of the spectrum of the most
# abundant taxon on log-log axes
data("SilvermanAGutData", package = "miaTime")
tse <- SilvermanAGutData
tse <- tse[, tse$SampleType == "Hourly" &
    tse$Normal_Noise_Sample == "Normal" & tse$Time.hr %in% 476:592 &
    colSums(SummarizedExperiment::assay(tse)) > 0]
tse <- tse[, !duplicated(paste(tse$Vessel, tse$Time.hr))]
tse <- mia::transformAssay(tse, method = "relabundance")
plotSpectrum(tse, y = mia::getTop(tse, top = 1), time.col = "Time.hr",
    group = "Vessel", assay.type = "relabundance", fit = "power") +
    ggplot2::labs(x = "frequency (cycles per hour)", colour = "vessel")


# Microbial load of 20 women sampled about daily for six weeks: with
# more than six subjects the subtitle summarises the slopes
data("temporalMicrobiome20", package = "miaTime")
tse <- temporalMicrobiome20[, !is.na(temporalMicrobiome20$day)]
plotSpectrum(tse, y = "cell_count_per_gram", time.col = "day",
    group = "person_id", fit = "power") +
    ggplot2::labs(x = "frequency (cycles per day)",
        y = "power of the cell count")
```
