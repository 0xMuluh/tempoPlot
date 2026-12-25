# Plot the repeated-measures correlation of two variables

`plotRmcorr()` draws two variables of the same samples against each
other with one fitted line per subject. The lines share the common
within-subject slope, and the subtitle gives the repeated-measures
correlation with its 95% confidence interval.

## Usage

``` r
plotRmcorr(x, ...)

# S4 method for class 'SummarizedExperiment'
plotRmcorr(x, x.var, y.var, group, assay.type = "counts", ...)

# S4 method for class 'MultiAssayExperiment'
plotRmcorr(x, ..., experiment = 1L)
```

## Arguments

- x:

  a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- ...:

  additional arguments passed to
  [`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html).

- x.var, y.var:

  `Character scalar`. Variables on the x and y axes: a column of
  `colData(x)`, a feature of `assay.type`, or `"<dimred>:<component>"`.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- assay.type:

  `Character scalar`. Specifies the assay that holds features named in
  `x.var` or `y.var`. (Default: `"counts"`)

- experiment:

  `Character scalar` or `integer scalar`. For a `MultiAssayExperiment`,
  the experiment to plot; its samples get the `colData` of `x`.
  (Default: `1L`)

## Value

A `ggplot` object.

## Details

The repeated-measures correlation of Bakdash and Marusich (2017,
doi:10.3389/fpsyg.2017.00456) is the association of the two variables
within subjects. It comes from the analysis of covariance
`lm(y.var ~ group + x.var)`: \\(r\_{rm} = \pm\sqrt{SS_x / (SS_x +
SS\_{error})}\\), with the sign of the common slope, and its p-value
from the F test of `x.var` with \\(L - N - 1\\) error degrees of
freedom, for \\(L\\) samples of \\(N\\) subjects. This equals the
Pearson correlation of the two variables after centring each on its
subject means. The confidence interval is that of the Fisher z
transformation with standard error \\(1 / \sqrt{df - 1}\\), as in the
rmcorr package; it needs two degrees of freedom. Each line passes
through its subject's means and spans the subject's values of `x.var`.
Samples with a missing value are dropped. Subjects with a single sample
are drawn without a line; they do not contribute to the correlation and
are counted separately.

The test treats the samples of a subject as independent given the
subject, so serial correlation in densely sampled time series makes the
p-value too small and the interval too narrow. Zhou et al. (2019,
doi:10.1038/s41586-019-1236-x, Fig. 5b) use the plot to relate host and
microbial measures within participants.

Up to six subjects are told apart by colour. With more, the points are
grey, those of subjects with a single sample fainter, and the lines are
drawn on top in one colour.

## References

Bakdash JZ, Marusich LR (2017). Repeated measures correlation.
*Frontiers in Psychology* 8:456.

## Examples

``` r
# Diversity against the relative abundance of a genus within subjects
data("hitchip1006", package = "miaTime")
tse <- hitchip1006
# Some profiles are stored twice; keep the first copy
tse <- tse[, !duplicated(t(SummarizedExperiment::assay(tse, "counts")))]
tse <- mia::transformAssay(tse, method = "relabundance")
plotRmcorr(tse, x.var = "Bacteroides vulgatus et rel.",
    y.var = "diversity", group = "subject",
    assay.type = "relabundance") +
    ggplot2::labs(x = "relative abundance of Bacteroides vulgatus et rel.")


# Two species within three bioreactors, sampled three times a day. The
# samples follow each other closely, so they are not independent: the
# p-value is far too small and the interval too narrow
data("minimalgut", package = "miaTime")
tse <- mia::transformAssay(minimalgut, method = "clr", pseudocount = 1)
plotRmcorr(tse, x.var = rownames(tse)[1L], y.var = rownames(tse)[2L],
    group = "StudyIdentifier", assay.type = "clr") +
    ggplot2::labs(x = "Akkermansia muciniphila (clr)",
        y = "Bacteroides xylanisolvens (clr)", colour = "bioreactor")
```
