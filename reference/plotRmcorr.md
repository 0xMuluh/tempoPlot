# Plot repeated-measures correlations

`plotRmcorr()` draws two variables of the same samples against each
other with one fitted line per subject. The lines share the common
within-subject slope, and the subtitle gives the repeated-measures
correlation with its 95% confidence interval. Several variables give a
heatmap of the correlation of each pair, such as genera by metabolites.

## Usage

``` r
plotRmcorr(x, ...)

# S4 method for class 'SummarizedExperiment'
plotRmcorr(
  x,
  x.var,
  y.var,
  group,
  assay.type = "counts",
  threshold = 0.05,
  p.adj.method = "fdr",
  ...
)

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
  [`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html),
  or for the heatmap to
  [`geom_tile`](https://ggplot2.tidyverse.org/reference/geom_tile.html).

- x.var, y.var:

  `Character scalar` or `character vector`. Variables on the x and y
  axes: columns of `colData(x)`, features of `assay.type`, or
  `"<dimred>:<component>"`. If either has several names, a heatmap has
  the variables of `x.var` in columns and those of `y.var` in rows, in
  the order given. Long names are easier to read in rows.

- group:

  `Character scalar`. Specifies the column from `colData(x)` that
  identifies subjects.

- assay.type:

  `Character scalar`. Specifies the assay that holds features named in
  `x.var` or `y.var`. (Default: `"counts"`)

- threshold:

  `Numeric scalar`. In the heatmap, pairs with an adjusted p-value below
  this are marked with a dot. Not used for a single pair. (Default:
  `0.05`)

- p.adj.method:

  `Character scalar`. Adjustment of the p-values in the heatmap, one of
  [`p.adjust.methods`](https://rdrr.io/r/stats/p.adjust.html). Not used
  for a single pair. (Default: `"fdr"`, Benjamini-Hochberg)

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

## Heatmap of several variables

Each tile is the correlation described above, computed for its pair
alone from the samples with both values, so pairs can rest on different
samples. The colours run from -1 to 1 in every plot, light grey at zero.
The caption gives the numbers of subjects with at least two such samples
and the error degrees of freedom, \\(L - N - 1\\). These, not the number
of samples, say how much a tile can be trusted: with few of them, strong
colours arise by chance.

Pairs that cannot be computed are dark grey: a variable that is constant
within all subjects, such as the age at enrolment, infinite values, such
as the logarithm of zero, or no error degree of freedom because too few
samples are repeated. The caption gives their number. A variable with
itself is left blank.

The p-values are adjusted over all pairs that were computed in the plot,
and the caption gives their number. A pair that is there twice, as a-b
and b-a, counts once in both numbers. The adjustment knows only the
pairs in the plot: if they were chosen from more variables because they
correlate, it is too weak. It does not repair p-values that are too
small because of serial correlation.

The correlation is linear, so skewed abundances and concentrations are
better given as logarithms or log ratios. Two variables that both rise
or fall with time, such as with the age of infants, correlate within
subjects without any other link. The heatmap shows neither the points
behind a tile nor whether subjects differ in slope; draw a pair of
interest alone to see them. Laursen et al. (2023, Fig. 4) show bacteria
and metabolites of infants in this way, with false discovery rates.

## References

Bakdash JZ, Marusich LR (2017). Repeated measures correlation.
*Frontiers in Psychology* 8:456.

Laursen MF, Sinha AK, Pedersen M, Roager HM (2023). Key bacterial taxa
determine longitudinal dynamics of aromatic amino acid catabolism in
infants' gut. *Gut Microbes* 15(1):2221426.
[doi:10.1080/19490976.2023.2221426](https://doi.org/10.1080/19490976.2023.2221426)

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


# The 15 most abundant genera against three short-chain fatty acids in the
# stool of people sampled in three seasons. The correlations are weak, and
# none is significant after adjustment
data("Kumaraswamy2024", package = "miaTime")
tse <- mia::transformAssay(Kumaraswamy2024, assay.type = "signal",
    method = "clr")
scfa <- SummarizedExperiment::assay(
    SingleCellExperiment::altExp(tse, "scfa"))
SummarizedExperiment::colData(tse) <- cbind(
    SummarizedExperiment::colData(tse),
    S4Vectors::DataFrame(log10(t(scfa))))
plotRmcorr(tse, x.var = rownames(scfa),
    y.var = mia::getTop(tse, top = 15, assay.type = "signal"),
    group = "subject", assay.type = "clr")


# Invented data: 12 subjects with five samples each. Metabolites 1 to 3
# follow genera 1 to 3; age is constant within subjects
set.seed(1)
subject <- rep(seq_len(12), each = 5)
genera <- matrix(rnorm(8 * 60), 8)
metabolites <- genera[1:4, ] * c(1, -1, 0.5, 0) + rnorm(4 * 60)
values <- rbind(genera, metabolites)
rownames(values) <- c(paste("genus", 1:8), paste("metabolite", 1:4))
toy <- SummarizedExperiment::SummarizedExperiment(
    assays = list(log = values),
    colData = S4Vectors::DataFrame(subject, age = 20 + subject))
plotRmcorr(toy, x.var = c(paste("metabolite", 1:4), "age"),
    y.var = paste("genus", 1:8), group = "subject", assay.type = "log") +
    ggplot2::labs(title = "Invented data")


# The same names in both arguments give every pair among them, here for
# some of the invented variables
vars <- c(paste("genus", 1:4), paste("metabolite", 1:4), "age")
plotRmcorr(toy, x.var = vars, y.var = vars, group = "subject",
    assay.type = "log") +
    ggplot2::labs(title = "Invented data")
```
