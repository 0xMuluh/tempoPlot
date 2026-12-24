library(SummarizedExperiment)
library(SingleCellExperiment)
library(MultiAssayExperiment)

sce <- SingleCellExperiment(
    assays = list(counts = matrix(c(0, 1, 2, 3, 0, 5), 2L,
        dimnames = list(c("f1", "f2"), c("s1", "s2", "s3")))),
    colData = DataFrame(id = c("a", "a", "b")),
    reducedDims = list(PCoA = matrix(1:9, 3L,
        dimnames = list(NULL, c("PC1", "PC2", "PC3")))))

test_that(".get_assay returns the named assay as a matrix", {
    expect_identical(.get_assay(sce, "counts"), assay(sce, "counts"))
    for (bad in list("none", NULL, 1L, c("counts", "counts"))) {
        expect_error(.get_assay(sce, bad),
            "'assay.type' must be one of assayNames\\(x\\)")
    }
})

test_that(".get_assay reads rows before the assay is made dense", {
    expect_identical(.get_assay(sce, "counts", rows = "f2"),
        assay(sce, "counts")["f2", , drop = FALSE])
    sparse <- sce
    assay(sparse, "counts") <- as(assay(sce, "counts"), "CsparseMatrix")
    expect_s4_class(assay(sparse, "counts"), "dgCMatrix")
    expect_equal(.get_assay(sparse, "counts", rows = c("f2", "f1")),
        assay(sce, "counts")[c("f2", "f1"), ])
    # f1 has mean 2/3 and f2 mean 3.
    expect_identical(.select_features(assay(sparse, "counts"), NULL, 1),
        "f2")
})

test_that(".select_features needs unique names of the selected rows", {
    m <- matrix(c(9, 5, 5, 1), 4L, dimnames = list(c("a", "b", "b", "c"),
        NULL))
    expect_error(.select_features(m, NULL, 2),
        "'b' is used by 2 rows of 'x'; use rownames(x) <- make.unique",
        fixed = TRUE)
    expect_error(.select_features(m, "b", NULL), "'b' is used by 2 rows")
    # Duplicates that are not drawn do not matter.
    expect_identical(.select_features(m, NULL, 1), "a")
    expect_identical(.select_features(m, c("c", "c", "a"), NULL),
        c("c", "a"))
    for (bad in list(NULL, c("", "b", "d", "c"), c(NA, "b", "d", "c"))) {
        rownames(m) <- bad
        expect_error(.select_features(m, NULL, 2), "rows without a name")
    }
    # More rows than one block of .row_means().
    m <- matrix(as.numeric(c(1:2500, 2500:1)), 2500L)
    m[7L, 1L] <- NA
    expect_equal(.row_means(m), rowMeans(m, na.rm = TRUE))
})

test_that(".group_factor keeps level order and counts missing values", {
    x <- sce
    x$arm <- factor(c("Placebo", "Low", NA),
        levels = c("Placebo", "Low", "High"))
    expect_message(f <- .group_factor(x, "arm"),
        "Removed 1 samples with a missing 'arm'.", fixed = TRUE)
    expect_identical(f, factor(c("Placebo", "Low", NA),
        levels = c("Placebo", "Low")))
    x$dose <- c(10, 2, 2)
    expect_no_message(f <- .group_factor(x, "dose"))
    expect_identical(levels(f), c("2", "10"))
    expect_error(.group_factor(x, "none"), "'group.by'")
    expect_error(.group_factor(x, "none", "facet.by"), "'facet.by'")
})

# Four subjects at two times, in arms with levels that are not sorted.
arms <- SummarizedExperiment(
    assays = list(counts = matrix(c(1, 3, 5, 7, 2, 4, 6, NA), 1L,
        dimnames = list("f", NULL))),
    colData = DataFrame(id = rep(c("a", "b", "c", "d"), 2),
        t = rep(c(0, 1), each = 4),
        arm = factor(rep(c("Placebo", "Placebo", "Low", "Low"), 2),
            levels = c("Placebo", "Low"))))
arm_table <- function(x, ...) .feature_table(x, "t", "id", "counts", NULL,
    1, level = "group", ...)

test_that(".feature_table averages the samples that have a value", {
    df <- arm_table(arms, group.by = "arm")
    expect_identical(levels(df$.panel), c("Placebo", "Low"))
    expect_equal(df$.value[df$.panel == "Low"], c(6, 6))
    expect_equal(df$.value[df$.panel == "Placebo"], c(2, 3))
    # Every value missing gives NA, not NaN.
    assay(arms)[1L, 7L] <- NA
    df <- arm_table(arms, group.by = "arm")
    expect_identical(df$.value[df$.panel == "Low"], c(6, NA))
    # Samples without an arm are left out with a message.
    arms$arm[1L] <- NA
    expect_message(df <- arm_table(arms, group.by = "arm"), "Removed 1")
    expect_equal(df$.value[df$.panel == "Placebo"], c(3, 3))
})

test_that(".feature_table gives the same table for a sparse assay", {
    sparse <- arms
    assay(sparse) <- as(assay(arms), "CsparseMatrix")
    expect_equal(arm_table(sparse, group.by = "arm"),
        arm_table(arms, group.by = "arm"))
})

test_that("means of single samples and many panels warn", {
    msg <- "Most times have a single sample, so the group means"
    expect_warning(.single_sample_means(c(1, 2, 3, 3)), msg)
    expect_no_warning(.single_sample_means(c(1, 1, 2, 2)))
    expect_warning(.single_sample_means(c(1, 1, 2, 2), c("x", "y")), msg)
    expect_no_warning(.single_sample_means(factor(1:4)))
    expect_no_warning(arm_table(arms))
    arms$t <- seq_len(8)
    expect_warning(arm_table(arms), msg)
    # A single series has nothing to average.
    expect_no_warning(.feature_table(arms, "t", NULL, "counts", NULL, 1,
        level = "group"))

    expect_no_warning(.check_panels(50L, "fewer"))
    expect_warning(.check_panels(51L, "level = \"group\""),
        "51 panels are too small to read; use level = \"group\".",
        fixed = TRUE)
    many <- arms[, rep(1:2, 51)]
    many$id <- rep(1:51, each = 2)
    many$t <- rep(1:2, 51)
    expect_warning(.feature_table(many, "t", "id", "counts", NULL, 1),
        "51 panels")
})

test_that("presence and empty samples are checked", {
    m <- matrix(c(-1, 0, 2, NA), 2L)
    expect_error(.present(m),
        "Presence above 'detection' = 0 needs non-negative abundances")
    expect_identical(.present(m, 1), m > 1)
    expect_silent(.check_nonnegative(matrix(c(0, NA, 2)), "x"))

    m <- matrix(c(1, 2, 0, 0, 1, NA), 2L,
        dimnames = list(NULL, c("a", "b", "c")))
    expect_message(kept <- .drop_empty_samples(m),
        "Removed 2 samples with a total of zero or NA.", fixed = TRUE)
    expect_identical(kept, m[, "a", drop = FALSE])
    expect_message(x <- .drop_empty_samples(m, sce), "Removed 2")
    expect_identical(colnames(x), "s1")
    expect_no_message(.drop_empty_samples(m[, "a", drop = FALSE]))
})

test_that(".check_column names the argument for a fixed colour", {
    colour.by <- "red"
    expect_error(.check_column(sce, colour.by),
        "one column name of colData(x); for one fixed colour use color = ",
        fixed = TRUE)
    group.by <- "red"
    expect_error(.check_column(sce, group.by),
        "'group.by' must be NULL or one column name of colData(x).",
        fixed = TRUE)
})

test_that(".require_column accepts one colData column and names the arg", {
    expect_no_error(.require_column(sce, "id"))
    group <- NULL
    expect_error(.require_column(sce, group),
        "'group' must be one column name of colData\\(x\\)")
    expect_error(.require_column(sce, "none", "state.col"), "'state.col'")
    expect_error(.require_column(sce, c("id", "id"), "group"), "'group'")
})

test_that(".get_reduced_dim takes a count or a vector of components", {
    rd <- .get_reduced_dim(sce, "PCoA", 2)
    expect_identical(colnames(rd), c("PCoA:1", "PCoA:2"))
    expect_equal(unname(rd), cbind(1:3, 4:6))
    rd <- .get_reduced_dim(sce, "PCoA", c(3, 1), n = 2L)
    expect_equal(unname(rd), cbind(7:9, 1:3))
    rd <- .get_reduced_dim(sce, "PCoA", c("PC2", "PC3"))
    expect_equal(unname(rd), cbind(4:6, 7:9))
    expect_identical(dim(.get_reduced_dim(sce, "PCoA", 3)), c(3L, 3L))
})

test_that(".get_reduced_dim errors on wrong dimred or components", {
    msg <- "'dimred' must be one of reducedDimNames"
    expect_error(.get_reduced_dim(sce, "none", c(1, 2)), msg)
    expect_error(.get_reduced_dim(sce, NULL, c(1, 2)), msg)
    expect_error(.get_reduced_dim(as(sce, "SummarizedExperiment"), "PCoA",
        c(1, 2)), msg)
    expect_error(.get_reduced_dim(sce, "PCoA", c(1, 4)), "'ncomponents'")
    expect_error(.get_reduced_dim(sce, "PCoA", 3, n = 2L), "select 2")
    expect_error(.get_reduced_dim(sce, "none", c(1, 2), arg = "dimred2"),
        "'dimred2'")
})

test_that(".primary_names maps experiment columns to primary samples", {
    e <- function(cols) SummarizedExperiment(
        assays = list(counts = matrix(0, 1L, length(cols),
            dimnames = list("f1", cols))))
    mae <- MultiAssayExperiment(
        experiments = ExperimentList(a = e(c("a1", "a2", "a3")),
            b = e(c("b3", "b1"))),
        colData = DataFrame(row.names = c("p1", "p2", "p3")),
        sampleMap = DataFrame(
            assay = factor(c("a", "a", "a", "b", "b")),
            primary = c("p1", "p2", "p3", "p1", "p3"),
            colname = c("a1", "a2", "a3", "b1", "b3")))
    expect_identical(.primary_names(mae, "a"), c("p1", "p2", "p3"))
    expect_identical(.primary_names(mae, "b"), c("p3", "p1"))
})

test_that(".next_in_subject pairs rows of the same subject", {
    ids <- c("a", "a", "b", "b", "b")
    expect_identical(.next_in_subject(ids), c(1L, 3L, 4L))
    expect_identical(.next_in_subject(ids, lag = 2L), 3L)
    expect_identical(.next_in_subject(c("a", NA, NA, "b")), integer(0))
    expect_identical(.next_in_subject(c("a", "a", NA)), 1L)
    expect_identical(.next_in_subject("a"), integer(0))
    expect_identical(.next_in_subject(character(0)), integer(0))
    # Pairs across a gap segment are skipped.
    expect_identical(.next_in_subject(ids, segment = c(1, 1, 1, 2, 2)),
        c(1L, 4L))
})

test_that(".check_flag and .check_number name the argument and range", {
    flag <- NA
    expect_error(.check_flag(flag), "'flag' must be TRUE or FALSE.",
        fixed = TRUE)
    expect_silent(.check_flag(FALSE))
    n <- 0
    expect_silent(.check_number(n, 0))
    expect_error(.check_number(n, 1),
        "'n' must be a single number of at least 1.", fixed = TRUE)
    expect_error(.check_number(n, 0, open = TRUE, null = TRUE),
        "'n' must be NULL or a single number above 0.", fixed = TRUE)
    expect_silent(.check_number(NULL, null = TRUE))
    expect_error(.check_number(n, 0, 1, open = TRUE),
        "'n' must be a single number in (0, 1].", fixed = TRUE)
    expect_silent(.check_number(1, 0, 1, open = TRUE))
    for (bad in list("a", c(1, 2), NA_real_, NULL)) {
        expect_error(.check_number(bad, arg = "x"),
            "'x' must be a single number.", fixed = TRUE)
    }
})

test_that(".present counts values above detection", {
    m <- matrix(c(0, 1, 2, NA), 2L)
    expect_identical(.present(m), m > 0)
    expect_identical(.present(m, 1), matrix(c(FALSE, FALSE, TRUE, NA), 2L))
    for (bad in list("a", c(1, 2), NA_real_, NULL)) {
        expect_error(.present(m, bad), "'detection' must be a single number")
    }
})

test_that(".tile_edges reaches halfway to neighbours, visits +-0.5", {
    expect_identical(.tile_edges(c(0, 1, 3)),
        list(lower = c(-0.5, 0.5, 2), upper = c(0.5, 2, 4)))
    expect_identical(.tile_edges(c(1, 2, 4), visit = TRUE),
        list(lower = c(0.5, 1.5, 3.5), upper = c(1.5, 2.5, 4.5)))
    expect_identical(.tile_edges(5), list(lower = 4.5, upper = 5.5))
    # A single time takes the median width of the other panels.
    expect_identical(.tile_edges(5, width = c(2, 4, 10)),
        list(lower = 3, upper = 7))
    expect_identical(.tile_edges(5, TRUE, width = 4),
        list(lower = 4.5, upper = 5.5))
})

test_that(".check_table_columns checks required and optional columns", {
    df <- data.frame(a = 1, b = 2)
    expect_silent(.check_table_columns(df, a.col = "a", b.col = NULL))
    expect_error(.check_table_columns(df, a.col = "z"),
        "'a.col' must be NULL or one column name of 'x'.", fixed = TRUE)
    expect_error(.check_table_columns(df, a.col = NULL, null = FALSE),
        "'a.col' must be one column name of 'x'.", fixed = TRUE)
    expect_error(.check_table_columns(df, a.col = c("a", "b"), null = FALSE),
        "'a.col'")
})
