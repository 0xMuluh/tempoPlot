library(SummarizedExperiment)
library(SingleCellExperiment)
library(ggplot2)

data("hitchip1006", package = "miaTime")
# Subjects sampled five times, without the profiles that are stored twice.
x <- hitchip1006[, !duplicated(t(assay(hitchip1006, "counts")))]
x <- x[, x$subject %in% names(which(table(x$subject) == 5))]
x$subject <- droplevels(x$subject)
pca <- prcomp(t(log1p(assay(x, "counts"))))$x[, 1:3]
reducedDim(x, "PCA") <- pca
n_subjects <- nlevels(x$subject)
ord <- order(x$subject, x$time)

test_that("plotPath checks its arguments", {
    expect_error(plotPath(x, "time", "subject"), "either")
    expect_error(plotPath(x, "time", "subject", dimred = "PCA",
        x.var = "diversity", y.var = "time"), "either")
    expect_error(plotPath(x, "time", "subject", x.var = "diversity"),
        "either")
    expect_error(plotPath(x, "time", "subject", dimred = "MDS"),
        "reducedDimNames")
    expect_error(plotPath(x, "time", "subject", dimred = "PCA",
        ncomponents = 3), "2 components")
    expect_error(plotPath(x, "time", "subject", dimred = "PCA",
        ncomponents = c(1, 9)), "2 components")
    expect_error(plotPath(x, "time", "subject", x.var = "missing",
        y.var = "diversity"), "'x.var' was not found")
    expect_error(plotPath(x, "time", "subject", dimred = "PCA",
        arrows = "yes"), "'arrows'")
    expect_error(plotPath(x, "time", "subject", x.var = rownames(x)[1L],
        y.var = "diversity", assay.type = "clr"),
        "'assay.type' must be one of assayNames")
})

test_that("plotPath joins each subject's samples in time order", {
    p <- plotPath(x, "time", "subject", dimred = "PCA")
    ld <- layer_data(p, 1L)
    expect_length(unique(ld$group), n_subjects)
    expect_equal(ld$x, unname(pca[ord, 1L]))
    expect_equal(ld$y, unname(pca[ord, 2L]))
    expect_identical(get_labs(p)$x, "PCA 1")
    expect_false(is.null(p$layers[[1L]]$geom_params$arrow))
    expect_identical(p$coordinates$ratio, 1)

    p <- plotPath(x, "time", "subject", dimred = "PCA",
        ncomponents = c("PC3", "PC2"), arrows = FALSE)
    ld <- layer_data(p, 1L)
    expect_equal(ld$x, unname(pca[ord, 3L]))
    expect_equal(ld$y, unname(pca[ord, 2L]))
    expect_null(p$layers[[1L]]$geom_params$arrow)
})

test_that("plotPath names ordination axes with their share of variance", {
    titles <- function(...) {
        labs <- get_labs(plotPath(x, "time", "subject", dimred = "PCA", ...))
        c(labs$x, labs$y)
    }
    expect_identical(titles(), c("PCA 1", "PCA 2"))
    # A share of the positive eigenvalues, whose sum is 10.
    attr(reducedDim(x, "PCA"), "eig") <- c(6, 3, 1, -2)
    expect_identical(titles(), c("PCA 1 (60%)", "PCA 2 (30%)"))
    expect_identical(titles(ncomponents = c("PC3", "PC2")),
        c("PCA 3 (10%)", "PCA 2 (30%)"))
    attr(reducedDim(x, "PCA"), "percentVar") <- c(45.4, 0.6, 0)
    expect_identical(titles(), c("PCA 1 (45%)", "PCA 2 (<1%)"))
    expect_identical(titles(ncomponents = c(1, 3)),
        c("PCA 1 (45%)", "PCA 3"))
    # A change or a lag plot has no share of the variance.
    expect_identical(titles(origin = "baseline"),
        c("change in PCA 1", "change in PCA 2"))
    expect_identical(titles(lag = 1),
        c("PCA 1 at a sample", "PCA 1, 1 sample later"))
    p <- plotPath(x, "time", "subject", x.var = "diversity",
        y.var = "time", origin = "baseline")
    expect_identical(get_labs(p)$x, "change in diversity")
})

test_that("plotPath reads the variance stored by mia and scater", {
    skip_if_not_installed("mia")
    y <- mia::addMDS(x, assay.type = "counts", method = "bray",
        name = "PCoA")
    eig <- attr(reducedDim(y, "PCoA"), "eig")
    expect_length(eig, ncol(x))
    share <- round(100 * eig[1:2] / sum(eig[eig > 0]))
    p <- plotPath(y, "time", "subject", dimred = "PCoA")
    expect_identical(get_labs(p)$x, paste0("PCoA 1 (", share[1L], "%)"))
    expect_identical(get_labs(p)$y, paste0("PCoA 2 (", share[2L], "%)"))

    skip_if_not_installed("scater")
    y <- suppressWarnings(scater::runPCA(x, assay.type = "counts",
        ncomponents = 2, name = "P"))
    percent <- round(attr(reducedDim(y, "P"), "percentVar"))
    expect_length(percent, 2L)
    p <- plotPath(y, "time", "subject", dimred = "P")
    expect_identical(get_labs(p)$x, paste0("P 1 (", percent[1L], "%)"))
})

test_that("plotPath plots two variables", {
    genus <- "Bacteroides vulgatus et rel."
    # Features come from counts by default, not from the first assay.
    assays(x) <- c(list(other = assay(x, "counts") * 0), as.list(assays(x)))
    p <- plotPath(x, "time", "subject", x.var = genus, y.var = "diversity",
        linewidth = 2)
    ld <- layer_data(p, 1L)
    expect_equal(ld$x, unname(assay(x, "counts")[genus, ord]))
    expect_equal(ld$y, x$diversity[ord])
    expect_true(all(ld$linewidth == 2))
    expect_identical(get_labs(p)$y, "diversity")
})

test_that("plotPath starts paths at zero with origin = 'baseline'", {
    ld <- layer_data(plotPath(x, "time", "subject", dimred = "PCA",
        origin = "baseline"), 1L)
    first <- !duplicated(ld$group)
    expect_equal(ld$x[first], rep(0, n_subjects))
    expect_equal(ld$y[first], rep(0, n_subjects))
    # Displacements from the first sample are kept.
    expect_equal(diff(ld$x)[!first[-1L]],
        diff(unname(pca[ord, 1L]))[!first[-1L]])
})

test_that("plotPath colours by a column and breaks paths at gaps", {
    p <- plotPath(x, "time", "subject", dimred = "PCA",
        colour.by = "subject")
    expect_length(unique(layer_data(p, 1L)$colour), n_subjects)
    p <- plotPath(x, "time", "subject", dimred = "PCA", colour.by = "sex")
    expect_setequal(layer_data(p, 1L)$colour, c("#0072B2", "#E69F00"))

    # A column may have the name of an aesthetic.
    x$colour <- x$sex
    p <- plotPath(x, "time", "subject", dimred = "PCA",
        colour.by = "colour")
    expect_setequal(layer_data(p, 1L)$colour, c("#0072B2", "#E69F00"))
    expect_identical(get_labs(p)$colour, "colour")

    gaps <- unlist(tapply(x$time, x$subject, function(t) diff(sort(t))))
    p <- plotPath(x, "time", "subject", dimred = "PCA", max.gap = 0.3)
    expect_length(unique(layer_data(p, 1L)$group),
        n_subjects + sum(gaps > 0.3))
})

test_that("plotPath breaks paths at visits without a sample", {
    x$visit <- factor(ave(x$time, x$subject, FUN = rank), levels = 1:5)
    gap <- x[, x$visit != "3"]
    p <- plotPath(gap, "visit", "subject", dimred = "PCA")
    expect_length(unique(layer_data(p, 1L)$group), 2L * n_subjects)
    # Lag pairs stay within paths: visits 1-2 and 4-5.
    p <- plotPath(gap, "visit", "subject", x.var = "diversity", lag = 1)
    expect_identical(nrow(p$data), 2L * n_subjects)
    p <- plotPath(gap, "visit", "subject", dimred = "PCA", max.gap = 2)
    expect_length(unique(layer_data(p, 1L)$group), n_subjects)
})

test_that("plotPath draws one path without group", {
    one <- x[, x$subject == x$subject[1L]]
    p <- plotPath(one, "time", dimred = "PCA", origin = "baseline")
    ld <- layer_data(p, 1L)
    expect_length(unique(ld$group), 1L)
    expect_equal(ld$x[1L], 0)
    p <- plotPath(one, "time", x.var = "diversity", lag = 1)
    expect_identical(nrow(p$data), ncol(one) - 1L)
})

test_that("plotPath checks centroids, field, lag and animate", {
    expect_error(plotPath(x, "time", "subject", dimred = "PCA",
        centroids = 1), "'centroids'")
    expect_error(plotPath(x, "time", "subject", dimred = "PCA",
        field = 0), "'field'")
    expect_error(plotPath(x, "time", "subject", dimred = "PCA",
        lag = 1, centroids = TRUE), "cannot be combined")
    expect_error(plotPath(x, "time", "subject", dimred = "PCA",
        group.by = "sex"), "use 'colour.by'")
})

test_that("plotPath draws mean paths per group and time", {
    x$visit <- factor(ave(x$time, x$subject, FUN = rank))
    p <- plotPath(x, "visit", "subject", dimred = "PCA",
        group.by = "sex", centroids = TRUE)
    cen <- p$layers[[3L]]$data
    pc <- SingleCellExperiment::reducedDim(x, "PCA")
    f1 <- x$sex == "female" & x$visit == "1"
    expect_equal(cen$.x[cen$.by == "female" & cen$.t == 1],
        mean(pc[f1, 1]))
    expect_true(all(layer_data(p, 1L)$alpha == 0.3))
    p <- plotPath(x, "visit", "subject", dimred = "PCA",
        centroids = TRUE)
    expect_setequal(p$layers[[3L]]$data$.t, seq_len(nlevels(x$visit)))
    # Times that no two subjects share give no mean path.
    x$own <- seq_len(ncol(x))
    expect_warning(plotPath(x, "own", "subject", dimred = "PCA",
        centroids = TRUE), "so 'centroids' summarise single samples")
})

test_that("plotPath colours paths and mean paths by group.by", {
    x$visit <- factor(ave(x$time, x$subject, FUN = rank))
    # The order of the levels sets the colours.
    x$arm <- factor(x$sex, levels = c("male", "female"))
    p <- plotPath(x, "visit", "subject", dimred = "PCA",
        group.by = "arm", centroids = TRUE)
    colours <- c(male = "#0072B2", female = "#E69F00")
    ld <- layer_data(p, 1L)
    expect_identical(ld$colour,
        unname(colours[as.character(x$arm[ord])]))
    expect_true(all(ld$alpha == 0.3))
    ld <- layer_data(p, 3L)
    expect_identical(ld$colour,
        unname(colours[as.character(p$layers[[3L]]$data$.by)]))
    expect_true(all(ld$linewidth == 1.2))
    expect_identical(get_labs(p)$colour, "arm")
    expect_identical(get_guide_data(p, "colour")$.label,
        c("male", "female"))

    # The same column twice is no other colour.
    p <- plotPath(x, "visit", "subject", dimred = "PCA",
        colour.by = "arm", group.by = "arm", centroids = TRUE)
    expect_setequal(layer_data(p, 3L)$colour, colours)

    # Another column colours the paths; mean paths differ by line type.
    p <- plotPath(x, "visit", "subject", dimred = "PCA",
        colour.by = "subject", group.by = "arm", centroids = TRUE)
    expect_length(unique(layer_data(p, 1L)$colour), n_subjects)
    ld <- layer_data(p, 3L)
    expect_identical(unique(ld$colour), "black")
    expect_length(unique(ld$linetype), 2L)
    expect_identical(get_labs(p)$linetype, "arm")
})

test_that("plotPath leaves out samples without a group", {
    x$visit <- factor(ave(x$time, x$subject, FUN = rank))
    x$arm <- as.character(x$sex)
    lost <- x$subject == levels(x$subject)[1L]
    x$arm[lost] <- NA
    expect_message(p <- plotPath(x, "visit", "subject", dimred = "PCA",
        group.by = "arm", centroids = TRUE),
        paste("Removed", sum(lost), "samples with a missing 'arm'."))
    expect_identical(nrow(p$data), sum(!lost))
    expect_false(anyNA(p$layers[[3L]]$data$.by))
})

test_that("plotPath draws a movement field", {
    p <- plotPath(x, "time", "subject", dimred = "PCA", field = 1)
    move <- p$layers[[3L]]$data
    # One cell: the mean of all steps within subjects.
    pc <- SingleCellExperiment::reducedDim(x, "PCA")[, 1]
    ord <- order(x$subject, x$time)
    s <- x$subject[ord]
    same <- s[-1L] == s[-length(s)]
    d <- diff(pc[ord])[same]
    expect_identical(nrow(move), 1L)
    expect_equal(move$.dx, mean(d))
    # The arrow starts at the mean position of the samples that move.
    start <- mean(pc[ord][-length(s)][same])
    ld <- layer_data(p, 3L)
    expect_equal(ld$x, start)
    expect_equal(ld$xend, start + mean(d))
})

test_that("plotPath draws lag plots", {
    p <- plotPath(x, "time", "subject", x.var = "diversity", lag = 1)
    ord <- order(x$subject, x$time)
    s <- x$subject[ord]
    v <- x$diversity[ord]
    keep <- s[-1L] == s[-length(s)]
    expect_equal(sort(p$data$.later), sort(v[-1L][keep]))
    expect_identical(class(p$layers[[1L]]$geom)[1L], "GeomAbline")
    expect_error(plotPath(x, "time", "subject", x.var = "diversity",
        lag = 50), "more than 'lag'")
})

test_that("plotPath animates over time", {
    skip_if_not_installed("gganimate")
    p <- plotPath(x, "time", "subject", dimred = "PCA", animate = TRUE)
    expect_s3_class(p, "gganim")
})
