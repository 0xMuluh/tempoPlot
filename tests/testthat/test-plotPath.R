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

# Subject a at times 1 to 5, b at 1 to 3, and 40 other subjects once. The
# sample of a at time 3 and the 40 others are the reference: 41 samples.
z <- qnorm(ppoints(40))
near <- SingleCellExperiment(
    assays = list(counts = matrix(1, 1L, 48L,
        dimnames = list("f", paste0("c", 1:48)))),
    colData = DataFrame(
        id = c(rep("a", 5L), rep("b", 3L), paste0("r", 1:40)),
        t = c(1:5, 1:3, rep(1, 40L)),
        healthy = rep(c(FALSE, TRUE, FALSE, TRUE), c(2L, 1L, 5L, 40L))),
    reducedDims = list(PCA = cbind(
        c(3, 2, 0, 1, 0.5, -2, -3, -1, z),
        c(1, 2, 0, 3, 0.5, -2, 1, -1, z[(seq_len(40L) * 7L) %% 41L]))))
reference <- function(x = near, ..., time.col = "t", group = "id") {
    plotPath(x, time.col, group, dimred = "PCA", reference = "healthy", ...)
}
geoms_of <- function(p) {
    vapply(p$layers, function(l) class(l$geom)[1L], character(1L),
        USE.NAMES = FALSE)
}
# Whether the points (x, y) are inside the region: the number of its edges
# to the right of a point is odd.
inside <- function(x, y, region) {
    edges <- do.call(rbind, lapply(split(region, region$.piece),
        function(r) {
            i <- c(seq_len(nrow(r))[-1L], 1L)
            data.frame(x1 = r$.x, y1 = r$.y, x2 = r$.x[i], y2 = r$.y[i])
        }))
    vapply(seq_along(x), function(k) {
        e <- edges[(edges$y1 > y[k]) != (edges$y2 > y[k]), ]
        at <- e$x1 + (y[k] - e$y1) / (e$y2 - e$y1) * (e$x2 - e$x1)
        sum(at > x[k]) %% 2 == 1
    }, logical(1L))
}

test_that("reference: arguments are checked", {
    expect_error(plotPath(near, "t", "id", dimred = "PCA",
        reference = "none"), "'reference' must be NULL or one column name")
    near$text <- "yes"
    expect_error(plotPath(near, "t", "id", dimred = "PCA",
        reference = "text"), "must be a logical column .* is character")
    lost <- near
    lost$healthy[1:2] <- NA
    expect_error(reference(lost), "NA values; 2 of 48 samples have none")
    lost$healthy <- TRUE
    expect_error(reference(lost), "is TRUE for all samples")
    lost$healthy <- FALSE
    expect_error(reference(lost), "is FALSE for all samples")
    expect_error(reference(lag = 1), "cannot be combined with 'lag'")
    expect_error(reference(origin = "baseline"), "or 'origin'")
})

test_that("reference: samples are a grey background, not a path", {
    expect_no_message(p <- reference(colour.by = "id"))
    expect_identical(geoms_of(p),
        c("GeomPoint", "GeomPolygon", "GeomPath", "GeomPoint"))
    pc <- unname(reducedDim(near, "PCA"))
    ld <- layer_data(p, 1L)
    expect_equal(ld$x, pc[near$healthy, 1L])
    expect_equal(ld$y, pc[near$healthy, 2L])
    expect_identical(unique(ld$fill), "grey70")
    # The path of a breaks at its reference sample: a, a and b.
    ld <- layer_data(p, 3L)
    expect_equal(ld$x, pc[!near$healthy, 1L])
    expect_identical(lengths(split(ld$x, ld$group), use.names = FALSE),
        c(2L, 3L, 2L))
    expect_setequal(ld$colour, c("#0072B2", "#E69F00"))
    # One key for points and region, with the numbers.
    expect_identical(get_guide_data(p, "fill")$.label,
        "41 samples of 41 subjects, 90% in the region")
    expect_identical(get_labs(p)$fill, "healthy")
})

test_that("reference: a path breaks at reference samples of its subject", {
    pieces <- function(p) {
        ld <- layer_data(p, 3L)
        lengths(split(ld$x, ld$group), use.names = FALSE)
    }
    # a before its reference sample at time 3, b, and a after it.
    near$date <- as.Date("2026-01-01") + near$t
    near$visit <- factor(near$t, levels = 1:5)
    expect_identical(pieces(reference(near, time.col = "date")),
        c(2L, 3L, 2L))
    expect_identical(pieces(reference(near, time.col = "visit")),
        c(2L, 3L, 2L))
    # With the reference sample at time 2, where a has another sample, a
    # breaks before that sample, whatever the order of the columns.
    near$t[3L] <- 2
    expect_identical(pieces(reference(near)), c(1L, 3L, 3L))
    expect_identical(pieces(reference(near[, 48:1])), c(1L, 3L, 3L))
})

test_that("reference: the region holds 90% of the samples", {
    p <- reference()
    region <- p$layers[[2L]]$data
    pc <- reducedDim(near, "PCA")[near$healthy, ]
    # 0.9 x 41 = 36.9, so 37 samples are inside.
    expect_identical(sum(inside(pc[, 1L], pc[, 2L], region)), 37L)
    # Two groups of samples far apart have a region each.
    v <- rep(c(0, 100), each = 20L) + rep(seq(-1, 1, length.out = 20L), 2L)
    region <- .density_region(v, rev(v), 0.9)
    expect_length(unique(region$.piece), 2L)
    # The region ends at the data, here at zero, or goes around them.
    y <- rep(c(0, 0, 0, 1, 5), 8L)
    region <- .density_region(seq_len(40L), y, 0.9)
    expect_equal(min(region$.y), 0)
    expect_gte(min(region$.x), 1)
    region <- .density_region(seq_len(40L), y, 0.9, cut = FALSE)
    expect_lt(min(region$.y), 0)
    expect_gte(sum(inside(seq_len(40L), y, region)), 36L)
    # The outline itself holds enough samples, also where the density
    # between the lines of the grid says otherwise.
    for (i in list(c(30, 89), c(50, 45), c(20, 7), c(40, 11))) {
        v <- qnorm(ppoints(i[1L], a = 0.5))
        w <- sin(i[2L] * seq_len(i[1L]))
        region <- .density_region(v, w, 0.9, cut = FALSE)
        expect_gte(sum(inside(v, w, region)), 0.9 * i[1L])
    }
    # The region of a narrow band stays near it: at none of the points at a
    # distance from the band, such as (10, 30), is a sample.
    band <- seq_len(200L) / 5
    region <- .density_region(band, band + rep(c(-1, 1), 100L), 0.9)
    expect_identical(inside(c(20, 10, 30), c(20, 30, 10), region),
        c(TRUE, FALSE, FALSE))
    expect_lt(max(abs(region$.x - region$.y)), 10)
    # No region around a line.
    expect_null(.density_region(seq_len(40L), rep(1, 40L), 0.9))
})

test_that("reference: few samples are points without a region", {
    # 20 of the first 27 samples are reference samples, 19 of the first 26.
    expect_no_message(p <- reference(near[, 1:27]))
    expect_identical(geoms_of(p)[2L], "GeomPolygon")
    expect_message(p <- reference(near[, 1:26]),
        "a region needs 20 samples, and 'healthy' has 19", fixed = TRUE)
    expect_identical(geoms_of(p), c("GeomPoint", "GeomPath", "GeomPoint"))
    expect_identical(get_guide_data(p, "fill")$.label,
        "19 samples of 19 subjects")
    reducedDim(near, "PCA")[near$healthy, 2L] <- 1
    expect_message(reference(near), "do not differ on both axes")
})

test_that("reference: samples need no time or subject", {
    near$t[near$healthy] <- NA
    near$id[near$healthy] <- NA
    p <- reference(near)
    expect_identical(get_guide_data(p, "fill")$.label,
        "41 samples, 90% in the region")
    expect_length(unique(layer_data(p, 3L)$group), 2L)
    # A path without group, over the samples of one subject.
    p <- reference(near[, near$healthy | 1:48 <= 5], group = NULL)
    expect_identical(get_guide_data(p, "fill")$.label,
        "41 samples, 90% in the region")
    # It is one piece: the reference samples may be of other subjects.
    ld <- layer_data(p, 3L)
    expect_equal(ld$x, c(3, 2, 1, 0.5))
    expect_length(unique(ld$group), 1L)
})

test_that("reference: axes, mean paths, fields and variables", {
    attr(reducedDim(near, "PCA"), "eig") <- c(6, 4)
    p <- reference(near)
    expect_identical(get_labs(p)$x, "PCA 1 (60%)")
    # Reference samples are in no mean and need no group.
    near$arm <- c(rep("u", 5L), rep("v", 3L), rep(NA, 40L))
    expect_no_message(p <- suppressWarnings(reference(near,
        group.by = "arm", centroids = TRUE)))
    cen <- p$layers[[5L]]$data
    expect_equal(cen$.x[cen$.by == "u"], c(3, 2, 1, 0.5))
    p <- reference(near, field = 1)
    # Steps of a from 1 to 2 and 4 to 5, and of b, not over time 3.
    expect_equal(p$layers[[5L]]$data$.dx, mean(c(-1, -0.5, -1, 2)))
    # Two columns of colData instead of an ordination; one has a gap.
    near$u <- reducedDim(near, "PCA")[, 1L]
    near$w <- reducedDim(near, "PCA")[, 2L]
    near$w[48L] <- NA
    expect_message(p <- plotPath(near, "t", "id", x.var = "u", y.var = "w",
        reference = "healthy"), "Left out 1 reference sample without")
    expect_identical(nrow(layer_data(p, 1L)), 40L)
    # The region is cut at the data for variables, not for an ordination.
    y <- rep(c(0, 0, 0, 1, 5), length.out = 41L)
    near$w[near$healthy] <- y
    reducedDim(near, "PCA")[near$healthy, 2L] <- y
    p <- plotPath(near, "t", "id", x.var = "u", y.var = "w",
        reference = "healthy")
    expect_equal(min(p$layers[[2L]]$data$.y), 0)
    expect_lt(min(reference(near)$layers[[2L]]$data$.y), 0)
})

test_that("reference: the background stands still in an animation", {
    skip_if_not_installed("gganimate")
    p <- reference(animate = TRUE)
    expect_s3_class(p, "gganim")
    expect_false(".t" %in% names(p$layers[[1L]]$data))
    dir <- tempfile("frames")
    dir.create(dir)
    files <- suppressMessages(gganimate::animate(p, nframes = 3,
        device = "png", renderer = gganimate::file_renderer(dir)))
    expect_length(files, 3L)
})
