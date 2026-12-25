library(SummarizedExperiment)
library(ggplot2)

# A sine with period 10 sampled unevenly.
set.seed(1)
t <- sort(runif(120, 0, 100))
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 120L)),
    colData = DataFrame(t = t, v = sin(2 * pi * t / 10),
        id = rep(c("a", "b"), 60), f = factor(seq_len(120))))

test_that("plotSpectrum checks its arguments", {
    expect_error(plotSpectrum(toy, "v", "f"), "numeric, Date or POSIXct")
    expect_error(plotSpectrum(toy[, 1:3], "v", "t"), "four or more")
    se <- toy
    rownames(se) <- "taxon"
    expect_error(plotSpectrum(se, "taxon", "t", assay.type = "clr"),
        "'assay.type' must be one of assayNames")
})

test_that("plotSpectrum finds the period of a sine", {
    df <- plotSpectrum(toy, "v", "t")$data
    expect_equal(df$frequency[which.max(df$power)], 0.1, tolerance = 0.05)
    p <- plotSpectrum(toy, "v", "t", group = "id")
    expect_identical(levels(p$data$.subject), c("a", "b"))
    expect_identical(p$labels$colour, "id")
    expect_setequal(layer_data(p)$colour, c("#0072B2", "#E69F00"))
    for (s in c("a", "b")) {
        d <- p$data[p$data$.subject == s, ]
        expect_equal(d$frequency[which.max(d$power)], 0.1,
            tolerance = 0.05)
    }
})

test_that("plotSpectrum gives Date frequencies per day", {
    days <- toy
    days$t <- as.Date("2020-01-01") + round(days$t)
    days <- days[, !duplicated(days$t)]
    df <- plotSpectrum(days, "v", "t")$data
    expect_equal(df$frequency[which.max(df$power)], 0.1, tolerance = 0.05)
})

test_that("plotSpectrum gives POSIXct frequencies per hour", {
    hours <- toy
    hours$t <- as.POSIXct("2020-01-01", tz = "UTC") + hours$t * 3600
    df <- plotSpectrum(hours, "v", "t")$data
    expect_equal(df$frequency[which.max(df$power)], 0.1, tolerance = 0.05)
})

test_that("plotSpectrum reads features from counts by default", {
    se <- toy
    assays(se) <- list(other = matrix(0, 1L, 120L),
        counts = matrix(se$v, 1L))
    rownames(se) <- "g"
    df <- plotSpectrum(se, "g", "t")$data
    expect_equal(df$frequency[which.max(df$power)], 0.1, tolerance = 0.05)
})

test_that("plotSpectrum fits a straight line on log-log axes", {
    p <- plotSpectrum(toy, "v", "t", group = "id", fit = "power")
    expect_s3_class(p$scales$get_scales("x")$trans, "transform")
    expect_s3_class(p$scales$get_scales("y")$trans, "transform")
    ld <- layer_data(p, 2L)
    # Solid fits on top of pale spectra.
    expect_true(all(ld$linetype %in% c("1", "solid")))
    expect_true(all(layer_data(p, 1L)$alpha == 0.3))
    for (s in c("a", "b")) {
        d <- p$data[p$data$.subject == s, ]
        b <- coef(lm(log10(power) ~ log10(frequency), d))[[2L]]
        fitted <- ld[ld$group == match(s, c("a", "b")), ]
        expect_equal(coef(lm(y ~ x, fitted))[[2L]], b)
        expect_match(p$labels$subtitle, sprintf("%s: slope %.2f", s, b),
            fixed = TRUE)
    }
    p <- plotSpectrum(toy, "v", "t", fit = "power")
    expect_match(p$labels$subtitle, "^slope -?[0-9.]+$")
    expect_true(all(layer_data(p, 2L)$colour == "black"))
    p <- plotSpectrum(toy, "v", "t", fit = "power", alpha = 0.8)
    expect_true(all(layer_data(p, 1L)$alpha == 0.8))
    expect_true(all(is.na(layer_data(plotSpectrum(toy, "v", "t"))$alpha)))
})

test_that(".lomb_scargle tapers by sample, and not below ten samples", {
    # Power as the sum of squares that a sine of frequency f explains.
    explained <- function(day, w, f) {
        fit <- lm(w ~ 0 + cos(2 * pi * f * day) + sin(2 * pi * f * day))
        sum(fitted(fit)^2) / (2 * var(w))
    }
    # Weights of stats::spec.taper() for the first tenth of the samples.
    ends <- list("9" = numeric(), "10" = 0.5,
        "50" = (1 - cos(pi * c(1, 3, 5, 7, 9) / 10)) / 2)
    set.seed(3)
    for (n in names(ends)) {
        day <- seq_len(as.integer(n))
        v <- rnorm(length(day))
        weight <- rep(1, length(day))
        m <- length(ends[[n]])
        weight[seq_len(m)] <- ends[[n]]
        weight <- pmin(weight, rev(weight))
        w <- unname(residuals(lm(v ~ day))) * weight
        spectrum <- .lomb_scargle(day, v)
        i <- c(20L, 100L, 150L)
        expect_equal(spectrum$power[i], vapply(spectrum$frequency[i],
            function(f) explained(day, w, f), numeric(1)))
    }
})

test_that("plotSpectrum leaves out constant and short series", {
    se <- toy
    se$v[se$id == "b"] <- 5
    expect_message(p <- plotSpectrum(se, "v", "t", group = "id",
        fit = "power"), "Removed 1 subjects with the same 'y'")
    expect_identical(levels(p$data$.subject), "a")
    expect_match(p$labels$subtitle, "^a: slope -?[0-9.]+$")
    expect_error(plotSpectrum(se[, se$id == "b"], "v", "t"),
        "with different values")
    few <- toy[, c(which(toy$id == "a"), which(toy$id == "b")[1:3])]
    expect_message(p <- plotSpectrum(few, "v", "t", group = "id"),
        "Removed 1 subjects with fewer than four samples")
    expect_identical(levels(p$data$.subject), "a")
    expect_no_message(plotSpectrum(toy, "v", "t", group = "id"))
})

test_that("plotSpectrum keeps the level order of the subjects", {
    se <- toy
    se$id <- factor(se$id, levels = c("b", "a"))
    p <- plotSpectrum(se, "v", "t", group = "id")
    expect_identical(levels(p$data$.subject), c("b", "a"))
    ld <- layer_data(p)
    expect_identical(unique(ld$colour[ld$group == 1L]), "#0072B2")
    expect_equal(ld$y[ld$group == 1L],
        p$data$power[p$data$.subject == "b"])
})

test_that("plotSpectrum summarises the slopes of many subjects", {
    guide <- function(p) p$scales$get_scales("colour")$guide
    se <- toy
    se$id <- rep(letters[1:7], length.out = 120)
    p <- plotSpectrum(se, "v", "t", group = "id", fit = "power")
    expect_identical(guide(p), "none")
    slope <- vapply(split(p$data, p$data$.subject), function(d)
        coef(lm(log10(power) ~ log10(frequency), d))[[2L]], numeric(1))
    expect_identical(p$labels$subtitle, sprintf(
        "slopes of 7 subjects: median %.2f, range %.2f to %.2f",
        median(slope), min(slope), max(slope)))
    expect_identical(guide(plotSpectrum(se, "v", "t", group = "id")),
        "none")
    se <- se[, se$id != "g"]
    p <- plotSpectrum(se, "v", "t", group = "id", fit = "power")
    expect_false(identical(guide(p), "none"))
    expect_match(p$labels$subtitle, "a: slope .*; f: slope ")
})
