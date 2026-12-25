# plotTransitionMatrix(layout = "visits")
library(SummarizedExperiment)
library(ggplot2)

# Two subjects at visits 1 to 4: s1 goes A, A, B; s2 goes B, NA, A, A.
toy <- SummarizedExperiment(
    assays = list(counts = matrix(1, 1L, 7L)),
    colData = DataFrame(
        id = c("s1", "s1", "s1", "s2", "s2", "s2", "s2"),
        t = c(1, 2, 3, 1, 2, 3, 4),
        v = factor(c(1, 2, 3, 1, 2, 3, 4)),
        state = c("A", "A", "B", "B", NA, "A", "A"),
        arm = c("x", "x", "x", "y", "y", "y", "y")))
visits <- function(x, ..., state.col = "state", time.col = "v",
        group = "id") {
    plotTransitionMatrix(x, state.col, time.col, group, layout = "visits",
        ...)
}

# What is drawn, one string per line or circle, sorted.
lines_of <- function(p, extra = NULL) {
    d <- p$layers[[1L]]$data
    sort(do.call(paste, c(unname(lapply(c(extra, ".visit", ".next", "from",
        "to", "n"), function(col) as.character(d[[col]]))), sep = " ")))
}
circles_of <- function(p, extra = NULL) {
    d <- p$layers[[2L]]$data
    sort(do.call(paste, unname(lapply(c(extra, ".visit", ".state", ".n"),
        function(col) as.character(d[[col]])))))
}

data("Kumaraswamy2024", package = "miaTime", envir = environment())
diet <- SummarizedExperiment(
    colData = colData(Kumaraswamy2024)[, c("subject", "timepoint", "cluster",
        "group")])
# Not the season: one subject was first sampled in autumn, last in summer.
diet$visit <- factor(diet$timepoint)
# Six of the subjects have a single sample, which gives a warning.
clusters <- function(..., x = diet) {
    suppressWarnings(visits(x, ..., state.col = "cluster",
        time.col = "visit", group = "subject"))
}

test_that("layout visits draws states at visits and moves between them", {
    p <- visits(toy)
    expect_identical(circles_of(p),
        c("1 A 1", "1 B 1", "2 A 1", "3 A 1", "3 B 1", "4 A 1"))
    # No line to or from the missing state of s2 at visit 2
    expect_identical(lines_of(p), c("1 2 A A 1", "2 3 A B 1", "3 4 A A 1"))
    expect_equal(p$layers[[1L]]$data$value, c(1, 1, 1))
    # Subjects with a state at each visit, in the lowest row
    n <- layer_data(p, 3L)
    expect_equal(n$label[order(n$x)], c(2, 1, 2, 1))
    expect_true(all(n$y == 1))
    # A stands above B, and lines run between the centres of the circles.
    d <- layer_data(p, 1L)
    d <- d[order(d$x), ]
    expect_equal(as.numeric(d$x), 1:3)
    expect_equal(as.numeric(d$xend), 2:4)
    expect_equal(as.numeric(d$y), c(3, 3, 3))
    expect_equal(as.numeric(d$yend), c(3, 2, 3))
    expect_identical(p$labels$x, "v")
    expect_identical(p$labels$y, "state")
})

test_that("layout visits counts subjects and shares of real data", {
    p <- clusters()
    expect_identical(circles_of(p), c("1 Cluster-B/R 36",
        "1 Cluster-P 40", "2 Cluster-B/R 31", "2 Cluster-P 39",
        "3 Cluster-B/R 30", "3 Cluster-P 38"))
    n <- layer_data(p, 3L)
    expect_equal(n$label[order(n$x)], c(76, 70, 68))
    d <- p$layers[[1L]]$data
    pick <- function(visit, from, to, col = "n") {
        d[[col]][d$.visit == visit & d$from == paste0("Cluster-", from) &
            d$to == paste0("Cluster-", to)]
    }
    first <- c(pick("1", "B/R", "B/R"), pick("1", "B/R", "P"),
        pick("1", "P", "B/R"), pick("1", "P", "P"))
    expect_equal(first, c(27, 5, 4, 32))
    second <- c(pick("2", "B/R", "B/R"), pick("2", "B/R", "P"),
        pick("2", "P", "B/R"), pick("2", "P", "P"))
    expect_equal(second, c(25, 3, 5, 33))
    # Of the 32 transitions from B/R at visit 1, not of the 36 subjects or
    # of all 68 transitions
    expect_equal(pick("1", "B/R", "P", "value"), 5 / 32)
    # Summed over the visits, the lines are the counts of the matrix.
    m <- suppressWarnings(plotTransitionMatrix(diet, "cluster", "visit",
        "subject", as.relative = FALSE))$data
    expect_equal(as.vector(tapply(d$n, list(d$from, d$to), sum)),
        as.vector(tapply(m$n, list(m$from, m$to), sum)))
    expect_equal(sum(d$n), 134)
})

test_that("widths and areas are proportional to the number of subjects", {
    old <- theme_set(theme_grey(11))
    on.exit(theme_set(old))
    p <- clusters()
    n <- p$layers[[1L]]$data$n
    expect_false(is.unsorted(rev(n)))
    expect_equal(layer_data(p, 1L)$linewidth, 5 * sqrt(33 / 40) * n / 33)
    expect_equal(layer_data(p, 2L)$size,
        10 * sqrt(p$layers[[2L]]$data$.n / 40))
    # Many rows have smaller circles: 50 mm over 20 states and the row n.
    many <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 40L)),
        colData = DataFrame(id = rep(1:20, 2L),
            v = factor(rep(1:2, each = 20L)), state = rep(LETTERS[1:20], 2L)))
    expect_equal(unique(layer_data(visits(many), 2L)$size), 50 / 21)
    # Many visits, and panels side by side, have smaller circles too: 60 mm
    # over 20 visits, and over three visits in each of three panels.
    long <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 40L)),
        colData = DataFrame(id = rep(1:2, each = 20L),
            v = factor(rep(1:20, 2L)), state = "A"))
    expect_equal(unique(layer_data(visits(long), 2L)$size), 60 / 20)
    wide <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 9L)),
        colData = DataFrame(id = rep(1:3, each = 3L),
            v = factor(rep(1:3, 3L)), state = "A",
            arm = rep(c("x", "y", "z"), each = 3L)))
    expect_equal(unique(layer_data(visits(wide, facet.by = "arm"), 2L)$size),
        60 / 3 / 3)
    # Legends have whole numbers from one.
    scales <- ggplot_build(p)$plot$scales
    for (aes in c("size", "linewidth")) {
        breaks <- scales$get_scales(aes)$get_breaks()
        breaks <- breaks[!is.na(breaks)]
        expect_identical(min(breaks), 1)
        expect_equal(breaks, round(breaks))
    }
})

test_that("a line of one subject can be seen beside a large one", {
    # Of 41 subjects in A, 40 stay and one goes to B.
    x <- SummarizedExperiment(assays = list(counts = matrix(1, 1L, 82L)),
        colData = DataFrame(id = rep(1:41, 2L),
            v = factor(rep(1:2, each = 41L)),
            state = rep(c("A", "B"), c(81L, 1L))))
    for (base in c(11, 7)) {
        old <- theme_set(theme_grey(base))
        p <- visits(x)
        d <- layer_data(p, 1L)
        theme_set(old)
        expect_equal(p$layers[[1L]]$data$n, c(40, 1))
        expect_equal(d$linewidth,
            c(5 * sqrt(40 / 41), 0.25) * base / 11)
        # Its share, 1 / 41, is not close to white.
        expect_lt(col2rgb(d$colour[2L])["red", ], 180)
    }
})

test_that("min.flow hides lines and reports how many", {
    text <- paste("1 of 8 lines, followed by fewer than 4 subjects (3 of",
        "134 transitions).")
    expect_message(p <- clusters(min.flow = 4), paste("Hid", text),
        fixed = TRUE)
    all <- clusters()
    expect_identical(nrow(p$layers[[1L]]$data), 7L)
    expect_equal(sum(p$layers[[1L]]$data$n), 131)
    # Circles and shares do not change.
    expect_identical(circles_of(p), circles_of(all))
    share <- function(p) {
        d <- p$layers[[1L]]$data
        d$value[d$.visit == "2" & d$from == d$to]
    }
    expect_equal(sort(share(p)), sort(c(25 / 28, 33 / 38)))
    caption <- strsplit(p$labels$caption, "\n")[[1L]]
    expect_identical(caption[3L], paste("Hidden:", text))
    expect_match(caption[1L], "n: subjects with a state")
    expect_match(caption[2L], "of all transitions from the same state")
    # Nothing can be hidden with the default, and zero is reported.
    expect_no_match(all$labels$caption, "Hidden")
    expect_no_message(p <- clusters(min.flow = 3))
    expect_match(p$labels$caption, "Hidden: 0 of 8 lines", fixed = TRUE)
    expect_error(clusters(min.flow = 34),
        "'min.flow' hides every line; the largest line has 33 subjects.",
        fixed = TRUE)
    expect_error(clusters(min.flow = 0), "'min.flow'")
    expect_warning(plotTransitionMatrix(toy, "state", "t", "id",
        min.flow = 2), "used only with layout")
})

test_that("layout visits without shares has one grey", {
    p <- clusters(as.relative = FALSE)
    expect_identical(unique(layer_data(p, 1L)$colour), "grey50")
    expect_null(p$scales$get_scales("colour"))
    expect_no_match(p$labels$caption, "Share")
    expect_equal(sum(p$layers[[1L]]$data$n), 134)
    p <- clusters(colour = "red", linetype = "dashed")
    expect_identical(unique(layer_data(p, 1L)$colour), "red")
    expect_identical(unique(layer_data(p, 1L)$linetype), "dashed")
    # Shares go from light to dark on a scale from 0 to 1.
    p <- clusters()
    expect_equal(p$scales$get_scales("colour")$limits, c(0, 1))
    grey <- col2rgb(layer_data(p, 1L)$colour)["red", ]
    share <- p$layers[[1L]]$data$value
    expect_false(is.unsorted(-grey[order(share)]))
    expect_gt(max(grey) - min(grey), 100)
})

test_that("layout visits splits panels by facet.by", {
    p <- visits(toy, facet.by = "arm")
    expect_identical(lines_of(p, "arm"),
        c("x 1 2 A A 1", "x 2 3 A B 1", "y 3 4 A A 1"))
    expect_identical(circles_of(p, "arm"), c("x 1 A 1", "x 2 A 1",
        "x 3 B 1", "y 1 B 1", "y 3 A 1", "y 4 A 1"))
    n <- layer_data(p, 3L)
    n <- n[order(n$PANEL, n$x), ]
    expect_equal(n$label, c(1, 1, 1, 0, 1, 0, 1, 1))
    # Shares within each diet group; panels in the order of the levels
    diet$group <- factor(diet$group, levels = c("D", "C", "B", "A"))
    p <- clusters(facet.by = "group", x = diet)
    d <- p$layers[[1L]]$data
    expect_equal(d$value[d$group == "D" & d$.visit == "1" &
        d$from == "Cluster-B/R" & d$to == "Cluster-P"], 2 / 8)
    expect_identical(as.character(ggplot_build(p)$layout$layout$group),
        c("D", "C", "B", "A"))
    # A subject has one panel; samples without a value are left out.
    toy$arm[3L] <- "z"
    expect_error(visits(toy, facet.by = "arm"),
        "'arm' changes within 1 subjects", fixed = TRUE)
    toy$arm[3L] <- NA
    expect_message(p <- visits(toy, facet.by = "arm"), "Removed 1 samples")
    expect_identical(lines_of(p, "arm"), c("x 1 2 A A 1", "y 3 4 A A 1"))
    expect_equal(sum(p$layers[[3L]]$data$.n), 5)
    toy$arm <- NA_character_
    expect_error(suppressMessages(visits(toy, facet.by = "arm")),
        "a state and a value of 'arm'")
})

test_that("layout visits joins neighbouring visits only", {
    # s1 misses visit 3 and visit 5 has no sample.
    toy$v <- factor(c(1, 2, 4, 1, 2, 3, 4), levels = 1:5)
    p <- visits(toy)
    expect_identical(lines_of(p), c("1 2 A A 1", "3 4 A A 1"))
    n <- layer_data(p, 3L)
    expect_equal(n$label[order(n$x)], c(2, 1, 1, 2, 0))
    expect_identical(layer_scales(p)$x$get_limits(), as.character(1:5))
    expect_identical(lines_of(visits(toy, max.gap = 1)), lines_of(p))
    expect_error(visits(toy, max.gap = 2), "'max.gap' must not be above 1")
    expect_error(visits(toy, max.gap = 0), "'max.gap'")
})

test_that("layout visits checks its input", {
    expect_error(visits(toy, time.col = "t"), "use factor(x", fixed = TRUE)
    # One subject is enough, one visit is not.
    one <- toy[, toy$id == "s1"]
    expect_identical(lines_of(visits(one)), c("1 2 A A 1", "2 3 A B 1"))
    expect_error(suppressWarnings(visits(toy[, toy$v == "1"])),
        "No subject has two consecutive samples")
    toy$v[2L] <- "1"
    expect_error(visits(toy), "duplicated")
})

test_that("states keep their order, with Other last and grey", {
    toy$state <- factor(c("Other", "B", "B", "A", NA, "Other", "A"),
        levels = c("Other", "B", "A", "unused"))
    p <- visits(toy)
    labels <- layer_scales(p)$y$get_labels()
    expect_identical(unname(as.character(labels)), c("n", "Other", "A", "B"))
    d <- layer_data(p, 2L)
    fill <- function(state) {
        unique(d$fill[p$layers[[2L]]$data$.state == state])
    }
    expect_identical(fill("Other"), "grey75")
    expect_identical(fill("B"), "#0072B2")
    expect_identical(fill("A"), "#E69F00")
    # Long names are broken.
    toy$state <- c("A", "A", "Faecalibacterium prausnitzii et rel.")[
        c(1, 2, 3, 3, 1, 1, 1)]
    labels <- as.character(layer_scales(visits(toy))$y$get_labels())
    expect_identical(labels[2L], "Faecalibacterium\nprausnitzii et rel.")
    # No word stands alone on the last line when it need not.
    expect_identical(tempoPlot:::.wrap_even(c("Ruminococcus obeum et rel.",
        "Type 1", "")), c("Ruminococcus\nobeum et rel.", "Type 1", ""))
})

test_that("layout visits does not depend on the order of the samples", {
    set.seed(1)
    p <- visits(toy[, sample(7L)])
    expect_identical(lines_of(p), lines_of(visits(toy)))
    expect_identical(circles_of(p), circles_of(visits(toy)))
    # Logical states work.
    toy$state <- toy$state == "A"
    expect_identical(lines_of(visits(toy)), c("1 2 TRUE TRUE 1",
        "2 3 TRUE FALSE 1", "3 4 TRUE TRUE 1"))
})

test_that("legends and caption of layout visits fit a column", {
    mm <- function(u) grid::convertUnit(sum(u), "mm", valueOnly = TRUE)
    for (page in list(c(183, 113, 11), c(89, 70, 7))) {
        old <- theme_set(theme_grey(page[3L]))
        grDevices::pdf(NULL, width = page[1L] / 25.4,
            height = page[2L] / 25.4)
        p <- suppressMessages(clusters(min.flow = 4))
        g <- ggplotGrob(p)
        part <- function(name) g$grobs[[which(g$layout$name == name)]]
        legend <- mm(part("guide-box-bottom")$widths)
        caption <- grid::convertWidth(grid::grobWidth(grid::textGrob(
            p$labels$caption, gp = grid::gpar(fontsize = 0.8 * page[3L]))),
            "mm", valueOnly = TRUE)
        grDevices::dev.off()
        theme_set(old)
        expect_gt(legend, 0)
        expect_lt(legend, page[1L] - 4)
        expect_lt(caption, page[1L] - 4)
    }
})
