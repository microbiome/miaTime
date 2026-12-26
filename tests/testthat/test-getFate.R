# One subject with two samples in each window; every fate is worked out by hand.
counts <- rbind(
    a = c(5, 5, 5, 5, 5, 5),
    b = c(2, 0, 0, 0, 0, 3),
    c = c(3, 3, 0, 0, 0, 0),
    d = c(1, 1, 1, 0, 0, 0),
    e = c(0, 0, 0, 0, 4, 4),
    f = c(0, 0, 2, 2, 0, 0),
    g = c(0, 0, 0, 1, 1, 0),
    h = c(0, 0, 0, 0, 0, 0))
windows <- c("before", "during", "after")
make_se <- function(mat = counts, subject = "s1"){
    SummarizedExperiment(
        assays = list(counts = mat),
        colData = DataFrame(
            subject = rep(subject, each = 6),
            time = rep(1:6, length(subject)),
            window = factor(rep(rep(windows, each = 2), length(subject)),
                levels = windows)))
}
se <- make_se()

data(SilvermanAGutData)

# Fates as a named vector
fates <- function(x, ...){
    res <- getFate(x, window.col = "window", ...)
    setNames(as.character(res[["fate"]]), res[["FeatureID"]])
}

test_that("getFate checks its input", {
    expect_error(getFate(se, window.col = "missing"))
    expect_error(getFate(se, window.col = "subject"), "factor")
    x <- se
    x$window <- factor(x$time)
    expect_error(getFate(x, window.col = "window"), "two or three levels")
    expect_error(getFate(se, window.col = "window", assay.type = "missing"))
    expect_error(getFate(se, window.col = "window", group = "missing"))
    expect_error(getFate(se, window.col = "window", detection = "a"))
    expect_error(getFate(se, window.col = "window", n.samples = 1),
        "requires 'time.col'")
    expect_error(getFate(se, window.col = "window", n.samples = 0,
        time.col = "time"), "n.samples")
    expect_error(getFate(se, window.col = "window", n.samples = 1,
        time.col = "subject"), "numeric")
    expect_error(getFate(make_se(counts - 1), window.col = "window"),
        "negative")
    expect_error(addFate(se, window.col = "window", name = 1))
})

test_that("getFate gives the fate of each feature", {
    # Feature h is never present
    expect_identical(fates(se), c(a = "kept", b = "regained", c = "lost",
        d = "lost", e = "new", f = "transient", g = "new"))
    # Features d and g are never above 1
    expect_identical(fates(se, detection = 1), c(a = "kept", b = "regained",
        c = "lost", e = "new", f = "transient"))
    # Only the last sample of each window
    expect_identical(fates(se, n.samples = 1, time.col = "time"),
        c(a = "kept", b = "new", c = "lost", d = "lost", e = "new",
            f = "transient", g = "transient"))
})

test_that("getFate returns abundances and numbers of samples", {
    res <- getFate(se, window.col = "window")
    expect_s4_class(res, "DataFrame")
    expect_identical(colnames(res), c("FeatureID", "fate", "mean_before",
        "mean_after", "n_before", "n_during", "n_after"))
    expect_identical(levels(res[["fate"]]),
        c("kept", "regained", "lost", "new", "transient"))
    expect_equal(res[["mean_before"]], c(5, 1, 3, 1, 0, 0, 0))
    expect_equal(res[["mean_after"]], c(5, 1.5, 0, 0, 4, 0, 0.5))
    expect_equal(res[["n_before"]], rep(2, 7))
    expect_equal(res[["n_during"]], rep(2, 7))
    expect_equal(res[["n_after"]], rep(2, 7))
    # Relative abundance: the samples before have 11 and 9 counts
    x <- transformAssay(se, method = "relabundance")
    rel <- getFate(x, window.col = "window", assay.type = "relabundance")
    expect_identical(rel[["fate"]], res[["fate"]])
    before <- tapply(rel[["mean_before"]], rel[["fate"]], sum)
    expect_equal(before[["kept"]], (5 / 11 + 5 / 9) / 2)
    expect_equal(before[["regained"]], (2 / 11 + 0) / 2)
    expect_equal(before[["lost"]], (4 / 11 + 4 / 9) / 2)
})

test_that("getFate works with two windows", {
    x <- se[, se$window != "during"]
    # A window without samples is not dropped silently
    expect_error(fates(x), "levels without samples: during")
    x$window <- droplevels(x$window)
    res <- getFate(x, window.col = "window")
    expect_identical(as.character(res[["fate"]]),
        c("kept", "kept", "lost", "lost", "new", "new"))
    expect_identical(res[["FeatureID"]], c("a", "b", "c", "d", "e", "g"))
    expect_identical(levels(res[["fate"]]), c("kept", "lost", "new"))
    expect_false("n_during" %in% colnames(res))
    # No value of a after, and none of c before: a can be kept or lost, and c
    # can be lost or never present
    assay(x, "counts")["a", 3:4] <- NA
    assay(x, "counts")["c", 1:2] <- NA
    expect_message(res <- fates(x), "2 fate\\(s\\) are unknown")
    expect_identical(res, c(b = "kept", d = "lost", e = "new", g = "new"))
})

test_that("getFate checks the order of the windows", {
    # Alphabetical levels: after, before, during
    x <- se
    x$window <- factor(as.character(x$window))
    expect_error(fates(x, time.col = "time"), "not in the order of 'time.col'")
    expect_message(fates(x), "after, before, during")
    # Also with two windows
    x <- x[, x$window != "during"]
    x$window <- droplevels(x$window)
    expect_error(fates(x, time.col = "time"), "after, before")
    # One subject of two with the wrong order
    x <- make_se(cbind(counts, counts), c("s1", "s2"))
    x$time[x$subject == "s2"] <- 6:1
    expect_error(fates(x, group = "subject", time.col = "time"),
        "in 1 subject")
    # The right order, with a missing time and a time shared by two windows
    x <- se
    x$time <- c(NA, 2, 2, 3, 4, 5)
    expect_identical(fates(x, time.col = "time"), fates(se))
})

test_that("getFate works per subject", {
    # The second subject has the samples of the first in reverse
    x <- make_se(cbind(counts, counts[, 6:1]), c("s1", "s2"))
    res <- getFate(x, window.col = "window", group = "subject")
    expect_identical(res[["subject"]], rep(c("s1", "s2"), each = 7))
    second <- res[res[["subject"]] == "s2", ]
    expect_identical(as.character(second[["fate"]]), c("kept", "regained",
        "new", "new", "lost", "transient", "lost"))
    # A subject without samples during is left out, not counted as loss
    y <- x[, !(x$subject == "s2" & x$window == "during")]
    expect_message(
        out <- getFate(y, window.col = "window", group = "subject"),
        "1 of 2 subjects")
    expect_equal(out, res[res[["subject"]] == "s1", ])
    # So is a subject without any window
    y <- x
    y$window[y$subject == "s2"] <- NA
    expect_message(
        out <- getFate(y, window.col = "window", group = "subject"),
        "1 of 2 subjects")
    expect_equal(out, res[res[["subject"]] == "s1", ])
    # And a subject with too few samples; its name is given
    y <- x[, -12]
    expect_message(out <- getFate(y, window.col = "window", group = "subject",
        n.samples = 2, time.col = "time"), "at least 2 sample.*left out: s2")
    expect_equal(out, res[res[["subject"]] == "s1", ])
    # Subjects can be a factor or numbers
    y <- x
    y$subject <- factor(y$subject, levels = c("s2", "s1"))
    out <- getFate(y, window.col = "window", group = "subject")
    expect_identical(out[["subject"]], rep(c("s2", "s1"), each = 7))
    expect_equal(out[8:14, ], res[1:7, ])
    y$subject <- rep(c(10, 2), each = 6)
    out <- getFate(y, window.col = "window", group = "subject")
    expect_identical(out[["subject"]], rep(c("2", "10"), each = 7))
    expect_identical(out[["fate"]][8:14], res[["fate"]][1:7])
    # Samples without a subject are not used
    y <- x
    y$subject[y$subject == "s2"] <- NA
    expect_equal(getFate(y, window.col = "window", group = "subject"),
        res[res[["subject"]] == "s1", ])
})

test_that("getFate warns about unequal numbers of samples", {
    # Without the last sample, b looks lost instead of regained
    x <- se[, 1:5]
    expect_warning(res <- fates(x), "different numbers of samples")
    expect_identical(res[["b"]], "lost")
    expect_no_warning(fates(x, n.samples = 1, time.col = "time"))
    # No window after has two samples left
    expect_error(fates(x, n.samples = 2, time.col = "time"),
        "at least 2 sample")
    # Neither has it if the time of a sample is missing
    x <- se
    x$time[6] <- NA
    expect_error(fates(x, n.samples = 2, time.col = "time"),
        "at least 2 sample")
    # The last samples are chosen by time, not by their order
    expect_identical(fates(se[, 6:1], n.samples = 1, time.col = "time"),
        fates(se, n.samples = 1, time.col = "time"))
    # Of two samples at the same time, the first is taken: b is present in the
    # first sample before, but not in the second
    x <- se
    x$time <- c(2, 2, 3, 4, 5, 6)
    expect_identical(fates(x, n.samples = 1, time.col = "time")[["b"]],
        "regained")
    # Two samples in each window of one subject, one in those of the other
    x <- make_se(cbind(counts, counts), c("s1", "s2"))[, c(1:6, 8, 10, 12)]
    expect_warning(fates(x, group = "subject"), "different numbers of samples")
    expect_no_warning(
        fates(x, group = "subject", n.samples = 1, time.col = "time"))
})

test_that("getFate handles missing values", {
    mat <- counts
    # No value during: kept and regained cannot be told apart, but c is lost
    # in any case
    mat[c("a", "c"), 3:4] <- NA
    # One value left before
    mat["b", 2] <- NA
    # No value before: e can be new or kept
    mat["e", 1:2] <- NA
    # No value after: f can be transient or new
    mat["f", 5:6] <- NA
    expect_message(res <- fates(make_se(mat)), "3 fate\\(s\\) are unknown")
    expect_identical(res,
        c(b = "regained", c = "lost", d = "lost", g = "new"))
    res <- suppressMessages(getFate(make_se(mat), window.col = "window"))
    expect_equal(res[["mean_before"]], c(2, 3, 1, 0))
    # A sample without any value is not used
    mat <- counts
    mat[, 6] <- NA
    expect_warning(res <- getFate(make_se(mat), window.col = "window"),
        "different numbers of samples")
    expect_equal(unique(res[["n_after"]]), 1)
    expect_identical(as.character(res[["fate"]])[2L], "lost")
})

test_that("getFate does not depend on the order of features", {
    res <- fates(se)
    expect_identical(fates(se[8:1, ])[names(res)], res)
})

test_that("getFate finds the fates of taxa in artificial guts", {
    tse <- SilvermanAGutData
    tse <- tse[, tse$SampleType == "Daily" &
        tse$Normal_Noise_Sample == "Normal"]
    tse$window <- cut(tse$Time.hr / 24, breaks = c(0, 11, 14, 20),
        labels = windows)
    # Counted from the assay separately
    res <- getFate(tse, window.col = "window", group = "Vessel",
        n.samples = 2, time.col = "Time.hr")
    res <- table(res[["Vessel"]], res[["fate"]])
    expect_equal(as.vector(res["1", ]), c(39, 3, 21, 21, 9))
    expect_equal(as.vector(res["2", ]), c(42, 8, 13, 44, 6))
    expect_equal(as.vector(res["3", ]), c(43, 4, 17, 15, 15))
    expect_equal(as.vector(res["4", ]), c(40, 10, 12, 15, 4))
    # All samples: more taxa before, and more of them look lost
    expect_warning(
        res <- getFate(tse, window.col = "window", group = "Vessel"),
        "different numbers of samples")
    res <- table(res[["Vessel"]], res[["fate"]])
    expect_equal(as.vector(res["1", ]), c(48, 8, 85, 29, 6))
    expect_equal(as.vector(res["4", ]), c(48, 19, 99, 11, 1))
})

test_that("addFate stores the table in metadata", {
    res <- getFate(se, window.col = "window")
    x <- addFate(se, window.col = "window")
    expect_equal(metadata(x)[["fate"]], res)
    x <- addFate(se, window.col = "window", name = "windows")
    expect_equal(metadata(x)[["windows"]], res)
    # In an alternative experiment
    sce <- SingleCellExperiment(
        assays = list(counts = counts), colData = colData(se))
    altExp(sce, "alt") <- se
    sce <- addFate(sce, window.col = "window", altexp = "alt")
    expect_equal(metadata(altExp(sce, "alt"))[["fate"]], res)
    expect_null(metadata(sce)[["fate"]])
})
