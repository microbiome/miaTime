# Six subjects sampled every four hours over two days
time <- rep(seq(0, 44, by = 4), times = 6)
subject <- rep(paste0("S", 1:6), each = 12)
# Makes an object from a matrix (features x samples)
make_se <- function(mat, time, subject = rep("S1", length(time))){
    rownames(mat) <- paste0("taxon", seq_len(nrow(mat)))
    colnames(mat) <- paste0("sample", seq_len(ncol(mat)))
    SummarizedExperiment(assays = list(counts = mat),
        colData = DataFrame(time = time, subject = subject))
}
curve_at <- function(time, mean, amplitude, peak, period = 24){
    mean + amplitude * cos(2 * pi * (time - peak) / period)
}

set.seed(1)
# Subjects at different levels; the first feature has a rhythm
noise <- matrix(rnorm(20 * 72), nrow = 20)
subject_effect <- matrix(rnorm(20 * 6, sd = 3), nrow = 20)
mat <- noise + subject_effect[, rep(1:6, each = 12)]
mat[1, ] <- mat[1, ] + curve_at(time, 0, 2, 8)
se <- make_se(mat, time, subject)

test_that("getRhythm checks its input", {
    expect_error(getRhythm(se, period = 24))
    expect_error(getRhythm(se, time.col = "missing", period = 24))
    expect_error(getRhythm(se, time.col = "time"))
    expect_error(getRhythm(se, time.col = "time", period = "24"))
    expect_error(getRhythm(se, time.col = "time", period = 0), "positive")
    expect_error(getRhythm(se, time.col = "time", period = -24), "positive")
    expect_error(getRhythm(se, time.col = "time", period = NA_real_),
        "positive")
    expect_error(getRhythm(se, time.col = "time", period = 24,
        assay.type = "missing"))
    expect_error(getRhythm(se, time.col = "time", period = 24,
        group = "missing"))
    expect_error(getRhythm(se, time.col = "time", period = 24,
        p.adj.method = "missing"))
    expect_error(addRhythm(se, time.col = "time", period = 24, name = 1))
})

test_that("getRhythm refuses times that are not numbers", {
    x <- se
    x$date <- as.Date("2024-01-01") + seq_len(ncol(x))
    x$datetime <- as.POSIXct("2024-01-01", tz = "UTC") + x$time * 3600
    x$factor <- factor(x$time)
    x$difftime <- as.difftime(x$time, units = "hours")
    for( col in c("date", "datetime", "factor", "difftime", "subject") ){
        expect_error(getRhythm(x, time.col = col, period = 24), "numeric")
    }
})

test_that("getRhythm needs four different times of the cycle", {
    # Three times of the day over many days
    three <- make_se(matrix(rnorm(30), nrow = 1), rep(c(0, 8, 16), 10) +
        rep(24 * 0:9, each = 3))
    expect_error(getRhythm(three, time.col = "time", period = 24), "four")
    # The same samples have many different times of a longer cycle
    expect_no_error(getRhythm(three, time.col = "time", period = 240))
    # The division by the period is not exact, but the times are the same
    inexact <- make_se(matrix(rnorm(30), nrow = 1), rep(1:3, 10) * 0.1 +
        rep(0.3 * 0:9, each = 3))
    expect_error(getRhythm(inexact, time.col = "time", period = 0.3), "four")
})

test_that("getRhythm needs different times within subjects", {
    # Each subject is always sampled at the same time of the day
    x <- make_se(matrix(rnorm(8), nrow = 1), c(0, 24, 6, 30, 12, 36, 18, 42),
        rep(letters[1:4], each = 2))
    expect_error(getRhythm(x, time.col = "time", period = 24,
        group = "subject"), "within each 'group'")
    # Each subject is sampled once
    x$subject <- letters[1:8]
    expect_error(getRhythm(x, time.col = "time", period = 24,
        group = "subject"), "within each 'group'")
    expect_no_error(getRhythm(x, time.col = "time", period = 24))
})

test_that("getRhythm finds a known curve", {
    hours <- seq(0, 20, by = 4)
    peaks <- c(8, 0, 23.5, 12, 18.25)
    x <- make_se(t(vapply(peaks, function(p) curve_at(hours, 10, 3, p),
        numeric(6))), hours)
    res <- getRhythm(x, time.col = "time", period = 24)
    expect_s4_class(res, "DataFrame")
    expect_identical(rownames(res), rownames(x))
    expect_identical(colnames(res), c("mean", "amplitude", "peak_time",
        "pval", "p_adj", "n_samples"))
    expect_equal(res[["mean"]], rep(10, 5))
    expect_equal(res[["amplitude"]], rep(3, 5))
    expect_equal(res[["n_samples"]], rep(6L, 5))
    expect_true(all(res[["pval"]] < 1e-10))
    # A peak at 0 may be just below 24 because of rounding
    expect_true(all(res[["peak_time"]] >= 0 & res[["peak_time"]] < 24))
    difference <- (res[["peak_time"]] - peaks + 12) %% 24 - 12
    expect_equal(difference, rep(0, 5))
    # Whole periods, also before time 0, do not change the result
    x$time <- x$time + 24 * c(0, 3, -2, 1, 0, -5)
    expect_equal(getRhythm(x, time.col = "time", period = 24)[-2, ],
        res[-2, ])
    # Another unit of time
    x$time <- hours / 24
    expect_equal(getRhythm(x, time.col = "time", period = 1)[1, "peak_time"],
        8 / 24)
})

# Reference: linear models with one intercept per subject
fit_reference <- function(y, time, subject = NULL){
    df <- data.frame(y = y, c = cos(2 * pi * time / 24),
        s = sin(2 * pi * time / 24))
    df$subject <- subject
    null <- if( is.null(subject) ) y ~ 1 else y ~ 0 + subject
    fit0 <- lm(null, df)
    fit <- lm(update(null, . ~ . + c + s), df)
    b <- coef(fit)
    n <- length(b)
    c(mean(b[seq_len(n - 2)]), sqrt(sum(b[c(n - 1, n)]^2)),
        anova(fit0, fit)[["Pr(>F)"]][[2]])
}

test_that("getRhythm equals linear models", {
    res <- getRhythm(se, time.col = "time", period = 24)
    ref <- apply(mat, 1, fit_reference, time = time)
    expect_equal(res[["mean"]], ref[1, ])
    expect_equal(res[["amplitude"]], ref[2, ])
    expect_equal(res[["pval"]], ref[3, ])
    # With subjects
    res <- getRhythm(se, time.col = "time", period = 24, group = "subject")
    ref <- apply(mat, 1, fit_reference, time = time, subject = subject)
    expect_equal(res[["mean"]], ref[1, ])
    expect_equal(res[["amplitude"]], ref[2, ])
    expect_equal(res[["pval"]], ref[3, ])
    expect_equal(res[["p_adj"]], p.adjust(ref[3, ], method = "fdr"))
    expect_lt(res[["pval"]][[1]], 1e-6)
    expect_equal(res[["peak_time"]][[1]], 8, tolerance = 0.2)
    res <- getRhythm(se, time.col = "time", period = 24, group = "subject",
        p.adj.method = "bonferroni")
    expect_equal(res[["p_adj"]], p.adjust(ref[3, ], method = "bonferroni"))
})

test_that("getRhythm equals linear models with unbalanced data", {
    # Different numbers of samples and irregular times; missing values
    set.seed(2)
    keep <- sort(sample(72, 40))
    x <- se[, keep]
    x$time <- x$time + runif(40, -1, 1)
    m <- assay(x, "counts")
    m[sample(length(m), 80)] <- NA
    m[2, 1:2] <- c(Inf, -Inf)
    assay(x, "counts") <- m
    res <- getRhythm(x, time.col = "time", period = 24, group = "subject")
    for( i in seq_len(nrow(x)) ){
        ok <- is.finite(m[i, ])
        ok[ok] <- x$subject[ok] %in% names(which(table(x$subject[ok]) > 1))
        ref <- fit_reference(m[i, ok], x$time[ok], x$subject[ok])
        expect_equal(c(res[i, "mean"], res[i, "amplitude"], res[i, "pval"]),
            ref)
        expect_equal(res[i, "n_samples"], sum(ok))
    }
})

test_that("p-values are uniform without a rhythm", {
    set.seed(3)
    y <- matrix(rnorm(2000 * 72), nrow = 2000) +
        matrix(rnorm(2000 * 6, sd = 3), nrow = 2000)[, rep(1:6, each = 12)]
    x <- make_se(y, time, subject)
    p <- getRhythm(x, time.col = "time", period = 24,
        group = "subject")[["pval"]]
    # Four standard errors around 0.05
    expect_gt(mean(p < 0.05), 0.03)
    expect_lt(mean(p < 0.05), 0.07)
    # Fewer samples from some subjects than from others
    x <- x[, c(1:12, 13:20, 25:30, 37:40, 49:51, 61:62)]
    p <- getRhythm(x, time.col = "time", period = 24,
        group = "subject")[["pval"]]
    expect_gt(mean(p < 0.05), 0.03)
    expect_lt(mean(p < 0.05), 0.07)
})

test_that("getRhythm handles features that cannot be tested", {
    m <- mat[1:6, ]
    # The same value in all samples
    m[2, ] <- 0.1
    m[3, ] <- 0
    # The same value in all samples of a subject
    m[4, ] <- rep(1:6, each = 12) / 10
    # No values, and values from too few times
    m[5, ] <- NA
    m[6, !time %in% c(0, 4, 8)] <- NA
    x <- make_se(m, time, subject)
    expect_no_warning(res <- getRhythm(x, time.col = "time", period = 24,
        group = "subject"))
    expect_equal(res[["mean"]][2:6], c(0.1, 0, 0.35, NA, NA))
    expect_equal(res[["amplitude"]][2:6], c(0, 0, 0, NA, NA))
    expect_true(all(is.na(res[["peak_time"]][2:6])))
    expect_true(all(is.na(res[["pval"]][2:6])))
    expect_true(all(is.na(res[["p_adj"]][2:6])))
    expect_equal(res[["n_samples"]], c(72, 72, 72, 72, 0, 18))
    # Features without a test do not count in the adjustment
    expect_equal(res[["p_adj"]][[1]], res[["pval"]][[1]])
    # Without residual degrees of freedom, there is a curve but no p-value
    x <- make_se(matrix(c(1, 3, 2, 5), nrow = 1), c(0, 6, 3, 15),
        c("a", "a", "b", "b"))
    expect_no_warning(res <- getRhythm(x, time.col = "time", period = 24,
        group = "subject"))
    expect_false(is.na(res[["amplitude"]]))
    expect_true(is.na(res[["pval"]]))
})

test_that("getRhythm tells about infinite values", {
    # A feature that is absent for half of the day
    counts <- ifelse(time %% 24 %in% c(4, 8, 12), 100, 0)
    counts[time %% 24 == 8] <- 200
    x <- make_se(rbind(counts, 100), time, subject)
    expect_no_message(res <- getRhythm(x, time.col = "time", period = 24,
        group = "subject"))
    expect_equal(res[["peak_time"]][[1]], 8)
    expect_lt(res[["pval"]][[1]], 0.05)
    # The logarithm of zero is infinite, and the other times are too few
    assay(x, "counts") <- log10(assay(x, "counts"))
    expect_message(res <- getRhythm(x, time.col = "time", period = 24,
        group = "subject"), "Infinite values")
    expect_true(is.na(res[["amplitude"]][[1]]))
    expect_equal(res[["n_samples"]], c(36, 72))
})

test_that("getRhythm works with one subject", {
    one <- se[, se$subject == "S1"]
    expect_equal(
        getRhythm(one, time.col = "time", period = 24, group = "subject"),
        getRhythm(one, time.col = "time", period = 24))
})

test_that("samples without a time, a group or a second sample are left out", {
    ref <- getRhythm(se[, 13:72], time.col = "time", period = 24,
        group = "subject")
    x <- se
    x$time[1:12] <- NA
    expect_message(res <- getRhythm(x, time.col = "time", period = 24,
        group = "subject"), "left out")
    expect_equal(res, ref)
    x <- se
    x$subject[1:12] <- NA
    expect_message(res <- getRhythm(x, time.col = "time", period = 24,
        group = "subject"), "left out")
    expect_equal(res, ref)
    # A subject with one sample does not inform the curve
    expect_equal(getRhythm(se[, 12:72], time.col = "time", period = 24,
        group = "subject"), ref)
})

test_that("getRhythm averages samples of a subject at the same time", {
    ref <- getRhythm(se, time.col = "time", period = 24, group = "subject")
    # Two samples around the original value
    x <- se[, c(1:72, 1)]
    colnames(x) <- paste0("sample", 1:73)
    m <- assay(x, "counts")
    m[, 1] <- m[, 1] - 1
    m[, 73] <- m[, 73] + 1
    # Only one of the two has a value
    m[3, 1] <- NA
    m[3, 73] <- mat[3, 1]
    assay(x, "counts") <- m
    expect_message(res <- getRhythm(x, time.col = "time", period = 24,
        group = "subject"), "replicated samples")
    expect_equal(res, ref)
    # Without subjects, the samples are independent
    expect_no_message(res <- getRhythm(x, time.col = "time", period = 24))
    expect_equal(res[["n_samples"]][1:3], c(73, 73, 72))
})

test_that("a rhythm in one feature gives shares the opposite peak", {
    m <- rbind(exp(curve_at(time, 5, 1, 8)), 100, 200)
    x <- make_se(m, time, subject)
    expect_equal(getRhythm(x, time.col = "time", period = 24,
        group = "subject")[["amplitude"]][2:3], c(0, 0))
    x <- transformAssay(x, method = "relabundance")
    res <- getRhythm(x, time.col = "time", period = 24, group = "subject",
        assay.type = "relabundance")
    expect_equal(res[["peak_time"]], c(8, 20, 20))
    expect_true(all(res[["pval"]] < 0.05))
})

test_that("addRhythm adds the columns to rowData", {
    res <- getRhythm(se, time.col = "time", period = 24, group = "subject")
    x <- addRhythm(se, time.col = "time", period = 24, group = "subject")
    expect_s4_class(x, "SummarizedExperiment")
    expect_identical(colnames(rowData(x)), paste0("rhythm_", colnames(res)))
    colnames(res) <- paste0("daily_", colnames(res))
    x <- addRhythm(se, time.col = "time", period = 24, group = "subject",
        name = "daily")
    expect_equal(rowData(x), res)
    # Results of an alternative experiment are stored there
    tse <- TreeSummarizedExperiment(assays = list(counts = mat[1:2, ]),
        colData = colData(se))
    altExp(tse, "all") <- se
    tse <- addRhythm(tse, time.col = "time", period = 24, group = "subject",
        name = "daily", altexp = "all")
    expect_equal(rowData(altExp(tse, "all")), res)
    expect_identical(ncol(rowData(tse)), 0L)
})
