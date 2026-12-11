data(HMP_2019_ibdmdb)
tse <- HMP_2019_ibdmdb
time <- "days_from_first_collection"

test_that("getTurnover checks its input", {
    expect_error(getTurnover(tse, time.col = "missing"))
    expect_error(getTurnover(tse, time.col = "subject_id"), "numeric")
    expect_error(getTurnover(tse, time.col = time, assay.type = "missing"))
    expect_error(getTurnover(tse, time.col = time,
        assay.type = "relabundance", method = "missing"))
    expect_error(getTurnover(tse, time.col = time,
        assay.type = "relabundance", detection = "a"))
    expect_error(addTurnover(tse, time.col = time,
        assay.type = "relabundance", name = "a"))
})

test_that("getTurnover equals codyn::turnover", {
    # codyn::turnover() of subjects C3003 and C3005, without zero abundances
    get <- function(method){
        res <- getTurnover(tse, time.col = time, group = "subject_id",
            assay.type = "relabundance", method = method)
        res <- res[!is.na(res[[method]]), ]
        res[[method]][match(c("C3003", "C3005"),
            tse[, rownames(res)]$subject_id)]
    }
    expect_equal(get("total"), c(23 / 67, 46 / 87))
    expect_equal(get("appearance"), c(12 / 67, 9 / 87))
    expect_equal(get("disappearance"), c(11 / 67, 37 / 87))
})

test_that("getTurnover compares each sample with the previous one", {
    res <- getTurnover(tse, time.col = time, group = "subject_id",
        assay.type = "relabundance")
    expect_identical(colnames(res), c("total", "appearance", "disappearance",
        "time_diff", "ref_samples"))
    expect_identical(rownames(res), colnames(tse))
    # Same reference samples as stepwise divergence
    div <- getStepwiseDivergence(tse, time.col = time, group = "subject_id",
        assay.type = "relabundance")
    expect_identical(res[["ref_samples"]], div[["ref_samples"]])
    expect_identical(is.na(res[["total"]]), is.na(div[["divergence"]]))
    expect_true(all(res[["total"]] >= 0 & res[["total"]] <= 1,
        na.rm = TRUE))
})

test_that("a higher detection threshold makes more features absent", {
    res <- vapply(c(0, 0.01, 0.1), function(d)
        getTurnover(tse, time.col = time, group = "subject_id",
            assay.type = "relabundance", detection = d)[["total"]] |>
            mean(na.rm = TRUE), numeric(1))
    expect_false(any(duplicated(res)))
})

test_that(".turnover counts gains and losses among features present", {
    cur <- c(TRUE, TRUE, FALSE, FALSE)
    prev <- c(TRUE, FALSE, TRUE, FALSE)
    expect_equal(.turnover(cur, prev, "total"), 2 / 3)
    expect_equal(.turnover(cur, prev, "appearance"), 1 / 3)
    expect_equal(.turnover(cur, prev, "disappearance"), 1 / 3)
    expect_equal(.turnover(cur, cur, "total"), 0)
    expect_true(is.na(.turnover(c(FALSE, FALSE), c(FALSE, FALSE), "total")))
})

test_that("addTurnover adds the results to colData", {
    x <- addTurnover(tse, time.col = time, group = "subject_id",
        assay.type = "relabundance", method = "appearance",
        name = c("gained", "dt", "prev"))
    expect_true(all(c("gained", "dt", "prev") %in% colnames(colData(x))))
    expect_equal(x[["gained"]], getTurnover(tse, time.col = time,
        group = "subject_id", assay.type = "relabundance",
        method = "appearance")[["appearance"]])
})

test_that("several turnovers can be calculated at once", {
    res <- getTurnover(tse, time.col = time, group = "subject_id",
        assay.type = "relabundance", method = c("appearance", "total"))
    expect_identical(colnames(res),
        c("appearance", "total", "time_diff", "ref_samples"))
    # Same values as one method at a time
    one <- getTurnover(tse, time.col = time, group = "subject_id",
        assay.type = "relabundance", method = "appearance")
    expect_identical(res[["appearance"]], one[["appearance"]])
    expect_identical(res[["ref_samples"]], one[["ref_samples"]])
    # addTurnover names the columns after the methods by default
    x <- addTurnover(tse, time.col = time, group = "subject_id",
        assay.type = "relabundance",
        method = c("appearance", "disappearance"))
    expect_true(all(c("appearance", "disappearance", "time_diff",
        "ref_samples") %in% colnames(colData(x))))
    # One name per method, plus two
    expect_error(addTurnover(tse, time.col = time,
        assay.type = "relabundance", method = c("appearance", "total"),
        name = c("a", "b", "c")))
})

test_that("turnover columns are named after the methods", {
    get <- function(...) getTurnover(tse, time.col = time,
        group = "subject_id", assay.type = "relabundance", ...)
    # Columns follow the order of the methods
    res <- get(method = c("disappearance", "total"))
    expect_identical(colnames(res),
        c("disappearance", "total", "time_diff", "ref_samples"))
    expect_identical(res[["disappearance"]],
        get(method = "disappearance")[["disappearance"]])
    expect_identical(res[["total"]], get(method = "total")[["total"]])
    # addTurnover: by default all methods, named after themselves
    x <- addTurnover(tse, time.col = time, group = "subject_id",
        assay.type = "relabundance")
    expect_true(all(c("total", "appearance", "disappearance", "time_diff",
        "ref_samples") %in% colnames(colData(x))))
    # Custom names are given in the same order as the methods
    x <- addTurnover(tse, time.col = time, group = "subject_id",
        assay.type = "relabundance", method = c("appearance", "disappearance"),
        name = c("gained", "lost", "dt", "prev"))
    expect_identical(x[["gained"]], get(method = "appearance")[["appearance"]])
    expect_identical(x[["lost"]], res[["disappearance"]])
    expect_identical(x[["dt"]], res[["time_diff"]])
    expect_identical(x[["prev"]], res[["ref_samples"]])
    # One name per method, plus two: too few and too many names
    expect_error(addTurnover(tse, time.col = time,
        assay.type = "relabundance", name = c("a", "b", "c", "d")))
    expect_error(addTurnover(tse, time.col = time,
        assay.type = "relabundance", method = "total",
        name = c("a", "b", "c", "d")))
})
