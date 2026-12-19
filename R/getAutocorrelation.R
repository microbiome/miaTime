#' @name
#' getAutocorrelation
#'
#' @export
#'
#' @title
#' Autocorrelation of features over time
#'
#' @description
#' Calculates the autocorrelation of each feature within each subject at
#' lags of one or more time steps.
#'
#' @details
#' The samples of each subject must lie on a regular grid of time steps of
#' length \code{time.step}. Grid points without a sample are treated as
#' missing, and replicated samples at the same time are averaged. The
#' autocorrelation is computed with \code{\link[stats:acf]{acf}}, passing
#' missing values through.
#'
#' For irregularly sampled data, where samples do not lie on a common grid,
#' use \code{getVariogram()}, which estimates how
#' fast communities change at arbitrary time lags.
#'
#' @return
#' \code{getAutocorrelation} returns a \code{DataFrame} with one row per
#' feature, subject and lag, and the columns \code{FeatureID}, \code{group}
#' (when given), \code{lag} (in time steps), \code{time_lag} (in the units of
#' \code{time.col}), \code{acf} and \code{n_pairs} (the pairs of values of the
#' feature behind the estimate). \code{addAutocorrelation} returns \code{x}
#' with the table in its \code{metadata}.
#'
#' @inheritParams addBaselineDivergence
#'
#' @param time.step \code{NULL} or \code{Numeric scalar}. The time between
#' two consecutive time steps, in the units of \code{time.col}. If
#' \code{NULL}, the shortest time between two samples of a subject.
#' (Default: \code{NULL})
#'
#' @param max.lag \code{NULL} or \code{Integer scalar}. The largest lag, in
#' time steps. If \code{NULL}, \code{floor(10 * log10(n))}, where \code{n} is
#' the number of time steps in the series of a subject, as in \code{acf}.
#' Lags are at most \code{n - 1}. (Default: \code{NULL})
#'
#' @param name \code{Character scalar}. Specifies a name for storing the
#' results. (Default: \code{"autocorrelation"})
#'
#' @param ... additional arguments.
#'
#' @examples
#' library(miaTime)
#'
#' # Artificial gut with four vessels sampled every hour
#' data(SilvermanAGutData)
#' tse <- SilvermanAGutData
#' tse <- tse[, tse$SampleType == "Hourly" & !is.na(tse$Time.hr) &
#'     colSums(assay(tse, "counts")) > 0]
#' tse <- transformAssay(tse, method = "relabundance")
#'
#' # Autocorrelation of each taxon in each vessel at lags up to one day
#' df <- getAutocorrelation(tse, time.col = "Time.hr", group = "Vessel",
#'     assay.type = "relabundance", max.lag = 24)
#' df
#'
#' # Give the time step, here one hour
#' df <- getAutocorrelation(tse, time.col = "Time.hr", group = "Vessel",
#'     assay.type = "relabundance", time.step = 1)
#'
#' # Store the results in metadata
#' tse <- addAutocorrelation(tse, time.col = "Time.hr", group = "Vessel",
#'     assay.type = "relabundance")
#' metadata(tse)[["autocorrelation"]]
#'
#' @seealso
#' \code{\link[stats:acf]{acf}}
NULL

#' @rdname getAutocorrelation
#' @export
setMethod("addAutocorrelation", signature = c(x = "SummarizedExperiment"),
    function(x, name = "autocorrelation", ...){
        temp <- .check_input(name, list("character scalar"))
        x <- .check_and_get_altExp(x, ...)
        args <- c(list(x = x), list(...)[!names(list(...)) %in% c("altexp")])
        res <- do.call(getAutocorrelation, args)
        x <- .add_values_to_metadata(x, name, res, ...)
        return(x)
    }
)

#' @rdname getAutocorrelation
#' @export
setMethod("getAutocorrelation", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, assay.type = "counts", group = NULL,
            time.step = NULL, max.lag = NULL, ...){
        ############################## Input check #############################
        x <- .check_and_get_altExp(x, ...)
        temp <- .check_input(
            time.col, list("character scalar"), colnames(colData(x)))
        if( !is.numeric(x[[time.col]]) || anyNA(x[[time.col]]) ){
            stop("'time.col' must specify a numeric column from colData(x) ",
                "without missing values.", call. = FALSE)
        }
        .check_assay_present(assay.type, x)
        temp <- .check_input(
            group, list(NULL, "character scalar"), colnames(colData(x)))
        temp <- .check_input(time.step, list(NULL, "numeric scalar"))
        if( !is.null(time.step) && time.step <= 0 ){
            stop("'time.step' must be positive.", call. = FALSE)
        }
        temp <- .check_input(max.lag, list(NULL, "numeric scalar"))
        ########################### Input check end ############################
        time <- x[[time.col]]
        subject <- if( is.null(group) ) rep("all", ncol(x)) else
            as.character(x[[group]])
        mat <- as.matrix(assay(x, assay.type))
        data <- .prepare_data_for_autocorrelation(
            mat, time, subject, time.step)
        res <- .calculate_autocorrelation(
            data[["series"]], data[["time.step"]], max.lag)
        if( is.null(group) ){
            res[["group"]] <- NULL
        } else{
            names(res)[names(res) == "group"] <- group
        }
        return(DataFrame(res, check.names = FALSE))
    }
)

################################ HELP FUNCTIONS ################################

# Places the samples of each subject on a regular grid of time steps. Returns
# the time step and a list with one matrix (features x time steps) for each
# subject. Time steps without a sample are NA.
.prepare_data_for_autocorrelation <- function(mat, time, subject, time.step){
    data <- .average_replicates(mat, time, subject)
    mat <- data[["mat"]]
    time <- data[["time"]]
    subject <- data[["subject"]]
    # By default, the time step is the shortest time between two samples of a
    # subject.
    if( is.null(time.step) ){
        gaps <- unlist(tapply(time, subject, function(t) diff(sort(t))))
        time.step <- min(gaps)
    }
    series <- lapply(split(seq_along(time), subject), function(idx){
        # Position of each sample on the grid
        k <- (time[idx] - min(time[idx])) / time.step
        if( any(abs(k - round(k)) > 1e-8) ){
            stop("The samples of each subject must lie on a regular grid of ",
                "time steps; use getVariogram() for irregular sampling.",
                call. = FALSE)
        }
        k <- round(k)
        res <- matrix(NA_real_, nrow(mat), max(k) + 1L,
            dimnames = list(rownames(mat), NULL))
        res[, k + 1L] <- mat[, idx, drop = FALSE]
        return(res)
    })
    return(list(series = series, time.step = time.step))
}

# Averages replicated samples, i.e. samples of the same subject at the same
# time point.
.average_replicates <- function(mat, time, subject){
    key <- paste(subject, time, sep = "\r")
    if( anyDuplicated(key) ){
        message("The dataset contains replicated samples. The average ",
            "abundance is calculated for each time point.")
        key <- factor(key, levels = unique(key))
        num_replicates <- as.vector(table(key))
        # Sum the samples of each time point and divide by their number
        mat <- rowsum(t(mat), key, reorder = FALSE)
        mat <- t(mat / num_replicates)
        first <- !duplicated(key)
        time <- time[first]
        subject <- subject[first]
    }
    return(list(mat = mat, time = time, subject = subject))
}

# Autocorrelation of each feature (row) in the series of each subject.
#' @importFrom stats acf na.pass
.calculate_autocorrelation <- function(series, time.step, max.lag){
    res <- lapply(names(series), function(s){
        x <- series[[s]]
        n <- ncol(x)
        # acf() returns lags 0 to max.lag; drop lag 0
        acfs <- lapply(seq_len(nrow(x)), function(i){
            acf(x[i, ], lag.max = max.lag, plot = FALSE,
                na.action = na.pass)[["acf"]][-1]
        })
        lags <- seq_along(acfs[[1L]])
        # Number of observations behind each autocorrelation: pairs of
        # values 'lag' time steps apart where neither is NA, per feature
        present <- !is.na(x)
        n_pairs <- vapply(lags, function(l){
            rowSums(present[, seq_len(n - l), drop = FALSE] &
                present[, (l + 1L):n, drop = FALSE])
        }, numeric(nrow(x)))
        data.frame(
            FeatureID = rep(rownames(x), each = length(lags)),
            group = s,
            lag = rep(lags, nrow(x)),
            time_lag = rep(lags * time.step, nrow(x)),
            acf = unlist(acfs),
            n_pairs = as.vector(t(n_pairs)))
    })
    return(do.call(rbind, res))
}
