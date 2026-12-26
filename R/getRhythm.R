#' @name
#' getRhythm
#'
#' @export
#'
#' @title
#' Rhythm of features over a cycle of known length
#'
#' @description
#' Fits a cosine curve with a given period, for example 24 hours, to each
#' feature, and tests whether the feature follows it.
#'
#' @details
#' The cosinor model (Cornelissen 2014) describes the abundance \eqn{y} of a
#' feature in subject \eqn{s} at time \eqn{t} with a cosine curve of period
#' \eqn{P}
#'
#' \deqn{y_{s}(t) = m_{s} + b \cos(2 \pi t / P) + g \sin(2 \pi t / P) +
#' \epsilon}
#'
#' The amplitude is \eqn{\sqrt{b^{2} + g^{2}}}, half of the difference between
#' the highest and the lowest point of the curve. The peak time is the time of
#' the highest point, from 0 up to, but not including, \code{period}. It is
#' counted from time 0 of \code{time.col}. The p-value is from the F test of
#' zero amplitude. Every fit returns a peak time, also when there is no
#' rhythm, so interpret it only for features with a small p-value.
#'
#' With \code{group}, each subject has its own level \eqn{m_{s}}, while the
#' curve is the same for all subjects. The levels are fixed effects of a linear
#' model. Only changes within subjects then inform the curve, the levels of
#' the subjects can be anything, also related to the time of sampling, and the
#' F test is exact for normally distributed residuals, also with few subjects
#' or unequal numbers of samples. A model with random levels would also use the
#' differences between subjects, but its p-values are approximate, and can be
#' wrong if the levels are related to the time of sampling. If the subjects
#' have different peak times, the common curve may fit none of them.
#'
#' The test looks for one cosine shape. It finds short pulses and asymmetric
#' rhythms less often, and the fitted peak time of an asymmetric rhythm can be
#' hours away from its highest point. A large p-value does not show that there
#' is no rhythm.
#'
#' The model treats the residuals of a subject as independent. In dense
#' series, neighbouring samples resemble each other also without a rhythm, and
#' the p-values are then too small. In simulated hourly series of six subjects
#' over two days, with a correlation of 0.7 between neighbouring values, about
#' half of the features without a rhythm had a p-value below 0.05. See
#' \code{\link[miaTime:getAutocorrelation]{getAutocorrelation()}}.
#'
#' The samples should cover the whole cycle: from samples of one part of the
#' day, the curve is only extrapolated to the rest. Hughes et al. (2017)
#' recommend samples at least every 2 hours over two full cycles for daily
#' rhythms. At least four different times of the cycle are required.
#'
#' Relative abundances sum to one. A strong rhythm in one feature therefore
#' gives the others a rhythm with the opposite peak (see the example, and
#' Gloor et al. 2017 on compositional data). Use absolute abundances, or log
#' ratios to a reference that has no rhythm. In the centered log-ratio, the
#' reference is the mean of all features, so that a rhythm of one feature
#' still reaches the others, but less the more features there are.
#'
#' Missing and infinite values are ignored, and so are samples without a time
#' or \code{group}. With \code{group}, samples of a subject at the same time
#' are averaged, and a subject with a single value of a feature is left out,
#' because it does not inform the curve.
#'
#' If values are missing because the feature was not detected, for example
#' after taking the logarithm of zero, the times without the feature are lost,
#' and a feature that is present for only a part of the cycle may get no result.
#' Replace such values before the fit, for example with the \code{pseudocount}
#' of \code{\link[mia:transformAssay]{transformAssay()}} or with the detection
#' limit.
#'
#' @references
#' Cornelissen G (2014) Cosinor-based rhythmometry. Theoretical Biology and
#' Medical Modelling 11, 16. doi: 10.1186/1742-4682-11-16
#'
#' Hughes ME, et al. (2017) Guidelines for genome-scale analysis of biological
#' rhythms. Journal of Biological Rhythms 32(5), 380-393.
#' doi: 10.1177/0748730417728663
#'
#' Gloor GB, et al. (2017) Microbiome datasets are compositional: and this is
#' not optional. Frontiers in Microbiology 8, 2224.
#' doi: 10.3389/fmicb.2017.02224
#'
#' @return
#' \code{getRhythm} returns a \code{DataFrame} with one row per feature and
#' the columns
#' \itemize{
#'   \item \code{mean}: the mean level of the curve; with \code{group}, the
#'   average of the levels of the subjects.
#'   \item \code{amplitude}: the amplitude, in the units of the assay.
#'   \item \code{peak_time}: the peak time, in the units of \code{time.col}.
#'   \item \code{pval}: the p-value of zero amplitude.
#'   \item \code{p_adj}: the adjusted p-value.
#'   \item \code{n_samples}: the number of samples used, after averaging.
#' }
#' A feature that does not vary within subjects has amplitude 0 and no peak
#' time or p-value (\code{NA}). A feature with values from too few times of
#' the cycle gets \code{NA}, apart from \code{n_samples}.
#' If there are only two values more than subjects, the curve is returned
#' without p-values.
#' \code{addRhythm} adds these columns to \code{rowData(x)}, with \code{name}
#' and an underscore before each column name.
#'
#' @inheritParams addBaselineDivergence
#'
#' @param time.col \code{Character scalar}. Specifies a name of the column from
#' \code{colData} that identifies the sampling time points for the samples.
#' The column must be numeric, for example hours from midnight of the first
#' day. Convert dates and times of day to numbers first, for example with
#' \code{as.numeric(difftime(time, start, units = "hours"))}.
#'
#' @param period \code{Numeric scalar}. The length of the cycle, in the units
#' of \code{time.col}, for example 24 for a daily rhythm when the time is in
#' hours.
#'
#' @param assay.type \code{Character scalar}. Specifies which assay values are
#' used. (Default: \code{"counts"})
#'
#' @param group \code{NULL} or \code{Character scalar}. Specifies a name of the
#' column from \code{colData} that identifies the subjects. Give it whenever
#' subjects have several samples. If \code{NULL}, all samples are treated as
#' independent, as when each subject is sampled once. (Default: \code{NULL})
#'
#' @param p.adj.method \code{Character scalar}. Specifies adjustment method of
#' p-values. Passed to \code{\link[stats:p.adjust]{p.adjust}} function.
#' (Default: \code{"fdr"})
#'
#' @param name \code{Character scalar}. Specifies the start of the column names
#' for storing the results. (Default: \code{"rhythm"})
#'
#' @param ... additional arguments.
#'
#' @examples
#' library(miaTime)
#'
#' # Simulated data: six subjects sampled every four hours over two days. The
#' # first of five taxa has a daily rhythm with a peak at 8 hours, the others
#' # have no rhythm.
#' set.seed(1)
#' time <- rep(seq(0, 44, by = 4), times = 6)
#' subject <- rep(1:6, each = 12)
#' level <- matrix(rnorm(5 * 6, mean = 6, sd = 0.3), nrow = 5)[, subject]
#' level[1, ] <- level[1, ] + cos(2 * pi * (time - 8) / 24)
#' counts <- matrix(rpois(5 * 72, exp(level)), nrow = 5, dimnames = list(
#'     paste0("taxon", 1:5), paste0("sample", 1:72)))
#' tse <- TreeSummarizedExperiment(
#'     assays = list(counts = counts),
#'     colData = DataFrame(time = time, subject = paste0("S", subject)))
#'
#' # The simulated counts are absolute abundances. Fit their logarithm.
#' tse <- transformAssay(tse, method = "log10")
#' getRhythm(tse, time.col = "time", period = 24, group = "subject",
#'     assay.type = "log10")
#'
#' # In relative abundances, the other taxa seem to peak 12 hours later
#' tse <- transformAssay(tse, method = "relabundance")
#' getRhythm(tse, time.col = "time", period = 24, group = "subject",
#'     assay.type = "relabundance")
#'
#' # Store the results in rowData
#' tse <- addRhythm(tse, time.col = "time", period = 24, group = "subject",
#'     assay.type = "log10")
#' rowData(tse)
#'
#' @seealso
#' \code{\link[miaTime:getAutocorrelation]{getAutocorrelation()}}
NULL

#' @rdname getRhythm
#' @export
setMethod("getRhythm", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, period, assay.type = "counts", group = NULL,
            p.adj.method = "fdr", ...){
        ############################## Input check #############################
        x <- .check_and_get_altExp(x, ...)
        temp <- .check_input(
            time.col, list("character scalar"), colnames(colData(x)))
        # Dates, date-times, time differences and factors are not numeric
        if( !is.numeric(x[[time.col]]) ){
            stop("'time.col' must specify numeric column from colData(x). ",
                "Convert dates to numbers, for example to hours from the ",
                "start.", call. = FALSE)
        }
        temp <- .check_input(period, list("numeric scalar"))
        if( !is.finite(period) || period <= 0 ){
            stop("'period' must be positive.", call. = FALSE)
        }
        .check_assay_present(assay.type, x)
        temp <- .check_input(
            group, list(NULL, "character scalar"), colnames(colData(x)))
        temp <- .check_input(
            p.adj.method, list("character scalar"), p.adjust.methods)
        ########################### Input check end ############################
        subject <- if( is.null(group) ) rep("all", ncol(x)) else
            as.character(x[[group]])
        mat <- as.matrix(assay(x, assay.type))
        data <- .prepare_data_for_rhythm(
            mat, x[[time.col]], subject, average = !is.null(group))
        .check_rhythm_design(data[["time"]], data[["subject"]], period)
        res <- .calculate_rhythm(
            data[["mat"]], data[["time"]], data[["subject"]], period,
            p.adj.method)
        return(res)
    }
)

#' @rdname getRhythm
#' @export
setMethod("addRhythm", signature = c(x = "SummarizedExperiment"),
    function(x, name = "rhythm", ...){
        temp <- .check_input(name, list("character scalar"))
        res <- getRhythm(x, ...)
        col_names <- paste0(name, "_", colnames(res))
        res <- as.list(res) |> unname()
        x <- .add_values_to_colData(x, res, col_names, MARGIN = 1L, ...)
        return(x)
    }
)

################################ HELP FUNCTIONS ################################

# Drops samples without a time or subject. Samples of one subject at the same
# time are not independent, so they are averaged (if average = TRUE).
.prepare_data_for_rhythm <- function(mat, time, subject, average){
    # Infinite values, such as the logarithm of zero, count as missing
    if( any(is.infinite(mat)) ){
        message("Infinite values are treated as missing. If they are ",
            "logarithms of zero, consider a pseudocount.")
    }
    mat[!is.finite(mat)] <- NA
    keep <- is.finite(time) & !is.na(subject)
    if( !all(keep) ){
        message("Samples without a time or group are left out.")
        mat <- mat[, keep, drop = FALSE]
        time <- time[keep]
        subject <- subject[keep]
    }
    if( !average ){
        return(list(mat = mat, time = time, subject = subject))
    }
    # Average over the values that are not missing: the mean with zeros in
    # place of missing values, divided by the share of values present. Without
    # any value, this gives NaN.
    present <- !is.na(mat)
    mat[!present] <- 0
    data <- .average_replicates(mat, time, subject)
    share <- suppressMessages(.average_replicates(present + 0, time, subject))
    data[["mat"]] <- data[["mat"]] / share[["mat"]]
    return(data)
}

# Stops if no feature could be fitted with these samples.
.check_rhythm_design <- function(time, subject, period){
    if( .count_cycle_times(time, period) < 4L ){
        stop("The samples must cover at least four different times of the ",
            "cycle. Check 'period' and the units of 'time.col'.",
            call. = FALSE)
    }
    keep <- .has_several_samples(subject)
    if( !.can_fit_rhythm(time[keep], subject[keep], period) ){
        stop("The samples within each 'group' cover too few different times ",
            "of the cycle to fit a rhythm.", call. = FALSE)
    }
    return(NULL)
}

# Number of different times of the cycle. Times that are whole periods apart
# are the same; rounding removes the inaccuracy of the division.
.count_cycle_times <- function(time, period){
    phase <- round((time %% period) / period, 8) %% 1
    return(length(unique(phase)))
}

# TRUE for samples of subjects that have more than one sample
.has_several_samples <- function(subject){
    return(subject %in% subject[duplicated(subject)])
}

# The curve can be fitted if there are enough times and if the cosine and the
# sine still differ from each other, and from zero, within the subjects.
.can_fit_rhythm <- function(time, subject, period){
    if( .count_cycle_times(time, period) < 4L ){
        return(FALSE)
    }
    terms <- .center_by_subject(.get_cosinor_terms(time, period), subject)
    smallest <- min(svd(terms)[["d"]])
    return(smallest > 1e-6 * sqrt(length(time)))
}

# The two explanatory variables of the model, one row per sample
.get_cosinor_terms <- function(time, period){
    angle <- 2 * pi * (time %% period) / period
    return(cbind(cos(angle), sin(angle)))
}

# Subtracts the mean of each subject from each column of a matrix
#' @importFrom stats ave
.center_by_subject <- function(mat, subject){
    return(apply(mat, 2L, function(v) v - ave(v, subject)))
}

# Fits the model to each feature and puts the results into one table.
#' @importFrom stats p.adjust p.adjust.methods
.calculate_rhythm <- function(mat, time, subject, period, p.adj.method){
    res <- vapply(seq_len(nrow(mat)), function(i){
        .fit_rhythm(mat[i, ], time, subject, period)
    }, numeric(5))
    res <- DataFrame(t(res))
    rownames(res) <- rownames(mat)
    res[["n_samples"]] <- as.integer(res[["n_samples"]])
    res[["p_adj"]] <- p.adjust(res[["pval"]], method = p.adj.method)
    # Place the adjusted p-value next to the p-value
    res <- res[, c("mean", "amplitude", "peak_time", "pval", "p_adj",
        "n_samples")]
    return(res)
}

# Cosinor fit of one feature. Subtracting the subject means from both sides of
# the model gives the same curve and residuals as a model with one intercept
# per subject, but is faster with many subjects.
#' @importFrom stats ave lm.fit pf
.fit_rhythm <- function(y, time, subject, period){
    res <- c(mean = NA_real_, amplitude = NA_real_, peak_time = NA_real_,
        pval = NA_real_, n_samples = 0)
    # Use the values that are not missing, from subjects with several of them
    keep <- !is.na(y)
    keep[keep] <- .has_several_samples(subject[keep])
    y <- y[keep]
    time <- time[keep]
    subject <- subject[keep]
    res[["n_samples"]] <- length(y)
    if( !.can_fit_rhythm(time, subject, period) ){
        return(res)
    }
    y_centered <- y - ave(y, subject)
    # A feature that is constant within subjects, up to rounding error, has no
    # rhythm and no variation to test it against
    if( sum(y_centered^2) <= 1e-20 * sum(y^2) ){
        res[["mean"]] <- mean(tapply(y, subject, mean))
        res[["amplitude"]] <- 0
        return(res)
    }
    terms <- .get_cosinor_terms(time, period)
    fit <- lm.fit(.center_by_subject(terms, subject), y_centered)
    b <- unname(fit[["coefficients"]])
    # Level of each subject: the mean of what the curve does not explain
    subject_levels <- tapply(y - as.vector(terms %*% b), subject, mean)
    res[["mean"]] <- mean(subject_levels)
    res[["amplitude"]] <- sqrt(sum(b^2))
    peak_time <- (atan2(b[2L], b[1L]) * period / (2 * pi)) %% period
    # Rounding error can put a peak at time 0 just outside of the cycle
    if( peak_time < 0 || peak_time >= period ){
        peak_time <- 0
    }
    res[["peak_time"]] <- peak_time
    # F test of the two coefficients. The subject levels and the coefficients
    # use up degrees of freedom; without any left, there is no test.
    df <- length(y) - length(subject_levels) - 2L
    if( df > 0L ){
        explained <- sum(fit[["fitted.values"]]^2) / 2
        unexplained <- sum(fit[["residuals"]]^2) / df
        res[["pval"]] <- pf(explained / unexplained, 2, df, lower.tail = FALSE)
    }
    return(res)
}
