#' @name
#' getTurnover
#'
#' @export
#'
#' @title
#' Turnover of features between consecutive samples
#'
#' @description
#' Calculates the proportion of features that appear or disappear between each
#' sample and the previous sample of the same subject.
#'
#' @details
#' Turnover (Hallett et al. 2016) compares which features are present (above
#' \code{detection}) in two samples. With \eqn{G} features gained, \eqn{L}
#' features lost and \eqn{N} features present in either sample, total turnover
#' is \eqn{(G + L) / N}, appearance is \eqn{G / N} and disappearance is
#' \eqn{L / N}. The previous sample is chosen as in
#' \code{\link[miaTime:getStepwiseDivergence]{getStepwiseDivergence()}}.
#'
#' @references
#' Hallett LM, et al. (2016) codyn: An R package of community dynamics
#' metrics. Methods in Ecology and Evolution 7(10), 1146-1151.
#' doi: 10.1111/2041-210X.12569
#'
#' @return
#' \code{getTurnover} returns a \code{DataFrame} with one row per sample and
#' one column per turnover \code{method}, then the time from the previous
#' sample and the previous sample.
#' \code{addTurnover} adds these to \code{colData(x)}. The first sample of each
#' subject gets \code{NA}.
#'
#' @inheritParams getStepwiseDivergence
#'
#' @param method \code{Character vector}. The turnovers to calculate, one or
#' more of \code{"total"}, \code{"appearance"} and \code{"disappearance"}.
#' (Default: \code{c("total", "appearance", "disappearance")})
#'
#' @param detection \code{Numeric scalar}. Abundance above which a feature is
#' considered present. (Default: \code{0})
#'
#' @param name \code{Character vector}. Specifies the names of the columns
#' of results: one per \code{method}, then the time difference and the
#' reference samples. (Default: \code{c(method, "time_diff",
#' "ref_samples")})
#'
#' @param ... additional arguments.
#'
#' @examples
#' library(miaTime)
#'
#' # Two faecal samples of each subject in an IBD cohort
#' data(HMP_2019_ibdmdb)
#' tse <- HMP_2019_ibdmdb
#'
#' # Proportion of taxa gained since the first sample
#' tse <- addTurnover(
#'     tse,
#'     time.col = "days_from_first_collection",
#'     group = "subject_id",
#'     assay.type = "relabundance"
#' )
#'
#' colData(tse)
#'
#' @seealso
#' \code{\link[miaTime:getStepwiseDivergence]{getStepwiseDivergence()}}
NULL

#' @rdname getTurnover
#' @export
setMethod("getTurnover", signature = c(x = "SummarizedExperiment"),
    function(x, time.col, assay.type = "counts", time.interval = 1L,
            time.lag = NULL, group = NULL,
            method = c("total", "appearance", "disappearance"),
            detection = 0, ...){
        ############################# INPUT CHECK ##############################
        temp <- .check_input(
            time.col, list("character scalar"), colnames(colData(x)))
        if( !is.numeric(x[[time.col]]) ){
            stop("'time.col' must specify numeric column from colData(x)",
                call. = FALSE)
        }
        .check_assay_present(assay.type, x)
        temp <- .check_input(
            group, list(NULL, "character scalar"), colnames(colData(x)))
        # Several turnovers can be calculated at once
        method <- match.arg(method,
            c("total", "appearance", "disappearance"), several.ok = TRUE)
        temp <- .check_input(detection, list("numeric scalar"))
        if( is.null(colnames(x)) ){
            colnames(x) <- paste0("col", seq_len(ncol(x)))
        }
        ########################### INPUT CHECK END ############################
        x <- .check_and_get_altExp(x, ...)
        args <- .add_reference_samples_to_coldata(
            x, time.col, group, time.interval = time.interval,
            time.lag = time.lag, reference.method = "stepwise", ...)
        # One column of turnovers per method
        res <- lapply(method, function(m){
            .calculate_turnover(
                mat = assay(args[["x"]], assay.type),
                method = m,
                reference = args[["x"]][[args[["reference"]]]],
                detection = detection
            )
        })
        res <- do.call(cbind, res)
        # Add time difference and convert results into single table
        time_res <- .get_time_difference(
            args[["x"]], time.col, args[["reference"]])
        res <- .convert_divergence_to_df(
            args[["x"]], res, time_res, args[["reference"]],
            name = c(method, "time_diff", "ref_samples"))
        return(res)
    }
)

#' @rdname getTurnover
#' @export
setMethod("addTurnover", signature = c(x = "SummarizedExperiment"),
    function(x, method = c("total", "appearance", "disappearance"),
            name = c(method, "time_diff", "ref_samples"), ...){
        # One name per method, then the time difference and the reference
        .check_input(name, c("character vector"),
            length = length(method) + 2L)
        res <- getTurnover(x, method = method, ...)
        res <- as.list(res) |> unname()
        x <- .add_values_to_colData(x, res, name, ...)
        return(x)
    }
)

################################ HELP FUNCTIONS ################################

.calculate_turnover <- function(mat, method, reference, detection){
    present <- mat > detection
    # With repeated time points, a sample has several previous samples; their
    # turnovers are averaged.
    res <- vapply(mat |> ncol() |> seq_len(), function(i){
        ref <- reference[i] |> unlist() |> na.omit()
        if( length(ref) == 0L ){
            return(NA_real_)
        }
        temp <- vapply(ref, function(j)
            .turnover(present[, i], present[, j], method), numeric(1))
        temp <- temp |> mean()
        return(temp)
    }, numeric(1))
    return(res)
}

# Proportion of the features present in either sample that were gained, lost
# or both, from the previous sample (prev) to the current one (cur).
.turnover <- function(cur, prev, method){
    n <- sum(cur | prev)
    if( n == 0L ){
        return(NA_real_)
    }
    changed <- switch(method,
        total = cur != prev,
        appearance = cur & !prev,
        disappearance = !cur & prev)
    return(sum(changed) / n)
}
