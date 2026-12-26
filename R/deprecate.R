#' Deprecated functions
#'
#' These functions are deprecated. Use the functions named in the messages
#' instead.
#'
#' \code{getSurvival()} and \code{addSurvival()} are replaced by
#' \code{\link{getCox}()} and \code{\link{addCox}()}. Their argument
#' \code{nvar} is \code{max.features} in the new functions.
#' \code{addSurvival()} keeps its earlier default \code{name}.
#'
#' @param x A
#'   \code{\link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}}
#'   object.
#'
#' @param name \code{Character vector} of length 3. Names for the results, as
#'   in \code{\link{addCox}()}.
#'   (Default: \code{c("survival_coef", "survival_risk_score", "survival")})
#'
#' @param ... Additional arguments. See the replacing function.
#'
#' @return See the replacing function.
#'
#' @name deprecate
NULL

#' @rdname deprecate
#' @export
setGeneric("getSurvival", signature = "x", function(x, ...)
    standardGeneric("getSurvival"))

#' @rdname deprecate
#' @export
setMethod("getSurvival", signature = c(x = "SummarizedExperiment"),
    function(x, ...){
        .Deprecated(msg = paste0(
            "'getSurvival' is deprecated. Use 'getCox' instead; ",
            "'nvar' is now 'max.features'."))
        args <- c(list(x = x), .rename_nvar(list(...)))
        do.call(getCox, args)
    }
)

#' @rdname deprecate
#' @export
setGeneric("addSurvival", signature = "x", function(x, ...)
    standardGeneric("addSurvival"))

#' @rdname deprecate
#' @export
setMethod("addSurvival", signature = c(x = "SummarizedExperiment"),
    function(
        x, name = c("survival_coef", "survival_risk_score", "survival"),
        ...){
        .Deprecated(msg = paste0(
            "'addSurvival' is deprecated. Use 'addCox' instead; ",
            "'nvar' is now 'max.features'."))
        args <- c(list(x = x, name = name), .rename_nvar(list(...)))
        do.call(addCox, args)
    }
)

# The argument 'nvar' of getSurvival() is 'max.features' in getCox()
.rename_nvar <- function(args){
    names(args)[names(args) == "nvar"] <- "max.features"
    return(args)
}
