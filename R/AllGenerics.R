# All generic methods are listed here

#' @rdname getBaselineDivergence
#' @export
setGeneric("getBaselineDivergence", signature = "x", function(x, ...)
    standardGeneric("getBaselineDivergence"))

#' @rdname getBaselineDivergence
#' @export
setGeneric("addBaselineDivergence", signature = "x", function(x, ...)
    standardGeneric("addBaselineDivergence"))

#' @rdname getStepwiseDivergence
#' @export
#'
setGeneric("getStepwiseDivergence", signature = c("x"), function(x, ...)
    standardGeneric("getStepwiseDivergence"))

#' @rdname getStepwiseDivergence
#' @export
setGeneric("addStepwiseDivergence", signature = "x", function(x, ...)
    standardGeneric("addStepwiseDivergence"))

#' @rdname getTurnover
#' @export
setGeneric("getTurnover", signature = "x", function(x, ...)
    standardGeneric("getTurnover"))

#' @rdname getTurnover
#' @export
setGeneric("addTurnover", signature = "x", function(x, ...)
    standardGeneric("addTurnover"))

#' @rdname getBimodality
#' @export
setGeneric("getBimodality", signature = "x", function(x, ...)
    standardGeneric("getBimodality"))

#' @rdname getBimodality
#' @export
setGeneric("addBimodality", signature = "x", function(x, ...)
    standardGeneric("addBimodality"))

#' @rdname getShortTermChange
#' @export
setGeneric("addShortTermChange", signature = "x", function(x, ...)
    standardGeneric("addShortTermChange"))

#' @rdname getShortTermChange
#' @export
setGeneric("getShortTermChange", signature = "x", function(x, ...)
    standardGeneric("getShortTermChange"))

#' @rdname getStability
#' @export
setGeneric("getStability", signature = "x", function(x, ...)
    standardGeneric("getStability"))

#' @rdname getStability
#' @export
setGeneric("addStability", signature = "x", function(x, ...)
    standardGeneric("addStability"))

#' @rdname getCox
#' @export
setGeneric("getCox", signature = "x", function(x, ...)
    standardGeneric("getCox"))

#' @rdname getCox
#' @export
setGeneric("addCox", signature = "x", function(x, ...)
    standardGeneric("addCox"))

#' @rdname getSamplingSummary
#' @export
setGeneric("getSamplingSummary", signature = "x", function(x, ...)
    standardGeneric("getSamplingSummary"))

#' @rdname getAutocorrelation
#' @export
setGeneric("getAutocorrelation", signature = "x", function(x, ...)
    standardGeneric("getAutocorrelation"))

#' @rdname getAutocorrelation
#' @export
setGeneric("addAutocorrelation", signature = "x", function(x, ...)
    standardGeneric("addAutocorrelation"))

#' @rdname getVariogram
#' @export
setGeneric("getVariogram", signature = "x", function(x, ...)
    standardGeneric("getVariogram"))

#' @rdname getVariogram
#' @export
setGeneric("addVariogram", signature = "x", function(x, ...)
    standardGeneric("addVariogram"))

#' @rdname getVariogramModel
#' @export
setGeneric("getVariogramModel", signature = "x", function(x, ...)
    standardGeneric("getVariogramModel"))

#' @rdname getVariogramModel
#' @export
setGeneric("addVariogramModel", signature = "x", function(x, ...)
    standardGeneric("addVariogramModel"))

#' @rdname getRankShift
#' @export
setGeneric("getRankShift", signature = "x", function(x, ...)
    standardGeneric("getRankShift"))

#' @rdname getRankShift
#' @export
setGeneric("addRankShift", signature = "x", function(x, ...)
    standardGeneric("addRankShift"))
