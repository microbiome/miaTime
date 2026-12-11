#' @name
#' getBimodality
#'
#' @title
#' Calculate coefficient of bimodality.
#'
#' @description
#' This function calculates coefficient of bimodality for each taxa.
#'
#' @details
#' This function calculates coefficient of bimodality for each taxa. If the
#' dataset includes grouping, for instance, individual systems or patients,
#' the coefficient is calculated for each group separately.
#'
#' The coefficient of bimodality measures whether a taxon has bimodal abundance.
#' For instance, certain taxon can be high-abundant in some timepoints while
#' in others it might be rare. The coefficient can help to determine these
#' taxa.
#'
#' The coefficient of bimodality (b) is defined as follows:
#'
#' \deqn{b = \frac{1+skewness^{2}}{kurtosis+3}}
#'
#' where skewness is calculated as follows
#'
#' \deqn{skewness = \frac{\sum_{i=1}^{n}(x_{i}-\overline{x})^{3}/n}{
#' \sum_{i=1}^{n}(x_{i}-\overline{x})^{2}/n]^{3/2}}}
#'
#' and kurtosis is the excess kurtosis
#'
#' \deqn{kurtosis = \frac{\sum_{i=1}^{n}(x_{i}-\overline{x})^{4}/n}{
#' (\sum_{i=1}^{n}(x_{i}-\overline{x})^{2}/n)^{2}} - 3}
#'
#' The coefficient ranges from 0-1, where 1 means high bimodality (two equally
#' frequent values). A uniform distribution gives 5/9. The
#' coefficient was introduced in the paper Shade A et al. 2014, where they used
#' bimodality and abundance to determine conditionally rare taxa (CRT).
#'
#' With \code{method = "potential"}, the score comes from potential analysis
#' (Livina et al. 2010), repeated on bootstrap resamples as in Lahti et al.
#' (2014). In each resample, the abundances of a feature are smoothed with a
#' Gaussian kernel density, and the maxima of the density that are high and
#' well separated by minima count as modes. The score is the share of
#' resamples with more than one mode, from 0 (unimodal) to 1. Missing and
#' infinite values are ignored. Features with fewer than 15 values get
#' \code{NA}, because the score cannot be estimated from so few values. Small
#' random noise separates tied values, so set a seed for reproducible scores.
#'
#' @references
#'
#' Shade A, et al. (2014)
#' Conditionally Rare Taxa Disproportionately Contribute to Temporal Changes in
#' Microbial Diversity. doi: 10.1128/mbio.01371-14
#'
#' Livina V, et al. (2010)
#' Potential analysis reveals changing number of climate states during the
#' last 60 kyr. Climate of the Past 6, 77-82.
#'
#' Lahti L, et al. (2014)
#' Tipping elements in the human intestinal ecosystem.
#' Nature Communications 5, 4344.
#'
#' @return
#' \code{DataFrame} or \code{x} with results added to its \code{rowData}.
#'
#' @inheritParams addBaselineDivergence
#'
#' @param method \code{Character scalar}. The score: the coefficient of
#' bimodality (\code{"coefficient"}) or the multimodality score of potential
#' analysis (\code{"potential"}). (Default: \code{"coefficient"})
#'
#' @param name \code{Character scalar}. Specifies a column name for storing
#' bimodality results. (Default: \code{"bimodality"})
#'
#' @param ... additional arguments.
#' \itemize{
#'   \item \code{group}: \code{Character scalar}. Specifies a name of the column
#'   from \code{colData} that identifies the grouping of the samples.
#'   (Default: \code{NULL})
#'   \item \code{peak.threshold}: \code{Numeric scalar}. For
#'   \code{method = "potential"}, how much higher than its neighbouring
#'   minima a maximum must be to count as a mode, in units of the kernel
#'   height. (Default: \code{1})
#'   \item \code{bw.adjust}: \code{Numeric scalar}. For
#'   \code{method = "potential"}, multiplies the bandwidth of the density.
#'   (Default: \code{1})
#'   \item \code{bs.iter}: \code{Integer scalar}. For
#'   \code{method = "potential"}, the number of bootstrap resamples.
#'   (Default: \code{100})
#'   \item \code{min.density}: \code{Numeric scalar}. For
#'   \code{method = "potential"}, the lowest density of a mode, in units of
#'   the kernel height. (Default: \code{1})
#' }
#'
#' @examples
#' library(miaTime)
#'
#' data(SilvermanAGutData)
#' tse <- SilvermanAGutData
#'
#' # In this example, we are only interested on vessel 1, in samples with reads.
#' tse <- tse[, tse[["Vessel"]] == 1 & colSums(assay(tse, "counts")) > 0]
#' tse <- transformAssay(tse, method = "relabundance")
#'
#' # Calculate bimodality
#' b <- getBimodality(tse)
#' # Determine taxa with high bimodality
#' bimodal_taxa <- names(b)[ which(b[[1]] > 0.95) ]
#'
#' # Determine taxa with abundance > 0.5%
#' abundant <- getAbundant(
#'     tse, assay.type = "relabundance", abundant.th = 0.5/100)
#'
#' # The detected CRT
#' crt <- intersect(bimodal_taxa, abundant)
#' head(crt)
#'
#' # Multimodality from potential analysis, for the abundant taxa
#' set.seed(1)
#' p <- getBimodality(tse[abundant, ], assay.type = "relabundance",
#'     method = "potential", bs.iter = 20)
#' head(p[order(-p[[1]]), , drop = FALSE])
#'
#' @seealso
#' \code{\link[mia:getAbundant]{mia::getConditionallyLowAbundant()}}
#'
NULL

#' @rdname getBimodality
#' @export
setMethod("addBimodality", signature = c(x = "SummarizedExperiment"),
    function(x, name = "bimodality", ...){
        .check_input(name, "character scalar")
        x <- .check_and_get_altExp(x, ...)
        args <- c(
            list(x = x, name = name),
            list(...)[!names(list(...)) %in% c("altexp")])
        res <- do.call(getBimodality, args) |> as.list()
        x <- .add_values_to_colData(x, unname(res), names(res), MARGIN = 1L)
        return(x)
    }
)

#' @rdname getBimodality
#' @export
setMethod("getBimodality", signature = c(x = "SummarizedExperiment"),
    function(x, assay.type = "counts",
            method = c("coefficient", "potential"), ...){
        x <- .check_and_get_altExp(x, ...)
        .check_assay_present(assay.type, x)
        method <- match.arg(method)
        res <- .calculate_bimodality(x, assay.type, method, ...)
        return(res)
    }
)

################################ HELP FUNCTIONS ################################

# This function calculates bimodality for each group for eacg feature.
#' @importFrom dplyr group_by across all_of summarize
#' @importFrom tidyr pivot_wider
.calculate_bimodality <- function(
        tse, assay.type, method = "coefficient", name = "bimodality",
        group = NULL, ...){
    # This following line is to suppress "no visible binding for" messages
    # in cmdcheck
    .data <- b <- NULL

    .check_input(name, "character scalar")
    .check_input(group, c("character scalar", "NULL"), colnames(colData(tse)))
    # Get data as long format
    df <- meltSE(tse, assay.type = assay.type, add.col = group)
    # Calculate bimodality for each group and feature
    res <- df |>
        group_by(across(all_of(c(group, "FeatureID")))) |>
        summarize(
            b = switch(method,
                coefficient = .calculate_bimodality_coefficient(
                    .data[[assay.type]], ...),
                potential = .calculate_multimodality(.data[[assay.type]], ...)),
            .groups = "drop"
            )
    # If grouping was used, put data to wide format so that columns include
    # groups and rows features.
    if( !is.null(group) ){
        res <- res |>
            pivot_wider(
                names_from = all_of(group),
                values_from = b
            )
    }
    # Put into DataFrame format and wrangle rownames
    res <- DataFrame(res, check.names = FALSE)
    rownames(res) <- res[["FeatureID"]]
    res[["FeatureID"]] <- NULL
    # Make sure that the order of data reflects the original data.
    res <- res[match(rownames(tse), rownames(res)), , drop = FALSE]
    # Rename columns by user specified name
    if( ncol(res) == 1L ){
        colnames(res) <- name
    } else{
        colnames(res) <- paste0(name, "_", colnames(res))
    }
    return(res)
}

# Function to calculate bimodality coefficient for single vector/taxon
.calculate_bimodality_coefficient <- function(x, ...) {
    skewness <- .calculate_skewness(x, ...)
    # Excess kurtosis, 0 for a normal distribution
    kurtosis <- .calculate_kurtosis(x, ...) - 3
    b <- (1 + skewness^2) / (kurtosis + 3)
    return(b)
}

# Function to calculate skewness for single vector/taxon
.calculate_skewness <- function(x, ...) {
    mean_x <- mean(x, ...)
    n <- length(x)
    numerator <- sum((x - mean_x)^3) / n
    denominator <- (sum((x - mean_x)^2) / n)^(3/2)
    skewness <- numerator / denominator
    return(skewness)
}

# Function to calculate kurtosis for single vector/taxon
.calculate_kurtosis <- function(x, ...) {
    mean_x <- mean(x, ...)
    n <- length(x)
    numerator <- sum((x - mean_x)^4) / n
    denominator <- (sum((x - mean_x)^2) / n)^2
    kurtosis <- numerator / denominator
    return(kurtosis)
}

# Multimodality score of one feature from bootstrapped potential analysis
# (Livina et al. 2010; Lahti et al. 2014; as in microbiome::multimodality).
# Counting the modes of one sample is unstable: a few values more or less can
# fill the valley between two peaks or add a small bump. The samples are
# therefore resampled many times, and the score is the share of resamples
# with more than one mode: 0 means always unimodal, 1 always multimodal.
# bs.iter is the number of resamples; the other arguments in ... go to
# .potential_maxima().
#' @importFrom stats rnorm
.calculate_multimodality <- function(x, bs.iter = 100, ...){
    # Drop missing and infinite values: Inf would make sd(x), and so the
    # noise below, NaN
    x <- x[is.finite(x)]
    # Without values there is nothing to score
    if( length(x) == 0L ){
        return(NA_real_)
    }
    # A constant feature has one mode
    if( length(unique(x)) == 1L ){
        return(0)
    }
    # The density grid has one point per five values, and two modes need at
    # least three points (peak, valley, peak). With fewer than 15 values the
    # score would always be 0, so it is not computed.
    if( floor(0.2 * length(x)) < 3L ){
        return(NA_real_)
    }
    # Small noise separates tied values (for example many zeros), which
    # would otherwise give a spiky density. It is random, so the score
    # depends on the seed.
    x <- x + rnorm(length(x), sd = sd(x) / 100)
    # Number of modes in each resample. A resample draws as many values as
    # there are samples, with replacement, so some samples appear several
    # times and others not at all.
    n_modes <- vapply(seq_len(bs.iter), function(i){
        xb <- x[sample(length(x), replace = TRUE)]
        length(.potential_maxima(xb, ...))
    }, numeric(1))
    # Share of resamples that had more than one mode
    res <- 1 - mean(n_modes <= 1)
    return(res)
}

# Modes of x, as positions on the density grid. The values are smoothed into
# a density; its peaks are candidate modes. A peak counts as a mode only if
# it is high enough (min.density) and rises clearly above the valleys next
# to it (peak.threshold). Both limits are in units of "height" below.
# In potential analysis, the peaks of the density are the wells of the
# potential -log(density), i.e. the stable states; the potential itself is
# not needed to find them.
#' @importFrom stats density dnorm
.potential_maxima <- function(
        x, peak.threshold = 1, bw.adjust = 1, min.density = 1, ...){
    # Gaussian kernel density: one bell per value, summed. The bell width
    # comes from Scott's rule ("nrd"), multiplied by bw.adjust (larger means
    # smoother, so fewer modes). The density is evaluated on a grid of one
    # point per five values, from the smallest to the largest value.
    de <- density(x, bw = "nrd", adjust = bw.adjust, kernel = "gaussian",
        n = floor(0.2 * length(x)), from = min(x), to = max(x))
    # Scale the density so that its area over the grid is 1: grid step times
    # the sum of the heights. From here on, f is a vector of heights and
    # positions are grid indices.
    f <- de[["y"]] / sum(diff(de[["x"]][seq_len(2)]) * de[["y"]])
    # Yardstick for "high enough": the top of one kernel bell, divided by the
    # grid size. Roughly the bump that a few values alone would make.
    height <- dnorm(0, sd = de[["bw"]]) / length(f)
    # All peaks of the density
    maxima <- .find_maxima(f)
    # Filter 1: drop peaks lower than min.density yardsticks. These are bumps
    # in the tails made by a few stray values.
    maxima <- maxima[f[maxima] >= min.density * height]
    # Valleys: the peaks of -f are the valleys of f. Keep one valley, the
    # lowest, between each pair of neighbouring peaks.
    minima <- .between_minima(f, maxima, .find_maxima(-f))
    # Filter 2: a peak that rises less than peak.threshold yardsticks above
    # one of its neighbouring valleys is only a shoulder of a bigger hill.
    # Drop it, together with the higher of its two valleys, so that the
    # shoulder and its neighbour become one hill. The peaks are visited from
    # left to right, and later peaks no longer see dropped valleys. Peaks
    # and valleys are only flagged here, so that the indices stay valid.
    drop_max <- logical(length(maxima))
    drop_min <- logical(length(minima))
    for( j in seq_along(maxima) ){
        # Valleys that are still in use, to the right and left of this peak
        right <- minima[minima > maxima[j] & !drop_min]
        left <- minima[minima < maxima[j] & !drop_min]
        # i1: nearest valley on the right, or on the left if there is none on
        # the right (last peak); NULL if there are no valleys at all
        i1 <- if( length(right) ) min(right) else if( length(left) )
            max(left)
        # i2: nearest valley on the left, or i1 if there is none (first peak)
        i2 <- if( length(left) ) max(left) else i1
        # The smaller of the two rises decides. With no valleys (a single
        # peak), there is nothing to compare and the peak is kept.
        if( !is.null(i1) &&
                min(f[maxima[j]] - f[i1], f[maxima[j]] - f[i2]) <
                peak.threshold * height ){
            drop_max[j] <- TRUE
            drop_min[minima == if( f[i1] > f[i2] ) i1 else i2] <- TRUE
        }
    }
    # The peaks that are left are the modes
    maxima <- maxima[!drop_max]
    return(maxima)
}

# Indices of the local maxima (peaks) of f; a flat top gives its middle
# index. A peak is where the curve turns from rising to falling.
.find_maxima <- function(f){
    # Direction of each step: +1 up, -1 down, 0 flat. d[k] is the step into
    # point k. The -Inf padding makes the first step rise and the last one
    # fall, so the end points can be peaks too.
    d <- sign(diff(c(-Inf, f, -Inf)))
    # Plateaus take the direction of the previous change, so that a flat top
    # is detected at its right edge and the walk below finds its left edge.
    for( i in which(d == 0) ){
        d[i] <- d[i - 1L]
    }
    # Up (+1) followed by down (-1): diff(d) is -2 at a peak
    ends <- which(diff(d) < 0)
    # For each peak, walk left while the height stays the same, to find
    # where a flat top starts (without a flat top, start == end)
    starts <- vapply(ends, function(e){
        s <- e
        while( s > 1L && f[s - 1L] == f[e] ){
            s <- s - 1L
        }
        s
    }, numeric(1))
    # The middle of each peak or flat top
    peaks <- round((starts + ends) / 2)
    return(peaks)
}

# The valley between each pair of neighbouring peaks: the lowest of the
# minima between them (their middle, if several are equally low). Minima
# outside the outermost peaks, such as the end points, are left out.
.between_minima <- function(f, maxima, minima){
    # With fewer than two peaks there is nothing to separate
    if( length(maxima) < 2L ){
        return(integer(0))
    }
    # For the pair (peak i - 1, peak i), the minima strictly between them
    # and the lowest of those; NULL if there is none
    res <- lapply(seq_along(maxima)[-1L], function(i){
        m <- minima[minima > maxima[i - 1L] & minima < maxima[i]]
        if( length(m) ) round(mean(m[f[m] == min(f[m])]))
    })
    # One valley per pair; unlist() drops any NULL
    res <- res |> unlist()
    return(res)
}
