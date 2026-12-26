#' @name
#' getFate
#'
#' @export
#'
#' @title
#' Fate of features through a perturbation
#'
#' @description
#' Finds which features each subject kept, regained, lost and gained between
#' windows of time, for instance before, during and after antibiotics.
#'
#' @details
#' A feature is present in a window when its abundance is above
#' \code{detection} in at least one sample of the window. Its fate is
#' \itemize{
#'   \item kept: present before, during and after,
#'   \item regained: present before and after but not during,
#'   \item lost: present before but not after,
#'   \item new: present after but not before,
#'   \item transient: present only during.
#' }
#' With two windows, before and after, a feature present in both is kept, and
#' regained and transient features cannot be told. Features present in no
#' window are left out. Taur et al. (2018) and Xue et al. (2023) used similar
#' classes to describe recovery after antibiotics.
#'
#' Absent means not detected. More samples or reads in a window find more
#' rare features, and this alone changes the fates: with more samples before,
#' more features look lost; with more samples after, more look new; and with
#' few samples during, more look regained. Subjects with different numbers of
#' samples cannot be compared either. Give \code{n.samples} to use the same
#' number of samples in every window of every subject. For unequal sequencing
#' depth, use \code{\link[mia:rarefyAssay]{rarefyAssay()}} first or a higher
#' \code{detection}. When one feature blooms, rare features can fall below
#' detection without being lost, and rarefying does not correct this. Some
#' features look lost or new even without a perturbation, so compare with
#' control subjects that have the same windows.
#'
#' Subjects without samples in every window are left out, with a message.
#' Missing values are ignored, and samples with only missing values are not
#' used. If a feature has no value in a window and its fate depends on that
#' window, the feature is left out for that subject, with a message.
#'
#' @references
#' Taur Y, et al. (2018) Reconstitution of the gut microbiota of
#' antibiotic-treated patients by autologous fecal microbiota transplant.
#' Science Translational Medicine 10(460), eaap9489.
#' doi: 10.1126/scitranslmed.aap9489
#'
#' Xue KS, et al. (2023) Prolonged delays in human microbiota transmission
#' after a controlled antibiotic perturbation. bioRxiv.
#' doi: 10.1101/2023.09.26.559480
#'
#' @return
#' \code{getFate} returns a \code{DataFrame} with one row per subject and
#' feature present in any window, and the columns \code{FeatureID},
#' \code{group} (when given), \code{fate}, \code{mean_before} and
#' \code{mean_after} (the mean abundance in the first and last window, in the
#' units of \code{assay.type}), and \code{n_before}, \code{n_during} (with
#' three windows) and \code{n_after} (the number of samples of the subject used
#' in each window).
#' \code{addFate} returns \code{x} with the table in its \code{metadata}.
#'
#' @inheritParams addBaselineDivergence
#'
#' @param window.col \code{Character scalar}. Specifies a factor from
#' \code{colData(x)} with two or three levels in the order of time: before,
#' (during) and after. The levels of a factor made from text are in alphabetical
#' order; set them with \code{factor(x, levels = ...)}. Samples with \code{NA}
#' are not used.
#'
#' @param assay.type \code{Character scalar}. Specifies which assay values are
#' used. (Default: \code{"counts"})
#'
#' @param group \code{NULL} or \code{Character scalar}. Specifies a column
#' from \code{colData(x)} that identifies the subjects. Samples with \code{NA}
#' are not used. If \code{NULL}, all samples are from one subject.
#' (Default: \code{NULL})
#'
#' @param detection \code{Numeric scalar}. Abundance above which a feature is
#' considered present. (Default: \code{0})
#'
#' @param n.samples \code{NULL} or \code{Integer scalar}. If specified, only
#' the last \code{n.samples} samples of each window are used, and subjects
#' with fewer are left out. Requires \code{time.col}; samples without a time
#' are not used. Samples at the same time are counted separately, and the first
#' of them in \code{x} are taken first. If \code{NULL}, all samples are used.
#' (Default: \code{NULL})
#'
#' @param time.col \code{NULL} or \code{Character scalar}. Specifies a column
#' from \code{colData(x)} with the sampling times. Used to check the order of
#' the windows and to find the last \code{n.samples} samples.
#' (Default: \code{NULL})
#'
#' @param name \code{Character scalar}. Specifies a name for storing the
#' results. (Default: \code{"fate"})
#'
#' @param ... additional arguments.
#'
#' @examples
#' library(miaTime)
#'
#' # Daily samples of four artificial guts. The feed of vessels 1 and 2 was
#' # found blocked on day 13, and this could have started any time after day
#' # 11; vessels 3 and 4 are controls.
#' data(SilvermanAGutData)
#' tse <- SilvermanAGutData
#' tse <- tse[, tse$SampleType == "Daily" &
#'     tse$Normal_Noise_Sample == "Normal"]
#' tse$window <- cut(tse$Time.hr / 24, breaks = c(0, 11, 14, 20),
#'     labels = c("before", "during", "after"))
#'
#' # Fate of each taxon in each vessel, from two samples per window
#' df <- getFate(tse, window.col = "window", group = "Vessel",
#'     n.samples = 2, time.col = "Time.hr")
#' df
#'
#' # The controls lose taxa too, but gain fewer than the disrupted vessels
#' table(df$Vessel, df$fate)
#'
#' # Store the results in metadata
#' tse <- addFate(tse, window.col = "window", group = "Vessel",
#'     n.samples = 2, time.col = "Time.hr")
#' metadata(tse)[["fate"]]
#'
#' @seealso
#' \code{\link[miaTime:getTurnover]{getTurnover()}}
NULL

#' @rdname getFate
#' @export
setMethod("addFate", signature = c(x = "SummarizedExperiment"),
    function(x, name = "fate", ...){
        temp <- .check_input(name, list("character scalar"))
        res <- getFate(x, ...)
        x <- .add_values_to_metadata(x, name, res, ...)
        return(x)
    }
)

#' @rdname getFate
#' @export
setMethod("getFate", signature = c(x = "SummarizedExperiment"),
    function(x, window.col, assay.type = "counts", group = NULL,
            detection = 0, n.samples = NULL, time.col = NULL, ...){
        ############################## Input check #############################
        x <- .check_and_get_altExp(x, ...)
        temp <- .check_input(
            window.col, list("character scalar"), colnames(colData(x)))
        window <- x[[window.col]]
        if( !is.factor(window) || !nlevels(window) %in% c(2L, 3L) ){
            stop("'window.col' must specify a factor from colData(x) with ",
                "two or three levels: before, (during) and after.",
                call. = FALSE)
        }
        empty <- levels(window)[!levels(window) %in% window]
        if( length(empty) > 0L ){
            stop("'window.col' has levels without samples: ",
                toString(empty), ". Remove them with droplevels() if there ",
                "is no such window.", call. = FALSE)
        }
        .check_assay_present(assay.type, x)
        temp <- .check_input(
            group, list(NULL, "character scalar"), colnames(colData(x)))
        temp <- .check_input(detection, list("numeric scalar"))
        temp <- .check_input(
            n.samples, list(NULL, "integer scalar"), limits = list(lower = 0))
        temp <- .check_input(
            time.col, list(NULL, "character scalar"), colnames(colData(x)))
        if( !is.null(time.col) && !is.numeric(x[[time.col]]) ){
            stop("'time.col' must specify numeric column from colData(x)",
                call. = FALSE)
        }
        if( !is.null(n.samples) && is.null(time.col) ){
            stop("'n.samples' requires 'time.col'.", call. = FALSE)
        }
        if( is.null(rownames(x)) ){
            rownames(x) <- paste0("row", seq_len(nrow(x)))
        }
        mat <- as.matrix(assay(x, assay.type))
        if( detection == 0 && any(mat < 0, na.rm = TRUE) ){
            stop("The assay has negative values, so abundance above ",
                "'detection = 0' does not tell which features are present.",
                call. = FALSE)
        }
        ########################### Input check end ############################
        subject <- if( is.null(group) ) rep("all", ncol(x)) else x[[group]]
        time <- if( !is.null(time.col) ) x[[time.col]]
        .check_window_order(window, subject, time)
        # Samples without any value do not tell which features are present
        window[colSums(!is.na(mat)) == 0] <- NA
        samples <- .get_window_samples(window, subject, time, n.samples)
        res <- .calculate_fate(mat, samples, detection)
        if( is.null(group) ){
            res[["group"]] <- NULL
        } else{
            names(res)[names(res) == "group"] <- group
        }
        return(DataFrame(res, check.names = FALSE))
    }
)

################################ HELP FUNCTIONS ################################

# Checks that the levels of the window are in the order of time. With levels
# in the wrong order, for instance alphabetical, lost features would look new.
.check_window_order <- function(window, subject, time){
    if( is.null(time) ){
        message("Order of the windows: ", toString(levels(window)),
            ". Give 'time.col' to check it.")
        return(invisible(NULL))
    }
    window[is.na(time)] <- NA
    wrong <- vapply(
        split(seq_along(subject), subject, drop = TRUE), function(idx){
            # Windows can share a time point, where one ends and another starts
            idx <- idx[order(time[idx], window[idx])]
            return(is.unsorted(as.integer(window[idx]), na.rm = TRUE))
        }, logical(1))
    if( any(wrong) ){
        stop("The levels of 'window.col' (", toString(levels(window)),
            ") are not in the order of 'time.col' in ", sum(wrong),
            " subject(s).", call. = FALSE)
    }
    return(invisible(NULL))
}

# Finds the samples of each subject in each window. Returns a list with one
# element per subject: a list with the indices of the samples in each window.
# Subjects without enough samples in every window are left out.
.get_window_samples <- function(window, subject, time, n.samples){
    if( !is.null(n.samples) ){
        window[is.na(time)] <- NA
    }
    samples <- lapply(
        split(seq_along(subject), subject, drop = TRUE), function(idx){
            # Latest sample first; tied samples keep their order
            if( !is.null(n.samples) ){
                idx <- idx[order(time[idx], decreasing = TRUE)]
            }
            return(split(idx, window[idx]))
        })
    n_min <- if( is.null(n.samples) ) 1L else n.samples
    complete <- vapply(
        samples, function(idx) all(lengths(idx) >= n_min), logical(1))
    if( !any(complete) ){
        stop("No subject has at least ", n_min, " sample(s) in every window.",
            call. = FALSE)
    }
    if( !all(complete) ){
        message(sum(!complete), " of ", length(complete), " subjects do not ",
            "have at least ", n_min, " sample(s) in every window and are ",
            "left out: ", toString(names(samples)[!complete], width = 200))
    }
    samples <- samples[complete]
    if( !is.null(n.samples) ){
        samples <- lapply(samples, function(idx)
            lapply(idx, function(i) i[seq_len(n.samples)]))
    }
    n <- unlist(lapply(samples, lengths))
    if( length(unique(n)) > 1L ){
        warning("The windows or subjects have different numbers of samples. ",
            "More samples find more features, which changes the fates. Use ",
            "'n.samples' to take the same number from every window.",
            call. = FALSE)
    }
    return(samples)
}

# Fate of each feature (row) in each subject. The samples come from
# .get_window_samples().
.calculate_fate <- function(mat, samples, detection){
    res <- lapply(seq_along(samples), function(i){
        # Abundances in each window (features x samples)
        windows <- lapply(samples[[i]], function(j) mat[, j, drop = FALSE])
        names(windows) <- if( length(windows) == 2L ) c("before", "after") else
            c("before", "during", "after")
        present <- lapply(windows, .is_present, detection = detection)
        n <- lapply(windows, ncol)
        names(n) <- paste0("n_", names(n))
        df <- data.frame(
            FeatureID = rownames(mat),
            group = names(samples)[i],
            fate = .get_fate(present[["before"]], present[["during"]],
                present[["after"]]),
            mean_before = rowMeans(windows[["before"]], na.rm = TRUE),
            mean_after = rowMeans(windows[["after"]], na.rm = TRUE),
            n,
            row.names = NULL)
        return(df[df[["fate"]] != "never", ])
    })
    res <- do.call(rbind, res)
    unknown <- res[["fate"]] == "unknown"
    if( any(unknown) ){
        message(sum(unknown), " fate(s) are unknown because of missing ",
            "values and are left out.")
        res <- res[!unknown, ]
    }
    rownames(res) <- NULL
    # Two windows cannot tell regained and transient features
    fates <- if( "n_during" %in% colnames(res) )
        c("kept", "regained", "lost", "new", "transient") else
        c("kept", "lost", "new")
    res[["fate"]] <- factor(res[["fate"]], levels = fates)
    return(res)
}

# Whether each feature is above detection in any sample of a window; NA if the
# feature has no value in the window.
.is_present <- function(mat, detection){
    present <- rowSums(mat > detection, na.rm = TRUE) > 0
    present[rowSums(!is.na(mat)) == 0] <- NA
    return(present)
}

# Fate from the presence in each window. The presence can be NA; the fate is
# unknown only if it depends on the missing presence.
.get_fate <- function(before, during, after){
    # With two windows, no feature can be regained or transient
    if( is.null(during) ){
        during <- before
    }
    fate <- rep("unknown", length(before))
    fate[which(before & during & after)] <- "kept"
    fate[which(before & !during & after)] <- "regained"
    fate[which(before & !after)] <- "lost"
    fate[which(!before & after)] <- "new"
    fate[which(!before & during & !after)] <- "transient"
    fate[which(!before & !during & !after)] <- "never"
    return(fate)
}
