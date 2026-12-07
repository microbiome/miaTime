#' @name
#' getCox
#'
#' @export
#'
#' @title
#' Survival analysis
#'
#' @description
#' Fit a (penalized) Cox proportional hazards model on microbiome data contained
#' in a SummarizedExperiment object. Data transformations (e.g. pairwise
#' log-ratios) should be handled upstream
#' (e.g. with \code{mia::transformAssay()}).
#'
#' @details
#' \code{getCox()} fits a Cox proportional hazards model with the
#' features of \code{assay.type} as predictors. By default
#' (\code{penalized = TRUE}), an elastic net penalized model is fitted with
#' \code{glmnet::cv.glmnet()}, and the penalty is selected by
#' cross-validation using the concordance index. With
#' \code{penalized = FALSE}, a standard model is fitted with
#' \code{survival::coxph()}.
#'
#' If \code{col.var} is specified, the penalized model first fits the
#' covariates with \code{coxph()} and uses their linear predictor as an
#' offset, so that the features are evaluated on top of the covariates. In the
#' standard model, the covariates are included as predictors.
#'
#' The features are used as they are. Transformations, such as pairwise
#' log-ratios, should be applied beforehand.
#'
#' Coefficients with absolute value not above \code{coef.threshold} are
#' removed, and the remaining coefficients are rescaled so that their absolute
#' values sum to 2, as in log-contrast models (Pujolassos et al. 2024). The
#' rescaled coefficients show the direction and relative weight of each
#' feature, but they are not log hazard ratios. The unscaled coefficients are
#' available from \code{fit}. Risk scores and C-index are calculated from the
#' fitted model and are not affected by the rescaling.
#'
#' \code{addCox()} adds the coefficients to \code{rowData} (\code{NA}
#' for features not in the model), the risk scores to \code{colData}, and the
#' full results to \code{metadata}.
#'
#' @param x A \code{SummarizedExperiment} object. For \code{plot()}, the
#' result of \code{getCox()}.
#'
#' @param time.col \code{Character scalar}. Column name in \code{colData(x)}
#' representing time to event or follow-up time. Must be numeric.
#'
#' @param event.col \code{Character scalar}. Column name in \code{colData(x)}
#' representing event occurrence. Accepts numeric (\code{0}/\code{1}) or
#' logical (\code{TRUE}/\code{FALSE}) values.
#'
#' @param col.var \code{Character vector}. Optional. Specifies covariate
#' columns in \code{colData(x)} to adjust for in the survival model.
#' (Default: \code{NULL})
#'
#' @param ... additional arguments.
#' \itemize{
#'   \item \code{penalized}: \code{Logical}. If \code{TRUE}, fit penalized Cox
#'   regression using \code{glmnet}. If \code{FALSE}, fit standard Cox model
#'   using \code{survival::coxph}. (Default: \code{TRUE})
#'
#'   \item \code{lambda}: \code{Character or numeric}. Penalization parameter
#'   passed to \code{\link[glmnet]{cv.glmnet}}. Use \code{"lambda.1se"},
#'   \code{"lambda.min"}, or a numeric value. (Default: \code{"lambda.1se"})
#'
#'   \item \code{alpha}: \code{Numeric scalar}. Elastic net mixing parameter
#'   that controls the balance between Lasso and Ridge regression:
#'   \code{alpha = 1} corresponds to Lasso,
#'   \code{alpha = 0} corresponds to Ridge.
#'   Values between 0 and 1 specify a combination of the two.
#'   (Default: \code{0.9})
#'
#'   \item \code{nfolds}: \code{Integer scalar}. Number of cross-validation
#'   folds for \code{cv.glmnet}. (Default: \code{10})
#'
#'   \item \code{max.features}: \code{Integer scalar}. Optional. Maximum
#'   number of features (log-ratios) to include in the model.
#'   (Default: \code{NULL})
#'
#'   \item \code{coef.threshold}: \code{Numeric scalar}. Minimum absolute value
#'   for a coefficient to be included in the final model. (Default: \code{0})
#' }
#'
#' @param name \code{Character vector} of length 3. Names for the
#' coefficients in \code{rowData}, the risk scores in \code{colData} and the
#' full results in \code{metadata}.
#' (Default: \code{c("cox_coef", "cox_risk_score", "cox")})
#'
#' @inheritParams addBaselineDivergence
#'
#' @param type \code{Character scalar}. What \code{plot()} shows:
#' \code{"coef"} for the coefficients of the features in the model, or
#' \code{"survival"} for Kaplan-Meier curves of the samples with risk scores
#' above and below the median. (Default: \code{"coef"})
#'
#' @return \code{getCox()} returns a list of class \code{"miatime_cox"} with
#' model summaries:
#' \itemize{
#'   \item \code{coef}: estimated model coefficients
#'   \item \code{risk_scores}: predicted risk scores
#'   \item \code{c_index}: apparent concordance index
#'   \item \code{c_index_cv_mean}: mean cross-validated C-index (if penalized)
#'   \item \code{c_index_cv_sd}: SD of cross-validated C-index (if penalized)
#'   \item \code{fit}: fitted model object (coxph or cv.glmnet)
#'   \item \code{time}, \code{event}: time to event and event status of the
#'   samples
#' }
#' \code{addCox()} returns \code{x} with the results added.
#' \code{plot()} returns a \code{ggplot} object.
#'
#' @seealso \code{\link[coda4microbiome]{coda_coxnet}},
#' \code{\link[glmnet]{cv.glmnet}}
#'
#' @references
#' Meritxell Pujolassos , Antoni Susín , M.Luz Calle (2024).
#' \emph{Microbiome compositional data analysis for survival studies }
#' NAR Genomics and Bioinformatics, 6(2), lqae038.
#' \doi{10.1093/nargab/lqae038}
#'
#' @examples
#' data(crohn_survival)
#' tse <- crohn_survival
#' tse <- transformAssay(tse, method = "relabundance")
#' set.seed(1)
#' tse <- addCox(
#'     tse, assay.type = "relabundance",
#'     time.col = "event_time", event.col = "event"
#' )
#'
#' # The concordance index and the coefficients of the features in the model
#' res <- metadata(tse)[["cox"]]
#' res[["c_index"]]
#' plot(res)
#'
#' # Time to event of samples with risk scores above and below the median;
#' # the scores come from the data the model was fitted to, so the separation
#' # is optimistic
#' plot(res, type = "survival")
#'
NULL

#' @rdname getCox
#' @export
setMethod("addCox", signature = c(x = "SummarizedExperiment"),
    function(
        x, time.col, event.col,
        name = c("cox_coef", "cox_risk_score", "cox"), ...){
        .check_input(name, "character vector", length = 3L)
        x <- .check_and_get_altExp(x, ...)
        # Run analysis
        args <- c(
            list(x = x, time.col = time.col, event.col = event.col),
            list(...)[!names(list(...)) %in% c("altexp")])
        res <- do.call(getCox, args)
        # Add feature coefficients to rowData. Features that are not in the
        # model get NA.
        coefs <- unname(res[["coef"]][rownames(x)])
        x <- .add_values_to_colData(x, list(coefs), name[[1L]], MARGIN = 1L)
        # Add risk scores to colData
        x <- .add_values_to_colData(x, list(res[["risk_scores"]]), name[[2L]])
        # Add all results to metadata
        x <- .add_values_to_metadata(x, name[[3L]], res, ...)
        return(x)
    }
)

#' @rdname getCox
#' @export
setMethod("getCox", signature(x = "SummarizedExperiment"),
    function(x, time.col, event.col, assay.type = "counts", col.var = NULL,
        ...){
        # Input checks
        x <- .check_data_for_survival(
            x, time.col, event.col, col.var, assay.type, ...)
        # Extract data
        args <- .get_data_for_survival(
            x, time.col, event.col, col.var, assay.type)
        args <- c(args, list(...))
        # Fit survival model
        res <- do.call(.calc_survival, args)
        # Keep the outcome for plotting
        res[["time"]] <- args[["time"]]
        res[["event"]] <- args[["status"]]
        class(res) <- c("miatime_cox", class(res))
        return(res)
    }
)

#' @rdname getCox
#' @importFrom ggplot2 ggplot aes .data geom_segment geom_point geom_step labs
#'     theme_minimal
#' @importFrom survival Surv survfit
#' @importFrom stats median
#' @export
plot.miatime_cox <- function(x, type = c("coef", "survival"), ...){
    type <- match.arg(type)
    if( type == "coef" ){
        p <- .plot_cox_coef(x, coefs)
    } else {
        p <- .plot_cox_survival(x)

    }
    return(p)
}

############################# Internal helpers #################################

# Check input validity for survival analysis
#
# Ensures that the required columns for survival analysis are present in
# colData, are of the correct type, and that the requested assay exists.
.check_data_for_survival <- function(
        x, time.col, event.col, col.var, assay.type, ...){
    # Ensure we are working with the correct alternative experiment
    x <- .check_and_get_altExp(x, ...)
    # Check that 'time.col' exists in colData and is a character scalar
    .check_input(time.col, list("character scalar"), colnames(colData(x)))
    # Check that 'event.col' exists in colData and is a character scalar
    .check_input(event.col, list("character scalar"), colnames(colData(x)))
    # Check that the requested assay is present in the object
    .check_assay_present(assay.type, x)
    # Verify that the time column contains numeric values
    if( !is.numeric(x[[time.col]]) ){
        stop("'time.col' must be numeric.", call. = FALSE)
    }
    # Verify that the status column is either logical or numeric (0/1)
    if( !is.logical(x[[event.col]]) && !is.numeric(x[[event.col]]) ){
        stop("'event.col' must be numeric (0/1) or logical.", call. = FALSE)
    }
    # If a grouping variable is provided, check it exists in colData
    if( !is.null(col.var) ){
        .check_input(col.var, list("character vector"), colnames(colData(x)))
    }
    return(x)
}

# Extract and prepare data for survival analysis
#
# Retrieves the assay matrix, survival time, survival status,
# and optional covariates from the input object,
# formatted for downstream survival models.
.get_data_for_survival <- function(
        x, time.col, event.col, col.var, assay.type){
    # Extract assay data (samples as rows, features as columns)
    mat <- assay(x, assay.type) |> t()
    # Extract survival time column and ensure numeric
    time <- x[[time.col]] |> as.numeric()
    # Extract survival status column and ensure numeric (0/1)
    status <- x[[event.col]] |> as.numeric()
    # Extract optional covariates from colData
    if( !is.null(col.var) ){
        col.var <- colData(x)[, col.var, drop = FALSE] |> as.data.frame()
    }
    # Return prepared components in a list
    res <- list(
        mat = mat,
        time = time,
        status = status,
        col.var = col.var
    )
    return(res)
}


# Dispatcher to fit a survival model
#
# Chooses between a penalized Cox model (via glmnet) and a standard Cox
# proportional hazards model, based on the `penalized` argument.
.calc_survival <- function(mat, time, status, col.var, penalized = TRUE, ...){
    if( !.is_a_bool(penalized) ){
        stop("'penalized' must be TRUE or FALSE.", call. = FALSE)
    }
    FUN <- if( penalized ) .fit_penalized_cox else .fit_standard_cox
    res <- FUN(mat = mat, time = time, status = status, col.var = col.var, ...)
    return(res)
}

# Fit a penalized Cox proportional hazards model using glmnet
#
# Performs cross-validated elastic net penalized Cox regression. Optional
# covariates
# can be included via an offset.
#' @importFrom survival Surv coxph
#' @importFrom glmnet cv.glmnet glmnet
#' @importFrom stats predict
.fit_penalized_cox <- function(
        mat, time, status, col.var, alpha = 0.9, nfolds = 10,
        lambda = "lambda.1se", ...){
    # Create survival response object as glmnet requires a Surv object for Cox
    # regression
    y <- Surv(time, status)

    # Fit Cox model for covariates (if provided) and use as offset. This is done
    # to estimate how microbiome profile improves the prediction compared to
    # conventional clinical variables.
    offset <- NULL
    if( !is.null(col.var) ){
        # Fit standard Cox on covariates only
        df_covar <- data.frame(col.var, check.names = FALSE)
        model_covar <- coxph(y ~ ., data = df_covar)
        # Compute the linear predictor (log-hazard ratio) from the
        # covariate-only Cox model.
        offset <- predict(model_covar, type = "lp")
    }

    # Fit penalized Cox model with cross-validation. Cross-validation identifies
    # the optimal penalty (lambda) while controlling overfitting. This model
    # uses microbial profile as predictor. If covariates where specified, the
    # model is built on top of the covariate-only model, i.e., to assess how
    # much microbes improve the prediction.
    fit <- cv.glmnet(
        x = mat, y = y, family = "cox", type.measure = "C",
        alpha = alpha, nfolds = nfolds, keep = TRUE,
        offset = offset
    )

    # Select lambda value based on user input and optional max.features
    # constraint to allow selecting lambda that balances model sparsity and
    # predictive performance
    lambda_value <- .lambda_selector(fit, lambda, ...)
    # Extract coefficients at chosen lambda
    coefs <- coef(fit, s = lambda_value)
    coefs <- setNames(as.vector(coefs), rownames(coefs))
    coefs <- .filter_and_normalize_coefs(coefs, ...)

    # Compute risk scores for all samples
    risk_scores <- predict(fit, mat, s = lambda_value, newoffset = offset) |>
        as.numeric()
    # Compute concordance index
    c_index <- .compute_c_index(risk_scores, y, penalized = TRUE)

    # Identify row in CV results corresponding to chosen lambda
    id_row <- which(fit[["glmnet.fit"]][["lambda"]] >= lambda_value) |> max()

    # Return all results as a list
    res <- list(
        coef = coefs,
        risk_scores = risk_scores,
        c_index = c_index,
        c_index_cv_mean = fit[["cvm"]][[id_row]],
        c_index_cv_sd = fit[["cvsd"]][[id_row]],
        fit = fit
    )
    return(res)
}

# Fit a standard Cox proportional hazards model
#
# Performs a standard (unpenalized) Cox regression on features and optional
# covariates. This is used when no penalization is desired.
.fit_standard_cox <- function(mat, time, status, col.var, ...){
    # Create survival response object as it is required input format for coxph
    y <- Surv(time, status)
    # Combine features and optional covariates into one data frame. The
    # response is not included, as all columns are used as predictors. Keep
    # the original feature names.
    if( is.null(col.var) ){
        df <- data.frame(mat, check.names = FALSE)
    } else {
        df <- data.frame(mat, col.var, check.names = FALSE)
    }

    # Fit standard Cox proportional hazards model
    fit <- coxph(y ~ ., data = df)

    # Extract raw coefficients. Non-syntactic names are backquoted in the
    # model terms.
    coefs <- coef(fit)
    names(coefs) <- gsub("^`|`$", "", names(coefs))
    # Filter and normalize coefficients
    coefs <- .filter_and_normalize_coefs(coefs, ...)
    #  Compute risk scores for all samples
    risk_scores <- predict(fit, type = "lp")
    #  Compute apparent concordance index
    c_index <- .compute_c_index(risk_scores, y, fit, penalized = FALSE)

    # Return results as a list
    res <- list(
        coef = coefs,
        risk_scores = as.numeric(risk_scores),
        c_index = c_index,
        fit = fit
    )
    return(res)
}

# Filter and normalize coefficients
#
# Removes coefficients with magnitude below a threshold and rescales the
# remaining coefficients.
.filter_and_normalize_coefs <- function(coefs, coef.threshold = 0, ...) {
    # Identify coefficients exceeding the threshold in absolute value
    # to remove very small coefficients so that we can focus on meaningful
    # predictors
    res <- coefs[ abs(coefs) > coef.threshold ]
    # Rescale the remaining coefficients
    if( length(res) > 0L ){
        res <- 2*res / sum(abs(res))
    }
    return(res)
}

# Compute concordance index (C-index) for survival predictions
#
# Evaluates the discriminative ability of a survival model:
# how well the predicted risk scores rank patients according to observed
# survival.
#' @importFrom glmnet Cindex
.compute_c_index <- function(risk_scores, y, fit = NULL, penalized = TRUE){
    res <- NA
    if( !(length(risk_scores) == 0 || all(risk_scores == 0)) ){
        if( penalized ){
            #  Penalized Cox: use glmnet's Cindex function
            res <- Cindex(pred = risk_scores, y)
        } else {
            # Standard Cox: extract C-index from the model summary
            res <- summary(fit)[["concordance"]][[1L]]
        }
    }
    return(res)
}

# Select lambda value from a cross-validated glmnet fit
#
# Allows choosing lambda based on CV results or restricting the model to a
# maximum number of variables.
.lambda_selector <- function(fit, lambda, max.features = NULL, ...) {
    # Handle max.features cutoff
    if( !is.null(max.features) ){
        # Identify lambda values with at most max.features non-zero
        # coefficients.
        valid <- which(fit[["glmnet.fit"]][["df"]] <= max.features)
        # If such lambdas exist, choose the lambda for model that has
        # highest number of taxa.
        if( length(valid) > 0L ){
            lambda <- fit[["glmnet.fit"]][["lambda"]][max(valid)]
        }
    }
    # Handle lambda selection by name
    if( is.character(lambda) ){
        # Convert character string to actual numeric lambda value from fit
        # Why: "lambda.min" or "lambda.1se" are stored inside fit; this
        # retrieves the correct numeric value
        lambda <- fit[[lambda]]
    }
    return(lambda)
}

# Plot cox models coefficient
.plot_cox_coef <- function(x, coefs){
    coefs <- sort(x[["coef"]][x[["coef"]] != 0])
    if( length(coefs) == 0L ){
        stop("The model has no features with a nonzero coefficient.",
             call. = FALSE)
    }
    df <- data.frame(
        feature = factor(names(coefs), levels = names(coefs)),
        coef = unname(coefs))
    p <- ggplot(df, aes(x = .data[["coef"]], y = .data[["feature"]])) +
        geom_segment(aes(x = 0, xend = .data[["coef"]],
                         yend = .data[["feature"]])) +
        geom_point() +
        labs(x = "Coefficient", y = NULL) +
        theme_minimal()
    return(p)
}

# Plot survival curve
.plot_cox_survival <- function(x){
    risk <- ifelse(
        x[["risk_scores"]] > median(x[["risk_scores"]]), "high", "low")
    if( length(unique(risk)) < 2L ){
        stop("The risk scores do not split the samples into two groups.",
            call. = FALSE)
    }
    df <- data.frame(time = x[["time"]], event = x[["event"]], risk = risk)
    km <- survfit(Surv(time, event) ~ risk, data = df)
    # Each curve starts from all samples without the event at time 0
    groups <- sub("^risk=", "", names(km[["strata"]]))
    df <- data.frame(
        time = c(rep(0, length(groups)), km[["time"]]),
        surv = c(rep(1, length(groups)), km[["surv"]]),
        risk = c(groups, rep(groups, km[["strata"]])))
    p <- ggplot(
        df,
        aes(x = .data[["time"]], y = .data[["surv"]], colour = .data[["risk"]])) +
        geom_step() +
        labs(x = "Time", y = "Without event", colour = "Risk") +
        theme_minimal()
    return(p)
}
