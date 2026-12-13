#' Load a caller saved by SNPSimulatoR
#'
#' Load an \code{SNPModel} or a one-caller \code{SNPTrainResult} written by
#' \code{SNPSimulatoR::saveModel} or \code{SNPSimulatoR::exportModels}.
#'
#' @details
#' The bundled caller is \code{system.file("extdata", "rpart.rds", package = "snvSpliceR")}.
#' It is the chromosome 22 \code{rpart} model from SNPSimulatoR, fitted on
#' NA12878. Pass any other saved caller through this function and then to
#' \code{callSnvs(criteria = "ml", model = ...)}.
#' SVM, random forest, xgboost and nnet callers need the matching package
#' at prediction time. Those packages are listed in Suggests.
#'
#' @param file File path of an RDS file. A length-one \code{SNPModel} is
#'     returned unchanged
#' @return An \code{SNPModel}
#' @examples
#' model <- loadSnvModel(system.file(
#'     "extdata", "rpart.rds", package = "snvSpliceR"
#' ))
#' model
#' @export
loadSnvModel <- function(file) {
    if (inherits(file, "SNPModel")) {
        return(.validateSnpModel(file))
    }
    if (inherits(file, "SNPTrainResult")) {
        return(.oneTrainModel(file))
    }
    if (!is.character(file) || length(file) != 1L || !file.exists(file)) {
        stop("Model file not found: ", file)
    }
    model <- readRDS(file)
    if (inherits(model, "SNPTrainResult")) {
        return(.oneTrainModel(model))
    }
    .validateSnpModel(model)
}

#' Keep one caller from a training result
#'
#' @param model An \code{SNPTrainResult}
#' @return An \code{SNPModel}
#' @keywords internal
#' @noRd
.oneTrainModel <- function(model) {
    callers <- model$models
    if (length(callers) != 1L) {
        stop(
            "This training result holds several callers. ",
            "Pass one SNPModel, for example trained$models$rpart"
        )
    }
    .validateSnpModel(callers[[1L]])
}

#' Check the fields callSnvs() reads from an SNPModel
#'
#' @param model Object loaded from RDS
#' @return The same object when it is usable
#' @keywords internal
#' @noRd
.validateSnpModel <- function(model) {
    if (!inherits(model, "SNPModel")) {
        stop("File does not contain an SNPModel saved by SNPSimulatoR")
    }
    if (!model$model %in% SUPPORTED_ML_MODELS) {
        stop(
            "Unsupported SNPModel type: ", model$model,
            ". Supported types: ",
            paste(SUPPORTED_ML_MODELS, collapse = ", ")
        )
    }
    missing <- setdiff(FEATURE_COLUMNS, model$features)
    if (length(missing) > 0L) {
        stop(
            "SNPModel features must include ",
            paste(FEATURE_COLUMNS, collapse = " and ")
        )
    }
    model
}

#' Resolve the bundled rpart caller or a user-supplied one
#'
#' @param model \code{"rpart"}, a path, or an \code{SNPModel}
#' @return An \code{SNPModel}
#' @keywords internal
#' @noRd
.resolveSnvModel <- function(model) {
    if (is.character(model) && length(model) == 1L && identical(model, "rpart")) {
        model <- system.file("extdata", "rpart.rds", package = "snvSpliceR")
        if (!nzchar(model)) {
            stop("The bundled rpart caller is not installed")
        }
    }
    loadSnvModel(model)
}

#' Coverage and the non-reference fraction used by SNPSimulatoR
#'
#' @param table A validated count table
#' @return A data.frame with \code{x_sum_norm} and \code{total}
#' @keywords internal
#' @noRd
.snvFeatures <- function(table) {
    total <- table$A + table$C + table$G + table$T
    refCount <- ifelse(
        table$reference == "A", table$A,
        ifelse(
            table$reference == "C", table$C,
            ifelse(table$reference == "G", table$G, table$T)
        )
    )
    data.frame(
        x_sum_norm = ifelse(total == 0, NA_real_, (total - refCount) / total),
        total = as.numeric(total),
        stringsAsFactors = FALSE
    )
}

#' Probability of the positive class
#'
#' @param prob A vector, matrix or data.frame of class probabilities
#' @return A numeric vector
#' @keywords internal
#' @noRd
.positiveProb <- function(prob) {
    if (is.null(dim(prob))) {
        return(as.numeric(prob))
    }
    prob <- as.matrix(prob)
    if ("1" %in% colnames(prob)) {
        return(as.numeric(prob[, "1"]))
    }
    if (ncol(prob) >= 2L) {
        return(as.numeric(prob[, 2L]))
    }
    as.numeric(prob[, 1L])
}

#' Scale features with the moments stored in an SVM caller
#'
#' @param x Feature data.frame
#' @param center Training column means
#' @param spread Training column standard deviations
#' @return A numeric matrix
#' @keywords internal
#' @noRd
.svmScale <- function(x, center, spread) {
    scale(x, center = center, scale = spread)
}

#' Decision value that favors the SNP class
#'
#' @param model A fitted LiblineaR model
#' @param scaled Scaled feature matrix
#' @return A numeric vector
#' @keywords internal
#' @noRd
.svmPositiveScore <- function(model, scaled) {
    predicted <- stats::predict(model, newx = scaled, decisionValues = TRUE)
    values <- predicted$decisionValues
    score <- as.numeric(values[, 1L])
    if (identical(colnames(values)[[1L]], "0")) {
        score <- -score
    }
    score
}

#' Require a Suggests package before scoring that caller
#'
#' @param package Package name
#' @param model Model name shown in the error
#' @return Invisible NULL
#' @keywords internal
#' @noRd
.requireModelPackage <- function(package, model) {
    if (!requireNamespace(package, quietly = TRUE)) {
        stop(
            "Package ", package, " is required to score an ", model,
            " caller. Install it with install.packages('", package, "')"
        )
    }
    invisible(NULL)
}

#' SNP probability from one SNPModel
#'
#' @param model An \code{SNPModel}
#' @param features Data.frame with the stored feature columns
#' @return A numeric vector of probabilities
#' @keywords internal
#' @noRd
.predictSnpModel <- function(model, features) {
    x <- as.data.frame(features)[, FEATURE_COLUMNS, drop = FALSE]
    fit <- model$fit
    kind <- model$model
    if (kind == "rpart") {
        .requireModelPackage("rpart", kind)
        return(.positiveProb(stats::predict(fit, newdata = x, type = "prob")))
    }
    if (kind == "log_reg") {
        return(as.numeric(stats::predict(fit, newdata = x, type = "response")))
    }
    if (kind == "SVM") {
        .requireModelPackage("LiblineaR", kind)
        scaled <- .svmScale(x, center = fit$center, spread = fit$scale)
        score <- .svmPositiveScore(fit$model, scaled)
        return(stats::plogis(
            fit$platt[["intercept"]] + fit$platt[["slope"]] * score
        ))
    }
    if (kind == "rand_forest") {
        .requireModelPackage("randomForest", kind)
        return(.positiveProb(stats::predict(fit, newdata = x, type = "prob")))
    }
    if (kind == "xgboost") {
        .requireModelPackage("xgboost", kind)
        return(as.numeric(stats::predict(fit, as.matrix(x))))
    }
    if (kind == "nnet") {
        .requireModelPackage("nnet", kind)
        return(as.numeric(stats::predict(
            fit, newdata = as.matrix(x), type = "raw"
        )))
    }
    stop("Unsupported SNPModel type: ", kind)
}

#' Score a site table with an SNPModel
#'
#' @param sites A one-sample site table
#' @param model An \code{SNPModel}
#' @param probability Store the probability in \code{ML_Prediction} when TRUE
#' @return A site table with \code{ML_Probability} and \code{ML_Prediction}
#' @keywords internal
#' @noRd
.callWithModel <- function(sites, model, probability) {
    model <- .resolveSnvModel(model)
    if (!is.logical(probability) || length(probability) != 1L ||
        is.na(probability)) {
        stop("probability must be TRUE or FALSE")
    }
    threshold <- model$threshold
    if (!is.numeric(threshold) || length(threshold) != 1L ||
        !is.finite(threshold) || threshold < 0 || threshold > 1) {
        threshold <- 0.5
    }
    sample <- .sampleName(sites)
    table <- .tableFromSites(sites)
    features <- .snvFeatures(table)
    ok <- is.finite(features$x_sum_norm) & is.finite(features$total)
    if (!any(ok)) {
        stop("No sites have a finite coverage and allele fraction")
    }
    prob <- .predictSnpModel(model, features[ok, , drop = FALSE])
    out <- table[ok, PILEUP_COLUMNS, drop = FALSE]
    out$ML_Probability <- as.numeric(prob)
    if (probability) {
        out$ML_Prediction <- out$ML_Probability
    } else {
        out$ML_Prediction <- as.integer(prob >= threshold)
    }
    rownames(out) <- NULL
    .asSites(out, sample = sample)
}
