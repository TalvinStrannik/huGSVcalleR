#' Reference-base index coded from 0 for the C++ workers
#'
#' @param reference Character vector of A, C, G, T
#' @return An integer vector
#' @keywords internal
#' @noRd
.refIndex <- function(reference) {
    match(reference, BASES) - 1L
}

#' Keep a worker count inside the range parallelFor accepts
#'
#' @param threads Requested workers
#' @return An integer of at least 1
#' @keywords internal
#' @noRd
.checkThreads <- function(threads) {
    if (length(threads) != 1L || is.na(threads) || !is.numeric(threads) ||
        threads < 1) {
        stop("threads must be one positive number")
    }
    as.integer(threads)
}

#' Extract coverage and the alternative-allele fraction
#'
#' Used by \code{callSnvs(criteria = "ml")}. Not part of the public API.
#'
#' @param data A site table
#' @param threads Workers for the count
#' @return A data.frame with \code{x_sum_norm} and \code{total}
#' @keywords internal
#' @noRd
extractFeatures <- function(data, threads = 1L) {
    threads <- .checkThreads(threads)
    .featuresFromTable(.readPileup(data), threads)
}

#' Coverage and allele fraction for a validated count table
#'
#' @param data A validated count table
#' @param threads Worker count already checked by the caller
#' @return A data.frame with \code{x_sum_norm} and \code{total}
#' @keywords internal
#' @noRd
.featuresFromTable <- function(data, threads) {
    feat <- extract_features(
        data$A, data$C, data$G, data$T, .refIndex(data$reference), threads
    )
    as.data.frame(feat, stringsAsFactors = FALSE)
}
