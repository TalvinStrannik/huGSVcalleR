#' huGSVspliceR: call SNVs and score their splice-site effect
#'
#' Call single-nucleotide variants from base counts and report how those
#' variants change annotated splice sites.
#'
#' @details
#' huGSVspliceR counts A, C, G and T from a BAM file, calls SNVs with an
#' entropy test or an alternative statistical criterion, and scores the
#' overlapping splice sites with the MaxEntScan implementation in VarCon.
#' A classifier saved by SNPSimulatoR can be used in place of the
#' statistical test. Read trimming, alignment and GATK preprocessing live
#' in the companion package huGSVcalleR.
#'
#' @name huGSVspliceR-package
#' @aliases huGSVspliceR
#' @useDynLib huGSVspliceR, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom RcppParallel RcppParallelLibs
#' @importFrom rpart rpart
#' @importFrom VarCon calculateMaxEntScanScore
#' @keywords internal
"_PACKAGE"
