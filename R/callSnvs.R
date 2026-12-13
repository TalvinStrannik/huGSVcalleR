#' Call single-nucleotide variants from a site table
#'
#' Call SNVs with one statistical test or with a classifier saved by
#' SNPSimulatoR.
#'
#' @details
#' The default criterion is \code{entropy}. \code{binomial} and
#' \code{poisson} use \code{rate} as the probability of a non-reference
#' read. That rate defaults to 1/1000, a human polymorphism scale. Fisher
#' does not use \code{rate}. \code{counting} stores the reference-read
#' fraction, which is not a p-value.
#'
#' \code{adjust = "BH"} adds a Benjamini-Hochberg column \code{p_adjust}
#' for \code{entropy}, \code{binomial}, \code{fisher} and \code{poisson}.
#' Counting and the classifier are left unchanged.
#'
#' \code{criteria = "ml"} scores \code{model}. The default \code{"rpart"}
#' is the bundled chromosome 22 caller. A path, an \code{SNPModel}, or a
#' one-caller \code{SNPTrainResult} from SNPSimulatoR is accepted.
#' \code{probability = TRUE} stores the SNP probability in
#' \code{ML_Prediction}. Otherwise that column is the class label 0 or 1,
#' and the probability stays in \code{ML_Probability}.
#'
#' The human genome is only the default annotation of the surrounding
#' helpers. This function itself sees nucleotide counts.
#'
#' @param fr_data A site table from \code{pileupBaseCounts} or
#'     \code{asSiteTable}, a count file, or a data.frame with the count
#'     columns
#' @param criteria One of \code{entropy}, \code{binomial}, \code{poisson},
#'     \code{fisher}, \code{counting} and \code{ml}. Default value is
#'     \code{entropy}
#' @param rate Substitution probability used by \code{binomial} and
#'     \code{poisson}. Default value is 0.001
#' @param adjust \code{"BH"} or \code{"none"}. Default value is \code{"BH"}
#' @param model \code{"rpart"}, a path to an RDS file, or an \code{SNPModel}.
#'     Used when \code{criteria = "ml"}. Default value is \code{"rpart"}
#' @param probability If \code{TRUE} and \code{criteria = "ml"},
#'     \code{ML_Prediction} is the SNP probability. Default value is
#'     \code{FALSE}
#' @param vcfDir Directory for a relative VCF name. \code{NULL} uses
#'     \code{workDir}
#' @param outputVCF VCF file name. \code{NULL}, the default, does not write
#'     a file
#' @param workDir Working directory. \code{NULL} uses the current directory
#' @return A one-sample \code{RangedSummarizedExperiment}. The score is a
#'     column of \code{rowData}
#' @examples
#' counts <- asSiteTable(system.file(
#'     "extdata", "test_pileup.csv", package = "snvSpliceR"
#' ))
#' callSnvs(counts, criteria = "entropy", outputVCF = NULL)
#' @export
callSnvs <- function(fr_data,
    criteria = "entropy",
    rate = DEFAULT_RATE,
    adjust = "BH",
    model = "rpart",
    probability = FALSE,
    vcfDir = NULL,
    outputVCF = NULL,
    workDir = NULL) {
    if (missing(fr_data)) {
        stop("fr_data is required. Build it with pileupBaseCounts() or asSiteTable()")
    }
    criteria <- match.arg(criteria, SUPPORTED_CALLERS)
    adjust <- match.arg(adjust, c("BH", "none"))
    .checkRate(rate)
    if (is.null(workDir)) {
        workDir <- getwd()
    }
    sites <- asSiteTable(fr_data)
    if (criteria == "ml") {
        scored <- .callWithModel(sites, model, probability)
        .writeScoredVcf(scored, "ML_Prediction", vcfDir, outputVCF, workDir)
        return(scored)
    }
    table <- .tableFromSites(sites)
    table[[criteria]] <- .runStatisticalTest(criteria, table, rate)
    scored <- .asSites(table, sample = .sampleName(sites))
    scored <- .adjustCallerPValues(scored, criteria, adjust)
    .writeScoredVcf(scored, criteria, vcfDir, outputVCF, workDir)
    scored
}

#' Check the substitution probability
#'
#' @param rate A single probability
#' @return The numeric rate
#' @keywords internal
#' @noRd
.checkRate <- function(rate) {
    if (length(rate) != 1L || !is.numeric(rate) || !is.finite(rate) ||
        rate <= 0 || rate >= 1) {
        stop("rate must be a single number strictly between 0 and 1")
    }
    rate
}

#' Run one statistical test
#'
#' @param criteria Test name
#' @param fr_table Count table
#' @param rate Substitution probability
#' @return A numeric vector
#' @keywords internal
#' @noRd
.runStatisticalTest <- function(criteria, fr_table, rate) {
    if (criteria == "entropy") {
        return(snp_entropy_cpp_parallel(fr_table, p_value = TRUE))
    }
    if (criteria == "binomial") {
        return(snp_binomial_cpp_parallel(fr_table, rate))
    }
    if (criteria == "poisson") {
        return(snp_poisson_cpp_parallel(fr_table, rate))
    }
    if (criteria == "fisher") {
        return(snp_fisher_cpp_parallel(fr_table))
    }
    if (criteria == "counting") {
        return(snp_counting_cpp_parallel(fr_table))
    }
    stop("Unknown criterion: ", criteria)
}

#' Store a Benjamini-Hochberg adjustment for p-value callers
#'
#' @param sites Scored site table
#' @param criteria Criterion name
#' @param adjust \code{"BH"} or \code{"none"}
#' @return The same table, with \code{p_adjust} when the criterion is a test
#' @keywords internal
#' @noRd
.adjustCallerPValues <- function(sites, criteria, adjust) {
    if (!identical(adjust, "BH") || !criteria %in% PVALUE_CALLERS) {
        return(sites)
    }
    rowData <- SummarizedExperiment::rowData(sites)
    rowData$p_adjust <- stats::p.adjust(rowData[[criteria]], method = "BH")
    SummarizedExperiment::rowData(sites) <- rowData
    sites
}
