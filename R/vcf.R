

#' QUAL value written for one test
#'
#' P-value tests are stored on the site table as p-values and written as
#' \code{-10 * log10(p)}. A p-value of 0 is written as 1000.
#' Counting and machine-learning scores are copied after rounding
#'
#' @param scores Numeric or class-label scores
#' @param test Criterion name
#' @return Scores ready for the VCF QUAL field
#' @keywords internal
#' @noRd
.qualFromScores <- function(scores, test) {
    pvalue_tests <- c("binomial", "poisson", "fisher", "entropy")
    if (is.numeric(scores) && test %in% pvalue_tests) {
        scores <- pmin(pmax(scores, 0), 1)
        scores <- -10 * log10(scores)
        scores[is.infinite(scores)] <- 1000
        return(round(scores, 4))
    }
    if (is.numeric(scores)) {
        return(round(scores, 4))
    }
    scores
}

#' Write a VCF for a scored site table
#'
#' @param sites Scored site table
#' @param score Score column name
#' @param vcfDir Directory for a relative file, or NULL
#' @param outputVCF File name, or NULL when no file is requested
#' @param workDir Working directory
#' @return Invisible NULL
#' @keywords internal
#' @noRd
.writeScoredVcf <- function(sites, score, vcfDir, outputVCF, workDir) {
    if (is.null(outputVCF)) {
        return(invisible(NULL))
    }
    if (!is.character(outputVCF) || length(outputVCF) != 1L ||
        !nzchar(outputVCF)) {
        stop("outputVCF must be a file name or NULL")
    }
    table <- .tableFromSites(sites)
    if (!score %in% colnames(table)) {
        stop("Call table must contain a score column named ", score)
    }
    table[[score]] <- .qualFromScores(table[[score]], score)
    qual_sites <- .asSites(table, sample = .sampleName(sites))
    exportSnvsToVcf(
        qual_sites,
        file = paste(outputVCF, score, sep = "."),
        vcfDir = vcfDir,
        workDir = workDir,
        score = score,
        phred = FALSE
    )
    invisible(NULL)
}

#' Rank chromosomes for VCF coordinate order
#'
#' Puts 1-22, X, Y and M ahead of other names, with or without a chr prefix
#'
#' @param chrom Character vector of chromosome names
#' @return Integer vector of sort keys
#' @keywords internal
#' @noRd
.vcfChromRank <- function(chrom) {
    bare <- sub("^chr", "", as.character(chrom))
    rank <- rep(NA_integer_, length(bare))
    numeric <- grepl("^[0-9]+$", bare)
    rank[numeric] <- as.integer(bare[numeric])
    rank[bare == "X"] <- 23L
    rank[bare == "Y"] <- 24L
    rank[bare %in% c("M", "MT")] <- 25L
    unknown <- is.na(rank)
    if (any(unknown)) {
        extra <- bare[unknown]
        rank[unknown] <- 100L + as.integer(
            factor(extra, levels = unique(extra))
        )
    }
    rank
}

#' Column converted to QUAL
#'
#' A class label in \code{ML_Prediction} is not a probability. When both
#' columns are present, Phred conversion reads \code{ML_Probability}
#'
#' @param calls A site table
#' @param score Requested score column
#' @param phred Whether QUAL is a Phred quality
#' @return Column name
#' @keywords internal
#' @noRd
.phredScoreColumn <- function(calls, score, phred) {
    if (!isTRUE(phred) || !identical(score, "ML_Prediction")) {
        return(score)
    }
    names <- if (inherits(calls, "SummarizedExperiment")) {
        colnames(SummarizedExperiment::rowData(calls))
    } else {
        colnames(calls)
    }
    if ("ML_Probability" %in% names) "ML_Probability" else score
}

#' Validate a scored call table
#'
#' @param calls A site table
#' @param score Name of the score column
#' @return A validated data.frame
#' @keywords internal
#' @noRd
.asCallTable <- function(calls, score) {
    calls <- .readPileup(calls)
    if (length(score) != 1L || !score %in% colnames(calls)) {
        stop("Call table must contain a score column named ", score)
    }
    calls
}

#' Empty VCF body
#'
#' @return A zero-row data.frame with the VCF columns
#' @keywords internal
#' @noRd
.emptyVcf <- function() {
    data.frame(
        CHROM = character(),
        POS = integer(),
        ID = character(),
        REF = character(),
        ALT = character(),
        QUAL = numeric(),
        FILTER = character(),
        INFO = character(),
        stringsAsFactors = FALSE
    )
}

#' Collapse allele rows into one VCF record per site
#'
#' One VCF row for every non-reference base that was seen
#'
#' @param calls A frequency table with a score column and \code{DP}
#' @param score Score column name
#' @return A data.table collapsed by position, or NULL
#' @keywords internal
#' @noRd
.collapseAltRows <- function(calls, score) {
    pieces <- lapply(BASES, function(base) {
        keep <- calls[[base]] > 0L & calls$reference != base
        if (!any(keep)) {
            return(NULL)
        }
        data.frame(
            position = calls$position[keep],
            reference = calls$reference[keep],
            DP = calls$DP[keep],
            score = calls[[score]][keep],
            ALT = base,
            MM = calls[[base]][keep],
            stringsAsFactors = FALSE
        )
    })
    long <- do.call(rbind, pieces)
    if (is.null(long) || nrow(long) == 0L) {
        return(NULL)
    }
    dt <- data.table::as.data.table(long)
    dt[, .(
        reference = reference[1L],
        DP = DP[1L],
        score = score[1L],
        ALT = paste(ALT, collapse = ","),
        MMsum = sum(MM),
        MM = paste(format(MM, scientific = FALSE, trim = TRUE), collapse = ",")
    ), by = position]
}

#' QUAL, FILTER and INFO columns of a VCF table
#'
#' @param collapsed Collapsed alternate-allele rows
#' @param phred If TRUE, convert the score to a Phred quality
#' @return A data.frame with the eight VCF columns
#' @keywords internal
#' @noRd
.finishVcf <- function(collapsed, phred) {
    collapsed$CHROM <- sub(":.*$", "", collapsed$position)
    collapsed$POS <- as.integer(sub("^.*:", "", collapsed$position))
    if (anyNA(collapsed$POS)) {
        stop("position must look like chrZ:coordinate")
    }
    collapsed$ID <- paste(
        paste(collapsed$position, collapsed$reference, sep = "_"),
        collapsed$ALT,
        sep = "/"
    )
    qual <- collapsed$score
    if (phred) {
        # -10 log10 of one minus the score, the Phred quality of the call
        # A complement below 1e-10, including a score of 1, is written as 100
        if (!is.numeric(qual) || anyNA(qual) || any(qual < 0 | qual > 1)) {
            stop("phred = TRUE needs scores between 0 and 1")
        }
        qual <- -10 * log10(pmax(1 - qual, 1e-10))
    }
    collapsed$QUAL <- if (is.numeric(qual)) {
        round(qual, 4)
    } else {
        as.character(qual)
    }
    collapsed$FILTER <- "."
    collapsed$INFO <- paste(
        paste0("DP=", as.integer(round(collapsed$DP))),
        paste0("MMsum=", as.integer(round(collapsed$MMsum))),
        paste0("MM=", collapsed$MM),
        sep = ";"
    )
    collapsed$REF <- collapsed$reference
    ord <- order(.vcfChromRank(collapsed$CHROM), collapsed$POS)
    out <- as.data.frame(collapsed)
    out <- out[ord, c(
        "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"
    )]
    rownames(out) <- NULL
    out
}

#' Build the eight VCF columns from a scored frequency table
#'
#' @param calls A frequency table
#' @param score Score column name
#' @param phred If TRUE, convert the score to a Phred quality
#' @return A data.frame with the eight VCF columns
#' @keywords internal
#' @noRd
.prepareVcfTable <- function(calls, score, phred = TRUE) {
    calls$DP <- rowSums(calls[, BASES])
    collapsed <- .collapseAltRows(calls, score)
    if (is.null(collapsed)) {
        return(.emptyVcf())
    }
    .finishVcf(collapsed, phred)
}

#' Resolve an optional VCF path
#'
#' @param file File name, absolute path, or NULL
#' @param vcfDir Directory for a relative file
#' @param workDir Working directory
#' @return A path, or NULL when nothing should be written
#' @keywords internal
#' @noRd
.resolveVcfPath <- function(file, vcfDir, workDir) {
    if (is.null(file)) {
        return(NULL)
    }
    absolute <- grepl("^[A-Za-z]:[/\\\\]", file) ||
        startsWith(file, "/") ||
        startsWith(file, "\\")
    if (!absolute) {
        if (is.null(workDir)) {
            workDir <- getwd()
        }
        if (is.null(vcfDir)) {
            vcfDir <- workDir
        } else if (!grepl("^([A-Za-z]:)?[/\\\\]", vcfDir)) {
            vcfDir <- file.path(workDir, vcfDir)
        }
        file <- file.path(vcfDir, file)
    }
    if (!grepl("\\.vcf$", file, ignore.case = TRUE)) {
        file <- paste0(file, ".vcf")
    }
    file
}

#' Header for the depth and allele-support fields
#'
#' @return A VCFHeader
#' @keywords internal
#' @noRd
.siteVcfHeader <- function() {
    info <- S4Vectors::DataFrame(
        Number = c("1", "1", "A"),
        Type = c("Integer", "Integer", "Integer"),
        Description = c(
            "Read depth",
            "Number of supporting reads for alternative alleles",
            "Number of supporting reads for each alternative allele"
        ),
        row.names = c("DP", "MMsum", "MM")
    )
    header <- VariantAnnotation::VCFHeader()
    header@header[["fileformat"]] <- S4Vectors::DataFrame(
        Value = "VCFv4.2",
        row.names = "fileformat"
    )
    VariantAnnotation::info(header) <- info
    header
}

#' CollapsedVCF from the eight text columns
#'
#' @param table Data.frame from \code{.prepareVcfTable}
#' @return A CollapsedVCF
#' @keywords internal
#' @noRd
.asVcf <- function(table) {
    header <- .siteVcfHeader()
    if (nrow(table) == 0L) {
        vcf <- VariantAnnotation::VCF(exptData = list(header = header))
        VariantAnnotation::header(vcf) <- header
        return(vcf)
    }
    alt <- strsplit(table$ALT, ",", fixed = TRUE)
    mm_text <- sub(".*MM=([0-9,]+)$", "\\1", table$INFO)
    mm <- lapply(strsplit(mm_text, ",", fixed = TRUE), as.integer)
    depth <- as.integer(sub("^DP=([0-9]+);.*", "\\1", table$INFO))
    mmsum <- as.integer(sub(".*MMsum=([0-9]+);.*", "\\1", table$INFO))
    ranges <- GenomicRanges::GRanges(
        seqnames = table$CHROM,
        ranges = IRanges::IRanges(
            start = table$POS,
            width = nchar(table$REF)
        )
    )
    names(ranges) <- table$ID
    vcf <- VariantAnnotation::VCF(rowRanges = ranges)
    VariantAnnotation::header(vcf) <- header
    VariantAnnotation::ref(vcf) <- Biostrings::DNAStringSet(table$REF)
    VariantAnnotation::alt(vcf) <- Biostrings::DNAStringSetList(alt)
    VariantAnnotation::qual(vcf) <- as.numeric(table$QUAL)
    VariantAnnotation::filt(vcf) <- table$FILTER
    VariantAnnotation::info(vcf) <- S4Vectors::DataFrame(
        DP = depth,
        MMsum = mmsum,
        MM = IRanges::IntegerList(mm)
    )
    vcf
}

#' Convert scored sites to a VCF object
#'
#' Convert sites that carry an alternative allele into a
#' \code{CollapsedVCF} object.
#'
#' @details
#' Each site with at least one non-reference read becomes one record.
#' \code{QUAL} is the score column, rounded to four digits when it is
#' numeric. The default writes a Phred quality,
#' \eqn{-10 \log_{10}(1 - p)}. A score of 1, and any score whose complement
#' is below \code{1e-10}, is written as 100. \code{phred = FALSE} copies
#' \code{score} unchanged.
#' \code{INFO} carries \code{DP}, \code{MMsum} and \code{MM}. Sites with no
#' alternative reads are skipped, because a VCF record needs an ALT allele.
#'
#' \code{file = NULL} returns the object and does not write a file. A file
#' name is resolved in \code{vcfDir}, and \code{.vcf} is added when it is
#' missing. An absolute \code{file} is used as given.
#'
#' When \code{phred} is \code{TRUE} and \code{score} is \code{ML_Prediction},
#' an \code{ML_Probability} column is the value converted to \code{QUAL}.
#' A table that only has \code{ML_Prediction} is converted from that column.
#' \code{phred = FALSE} copies \code{score} unchanged, including a class
#' label.
#'
#' \code{phred = TRUE} expects a probability from 0 to 1. A p-value from
#' \code{callSnvs()} is not that probability. \code{callSnvs()} writes
#' \code{-10 * log10(p)} for its p-value tests when \code{outputVCF} is set.
#'
#' @param calls A site table from \code{callSnvs()} or \code{makeSiteTable()}.
#'     The score is a column of the row data
#' @param file File name or path. \code{NULL}, the default, does not write
#'     a file
#' @param vcfDir Directory for a relative \code{file}. \code{NULL} uses
#'     \code{workDir}
#' @param workDir Working directory. \code{NULL} uses the current directory.
#'     A relative \code{vcfDir} is resolved inside it
#' @param score Name of the column copied into \code{QUAL}. Default value is
#'     \code{ML_Prediction}. With \code{phred = TRUE}, \code{ML_Probability}
#'     is used instead when that column is present
#' @param phred If \code{TRUE}, the default, convert the score to a Phred
#'     quality \eqn{-10 \log_{10}(1 - p)}. If \code{FALSE}, copy the score
#'     as it is
#' @return A \code{CollapsedVCF} object
#' @author Dzianis D. Sarnatski, Mikalai M. Yatskou, Vasily V. Grinev
#' @examples
#' calls <- data.frame(
#'     position = c("chr1:100", "chr1:200"),
#'     reference = c("A", "C"),
#'     A = c(10L, 1L),
#'     C = c(0L, 12L),
#'     G = c(6L, 0L),
#'     T = c(0L, 0L),
#'     ML_Prediction = c(0.9, 0.2),
#'     stringsAsFactors = FALSE
#' )
#' exportSnvsToVcf(makeSiteTable(calls), "example", vcfDir = tempdir())
#' @export
exportSnvsToVcf <- function(calls, file = NULL, vcfDir = NULL, workDir = NULL,
    score = "ML_Prediction", phred = TRUE) {
    if (!is.null(file) && (!is.character(file) || length(file) != 1L ||
        !nzchar(file))) {
        stop("file must be a file name or NULL")
    }
    if (!is.logical(phred) || length(phred) != 1L || is.na(phred)) {
        stop("phred must be TRUE or FALSE")
    }
    score <- .phredScoreColumn(calls, score, phred)
    calls <- .asCallTable(calls, score)
    vcf <- .asVcf(.prepareVcfTable(calls, score, phred))
    path <- .resolveVcfPath(file, vcfDir, workDir)
    if (!is.null(path)) {
        dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
        VariantAnnotation::writeVcf(vcf, path)
    }
    vcf
}
