#' Filter a BAM file
#' @description Multiparameter BAM file filtering.
#' @param bamDir character string giving the name (or path to and name) of
#'     directory with BAM file(s). NULL by default, which means the current
#'     working directory will be used instead of the specified BAM directory.
#' @param bamFile character string giving the name of input BAM file.
#' @param gr character string specifying the name of the tab-delimited TXT file
#'     containing coordinates of genomic location(-s) of interest. The default
#'     value is NULL. If so, this file must contains the following four fields:
#'     i) seqnames - the name of chromosome or scaffold with prefix "chr";
#'     ii) start   - start coordinate of genomic interval of interest;
#'     iii) end    - end coordinate of genomic interval of interest;
#'     iv) strand  - (optionally) strand information about genomic interval
#'                   of interest.
#'     TXT file with genomic location(-s) must be in working directory.
#' @param flag logical vector used to filter reads based on their flag entry.
#'     This is most easily created with the helper function scanBamFlag() from
#'     package Rsamtools. The function scanBamFlag() recognizes the following
#'     flags: isPaired, isProperPair, isUnmappedQuery, hasUnmappedMate,
#'     isMinusStrand, isMateMinusStrand, isFirstMateRead, isSecondMateRead,
#'     isNotPrimaryRead, isSecondaryAlignment, isNotPassingQualityControls,
#'     isDuplicate and isSupplementaryAlignment. The chosen flag must have
#'     value TRUE to be involved in filtration process and only such flag
#'     should be submitted to the function. Filtering by flag is not performed
#'     by default.
#' @param tlen integer value limiting the maximum template length. NULL by
#'     default that mean no any limitations.
#' @param mapq integer value limiting the minimum mapping quality. NULL by
#'     default that mean no any limitations.
#' @param index logical, FALSE by default. If TRUE, it allows to sort and index
#'     a new filtered BAM file.
#' @param threads numeric value giving the number of threads used for sorting.
#'     Default is one less than the number of logical cores, but at least 1.
#'     If the core count cannot be detected, one thread is used.
#' @param overwrite logical value indicating whether an existing output file
#'     with the same name should be overwritten. FALSE by default, in which
#'     case the function stops with an error if the output file already exists.
#' @param workDir character string giving the path to and name of work
#'     directory. NULL by default that means the current working directory.
#' @return A \code{BamFile} for the filtered alignment. The BAM is written
#'     because \code{Rsamtools::filterBam} requires a destination. When
#'     \code{index} is TRUE, that file is also sorted and indexed.
#' @author Vasily V. Grinev
#' @examples
#' ex <- system.file("extdata", package = "huGSVcalleR")
#' workDir <- tempdir()
#' file.copy(
#'     file.path(ex, c("test.bam", "test.bam.bai")),
#'     workDir,
#'     overwrite = TRUE
#' )
#' filterBamFile(
#'     bamDir = NULL,
#'     bamFile = "test.bam",
#'     mapq = 20,
#'     overwrite = TRUE,
#'     workDir = workDir
#' )
#' @export
#' @importFrom Rsamtools scanBamFlag ScanBamParam filterBam
#' @importFrom Rsamtools sortBam indexBam
#' @importFrom GenomicRanges makeGRangesListFromDataFrame
#' @importFrom IRanges IRangesList
#' @importFrom parallel detectCores
#' @importFrom utils read.table
#' @importFrom S4Vectors FilterRules
filterBamFile <- function(
      bamDir = NULL,
      bamFile,
      gr = NULL,
      flag = scanBamFlag(),
      tlen = NULL,
      mapq = NULL,
      index = FALSE,
      threads = max(1L, detectCores(logical = TRUE) - 1L, na.rm = TRUE),
      overwrite = FALSE,
      workDir = NULL
) {
    ### Setting the working directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    ### Full path to the BAM file.
    if (is.null(x = bamDir)) {
        path <- workDir
    } else {
        path <- paste(workDir, bamDir, sep = "/")
    }
    ### Building the filter parameters.
    param <- .buildFilterParam(gr, flag, tlen, mapq, workDir)
    filter <- .buildFilterRules(tlen)
    ### Output file and overwrite check.
    dest <- paste(
        path,
        sub(
            pattern = "\\.bam$",
            replacement = ".filtered.bam",
            x = bamFile
        ),
        sep = "/"
    )
    .checkFilteredBamOverwrite(dest, overwrite)
    ### Filtering. Rsamtools writes the destination BAM
    f <- filterBam(
        file = paste(path, bamFile, sep = "/"),
        index = paste(path, bamFile, sep = "/"),
        filter = filter,
        param = param,
        destination = dest,
        indexDestination = FALSE
    )
    ### Optional sorting and indexing.
    if (isTRUE(x = index)) {
        .sortAndIndexFilteredBam(f, threads)
    }
    Rsamtools::BamFile(f)
}

#' Sort and index a filtered BAM
#' @description Internal helper for filterBamFile. Sorts the filtered BAM
#'     and writes its index
#' @param f character path of the filtered BAM
#' @param threads integer number of threads for sorting
#' @return result of indexBam
#' @author Vasily V. Grinev
#' @keywords internal
#' @noRd
.sortAndIndexFilteredBam <- function(f, threads) {
    s <- sortBam(
        file = f,
        destination = sub(pattern = "\\.bam$", replacement = "", x = f),
        nThreads = threads
    )
    indexBam(files = s)
}

#' Build ScanBamParam for BAM filtering
#' @description Internal helper for filterBamFile(). Builds the ScanBamParam
#'     object with the specified flags, genomic regions, template length and
#'     mapping quality.
#' @param gr character string with the genomic regions file, or NULL.
#' @param flag logical vector with BAM flags.
#' @param tlen integer, maximum template length, or NULL.
#' @param mapq integer, minimum mapping quality, or NULL.
#' @param workDir character string giving the path to working directory.
#' @return ScanBamParam object.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.buildFilterParam <- function(gr, flag, tlen, mapq, workDir) {
    param <- ScanBamParam(flag = flag)
    if (!is.null(x = gr)) {
        GRs <- read.table(
            file = paste(workDir, gr, sep = "/"),
            sep = "\t",
            header = TRUE,
            quote = "\"",
            as.is = TRUE
        )
        GRs$split <- GRs$seqnames
        GRs <- makeGRangesListFromDataFrame(df = GRs, split.field = "split")
        param@which <- IRangesList(GRs)
    }
    if (!is.null(x = tlen)) {
        param@what <- "isize"
    }
    if (!is.null(x = mapq)) {
        param@mapqFilter <- as.integer(x = mapq)
    }
    param
}

#' Build FilterRules for BAM filtering
#' @description Internal helper for filterBamFile(). Builds the FilterRules
#'     object with the template length filter (if requested).
#' @param tlen integer, maximum template length, or NULL.
#' @return FilterRules object.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.buildFilterRules <- function(tlen) {
    if (!is.null(x = tlen)) {
        FilterRules(list(function(x) {
            # isize is negative on the reverse mate
            ok <- abs(x = x$isize) <= tlen
            ok[is.na(ok)] <- FALSE
            ok
        }))
    } else {
        FilterRules()
    }
}

#' Check overwrite flag for filtered BAM file
#' @description Internal helper for filterBamFile(). Removes the output file
#'     if overwrite = TRUE, otherwise stops with an error if the file exists.
#' @param dest character string with the output file name.
#' @param overwrite logical, whether to overwrite.
#' @return invisible(NULL).
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.checkFilteredBamOverwrite <- function(dest, overwrite) {
    if (file.exists(dest)) {
        if (isTRUE(overwrite)) {
            file.remove(dest)
        } else {
            stop(
                "Output file already exists: ",
                dest,
                ". Set overwrite = TRUE to replace it."
            )
        }
    }
    invisible(NULL)
}


#' Group short reads in BAM file
#' @description This is a wrapper function that uses the low-level function
#'     AddOrReplaceReadGroup() from package GATK to add read group tags to BAM
#'     file of interest. This stage could be unnecessary, if BAM file already
#'     contains read group tags.
#' @param bamDir character string giving the name (or path to and name) of
#'     directory with BAM file(s). NULL by default, which means the current
#'     working directory will be used instead of the specified BAM directory.
#' @param bamFile character string giving the name of input BAM file.
#' @param postfix character string that will be added to the output file name
#'     as postfix. "RG" by default.
#' @param SE if TRUE (by default), standard error determined by function
#'     AddOrReplaceReadGroup() will be writen in file STDERR.RG.TXT.
#' @param RGID RGID value for appropriate BAM field.
#' @param RGLB RGLB value for appropriate BAM field.
#' @param RGPL RGPL value for appropriate BAM field.
#' @param RGPU RGPU value for appropriate BAM field.
#' @param RGSM RGSM value for appropriate BAM field.
#' @param gatk_path character string giving the path to internal or external
#'     (system) GATK executive script. This path can be obtained by running
#'     Find.Gatk() or settled manually. Default value is "gatk", i.e. function
#'     will uses GATK systemly from $PATH.
#' @param workDir character string giving the path to and name of working
#'     directory. NULL by default that means the current working directory.
#'     Both bamDir (when provided) and bamFile must be somewhere inside
#'     directory, chosen as work directory.
#' @return The path of the BAM file written by GATK. GATK writes that file.
#'     When \code{SE} is TRUE, a standard-error log is written as well.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @examples
#' ex <- system.file("extdata", package = "huGSVcalleR")
#' workDir <- tempdir()
#' file.copy(
#'     file.path(ex, c("test.bam", "test.bam.bai")),
#'     workDir,
#'     overwrite = TRUE
#' )
#' if (nzchar(Sys.which("gatk"))) {
#'     groupReadsGATK(
#'         bamDir = NULL,
#'         bamFile = "test.bam",
#'         workDir = workDir
#'     )
#' }
#' @export
groupReadsGATK <- function(
      bamDir = NULL,
      bamFile,
      postfix = "RG",
      SE = TRUE,
      RGID = "Bam.Recal.RG",
      RGLB = "default.LIBRARY.ID",
      RGPL = "default.ILLUMINA",
      RGPU = "default.PLATFORM",
      RGSM = "default.SAMPLE",
      gatk_path = "gatk",
      workDir = NULL
) {
    ### Setting the working directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    ### Full path to the BAM file.
    if (is.null(x = bamDir)) {
        path <- workDir
    } else {
        path <- paste(workDir, bamDir, sep = "/")
    }
    ### Naming of output file and settings for saving of standard error.
    output <- .buildReadGroupsOutputName(bamFile, postfix)
    se <- .buildReadGroupsErrorName(bamFile, SE)
    ### Running of command. GATK writes the BAM file
    out_path <- paste(path, output, sep = "/")
    status <- system2(
        command = gatk_path,
        args = c(
            "AddOrReplaceReadGroups",
            paste("-I", paste(path, bamFile, sep = "/"), sep = " "),
            paste("-O", out_path, sep = " "),
            paste("--RGID", RGID, "--RGLB", RGLB, "--RGPL", RGPL,
                "--RGPU", RGPU, "--RGSM", RGSM,
                sep = " "
            )
        ),
        if (se == "") {
            stderr <- se
        } else {
            stderr <- paste(path, se, sep = "/")
        }
    )
    if (!is.null(status) && status != 0) {
        stop(
            "GATK AddOrReplaceReadGroups failed with exit code ",
            status
        )
    }
    out_path
}

#' Build output file name for groupReadsGATK()
#' @description Internal helper for groupReadsGATK(). Builds the output BAM
#'     file name from the input BAM file name and postfix.
#' @param bamFile character string giving the name of input BAM file.
#' @param postfix character string that will be added as postfix.
#' @return character string with the output file name.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.buildReadGroupsOutputName <- function(bamFile, postfix) {
    paste(
        gsub(pattern = ".bam", replacement = "", x = bamFile),
        postfix, "bam",
        sep = "."
    )
}

#' Build standard error file name for groupReadsGATK()
#' @description Internal helper for groupReadsGATK(). Builds the standard
#'     error log file name, or returns "" when SE = FALSE.
#' @param bamFile character string giving the name of input BAM file.
#' @param SE logical, save standard error?
#' @return character string with the standard error file name, or "".
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.buildReadGroupsErrorName <- function(bamFile, SE) {
    if (SE == TRUE) {
        paste(
            gsub(pattern = ".bam", replacement = "", x = bamFile),
            "STDERR.RG.TXT",
            sep = "."
        )
    } else {
        ""
    }
}


#' Index a reference genome
#' @description This is a wrapper function that uses the low-level function
#'     CreateSequenceDictionary() from package GATK to built .dict and/or .fai
#'     indices for reference genome of interest.
#' @param fastaDir character string giving the name (or path to and name) of
#'     folder for storing of reference genome.
#' @param faFile charater string giving the name of file containing reference
#'     genome in format *.FASTA or *.FA.
#' @param fai logical. If TRUE (by default), .fai index of FASTA file will be
#'     created in working diectory.
#' @param dict logical. If TRUE (by default), .dict index of FASTA file will be
#'     created in working diectory.
#' @param gatk_path character string giving the path to internal or external
#'     (system) GATK executive script. This path can be obtained by running
#'     Find.Gatk() or settled manualy. Default value is "gatk", i.e. function
#'     will uses GATK systemly from $PATH.
#' @param workDir character string giving the path to and name of working
#'     directory. NULL by default that means the current working directory.
#'     Both fastaDir (when provided) and faFile must be somewhere inside
#'     directory, chosen as working directory.
#' @return The paths of the index files that were written. Indexing writes
#'     those files because FASTA and GATK dictionaries are files.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @examples
#' workDir <- tempdir()
#' dir.create(file.path(workDir, "fasta"), showWarnings = FALSE)
#' writeLines(
#'     c(">chr1", paste(rep("ACGT", 40), collapse = "")),
#'     file.path(workDir, "fasta", "tiny.fa")
#' )
#' if (nzchar(Sys.which("gatk"))) {
#'     indexGenomeGATK(
#'         fastaDir = "fasta",
#'         faFile = "tiny.fa",
#'         workDir = workDir
#'     )
#' }
#' @export
#' @importFrom Rsamtools indexFa
indexGenomeGATK <- function(
      fastaDir = NULL,
      faFile,
      fai = TRUE,
      dict = TRUE,
      gatk_path = "gatk",
      workDir = NULL
) {
    ### Setting the working directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    ### Full path to the FASTA/FA file.
    if (is.null(x = fastaDir)) {
        path <- workDir
    } else {
        path <- paste(workDir, fastaDir, sep = "/")
    }
    ### Building the .fai index.
    fa_path <- paste(path, faFile, sep = "/")
    written <- character()
    if (fai == TRUE) {
        indexFa(file = fa_path)
        written <- c(written, paste0(fa_path, ".fai"))
    }
    ### Building the .dict index.
    if (dict == TRUE) {
        status <- system2(
            command = gatk_path,
            args = c("CreateSequenceDictionary", "-R", fa_path)
        )
        if (!is.null(status) && status != 0) {
            stop(
                "GATK CreateSequenceDictionary failed with exit code ",
                status
            )
        }
        written <- c(
            written,
            sub("\\.(fasta|fa)$", ".dict", fa_path, ignore.case = TRUE)
        )
    }
    written
}


#' Index a VCF file with known variants
#' @description This is a wrapper function that uses the low-level function
#'     IndexFeatureFile() from package GATK to built a .tbi index for VCF file
#'     with known variants.
#' @param vcfDir character string giving the name (or path to and name) of
#'     directory with VCF file(s). NULL by default, which means that the
#'     current working directory will be used instead of the specified VCF
#'     directory.
#' @param vcfFile character string giving the name of input VCF file.
#' @param output_name character string giving the name of index. NULL by
#'     default, which means that the name of input VCF file will be used.
#'     Important note: to be used correctly by the GATK, the VCF file and its
#'     index must have the same name.
#' @param gatk_path character string giving the path to internal or external
#'     (system) GATK executive script. This path can be obtained by running
#'     Find.Gatk() or settled manually. Default value is "gatk", i.e. function
#'     will uses GATK systemly from $PATH.
#' @param workDir character string giving the path to and name of working
#'     directory. NULL by default that means the current working directory.
#'     Both vcfDir (when provided) and vcfFile must be somewhere inside
#'     directory, chosen as working directory.
#' @return The path of the tabix index. GATK writes that file.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @examples
#' ex <- system.file("extdata", package = "huGSVcalleR")
#' workDir <- tempdir()
#' file.copy(
#'     file.path(ex, "test_truth.vcf"),
#'     file.path(workDir, "test.vcf"),
#'     overwrite = TRUE
#' )
#' if (nzchar(Sys.which("gatk"))) {
#'     indexVcfGATK(
#'         vcfDir = NULL,
#'         vcfFile = "test.vcf",
#'         workDir = workDir
#'     )
#' }
#' @export
indexVcfGATK <- function(
      vcfDir = NULL,
      vcfFile = NULL,
      output_name = NULL,
      gatk_path = "gatk",
      workDir = NULL
) {
    ### Setting the working directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    ### Full path to the VCF file.
    if (is.null(x = vcfDir)) {
        path <- workDir
    } else {
        path <- paste(workDir, vcfDir, sep = "/")
    }
    ### Running of command. GATK writes the index
    vcf_path <- paste(path, vcfFile, sep = "/")
    if (is.null(x = output_name)) {
        idx <- paste0(vcf_path, ".tbi")
        status <- system2(
            command = gatk_path,
            args = c("IndexFeatureFile -I", vcf_path)
        )
    } else {
        idx <- paste(path, output_name, sep = "/")
        status <- system2(
            command = gatk_path,
            args = c("IndexFeatureFile -I", vcf_path, "-O", idx)
        )
    }
    if (!is.null(status) && status != 0) {
        stop("GATK IndexFeatureFile failed with exit code ", status)
    }
    idx
}


#' Detect and mark duplicated reads
#' @description This is a wrapper function that uses the low-level function
#'     MarkDuplicates() from package GATK to find out and mark duplicated reads
#'     in BAM file(-s) of interest.
#' @param bamDir character string giving the name (or path to and name) of
#'     directory with BAM file(s). NULL by default, which means the current
#'     working directory will be used instead of the specified BAM directory.
#' @param bamFile character string giving the name of input BAM file.
#' @param postfix character string that will be added to the output file name
#'     as postfix. "markedDuplicates" by default.
#' @param removeDupls a way to deal with detected duplicated reads. With "no"
#'     all duplicated reads will be kept in output BAM file, with "yes" all
#'     duplicated reads will be removed, and with "seq" only optical and other
#'     sequencing duplicates will be removed.
#' @param SE if TRUE (by default), standard error determined by function
#'     MarkDuplicates() will be writen in file STDERR.MARKDUP.TXT.
#' @param gatk_path character string giving the path to internal or external
#'     (system) GATK executive script. This path can be obtained by running
#'     Find.Gatk() or settled manually. Default value is "gatk", i.e. function
#'     will uses GATK systemly from $PATH.
#' @param workDir character string giving the path to and name of working
#'     directory. NULL by default that means the current working directory.
#'     Both bamDir (when provided) and bamFile must be somewhere inside
#'     directory, chosen as working directory.
#' @return The path of the BAM file written by GATK. GATK also writes a
#'     metrics file. When \code{SE} is TRUE, a standard-error log is written.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @examples
#' ex <- system.file("extdata", package = "huGSVcalleR")
#' workDir <- tempdir()
#' file.copy(
#'     file.path(ex, c("test.bam", "test.bam.bai")),
#'     workDir,
#'     overwrite = TRUE
#' )
#' if (nzchar(Sys.which("gatk"))) {
#'     markDuplicatesGATK(
#'         bamDir = NULL,
#'         bamFile = "test.bam",
#'         workDir = workDir
#'     )
#' }
#' @export
markDuplicatesGATK <- function(
      bamDir = NULL,
      bamFile,
      postfix = "markedDuplicates",
      removeDupls = "no",
      SE = TRUE,
      gatk_path = "gatk",
      workDir = NULL
) {
    ### Setting the working directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    ### Full path to the BAM file.
    if (is.null(x = bamDir)) {
        path <- workDir
    } else {
        path <- paste(workDir, bamDir, sep = "/")
    }
    ### Settings of run.
    args_run <- .buildMarkDuplicatesArgs(path, bamFile, postfix, removeDupls)
    ### Settings for saving of standard error.
    se <- ""
    if (SE == TRUE) {
        se <- paste(
            gsub(pattern = ".bam", replacement = "", x = bamFile),
            "STDERR.MARKDUP.TXT",
            sep = "."
        )
    }
    ### Running of command. GATK writes the BAM and the metrics file
    status <- system2(
        command = gatk_path,
        args = c("MarkDuplicates", args_run),
        if (se == "") {
            stderr <- se
        } else {
            stderr <- paste(path, se, sep = "/")
        }
    )
    if (!is.null(status) && status != 0) {
        stop("GATK MarkDuplicates failed with exit code ", status)
    }
    paste(
        path,
        paste(
            gsub(pattern = ".bam", replacement = "", x = bamFile),
            postfix, "bam",
            sep = "."
        ),
        sep = "/"
    )
}

#' Build MarkDuplicates arguments
#' @description Internal helper for markDuplicatesGATK(). Builds the GATK
#'     MarkDuplicates arguments: input, output, metrics and the
#'     duplicate-removal flags.
#' @param path character string with the BAM directory.
#' @param bamFile character string with the BAM file name.
#' @param postfix character string with the output postfix.
#' @param removeDupls character string ("no", "yes" or "seq").
#' @return character vector with GATK MarkDuplicates arguments.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.buildMarkDuplicatesArgs <- function(path, bamFile, postfix, removeDupls) {
    input <- paste("-I", paste(path, bamFile, sep = "/"), sep = " ")
    output <- paste("-O",
        paste(path,
            paste(
                gsub(pattern = ".bam", replacement = "", x = bamFile),
                postfix, "bam",
                sep = "."
            ),
            sep = "/"
        ),
        sep = " "
    )
    metrics <- paste("-M",
        paste(path,
            paste(
                gsub(
                    pattern = ".bam",
                    replacement = "", x = bamFile
                ),
                postfix, "metrics.txt",
                sep = "."
            ),
            sep = "/"
        ),
        sep = " "
    )
    remove.d <- .resolveRemoveDuplicates(removeDupls)
    c(input, output, metrics, remove.d)
}

#' Resolve removeDuplicates flag
#' @description Internal helper for markDuplicatesGATK(). Converts the
#'     user-provided removeDupls value to the corresponding GATK arguments.
#' @param removeDupls character string ("no", "yes" or "seq").
#' @return character string with GATK arguments.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.resolveRemoveDuplicates <- function(removeDupls) {
    if (removeDupls == "no") {
        paste("--REMOVE_DUPLICATES", "FALSE")
    } else if (removeDupls == "yes") {
        paste("--REMOVE_DUPLICATES", "TRUE")
    } else if (removeDupls == "seq") {
        paste(
            "--REMOVE_DUPLICATES", "FALSE",
            "--REMOVE_SEQUENCING_DUPLICATES", "TRUE"
        )
    } else {
        paste("--REMOVE_DUPLICATES", "FALSE")
    }
}


#' Recalibrate a BAM file
#' @description This is a wrapper function that uses the low-level functions
#'     BaseRecalibrator() and ApplyBQSR() from package GATK to recalibrate
#'     sequencing quality scores of bases in BAM file of interest.
#' @param bamDir character string giving the name (or path to and name) of
#'     directory with BAM file(s). NULL by default, which means the current
#'     working directory will be used instead of the specified BAM directory.
#' @param bamFile character string giving the name of input BAM file.
#' @param vcfDir character string giving the name (or path to and name) of
#'     directory with VCF file(s). NULL by default, which means that the
#'     current working directory will be used instead of the specified VCF
#'     directory.
#' @param vcfFile character string giving the name of input VCF file.
#' @param fastaDir character string giving the name (or path to and name) of
#'     folder for storing of reference genome.
#' @param faFile charater string giving the name of file containing reference
#'     genome in format FASTA or FA.
#' @param createBQSR logical, TRUE by default. It allows to create a new BQSR
#'     table with provided BAM file, known variation sites and reference genome.
#' @param recalibrate logical, TRUE by default. It allows to run a recalibration
#'     process. For this purpose, the BQSR table provided trough nameBQSR or
#'     created by function itself if createBQSR=TRUE, will be used.
#' @param nameBQSR character string giving the name of pre-computed BQSR table.
#'     NULL by default.
#' @param postfix character string that will be added to the output file name
#'     as postfix. "Recalibrated" by default.
#' @param SE if TRUE (by default), standart error determined by function
#'     MarkDuplicates() will be writen in file STDERR.RECALIBRATION.TXT.
#' @param gatk_path character string giving the path to internal or external
#'     (system) GATK executive script. This path can be obtained by running
#'     Find.Gatk() or settled manually. Default value is "gatk", i.e. function
#'     will uses GATK systemly from $PATH.
#' @param workDir character string giving the path to and name of work
#'     directory. NULL by default that means the current working directory.
#'     All vcfDir, fastaDir, bamDir, as vcfFile, bamFile, fastaFile must be
#'     somewhere inside directory, chosen as work directory.
#' @return The path of the recalibrated BAM when \code{recalibrate} is TRUE,
#'     otherwise the path of the BQSR table. GATK writes those files. When
#'     \code{SE} is TRUE, a standard-error log is written as well.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @examples
#' ex <- system.file("extdata", package = "huGSVcalleR")
#' workDir <- tempdir()
#' file.copy(
#'     file.path(ex, c("test.bam", "test.bam.bai", "test_truth.vcf")),
#'     workDir,
#'     overwrite = TRUE
#' )
#' dir.create(file.path(workDir, "fasta"), showWarnings = FALSE)
#' writeLines(
#'     c(">chr1", paste(rep("ACGT", 40), collapse = "")),
#'     file.path(workDir, "fasta", "tiny.fa")
#' )
#' if (nzchar(Sys.which("gatk"))) {
#'     recalibrateBamGATK(
#'         bamDir = NULL,
#'         bamFile = "test.bam",
#'         vcfDir = NULL,
#'         vcfFile = "test_truth.vcf",
#'         fastaDir = "fasta",
#'         faFile = "tiny.fa",
#'         workDir = workDir
#'     )
#' }
#' @export
recalibrateBamGATK <- function(bamDir = NULL,
    bamFile,
    vcfDir = NULL,
    vcfFile,
    fastaDir = NULL,
    faFile,
    createBQSR = TRUE,
    recalibrate = TRUE,
    nameBQSR,
    postfix = "Recalibrated",
    SE = TRUE,
    gatk_path = "gatk",
    workDir = NULL) {
    ### Setting the working directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    ### Full paths to the input files.
    path <- .resolveGatkSubdir(bamDir, workDir)
    path2 <- .resolveGatkSubdir(vcfDir, workDir)
    path3 <- .resolveGatkSubdir(fastaDir, workDir)
    ### Generation of BQSR table.
    table_path <- NULL
    if (isTRUE(x = createBQSR)) {
        table_path <- .runBaseRecalibrator(
            path, bamFile, path2, vcfFile, path3, faFile,
            gatk_path
        )
    }
    ### Recalibration process.
    bam_path <- NULL
    if (isTRUE(x = recalibrate)) {
        bqsr_name <- .resolveBqsrName(bamFile, createBQSR, nameBQSR)
        se <- .resolveRecalibrationErrorName(bamFile, SE)
        bam_path <- .runApplyBQSR(
            path, bamFile, bqsr_name, postfix, se, gatk_path
        )
    }
    if (!is.null(bam_path)) bam_path else table_path
}

#' Resolve a GATK input subdirectory
#' @description Internal helper for recalibrateBamGATK(). Returns workDir
#'     when the subdirectory is NULL, or the joined path otherwise.
#' @param dir character string with the subdirectory name, or NULL.
#' @param workDir character string with the working directory.
#' @return character string with the full path.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.resolveGatkSubdir <- function(dir, workDir) {
    if (is.null(x = dir)) {
        workDir
    } else {
        paste(workDir, dir, sep = "/")
    }
}

#' Resolve recalibration standard error file name
#' @description Internal helper for recalibrateBamGATK(). Builds the
#'     STDERR.RECALIBRATION.TXT file name, or returns "" when SE = FALSE.
#' @param bamFile character string with the BAM file name.
#' @param SE logical, save standard error?
#' @return character string with the standard error file name, or "".
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.resolveRecalibrationErrorName <- function(bamFile, SE) {
    if (SE) {
        paste(
            gsub(pattern = ".bam", replacement = "", x = bamFile),
            "STDERR.RECALIBRATION.TXT",
            sep = "."
        )
    } else {
        ""
    }
}

#' Run BaseRecalibrator
#' @description Internal helper for recalibrateBamGATK(). Runs the GATK
#'     BaseRecalibrator tool to generate the BQSR table.
#' @param path character string with the BAM directory.
#' @param bamFile character string with the BAM file name.
#' @param path2 character string with the VCF directory.
#' @param vcfFile character string with the VCF file name.
#' @param path3 character string with the FASTA directory.
#' @param faFile character string with the FASTA file name.
#' @param gatk_path character string with the GATK executable.
#' @return invisible(NULL).
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.runBaseRecalibrator <- function(
      path, bamFile, path2, vcfFile, path3,
      faFile, gatk_path
) {
    bqsr_name <- paste(
        gsub(pattern = ".bam", replacement = "", x = bamFile),
        "bqsr.table",
        sep = "."
    )
    table_path <- paste(path, bqsr_name, sep = "/")
    status <- system2(
        command = gatk_path,
        args = c(
            "BaseRecalibrator",
            paste("-I", paste(path, bamFile, sep = "/"), sep = " "),
            paste("-O", table_path, sep = " "),
            paste("--known-sites", paste(path2, vcfFile, sep = "/"),
                sep = " "
            ),
            paste("-R", paste(path3, faFile, sep = "/"), sep = " ")
        )
    )
    if (!is.null(status) && status != 0) {
        stop("GATK BaseRecalibrator failed with exit code ", status)
    }
    table_path
}

#' Resolve BQSR table name
#' @description Internal helper for recalibrateBamGATK(). Returns the name of
#'     the BQSR table to use for recalibration.
#' @param bamFile character string with the BAM file name.
#' @param createBQSR logical, whether the BQSR table was created by the
#'     function itself.
#' @param nameBQSR character string with the name of a pre-computed BQSR
#'     table, or NULL.
#' @return character string with the BQSR table name.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.resolveBqsrName <- function(bamFile, createBQSR, nameBQSR) {
    if (isTRUE(x = createBQSR)) {
        paste(
            gsub(pattern = ".bam", replacement = "", x = bamFile),
            "bqsr.table",
            sep = "."
        )
    } else {
        nameBQSR
    }
}

#' Run ApplyBQSR
#' @description Internal helper for recalibrateBamGATK(). Runs the GATK
#'     ApplyBQSR tool to produce the recalibrated BAM file.
#' @param path character string with the BAM directory.
#' @param bamFile character string with the BAM file name.
#' @param bqsr_name character string with the BQSR table name.
#' @param postfix character string with the output postfix.
#' @param se character string with the standard error file, or "".
#' @param gatk_path character string with the GATK executable.
#' @return invisible(NULL).
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.runApplyBQSR <- function(path, bamFile, bqsr_name, postfix, se, gatk_path) {
    output <- paste(path,
        paste(
            gsub(pattern = ".bam", replacement = "", x = bamFile),
            postfix, "bam",
            sep = "."
        ),
        sep = "/"
    )
    status <- system2(
        command = gatk_path,
        args = c(
            "ApplyBQSR",
            paste("-bqsr", paste(path, bqsr_name, sep = "/"), sep = " "),
            paste("-I", paste(path, bamFile, sep = "/"), sep = " "),
            paste("-O", output, sep = " ")
        ),
        if (se == "") {
            stderr <- se
        } else {
            stderr <- paste(path, se, sep = "/")
        }
    )
    if (!is.null(status) && status != 0) {
        stop("GATK ApplyBQSR failed with exit code ", status)
    }
    output
}
