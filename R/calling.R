#' Call of single nucleotide variations using HaplotypeCaller GATK
#' @description Internal wrapper around GATK HaplotypeCaller for SNV
#'     calling. Called from callSNVs(criteria = "gatk").
#' @param bamDir character string giving the name (or path to and name) of
#'     directory with BAM file(s). NULL by default, which means the current
#'     working directory will be used instead of the specified BAM directory.
#' @param bamFile character string giving the name of input BAM file.
#' @param postfix character string that will be added to the output VCF file
#'     name as postfix. NA by default at which the postfix "GATK based SNVs"
#'     will be used.
#' @param fastaDir character string giving the name (or path to and name) of
#'     folder for storing of fai-indexed reference genome.
#' @param faFile charater string giving the name of file containing reference
#'     genome in format FASTA or FA.
#' @param intervals character string specifying the name of the tab-delimited
#'     TXT file containing coordinates of genomic location(-s) of interest. The
#'     default value is NULL. If so, this file must contains the following four
#'     fields:
#'     i) seqnames - the name of chromosome or scaffold with prefix "chr";
#'     ii) start   - start coordinate of genomic interval of interest;
#'     iii) end    - end coordinate of genomic interval of interest;
#'     iv) strand  - (optionally) strand information about genomic interval
#'                   of interest.
#'     TXT file with genomic location(-s) must be in working directory.
#' @param pcr_model GATK argument --pcr-indel-model. Possible values: NONE,
#'     AGRESSIVE, HOSTILE, CONSERVATIVE (by default). See HaplotypeCaller
#'     at https://gatk.broadinstitute.org for further details.
#' @param soft_clip GATK argument --dont-use-soft-clipped. TRUE by default.
#' @param ERC GATK ERC mode. "NONE" by default. Possible values: NONE, GVCF or
#'     BP_RESOLUTION. See HaplotypeCaller at https://gatk.broadinstitute.org
#'     for further details.
#' @param cores number of CPU cores to use for Hidden Markov Models. If "MAX"
#'     (by default), all available cores will be detected and used.
#' @param SE if TRUE (by default), standart error determined by GATK will be
#'     writen in file STDERR.HC.TXT.
#' @param gatk_path character string giving the path to internal or external
#'     (system) GATK executive script. This path can be obtained by running
#'     Find.Gatk() or settled manually. Default value is "gatk", i.e. function
#'     will uses GATK systemly from $PATH.
#' @param workDir character string giving the path to and name of working
#'     directory. NULL by default that means the current working directory.
#'     fastaDir, faFile, bamDir and bamFiles must be somewhere inside workDir.
#' @details HaplotypeCaller performs SNVs and short indels calling by local de
#'     novo assembly of mapped reads. GATK is not natively available on
#'     Windows; on Windows, use WSL2 or Docker and run GATK manually. See the
#'     INSTALL file for details.
#' @return a new VCF file with detected SNVs is written to \code{bamDir}.
#'     The function is called for its side effect and returns \code{NULL}
#'     invisibly.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @keywords internal
#' @noRd
#' @importFrom parallel detectCores
gatkCalleR <- function(
      bamDir = NULL,
      bamFile,
      postfix = NA,
      fastaDir = NULL,
      faFile,
      intervals = NULL,
      pcr_model = "CONSERVATIVE",
      soft_clip = TRUE,
      ERC = "NONE",
      cores = "MAX",
      SE = TRUE,
      gatk_path = NULL,
      workDir = NULL
) {
    ### Platform check.
    if (.Platform$OS.type == "windows") {
        stop(
            "GATK is not natively supported on Windows. ",
            "Please use WSL2 or Docker and run GATK manually, ",
            "then use callSNVs(criteria = 'fisher') or another method. ",
            "See the INSTALL file for details."
        )
    }
    ### Validation of GATK path.
    .validateGatkPath(gatk_path)
    ### Setting the working directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    ### Full paths to input files.
    path1 <- .resolveBamPath(bamDir, workDir)
    path2 <- .resolveFastaPath(fastaDir, workDir)
    ### Building the argument list.
    args <- .buildHaplotypeCallerArgs(
        path1, bamFile, path2, faFile, postfix, intervals,
        pcr_model, soft_clip, ERC, cores, SE, workDir
    )
    ### Running the command.
    .runHaplotypeCaller(gatk_path, args, path1, bamFile, SE)
    ### Returning nothing.
    invisible(NULL)
}

#' Validate GATK executable path
#' @description Internal helper for gatkCalleR(). Checks that the GATK
#'     executable is specified and exists either as a file or in $PATH.
#' @param gatk_path character string with the GATK executable path, or NULL.
#' @return invisible(NULL). Stops on error.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.validateGatkPath <- function(gatk_path) {
    if (is.null(x = gatk_path)) {
        stop(
            "Cannot run GATK without path. Please provide full path to GATK ",
            "executive script, or 'gatk' if it can be called from $PATH."
        )
    }
    if (!file.exists(gatk_path) && !nzchar(Sys.which(gatk_path))) {
        stop(
            "GATK executable not found: ", gatk_path,
            ". Provide a valid path or ensure 'gatk' is in $PATH."
        )
    }
    invisible(NULL)
}

#' Resolve BAM directory path
#' @description Internal helper for gatkCalleR(). Returns the full path to
#'     the BAM directory.
#' @param bamDir character string with the BAM directory, or NULL.
#' @param workDir character string with the working directory.
#' @return character string with the full path.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.resolveBamPath <- function(bamDir, workDir) {
    if (is.null(x = bamDir)) workDir else paste(workDir, bamDir, sep = "/")
}

#' Resolve FASTA directory path
#' @description Internal helper for gatkCalleR(). Returns the full path to
#'     the FASTA directory.
#' @param fastaDir character string with the FASTA directory, or NULL.
#' @param workDir character string with the working directory.
#' @return character string with the full path.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.resolveFastaPath <- function(fastaDir, workDir) {
    if (is.null(x = fastaDir)) workDir else paste(workDir, fastaDir, sep = "/")
}

#' Build HaplotypeCaller argument list
#' @description Internal helper for gatkCalleR(). Builds the character vector
#'     with all GATK HaplotypeCaller arguments.
#' @param path1 character string with the BAM directory.
#' @param bamFile character string with the BAM file name.
#' @param path2 character string with the FASTA directory.
#' @param faFile character string with the FASTA file name.
#' @param postfix character string with the output postfix, or NA.
#' @param intervals character string with the intervals file, or NULL.
#' @param pcr_model character string with the PCR indel model.
#' @param soft_clip logical, use soft-clipped bases?
#' @param ERC character string with the ERC mode.
#' @param cores number or "MAX".
#' @param SE logical, save standard error?
#' @param workDir character string with the working directory.
#' @return character vector with GATK arguments.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.buildHaplotypeCallerArgs <- function(
      path1, bamFile, path2, faFile,
      postfix, intervals, pcr_model,
      soft_clip, ERC, cores, SE, workDir
) {
    input <- paste("-I", file.path(path1, bamFile), sep = " ")
    bam_basename <- gsub(pattern = ".bam", replacement = "", x = bamFile)
    out_name <- if (!is.na(x = postfix)) {
        paste(bam_basename, postfix, "vcf", sep = ".")
    } else {
        paste(bam_basename, "HCaller", "vcf", sep = ".")
    }
    output <- paste("-O", file.path(path1, out_name), sep = " ")
    fa <- paste("-R", file.path(path2, faFile), sep = " ")
    if (!is.null(x = intervals)) {
        fa <- paste(fa, .buildIntervalsArgument(intervals, workDir))
    }
    pcr <- paste("--pcr-indel-model", pcr_model)
    softclip <- paste("--dont-use-soft-clipped-bases", soft_clip)
    erc <- paste("-ERC", ERC)
    if (cores == "MAX") {
        cores <- max(1L, detectCores(logical = TRUE), na.rm = TRUE)
    }
    cores <- paste("--native-pair-hmm-threads", cores)
    c("HaplotypeCaller", input, output, fa, pcr, softclip, erc, cores)
}

#' Build intervals argument for GATK
#' @description Internal helper for gatkCalleR(). Builds the --intervals
#'     argument from a tab-delimited TXT file.
#' @param intervals character string with the intervals file name.
#' @param workDir character string with the working directory.
#' @return character string with the --intervals argument.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.buildIntervalsArgument <- function(intervals, workDir) {
    GRs <- read.table(
        file = paste(workDir, intervals, sep = "/"),
        sep = "\t",
        header = TRUE,
        quote = "\"",
        as.is = TRUE
    )
    GRs <- paste(paste(GRs[, 1], GRs[, 2], sep = ":"), GRs[, 3], sep = "-")
    paste("--intervals", GRs)
}

#' Run GATK HaplotypeCaller
#' @description Internal helper for gatkCalleR(). Executes the GATK
#'     HaplotypeCaller and checks the exit code.
#' @param gatk_path character string with the GATK executable path.
#' @param args character vector with GATK arguments.
#' @param path1 character string with the BAM directory.
#' @param bamFile character string with the BAM file name.
#' @param SE logical, save standard error?
#' @return invisible(NULL). Stops on non-zero exit code.
#' @author Ilia M. Ilyushonak, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.runHaplotypeCaller <- function(gatk_path, args, path1, bamFile, SE) {
    se <- ""
    if (SE == TRUE) {
        se <- paste(
            gsub(pattern = ".bam", replacement = "", x = bamFile),
            "STDERR.HC.TXT",
            sep = "."
        )
    }
    status <- system2(
        command = gatk_path,
        args = args,
        if (se == "") {
            stderr <- se
        } else {
            stderr <- paste(path1, se, sep = "/")
        }
    )
    if (status != 0) {
        stop(
            "GATK HaplotypeCaller failed with exit code ", status,
            ". Check that gatk_path points to a valid GATK executable ",
            "and that the input files (BAM, FASTA, intervals) are correct."
        )
    }
    invisible(NULL)
}


#' Call of single nucleotide variations using Fisher’s exact test
#' @description Internal wrapper around Rsubread::exactSNP() for SNV
#'     calling. Called from callSNVs(criteria = "fisherRSubread").
#' @param bamDir character string giving the name (or path to and name) of
#'     directory with BAM file(-s). NULL by default, which means the current
#'     working directory will be used instead of the specified BAM directory.
#' @param bamFile character string giving the name of input BAM file.
#' @param fastaDir character string giving the name (or path to and name) of
#'     folder for storing of reference genome.
#' @param faFile charater string giving the name of file containing reference
#'     genome in format *.FASTA or *.FA.
#' @param baseq integer value, minimal "base quality" for each nucleotide in an
#'     alignment. Default value is 20 that means read nucleotides with quality
#'     scores less than 20 will be excluded from analysis.
#' @param mindepth integer value giving the minimal coverage of location
#'     containing the variation. Default value is 1.
#' @param maxdepth integer value giving the maximal coverage of location
#'     containing the variation. Default value is 1e6. This option is useful
#'     for removing PCR artifacts.
#' @param qvalue numeric value giving the q-value cutoff for variations calling
#'     at sequencing depth 50X. Default value is 12. The q-value is calcuated
#'     as -log10(p), where p is a p-value yielded from the Fisher’s exact test.
#'     The function exactSNP() automatically adjusts the q-value cutoff for
#'     each chromosomal location according to its sequencing depth, based on
#'     this cutoff.
#' @param trim integer value giving the number of nucleotides trimmed off from
#'     each end of the read. Default value is 0.
#' @param threads numeric value giving the number of threads/CPUs used. Default
#'     value is 1.
#' @param outputVCF character string giving the name of output VCF file. NULL
#'     by default, in which case the file name is generated automatically as
#'     <bam_basename>.fisherCalleR.SNVs.vcf. If not NULL, the file name is
#'     <bam_basename>.<outputVCF>.vcf.
#' @param workDir character string giving the path to and name of working
#'     directory. NULL by default that means the current working directory.
#' @return file of VCF format is written to the BAM directory. The function
#'     is called for its side effect and returns \code{NULL} invisibly.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
#' @importFrom Rsubread exactSNP
fisherCalleR <- function(
      bamDir = NULL,
      bamFile,
      fastaDir = NULL,
      faFile,
      baseq = 20,
      mindepth = 1, maxdepth = 1e6,
      qvalue = 12,
      trim = 0,
      threads = 1,
      outputVCF = NULL,
      workDir = NULL
) {
    ### Setting the working directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    ### Full path to the BAM file.
    path1 <- .resolveBamPath(bamDir, workDir)
    ### Full path to the reference genome.
    path2 <- .resolveFastaPath(fastaDir, workDir)
    ### Setting the BAM file.
    bam <- paste(path1, bamFile, sep = "/")
    ### Setting the FASTA file.
    fa <- paste(path2, faFile, sep = "/")
    ### Setting the output VCF file.
    if (is.null(x = outputVCF)) {
        vcf <- paste0(sub(".bam$", "", bam), ".fisherCalleR.SNVs.vcf")
    } else {
        vcf <- paste0(sub(".bam$", "", bam), ".", outputVCF, ".vcf")
    }
    ### Detection of SNVs.
    SNVs <- exactSNP(
        readFile = bam,
        isBAM = TRUE,
        refGenomeFile = fa,
        minBaseQuality = baseq,
        minReads = mindepth,
        maxReads = maxdepth,
        qvalueCutoff = qvalue,
        nTrimmedBases = trim,
        nthreads = threads,
        outputFile = vcf
    )
    ### Returning nothing: the VCF file is the only output.
    invisible(NULL)
}


#' Call single nucleotide variations using different statistical tests
#' @description This function is a wrapper that allows to call and control
#'     various low-level functions for identification of single nucleotide
#'     variations from NGS data.
#' @param fr_data A site table from \code{collectBasesPileup()} or
#'     \code{asSiteTable()}. Required for table-based criteria. A data.frame
#'     or a count file goes through \code{asSiteTable()} first.
#' @param criteria character string specifying which test to be performed.
#'     Only one criterion per call is allowed. The following values are
#'     possible: "binomial", "counting", "entropy" (by default), "fisher",
#'     "fisherRSubread", "gatk", "ml" and "poisson".
#' @param vcfDir character string giving the name (or path to and name) of
#'     directory for storing of generated VCF file(-s). NULL by default, which
#'     means the current working directory will be used instead of the
#'     specified BAM directory.
#' @param outputVCF Character string giving the name of the output VCF file.
#'     For a table-based criterion, \code{NULL} does not write a file. The
#'     written name is \code{<outputVCF>.<score>.vcf}. For
#'     \code{"fisherRSubread"}, \code{NULL} uses
#'     \code{<bam>.fisherCalleR.SNVs.vcf}.
#' @param bamDir character string giving the name (or path to and name) of
#'     directory with BAM file(-s). NULL by default, which means the current
#'     working directory will be used instead of the specified BAM directory.
#' @param bamFile character string giving the name of input BAM file.
#' @param fastaDir character string giving the name (or path to and name) of
#'     folder for storing of reference genome (with .fai indices if GATK).
#' @param faFile charater string giving the name of file containing reference
#'     genome in format *.FASTA or *.FA.
#' @param baseq integer value, minimal "base quality" for each nucleotide in an
#'     alignment. Default value is 20 that means read nucleotides with quality
#'     scores less than 20 will be excluded from analysis.
#' @param mindepth integer value giving the minimal coverage of location
#'     containing the variation. Default value is 1.
#' @param maxdepth integer value giving the maximal coverage of location
#'     containing the variation. Default value is 1e6. This option is useful
#'     for removing PCR artifacts.
#' @param qvalue numeric value giving the q-value cutoff for variations calling
#'     at sequencing depth 50X. Default value is 12. The q-value is calcuated
#'     as -log10(p), where p is a p-value yielded from the Fisher’s exact test.
#'     The function exactSNP() automatically adjusts the q-value cutoff for
#'     each chromosomal location according to its sequencing depth, based on
#'     this cutoff.
#' @param trim integer value giving the number of nucleotides trimmed off from
#'     each end of the read. Default value is 0.
#' @param threads numeric value giving the number of threads/CPUs used. Default
#'     value is 1.
#' @param postfix character string that will be added to the output VCF file
#'     name as postfix. NA by default at which the postfix "GATK based SNVs"
#'     will be used. Only with GATK.
#' @param intervals character string specifying the name of the tab-delimited
#'     TXT file containing coordinates of genomic location(-s) of interest. The
#'     default value is NULL. If so, this file must contains the following four
#'     fields:
#'     i) seqnames - the name of chromosome or scaffold with prefix "chr";
#'     ii) start   - start coordinate of genomic interval of interest;
#'     iii) end    - end coordinate of genomic interval of interest;
#'     iv) strand  - (optionally) strand information about genomic interval
#'                   of interest.
#'     TXT file with genomic location(-s) must be in working directory.
#' @param pcr_model GATK argument --pcr-indel-model. Possible values: NONE,
#'     AGRESSIVE, HOSTILE, CONSERVATIVE. See HaplotypeCaller
#'     at https://gatk.broadinstitute.org for further details.
#' @param soft_clip GATK argument --dont-use-soft-clipped. TRUE by default.
#' @param ERC GATK ERC mode. "NONE" by default. Possible values: NONE, GVCF or
#'     BP_RESOLUTION. See HaplotypeCaller at https://gatk.broadinstitute.org
#'     for further details.
#' @param cores number of CPU cores to use for Hidden Markov Models. If "MAX"
#'     (by default), all available cores will be detected and used.
#' @param SE if TRUE (by default), standart error determined by GATK will be
#'     writen in file STDERR.HC.TXT.
#' @param gatk_path character string giving the path to internal or external
#'     (system) GATK executive script. This path can be obtained by running
#'     Find.Gatk() or settled manually. Default value is "gatk", i.e. function
#'     will uses GATK systemly from $PATH.
#' @param workDir character string giving the path to and name of work
#'     directory. NULL by default that means the current working directory.
#' @param model character string specifying which machine learning model to
#'     use. Available options: "log_reg", "rand_forest", "rpart", "SVM",
#'     "xgboost". Default is "rpart". Only with criterion "ml".
#' @param pvalue logical indicating whether to return class probabilities
#'     instead of class labels. Default is FALSE. Only with criterion "ml".
#' @return For a table-based criterion, a one-sample
#'     \code{RangedSummarizedExperiment}. Assays are \code{A}, \code{C},
#'     \code{G} and \code{T}. The call score is a column of \code{rowData}:
#'     the criterion name for a statistical test, or \code{ML_Prediction}
#'     for \code{criteria = "ml"}. P-value tests keep the p-value in that
#'     column. When \code{outputVCF} is not \code{NULL}, a VCF file is also
#'     written. QUAL is \code{-10 * log10(p)} for those tests, the
#'     reference-read ratio for \code{"counting"}, and \code{ML_Prediction}
#'     for \code{"ml"}. BAM-based criteria write a VCF file and return
#'     \code{NULL} invisibly.
#' @details
#' The function supports two groups of criteria:
#'
#' * Table-based criteria (`"binomial"`, `"counting"`, `"entropy"`,
#'   `"fisher"`, `"poisson"`, `"ml"`) require `fr_data`, a site table
#'   from `collectBasesPileup()` or `asSiteTable()`.
#' * BAM-based criteria (`"fisherRSubread"`, `"gatk"`) require
#'   `bamFile` and work directly with the BAM file.
#'
#' The `"ml"` criterion applies one of five models trained with the
#' [SNPSimulatoR](https://github.com/TalvinStrannik/SNPSimulatoR)
#' package and stored in `inst/extdata`.
#' `GenerateSNPSeqGamma()` draws read counts from gamma distributions.
#' Those parameters were fitted to NA12878 pile-ups and HG001 variant
#' calls on human chromosome 22 (GRCh37). The training table has 20000
#' positions, half of them variant sites, and is split 80/20 after
#' `set.seed(144)`. Features `x1` to `x4` are the reference count and
#' the three non-reference counts in descending order. Fitting uses two
#' columns derived from them: `x_sum_norm`, the non-reference sum
#' divided by the total count, and `total`.
#'
#' `rpart.rds` is an `rpart` tree. `log_reg.rds` is a binomial `glm`,
#' and the object keeps the training frame. `rand_forest.rds` is a
#' `randomForest`. `SVM.rds` is a `LiblineaR` model of type 0 with
#' cost 10. `xgboost.json` is a 250-round model with objective
#' `binary:logistic`. Hyperparameters were left at the defaults of
#' those functions. The same steps are written in
#' `inst/scripts/train-ml-models.R`. SNPSimulatoR is the package to
#' use when a different simulated table or a newly trained model is
#' needed.
#' @author Dzianis D. Sarnatski, Mikalai M. Yatskou, Vasily V. Grinev
#' @examples
#' counts <- asSiteTable(system.file(
#'     "extdata", "test_pileup.csv", package = "huGSVcalleR"
#' ))
#' callSNVs(
#'     fr_data = counts,
#'     criteria = "fisher",
#'     outputVCF = "test_seq.fisher",
#'     workDir = tempdir()
#' )
#' @export
#' @importFrom data.table data.table
callSNVs <- function(fr_data,
    criteria = "entropy",
    vcfDir = NULL,
    outputVCF = NULL,
    bamDir = NULL,
    bamFile = NA,
    fastaDir = NULL,
    faFile = NA,
    baseq = 20,
    mindepth = 1,
    maxdepth = 1e6,
    qvalue = 12,
    trim = 0,
    threads = 1,
    postfix = NA,
    intervals = NULL,
    pcr_model = NA,
    soft_clip = TRUE,
    ERC = "NONE",
    cores = "MAX",
    SE = TRUE,
    gatk_path = NULL,
    workDir = NULL,
    model = "rpart",
    pvalue = FALSE) {
    # Validation of the input criteria and arguments
    criteria <- .validateCallerInputs(
        criteria, fr_data, missing(fr_data), bamFile
    )
    # Setting the working directory
    if (is.null(workDir)) {
        workDir <- getwd()
    }
    # Reading the site table when the criterion needs one
    sites <- .readCallerSiteTable(criteria, fr_data)
    result <- .dispatchCaller(
        criteria, sites, vcfDir, outputVCF,
        bamDir, bamFile, fastaDir, faFile,
        baseq, mindepth, maxdepth, qvalue, trim, threads,
        postfix, intervals, pcr_model, soft_clip, ERC, cores, SE,
        gatk_path, workDir, model, pvalue
    )
    if (criteria %in% SUPPORTED_TABLE_CALLERS) {
        return(result)
    }
    invisible(NULL)
}

#' Validate caller criteria and required arguments
#' @description Internal helper for callSNVs(). Validates the criteria
#'     against SUPPORTED_CALLERS and checks that the required arguments
#'     are supplied for the chosen caller group.
#' @param criteria character string with the chosen criterion.
#' @param fr_data original fr_data argument.
#' @param fr_data_missing logical, whether fr_data is missing.
#' @param bamFile character string with the BAM file name, or NA.
#' @return character string with the validated criterion.
#' @author Dzianis D. Sarnatski, Mikalai M. Yatskou, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.validateCallerInputs <- function(
      criteria, fr_data, fr_data_missing,
      bamFile
) {
    criteria <- match.arg(arg = criteria, choices = SUPPORTED_CALLERS)
    if (criteria %in% SUPPORTED_TABLE_CALLERS && fr_data_missing) {
        stop(
            "fr_data is required for criteria = '", criteria, "'. ",
            "Use collectBasesPileup() or asSiteTable() to build it."
        )
    }
    if (criteria %in% SUPPORTED_BAM_CALLERS && is.na(bamFile)) {
        stop("bamFile is required for criteria = '", criteria, "'.")
    }
    criteria
}

#' Read the site table for table-based callers
#' @description Internal helper for callSNVs(). Requires a one-sample site
#'     table when a table-based criterion is chosen; otherwise returns NULL.
#' @param criteria character string with the chosen criterion.
#' @param fr_data original fr_data argument.
#' @return A RangedSummarizedExperiment, or NULL.
#' @author Dzianis D. Sarnatski, Mikalai M. Yatskou, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.readCallerSiteTable <- function(criteria, fr_data) {
    if (!criteria %in% SUPPORTED_TABLE_CALLERS) {
        return(NULL)
    }
    .readPileup(fr_data)
    asSiteTable(fr_data)
}

#' Dispatch SNV calling to the appropriate low-level function
#' @description Internal helper for callSNVs(). Dispatches the SNV calling
#'     to the low-level function corresponding to the chosen criterion.
#' @param criteria character string with the chosen criterion.
#' @param sites Site table, or NULL for a BAM-based criterion.
#' @param vcfDir character string with the VCF directory.
#' @param outputVCF character string with the output VCF name.
#' @param bamDir character string with the BAM directory.
#' @param bamFile character string with the BAM file name.
#' @param fastaDir character string with the FASTA directory.
#' @param faFile character string with the FASTA file name.
#' @param baseq integer, minimal base quality.
#' @param mindepth integer, minimal coverage.
#' @param maxdepth integer, maximal coverage.
#' @param qvalue numeric, q-value cutoff.
#' @param trim integer, number of trimmed bases.
#' @param threads integer, number of threads.
#' @param postfix character string with the output postfix.
#' @param intervals character string with the intervals file, or NULL.
#' @param pcr_model character string with the PCR indel model.
#' @param soft_clip logical, use soft-clipped bases?
#' @param ERC character string with the ERC mode.
#' @param cores number or "MAX".
#' @param SE logical, save standard error?
#' @param gatk_path character string with the GATK executable.
#' @param workDir character string with the working directory.
#' @param model character string with the ML model name.
#' @param pvalue logical, return probabilities?
#' @return result of the low-level function.
#' @author Dzianis D. Sarnatski, Mikalai M. Yatskou, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.dispatchCaller <- function(
      criteria, sites, vcfDir, outputVCF,
      bamDir, bamFile, fastaDir, faFile,
      baseq, mindepth, maxdepth, qvalue, trim, threads,
      postfix, intervals, pcr_model, soft_clip, ERC,
      cores, SE, gatk_path, workDir, model, pvalue
) {
    switch(criteria,
        binomial = ,
        counting = ,
        entropy = ,
        fisher = ,
        poisson = .dispatchTableCaller(
            criteria, sites, vcfDir, outputVCF, workDir
        ),
        fisherRSubread = .dispatchFisherRSubread(
            bamDir, bamFile, fastaDir, faFile,
            baseq, mindepth, maxdepth, qvalue, trim, threads,
            outputVCF, workDir
        ),
        gatk = .dispatchGatk(
            bamDir, bamFile, postfix, fastaDir, faFile, intervals,
            pcr_model, soft_clip, ERC, cores, SE, gatk_path, workDir
        ),
        ml = .dispatchMl(
            sites, model, pvalue, vcfDir, outputVCF, workDir
        )
    )
}

#' Dispatch table-based callers
#' @description Internal helper for .dispatchCaller(). Runs the chosen
#'     statistical test, stores the score on the site table and writes
#'     the VCF file when outputVCF is set.
#' @param criteria character string with the test name.
#' @param sites Site table.
#' @param vcfDir character string with the VCF directory.
#' @param outputVCF character string with the output VCF name.
#' @param workDir character string with the working directory.
#' @return The scored site table.
#' @author Dzianis D. Sarnatski, Mikalai M. Yatskou, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.dispatchTableCaller <- function(
      criteria, sites, vcfDir, outputVCF,
      workDir
) {
    table <- .tableFromSites(sites)
    result <- .runStatisticalTest(criteria, table)
    table[[criteria]] <- result
    scored <- .asSites(table, sample = .sampleName(sites))
    .writeScoredVcf(scored, criteria, vcfDir, outputVCF, workDir)
    scored
}

#' Dispatch fisherRSubread caller
#' @description Internal helper for .dispatchCaller(). Wraps the
#'     fisherCalleR() call with its parameters.
#' @param bamDir character string with the BAM directory.
#' @param bamFile character string with the BAM file name.
#' @param fastaDir character string with the FASTA directory.
#' @param faFile character string with the FASTA file name.
#' @param baseq integer, minimal base quality.
#' @param mindepth integer, minimal coverage.
#' @param maxdepth integer, maximal coverage.
#' @param qvalue numeric, q-value cutoff.
#' @param trim integer, number of trimmed bases.
#' @param threads integer, number of threads.
#' @param outputVCF character string with the output VCF name.
#' @param workDir character string with the working directory.
#' @return invisible(NULL).
#' @author Dzianis D. Sarnatski, Mikalai M. Yatskou, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.dispatchFisherRSubread <- function(
      bamDir, bamFile, fastaDir, faFile,
      baseq, mindepth, maxdepth, qvalue,
      trim, threads, outputVCF, workDir
) {
    fisherCalleR(
        bamDir = bamDir,
        bamFile = bamFile,
        fastaDir = fastaDir,
        faFile = faFile,
        baseq = baseq,
        mindepth = mindepth,
        maxdepth = maxdepth,
        qvalue = qvalue,
        trim = trim,
        threads = threads,
        outputVCF = outputVCF,
        workDir = workDir
    )
    invisible(NULL)
}

#' Dispatch GATK caller
#' @description Internal helper for .dispatchCaller(). Wraps the
#'     gatkCalleR() call with its parameters.
#' @param bamDir character string with the BAM directory.
#' @param bamFile character string with the BAM file name.
#' @param postfix character string with the output postfix.
#' @param fastaDir character string with the FASTA directory.
#' @param faFile character string with the FASTA file name.
#' @param intervals character string with the intervals file, or NULL.
#' @param pcr_model character string with the PCR indel model.
#' @param soft_clip logical, use soft-clipped bases?
#' @param ERC character string with the ERC mode.
#' @param cores number or "MAX".
#' @param SE logical, save standard error?
#' @param gatk_path character string with the GATK executable.
#' @param workDir character string with the working directory.
#' @return invisible(NULL).
#' @author Dzianis D. Sarnatski, Mikalai M. Yatskou, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.dispatchGatk <- function(
      bamDir, bamFile, postfix, fastaDir, faFile,
      intervals, pcr_model, soft_clip, ERC, cores, SE,
      gatk_path, workDir
) {
    gatkCalleR(
        bamDir = bamDir,
        bamFile = bamFile,
        postfix = postfix,
        fastaDir = fastaDir,
        faFile = faFile,
        intervals = intervals,
        pcr_model = pcr_model,
        soft_clip = soft_clip,
        ERC = ERC,
        cores = cores,
        SE = SE,
        gatk_path = gatk_path,
        workDir = workDir
    )
    invisible(NULL)
}

#' Dispatch ML caller
#' @description Internal helper for .dispatchCaller(). Wraps the
#'     mlCalleR() call with its parameters.
#' @param sites Site table.
#' @param model character string with the ML model name.
#' @param pvalue logical, return probabilities?
#' @param vcfDir character string with the VCF directory.
#' @param outputVCF character string with the output VCF name.
#' @param workDir character string with the working directory.
#' @return The scored site table.
#' @author Dzianis D. Sarnatski, Mikalai M. Yatskou, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.dispatchMl <- function(
      sites, model, pvalue, vcfDir, outputVCF,
      workDir
) {
    scored <- mlCalleR(sites = sites, model = model, pvalue = pvalue)
    .writeScoredVcf(scored, "ML_Prediction", vcfDir, outputVCF, workDir)
    scored
}

#' Run a statistical test on the frequency table
#' @description Internal helper for callSNVs(). Dispatches to the appropriate
#'     C++ statistical test.
#' @param criteria character string with the test name.
#' @param fr_table data.frame with the frequency table.
#' @return numeric vector with test results.
#' @author Dzianis D. Sarnatski, Mikalai M. Yatskou, Vasily V. Grinev.
#' @keywords internal
#' @noRd
.runStatisticalTest <- function(criteria, fr_table) {
    if (criteria == "entropy") {
        return(snp_entropy_cpp_parallel(fr_table, p_value = TRUE))
    }
    tests <- list(
        counting = snp_counting_cpp_parallel,
        binomial = snp_binomial_cpp_parallel,
        fisher = snp_fisher_cpp_parallel,
        poisson = snp_poisson_cpp_parallel
    )
    tests[[criteria]](fr_table)
}


#' Call single nucleotide variations using machine learning models
#' @description Internal wrapper around pre-trained machine learning models
#'     for SNV calling. Called from callSNVs(criteria = "ml").
#' @param sites A one-sample site table.
#' @param model character string specifying which machine learning model to use.
#'     Available options: "log_reg", "rand_forest", "rpart", "SVM", "xgboost".
#'     Default is "rpart".
#' @param pvalue logical indicating whether to return class probabilities
#'     instead of class labels (default: FALSE). If TRUE, returns probability
#'     of belonging to positive class (1).
#' @return A one-sample site table with \code{ML_Prediction} in rowData.
#' @author Dzianis D. Sarnatski
#' @keywords internal
#' @noRd
#' @importFrom data.table data.table
#' @import randomForest
#' @import LiblineaR
#' @import rpart
mlCalleR <- function(sites, model = "rpart", pvalue = FALSE) {
    # Validation of the input model
    if (!model %in% SUPPORTED_ML_MODELS) {
        stop(paste(
            "Invalid model specified:", model,
            ". Available options:",
            paste(SUPPORTED_ML_MODELS, collapse = ", ")
        ))
    }
    fr_table <- .tableFromSites(sites)
    required_cols <- c("position", "reference", "A", "C", "G", "T")
    if (!all(required_cols %in% colnames(fr_table))) {
        stop(paste(
            "Input data must contain columns:",
            paste(required_cols, collapse = ", ")
        ))
    }
    prepared <- .prepareMLFeatures(fr_table)
    model.obj <- .loadMLModel(model)
    prediction <- .predictML(model.obj, model, prepared$data.features, pvalue)
    scored <- prepared$fr_table_filt
    scored$ML_Prediction <- prediction
    .asSites(scored, sample = .sampleName(sites))
}

#' Prepare features for ML prediction
#' @description Internal helper for mlCalleR(). Extracts the features from the
#'     frequency table, normalizes them, and filters out non-finite rows.
#' @param fr_table data.frame with the frequency table.
#' @return list with data.features and fr_table_filt.
#' @author Dzianis D. Sarnatski.
#' @keywords internal
#' @noRd
.prepareMLFeatures <- function(fr_table) {
    features <- c("x1", "x2", "x3", "x4")
    data.features <- vectorise_data_cpp_parallel(fr_table, features = features)
    total <- rowSums(data.features)
    target_cols <- c("x2", "x3", "x4")
    existing_cols <- target_cols[target_cols %in% names(data.features)]
    if (length(existing_cols) > 0) {
        x_sum <- rowSums(
            data.features[, existing_cols, drop = FALSE],
            na.rm = TRUE
        )
    } else {
        stop("Non-reference columns (x2, x3, x4) are missing in data.features.")
    }
    data.features <- data.frame(
        x_sum_norm = x_sum / total,
        total = total
    )
    finite_rows <- is.finite(data.features$x_sum_norm) &
        is.finite(data.features$total)
    list(
        data.features = data.features[finite_rows, , drop = FALSE],
        fr_table_filt = fr_table[finite_rows, , drop = FALSE]
    )
}

#' Load pre-trained ML model
#' @description Internal helper for mlCalleR(). Loads the pre-trained model
#'     from inst/extdata/.
#' @param model character string with the model name.
#' @return loaded model object.
#' @author Dzianis D. Sarnatski.
#' @keywords internal
#' @noRd
.loadMLModel <- function(model) {
    if (model == "xgboost") {
        model.path <- system.file("extdata", paste0(model, ".json"),
            package = "huGSVcalleR"
        )
        if (!nzchar(model.path) || !file.exists(model.path)) {
            stop(
                "Model file not found: ", model.path,
                ". Expected a .json file in inst/extdata/."
            )
        }
        xgboost::xgb.load(model.path)
    } else {
        model.path <- system.file("extdata", paste0(model, ".rds"),
            package = "huGSVcalleR"
        )
        if (!nzchar(model.path) || !file.exists(model.path)) {
            stop(
                "Model file not found: ", model.path,
                ". Expected a .rds file in inst/extdata/."
            )
        }
        readRDS(model.path)
    }
}

#' Make ML predictions
#' @description Internal helper for mlCalleR(). Dispatches to the appropriate
#'     prediction function based on the model type.
#' @param model.obj loaded model object.
#' @param model character string with the model name.
#' @param data.features data.frame with the features.
#' @param pvalue logical, return probabilities?
#' @return prediction vector.
#' @author Dzianis D. Sarnatski.
#' @keywords internal
#' @noRd
.predictML <- function(model.obj, model, data.features, pvalue) {
    if (model == "xgboost") {
        .predictXgboost(model.obj, data.features, pvalue)
    } else if (model == "rpart") {
        .predictRpart(model.obj, data.features, pvalue)
    } else if (model == "log_reg") {
        .predictLogReg(model.obj, data.features, pvalue)
    } else if (model == "rand_forest") {
        .predictRandForest(model.obj, data.features, pvalue)
    } else if (model == "SVM") {
        .predictSVM(model.obj, data.features, pvalue)
    }
}

#' Predict with xgboost
#' @description Internal helper for mlCalleR(). Makes predictions with an
#'     xgboost model.
#' @param model.obj loaded xgboost model.
#' @param data.features data.frame with the features.
#' @param pvalue logical, return probabilities?
#' @return prediction vector.
#' @author Dzianis D. Sarnatski.
#' @keywords internal
#' @noRd
.predictXgboost <- function(model.obj, data.features, pvalue) {
    pred <- predict(
        model.obj,
        xgboost::xgb.DMatrix(data = as.matrix(data.features))
    )
    if (pvalue) {
        pred
    } else {
        pred |>
            round() |>
            as.factor()
    }
}

#' Predict with rpart
#' @description Internal helper for mlCalleR(). Makes predictions with an
#'     rpart model.
#' @param model.obj loaded rpart model.
#' @param data.features data.frame with the features.
#' @param pvalue logical, return probabilities?
#' @return prediction vector.
#' @author Dzianis D. Sarnatski.
#' @keywords internal
#' @noRd
.predictRpart <- function(model.obj, data.features, pvalue) {
    if (pvalue) {
        pred <- predict(model.obj, newdata = data.features, type = "prob")
        if (is.list(pred)) {
            vapply(pred, function(x) x[2], numeric(1))
        } else if (is.matrix(pred)) {
            pred[, 2]
        } else {
            pred
        }
    } else {
        predict(model.obj, newdata = data.features, type = "class")
    }
}

#' Predict with logistic regression
#' @description Internal helper for mlCalleR(). Makes predictions with a
#'     logistic regression model.
#' @param model.obj loaded glm model.
#' @param data.features data.frame with the features.
#' @param pvalue logical, return probabilities?
#' @return prediction vector.
#' @author Dzianis D. Sarnatski.
#' @keywords internal
#' @noRd
.predictLogReg <- function(model.obj, data.features, pvalue) {
    pred <- predict(
        model.obj,
        newdata = data.features,
        type = "response"
    ) |> as.vector()
    if (pvalue) {
        pred
    } else {
        ifelse(pred > 0.5, 1, 0) |> as.factor()
    }
}

#' Predict with random forest
#' @description Internal helper for mlCalleR(). Makes predictions with a
#'     random forest model.
#' @param model.obj loaded randomForest model.
#' @param data.features data.frame with the features.
#' @param pvalue logical, return probabilities?
#' @return prediction vector.
#' @author Dzianis D. Sarnatski.
#' @keywords internal
#' @noRd
.predictRandForest <- function(model.obj, data.features, pvalue) {
    if (pvalue) {
        pred <- predict(model.obj, newdata = data.features, type = "prob")
        if (is.list(pred)) {
            vapply(pred, function(x) x[2], numeric(1))
        } else if (is.matrix(pred)) {
            pred[, 2]
        } else {
            as.vector(pred)
        }
    } else {
        predict(model.obj, newdata = data.features, type = "class")
    }
}

#' Predict with SVM
#' @description Internal helper for mlCalleR(). Makes predictions with an
#'     SVM model.
#' @param model.obj loaded LiblineaR model.
#' @param data.features data.frame with the features.
#' @param pvalue logical, return probabilities?
#' @return prediction vector.
#' @author Dzianis D. Sarnatski.
#' @keywords internal
#' @noRd
.predictSVM <- function(model.obj, data.features, pvalue) {
    if (pvalue) {
        pred_obj <- predict(
            model.obj,
            newx = as.matrix(data.features),
            proba = TRUE
        )
        if (is.null(pred_obj$probabilities) ||
            ncol(pred_obj$probabilities) < 2) {
            stop(
                "SVM model does not support probability output. ",
                "It must be trained with LiblineaR type 0, 6 or 7 ",
                "(logistic regression) to compute probabilities. ",
                "Use pvalue = FALSE for class labels."
            )
        }
        pred_obj$probabilities[, "1"]
    } else {
        predict(
            model.obj,
            newx = as.matrix(data.features),
            proba = FALSE
        )$predictions
    }
}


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
    convertCallsToVcf(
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
#' \code{callSNVs()} is not that probability. \code{callSNVs()} writes
#' \code{-10 * log10(p)} for its p-value tests when \code{outputVCF} is set.
#'
#' @param calls A site table from \code{callSNVs()} or \code{asSiteTable()}.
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
#' convertCallsToVcf(asSiteTable(calls), "example", vcfDir = tempdir())
#' @export
convertCallsToVcf <- function(calls, file = NULL, vcfDir = NULL, workDir = NULL,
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
