read_vcf_body <- function(path) {
    lines <- readLines(path)
    lines <- lines[!startsWith(lines, "#")]
    read.delim(
        text = paste(lines, collapse = "\n"),
        header = FALSE,
        sep = "\t",
        col.names = c(
            "CHROM", "POS", "ID", "REF", "ALT",
            "QUAL", "FILTER", "INFO"
        )
    )
}

run_table_caller <- function(criteria, output, model = "rpart",
    probability = FALSE) {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    td <- tempfile(paste0("call-", criteria, "-"))
    dir.create(td)
    ex_before <- list.files(system.file(
        "extdata",
        package = "huGSVspliceR"
    ))
    sites <- callSnvs(
        sites = makeSiteTable(fr),
        criteria = criteria,
        model = model,
        probability = probability,
        vcfDir = NULL,
        outputVCF = output,
        workDir = td
    )
    expect_s4_class(sites, "RangedSummarizedExperiment")
    score <- if (criteria == "ml") "ML_Prediction" else criteria
    expect_true(score %in% colnames(SummarizedExperiment::rowData(sites)))
    ex_after <- list.files(system.file(
        "extdata",
        package = "huGSVspliceR"
    ))
    expect_identical(ex_after, ex_before)
    td
}

test_that("callSNVs fisher records the three pileup sites", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    td <- run_table_caller("fisher", "sites")
    body <- read_vcf_body(file.path(td, "sites.fisher.vcf"))
    expect_equal(body$CHROM, rep("chr1", 3))
    expect_equal(body$POS, c(100, 200, 300))
    expect_equal(body$REF, c("A", "C", "G"))
    expect_equal(body$ALT, c("G", "G", "T"))
    expect_true(all(is.finite(body$QUAL)))
    expect_true(all(body$QUAL >= 0))
    strongest <- body$QUAL[body$POS == 200]
    expect_true(strongest >= max(body$QUAL[body$POS != 200]))
})

test_that("callSNVs binomial QUAL is a positive Phred score", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    td <- run_table_caller("binomial", "sites")
    body <- read_vcf_body(file.path(td, "sites.binomial.vcf"))
    expect_equal(nrow(body), 3)
    expect_true(all(is.finite(body$QUAL)))
    expect_true(all(body$QUAL > 0))
})

test_that("callSNVs counting stores the reference-read ratio", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    td <- run_table_caller("counting", "sites")
    body <- read_vcf_body(file.path(td, "sites.counting.vcf"))
    row <- body[body$POS == 100, ]
    expect_equal(row$REF, "A")
    expect_equal(row$QUAL, 0.8)
})

test_that("callSNVs entropy and poisson write one row per pileup site", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    for (criteria in c("entropy", "poisson")) {
        td <- run_table_caller(criteria, "sites")
        body <- read_vcf_body(file.path(td, paste0("sites.", criteria, ".vcf")))
        expect_equal(body$POS, c(100, 200, 300))
        expect_true(all(body$QUAL >= 0))
    }
})

test_that("callSNVs rpart writes probabilities between 0 and 1", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    skip_if_not_installed("rpart")
    td <- run_table_caller("ml", "sites", probability = TRUE)
    body <- read_vcf_body(file.path(td, "sites.ML_Prediction.vcf"))
    expect_true(nrow(body) > 0)
    expect_true(all(body$QUAL >= 0 & body$QUAL <= 1))
})

test_that("callSNVs stops without sites for table-based criteria", {
    expect_error(
        callSnvs(criteria = "fisher", outputVCF = "x"),
        "sites is required"
    )
})

test_that("callSnvs rejects the removed GATK criterion", {
    expect_error(
        callSnvs(
            sites = data.frame(
                position = "chr1:1", reference = "A",
                A = 1L, C = 0L, G = 0L, T = 0L
            ),
            criteria = "gatk"
        ),
        "should be one of"
    )
})

test_that("callSnvs accepts a count file and a data.frame", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    from_file <- callSnvs(sites = fr, criteria = "counting", adjust = "none")
    from_frame <- callSnvs(
        sites = data.frame(
            position = "chr1:1",
            reference = "A",
            A = 8L, C = 1L, G = 0L, T = 0L
        ),
        criteria = "counting",
        adjust = "none"
    )
    expect_s4_class(from_file, "RangedSummarizedExperiment")
    expect_s4_class(from_frame, "RangedSummarizedExperiment")
})

test_that("callSNVs stops on invalid criteria", {
    expect_error(
        callSnvs(sites = "x.csv", criteria = "unknown", outputVCF = "x"),
        "'arg' should be one of"
    )
})

test_that("callSNVs keeps p-values on the site table and writes Phred QUAL", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    td <- tempfile("call-se-")
    dir.create(td)
    scored <- callSnvs(
        sites = makeSiteTable(fr),
        criteria = "fisher",
        outputVCF = "sites",
        workDir = td
    )
    expect_s4_class(scored, "RangedSummarizedExperiment")
    p <- SummarizedExperiment::rowData(scored)$fisher
    expect_true(all(p > 0 & p <= 1))
    body <- read_vcf_body(file.path(td, "sites.fisher.vcf"))
    qual <- -10 * log10(p)
    qual[is.infinite(qual)] <- 1000
    expect_equal(body$QUAL, round(qual, 4))
    expect_equal(body$POS, c(100, 200, 300))
})
