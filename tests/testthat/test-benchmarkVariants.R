test_that("benchmarkVariants returns expected metrics", {
    ref <- system.file("extdata", "test_truth.vcf", package = "huGSVspliceR")
    qry <- system.file("extdata", "test_query.vcf", package = "huGSVspliceR")
    skip_if(ref == "" || qry == "", "test VCF not available")
    td <- tempdir()
    file.copy(ref, file.path(td, "ref.vcf"), overwrite = TRUE)
    file.copy(qry, file.path(td, "query.vcf"), overwrite = TRUE)
    metrics <- benchmarkVariants(
        vcfDir = NULL,
        ref_vcf = "ref.vcf", query_vcf = "query.vcf",
        nPositions = 10,
        workDir = td
    )
    # 1 TP (chr1:100), 1 FP (chr1:300), 1 FN (chr1:200)
    expect_equal(as.integer(metrics["ALL", "TP"]), 1)
    expect_equal(as.integer(metrics["ALL", "FP"]), 1)
    expect_equal(as.integer(metrics["ALL", "FN"]), 1)
    expect_equal(as.integer(metrics["ALL", "TN"]), 7)
    expect_equal(metrics["ALL", "MCC"], 0.375)
})

test_that("benchmarkVariants writes feature table", {
    ref <- system.file("extdata", "test_truth.vcf", package = "huGSVspliceR")
    qry <- system.file("extdata", "test_query.vcf", package = "huGSVspliceR")
    skip_if(ref == "" || qry == "", "test VCF not available")
    td <- tempdir()
    file.copy(ref, file.path(td, "ref.vcf"), overwrite = TRUE)
    file.copy(qry, file.path(td, "query.vcf"), overwrite = TRUE)
    held <- benchmarkVariants(
        vcfDir = NULL,
        ref_vcf = "ref.vcf", query_vcf = "query.vcf",
        featureTable = TRUE, workDir = td
    )
    expect_s3_class(attr(held, "featureTable"), "data.frame")
    outfile <- file.path(td, "benchmark-features.csv")
    expect_false(file.exists(outfile))
    benchmarkVariants(
        vcfDir = NULL,
        ref_vcf = "ref.vcf", query_vcf = "query.vcf",
        file = outfile, workDir = td
    )
    expect_true(file.exists(outfile))
    features <- read.csv(outfile)
    expect_true(all(c("tag", "CHROM", "POS", "REF", "ALT") %in%
        colnames(features)))
    expect_equal(sort(unique(features$tag)), c("FN", "FP", "TP"))
})
