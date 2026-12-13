test_that("spliceSitesFromGtf returns fiveSSs and threeSSs", {
    gtf <- system.file("extdata", "test_annotation.gtf", package = "snvSpliceR")
    skip_if(gtf == "", "test GTF not available")
    res <- spliceSitesFromGtf(
        x = basename(gtf),
        gtfDir = NULL,
        workDir = dirname(gtf)
    )
    expect_type(res, "list")
    expect_named(res, c("fiveSSs", "threeSSs"))
    expect_s4_class(res$fiveSSs, "GRanges")
    expect_s4_class(res$threeSSs, "GRanges")
})
