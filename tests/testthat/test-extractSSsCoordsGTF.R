test_that("extractSpliceSitesFromGtf returns fiveSSs and threeSSs", {
    gtf <- system.file("extdata", "test_annotation.gtf", package = "huGSVspliceR")
    skip_if(gtf == "", "test GTF not available")
    res <- extractSpliceSitesFromGtf(exons = gtf)
    expect_type(res, "list")
    expect_named(res, c("fiveSSs", "threeSSs"))
    expect_s4_class(res$fiveSSs, "GRanges")
    expect_s4_class(res$threeSSs, "GRanges")
})
