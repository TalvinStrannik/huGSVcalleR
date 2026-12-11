test_that("reportQAlResults writes two PDF files", {
    bam <- system.file("extdata", "test.bam", package = "huGSVcalleR")
    bai <- system.file("extdata", "test.bam.bai", package = "huGSVcalleR")
    skip_if(bam == "" || bai == "", "test BAM not available")
    td <- tempdir()
    file.copy(bam, file.path(td, "test.bam"), overwrite = TRUE)
    file.copy(bai, file.path(td, "test.bam.bai"), overwrite = TRUE)
    qal <- assessQAlignedReads(
        bamDir = NULL, bamFile = "test.bam",
        workDir = td
    )
    quiet <- tempfile("qal-quiet-")
    dir.create(quiet)
    report <- reportQAlResults(x = qal, output = NULL, workDir = quiet)
    expect_s3_class(report$metrics, "data.frame")
    expect_false(any(grepl("\\.pdf$", list.files(quiet))))
    reportQAlResults(x = qal, output = qal$SN, workDir = td)
    metrics <- file.path(td, paste0("Mapping quality metrics of ", qal$SN, ".pdf"))
    plots <- file.path(td, paste0("Mapping quality plots of ", qal$SN, ".pdf"))
    expect_gt(file.info(metrics)$size, 500)
    expect_gt(file.info(plots)$size, 500)
})
