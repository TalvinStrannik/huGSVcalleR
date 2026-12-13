test_that("makeSiteTable stores one assay per base", {
    sites <- makeSiteTable(data.frame(
        position = c("chr1:1", "chr1:2"),
        reference = c("A", "C"),
        A = c(8L, 1L),
        C = c(1L, 9L),
        G = c(0L, 0L),
        T = c(0L, 0L),
        stringsAsFactors = FALSE
    ))
    expect_s4_class(sites, "RangedSummarizedExperiment")
    expect_equal(
        SummarizedExperiment::assayNames(sites),
        c("A", "C", "G", "T")
    )
    expect_equal(
        as.character(SummarizedExperiment::rowData(sites)$reference),
        c("A", "C")
    )
    expect_equal(
        unname(SummarizedExperiment::assay(sites, "A")[, 1L]),
        c(8L, 1L)
    )
})

test_that("exportSnvsToVcf keeps alternative alleles and the score", {
    calls <- data.frame(
        position = c("chr2:50", "chr1:100", "chr1:200", "chr1:300"),
        reference = c("C", "A", "G", "A"),
        A = c(0L, 10L, 0L, 8L),
        C = c(10L, 0L, 0L, 2L),
        G = c(0L, 6L, 12L, 3L),
        T = c(4L, 0L, 0L, 0L),
        ML_Prediction = c(0.2, 0.9, 0.8, 0.7),
        stringsAsFactors = FALSE
    )
    dir <- tempfile("vcf")
    dir.create(dir)
    vcf <- exportSnvsToVcf(
        makeSiteTable(calls),
        file = file.path(dir, "sites.vcf")
    )
    path <- file.path(dir, "sites.vcf")
    expect_s4_class(vcf, "CollapsedVCF")
    expect_true(file.exists(path))
    expect_equal(
        as.character(GenomicRanges::seqnames(vcf)),
        c("chr1", "chr1", "chr2")
    )
    expect_equal(GenomicRanges::start(vcf), c(100L, 300L, 50L))
    expect_equal(as.character(VariantAnnotation::ref(vcf)), c("A", "A", "C"))
    expect_equal(
        unname(as.character(unlist(VariantAnnotation::alt(vcf)))),
        c("G", "C", "G", "T")
    )
    expect_equal(
        unname(VariantAnnotation::qual(vcf)),
        round(c(-10 * log10(0.1), -10 * log10(0.3), -10 * log10(0.8)), 4)
    )
    expect_equal(VariantAnnotation::info(vcf)$MMsum, c(6L, 5L, 4L))
    body <- readLines(path)
    body <- body[!startsWith(body, "#")]
    expect_equal(length(body), 3L)
    expect_match(body[[1L]], "^chr1\t100\t")
    expect_true(any(grepl("MMsum=5", body)))
    bare <- exportSnvsToVcf(makeSiteTable(calls))
    expect_s4_class(bare, "CollapsedVCF")
    copied <- exportSnvsToVcf(makeSiteTable(calls), phred = FALSE)
    expect_equal(unname(VariantAnnotation::qual(copied)), c(0.9, 0.7, 0.2))
    unlink(dir, recursive = TRUE)
})

test_that("exportSnvsToVcf can store a Phred quality", {
    calls <- data.frame(
        position = c("chr1:100", "chr1:200"),
        reference = c("A", "A"),
        A = c(10L, 10L),
        C = c(4L, 4L),
        G = 0L,
        T = 0L,
        ML_Prediction = c(0.9, 1),
        stringsAsFactors = FALSE
    )
    dir <- tempfile("phred")
    dir.create(dir)
    vcf <- exportSnvsToVcf(
        makeSiteTable(calls),
        file = file.path(dir, "phred.vcf"),
        phred = TRUE
    )
    path <- file.path(dir, "phred.vcf")
    expect_equal(unname(VariantAnnotation::qual(vcf)), c(10, 100))
    body <- readLines(path)
    body <- body[!startsWith(body, "#")]
    expect_match(body[[1L]], "\t10\t")
    expect_match(body[[2L]], "\t100\t")
    expect_error(
        exportSnvsToVcf(
            makeSiteTable(calls),
            file = file.path(tempdir(), "bad.vcf"),
            phred = "yes"
        ),
        "phred"
    )
    calls$ML_Prediction <- c(0.9, 1.2)
    expect_error(
        exportSnvsToVcf(
            makeSiteTable(calls),
            file = file.path(tempdir(), "bad.vcf"),
            phred = TRUE
        ),
        "between 0 and 1"
    )
    unlink(path)
})

test_that("class labels are not converted as if they were probabilities", {
    calls <- data.frame(
        position = c("chr1:100", "chr1:200"),
        reference = c("A", "A"),
        A = c(10L, 10L),
        C = c(4L, 4L),
        G = 0L,
        T = 0L,
        ML_Prediction = c(1L, 0L),
        ML_Probability = c(0.9, 0.2),
        stringsAsFactors = FALSE
    )
    vcf <- exportSnvsToVcf(makeSiteTable(calls))
    expect_equal(
        unname(VariantAnnotation::qual(vcf)),
        round(c(-10 * log10(0.1), -10 * log10(0.8)), 4)
    )
    labels <- exportSnvsToVcf(makeSiteTable(calls), phred = FALSE)
    expect_equal(unname(VariantAnnotation::qual(labels)), c(1, 0))
    calls$ML_Probability <- NULL
    from_label <- exportSnvsToVcf(makeSiteTable(calls))
    expect_equal(unname(VariantAnnotation::qual(from_label)), c(100, 0))
})
