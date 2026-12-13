test_that("summarizeSnvEffects reports a negative delta for a weakened donor", {
    skip_if_not_installed("VarCon")
    genome <- Biostrings::DNAStringSet(c(
        chr1 = paste(rep("A", 30), collapse = "")
    ))
    Biostrings::subseq(genome, start = 10, width = 9) <- "CAGGTAAGT"
    vcf <- exportSnvsToVcf(makeSiteTable(data.frame(
        position = "chr1:12",
        reference = "G",
        A = 0L, C = 8L, G = 2L, T = 0L,
        entropy = 0.01,
        stringsAsFactors = FALSE
    )), score = "entropy", phred = FALSE)
    effect <- summarizeSnvEffects(
        vcf, GenomicRanges::GRanges("chr1:10-18:+"), genome
    )
    expect_equal(S4Vectors::mcols(effect)$score_ref, 10.86)
    expect_lt(S4Vectors::mcols(effect)$delta, 0)
})

test_that("scoreSpliceSites scores a canonical donor site", {
    skip_if_not_installed("VarCon")
    sites <- Biostrings::DNAStringSet(c(donor = "CAGGTAAGT"))
    scores <- scoreSpliceSites(x = sites, type = 5)
    expect_equal(scores$ss_seq, "CAGGTAAGT")
    expect_equal(scores$max.ent_score, 10.86)
})

test_that("extractSpliceSiteSequences returns the hg38 bases", {
    skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
    seqs <- extractSpliceSiteSequences(
        x = GenomicRanges::GRanges("chr1:100000-100008:+")
    )
    expect_s4_class(seqs, "DNAStringSet")
    expect_equal(unname(as.character(seqs)), "CACTAAGCA")
})

test_that("introduceSNVtoSSs substitutes the alternate base", {
    skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
    genome <- getExportedValue(
        "BSgenome.Hsapiens.UCSC.hg38",
        "BSgenome.Hsapiens.UCSC.hg38"
    )
    pos <- 100000L
    ref <- as.character(BSgenome::getSeq(
        genome,
        GenomicRanges::GRanges("chr1", IRanges::IRanges(pos, pos))
    ))
    alt <- setdiff(c("A", "C", "G", "T"), ref)[1]
    td <- tempfile("splice-")
    dir.create(td)
    writeLines(
        c(
            "##fileformat=VCFv4.2",
            "##contig=<ID=chr1,length=248956422>",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            paste("chr1", pos, ".", ref, alt, "10", "PASS", ".", sep = "\t")
        ),
        file.path(td, "splice.vcf")
    )
    res <- applySnvsToSpliceSites(
        x = GenomicRanges::GRanges(
            "chr1:99995-100010:+",
            ss_id = "ss1",
            gene_id = "GENE1",
            transcript_id = "TX1"
        ),
        vcfDir = NULL,
        vcfFile = "splice.vcf",
        workDir = td
    )
    expect_equal(substr(res$annotation$seq_original, 6, 6), ref)
    expect_equal(substr(res$annotation$seq_corrected, 6, 6), alt)
    expect_equal(
        unname(as.character(res$sequences)),
        res$annotation$seq_corrected
    )
})

test_that("predictCodingChanges stops when the OrgDb package is missing", {
    skip_if(requireNamespace("org.Hs.eg.db", quietly = TRUE))
    td <- tempfile("aa-")
    dir.create(td)
    writeLines(
        c(
            "##fileformat=VCFv4.2",
            "##contig=<ID=chr1,length=1000>",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            paste("chr1", 100, ".", "A", "G", "10", "PASS", ".", sep = "\t")
        ),
        file.path(td, "coding.vcf")
    )
    write.table(
        data.frame(
            transcript_id = "TX",
            gene_id = "GENE",
            protein_id = "PROT",
            pdb_id = NA_character_,
            swissprot = NA_character_,
            trembl = NA_character_
        ),
        file = file.path(td, "proteins.txt"),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
    expect_error(
        predictCodingChanges(
            vcfDir = NULL,
            vcfFile = "coding.vcf",
            proteins = "proteins.txt",
            workDir = td
        ),
        "org.Hs.eg.db"
    )
})
