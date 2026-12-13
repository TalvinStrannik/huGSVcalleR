#' @title Rebuild the package example from the public NA12878 BAM
#' @description Download the public 10x Genomics NA12878 phased BAM and
#'   chromosome 22 of hg19 with BiocFileCache, then write the small BAM,
#'   reference window and site table shipped in inst/extdata. Pass a local
#'   BAM path to reuse a copy that is already on disk.
#'
#' Run from the package root:
#'   Rscript inst/scripts/prepare-package-data.R
#'   Rscript inst/scripts/prepare-package-data.R D:/path/to/NA12878_phased_possorted_bam.bam
#'
#' The cache is HUGSVSPLICE_CACHE, or huGSVspliceR-cache in the working directory
#' A local BAM uses huGSVspliceR-cache next to that file when HUGSVSPLICE_CACHE
#' is unset
#'
#' The BAM is the 10x Genomics NA12878 phased alignment on GRCh37:
#' https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/10XGenomics/NA12878_phased_possorted_bam.bam
#'
#' The window is chr22:17038600-17039150. Heterozygous sites there have
#' about half the reads, so the example is not a single noisy position

bamUrl <- paste0(
    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/",
    "data/NA12878/10XGenomics/NA12878_phased_possorted_bam.bam"
)
baiUrl <- paste0(bamUrl, ".bai")
fastaUrl <- paste0(
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/",
    "chromosomes/chr22.fa.gz"
)

windowStart <- 17038600L
windowEnd <- 17039150L
baseq <- 20L
mapq <- 20L

cached_file <- function(bfc, url) {
    path <- BiocFileCache::bfcrpath(bfc, url)
    message("Cached ", url)
    path
}

place_beside <- function(source, dest) {
    if (file.exists(dest)) {
        return(invisible(dest))
    }
    linked <- suppressWarnings(file.link(source, dest))
    if (!isTRUE(linked)) {
        linked <- suppressWarnings(file.symlink(source, dest))
    }
    if (!isTRUE(linked) || !file.exists(dest)) {
        copied <- file.copy(source, dest)
        if (!isTRUE(copied)) {
            stop("Could not place ", dest)
        }
    }
    invisible(dest)
}

if (requireNamespace("pkgload", quietly = TRUE) &&
    file.exists("DESCRIPTION")) {
    pkgload::load_all(".", quiet = TRUE)
} else {
    library(huGSVspliceR)
}

args <- commandArgs(trailingOnly = TRUE)
localBam <- if (length(args) >= 1L && nzchar(args[[1L]])) args[[1L]] else ""
cache <- Sys.getenv("HUGSVSPLICE_CACHE", unset = "")
if (nzchar(localBam)) {
    bam <- normalizePath(localBam, winslash = "/", mustWork = TRUE)
    if (!file.exists(paste0(bam, ".bai"))) {
        stop("The BAM index is not beside the BAM: ", paste0(bam, ".bai"))
    }
    message("Using a local copy of ", bamUrl)
    if (!nzchar(cache)) {
        cache <- file.path(dirname(bam), "huGSVspliceR-cache")
    }
} else if (!nzchar(cache)) {
    cache <- "huGSVspliceR-cache"
}
bfc <- BiocFileCache::BiocFileCache(cache, ask = FALSE)
if (!nzchar(localBam)) {
    bam <- cached_file(bfc, bamUrl)
    place_beside(cached_file(bfc, baiUrl), paste0(bam, ".bai"))
}
fastaPath <- cached_file(bfc, fastaUrl)
reference <- Biostrings::readDNAStringSet(fastaPath)
names(reference) <- sub(" .*", "", names(reference))
if (!"chr22" %in% names(reference)) {
    stop("The hg19 chr22 sequence was not named chr22")
}

counted <- pileupBaseCounts(
    bamFile = bam,
    gr = GenomicRanges::GRanges(
        "chr22", IRanges::IRanges(windowStart, windowEnd)
    ),
    canonicalOnly = TRUE,
    baseq = baseq,
    mapq = mapq,
    coverage = 10,
    genome = reference,
    threads = 1L
)
if (nrow(counted) == 0L) {
    stop("The window has no site at coverage >= 10")
}
colnames(counted) <- "NA12878"
table <- huGSVspliceR:::.tableFromSites(counted)
message(
    "chr22:", windowStart, "-", windowEnd,
    " has ", nrow(table), " sites at coverage >= 10"
)
dir.create("inst/extdata", showWarnings = FALSE)
out <- "inst/extdata/na12878_chr22.csv"
utils::write.csv(table, out, row.names = FALSE)
message("Wrote ", nrow(table), " sites to ", out)

win <- SummarizedExperiment::rowRanges(counted)
winStart <- min(GenomicRanges::start(win))
winEnd <- max(GenomicRanges::start(win))
bamOut <- "inst/extdata/na12878_chr22.bam"
Rsamtools::filterBam(
    file = bam,
    destination = bamOut,
    param = Rsamtools::ScanBamParam(
        which = GenomicRanges::GRanges(
            "chr22", IRanges::IRanges(winStart, winEnd)
        )
    )
)
Rsamtools::indexBam(bamOut)
windowSeq <- Biostrings::subseq(
    reference["chr22"],
    start = winStart,
    end = winEnd
)
names(windowSeq) <- sprintf("chr22:%s-%s", winStart, winEnd)
Biostrings::writeXStringSet(
    windowSeq,
    "inst/extdata/na12878_chr22.fa"
)
message(
    "Wrote ", bamOut, " and the reference window chr22:",
    winStart, "-", winEnd
)
