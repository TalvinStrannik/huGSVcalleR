

#' Extract of splice site sequences from a reference genome
#' @description Extraction of splice site sequences from the reference
#'     genome.
#' @param x genomic coordinates of 5' or 3' splice sites. It can be the
#'     name of object of class GRanges (as output of
#'     extractSpliceSitesFromJunctions() or extractSpliceSitesFromGtf() function) or
#'     tab-delimited TXT file with the following fields:
#'     i) seqnames - name of chromosome or scaffold with prefix "chr";
#'     ii) start   - start coordinate of splice site;
#'     iii) end    - end coordinate of splice site;
#'     iv) strand  - strand information about splice site;
#'     v-...) ...  - (optionally) any metadata.
#'     If TXT file, it should be in work directory.
#' @param genome character string giving the name of the BSgenome data
#'     package to be used for reference sequence extraction. Default
#'     value is package BSgenome.Hsapiens.UCSC.hg38.
#' @param workDir character string giving the path to and name of work
#'     directory. NULL by default that mean the current working directory.
#' @return object of class DNAStringSet containing splice site sequences.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @examples
#' if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
#'     coords <- GenomicRanges::GRanges("chr1:100000-100008:+")
#'     extractSpliceSiteSequences(x = coords)
#' }
#' @export
#' @importFrom BSgenome getSeq
#' @importFrom GenomicRanges makeGRangesFromDataFrame seqnames start
#'     end strand
#' @importFrom methods is
extractSpliceSiteSequences <- function(x,
    genome = "BSgenome.Hsapiens.UCSC.hg38",
    workDir = NULL) {
    ### Setting the working directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    ### Loading of the genomic coordinates of splice sites.
    coordsSSs <- .loadSpliceSiteCoords(x, workDir)
    genome_obj <- .resolveGenome(genome)
    seqSSs <- .sequenceFromGenome(genome_obj, coordsSSs)
    names(x = seqSSs) <- .spliceSiteSeqNames(coordsSSs)
    ### Returning the final object.
    return(seqSSs)
}

#' Load splice site coordinates
#' @description Internal helper for extractSpliceSiteSequences(). Returns a GRanges
#'     object either directly (when x is already an object) or by reading
#'     a tab-delimited TXT file.
#' @param x GRanges object or character string with the file name.
#' @param workDir character string with the working directory.
#' @return GRanges object with splice site coordinates.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @keywords internal
#' @noRd
.loadSpliceSiteCoords <- function(x, workDir) {
    if (is.object(x = x)) {
        return(x)
    }
    frt <- tools::file_ext(x = x)
    if (!frt %in% "txt") {
        stop("Invalid file format")
    }
    coordsSSs <- read.table(
        file = paste(workDir, x, sep = "/"),
        sep = "\t",
        header = TRUE,
        quote = "\"",
        as.is = TRUE
    )
    makeGRangesFromDataFrame(
        df = coordsSSs,
        keep.extra.columns = TRUE
    )
}

#' Build splice site sequence names
#' @description Internal helper for extractSpliceSiteSequences(). Builds the sequence
#'     names in the form "chr:start-end_strand".
#' @param coordsSSs GRanges object with splice site coordinates.
#' @return character vector with sequence names.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @keywords internal
#' @noRd
.spliceSiteSeqNames <- function(coordsSSs) {
    paste(
        paste(seqnames(x = coordsSSs),
            paste(start(x = coordsSSs),
                end(x = coordsSSs),
                sep = "-"
            ),
            sep = ":"
        ),
        strand(x = coordsSSs),
        sep = "_str"
    )
}

#' Extract genomic coordinates of splice sites from exon-exon junctions
#' @description Extraction of the genomic coordinates of splice sites
#'     using experimentally detected exon-exon junctions.
#' @param x character string specifying the name of the tab-delimited TXT
#'     file with experimentally detected exon-exon junctions. This file
#'     must contain the following fields:
#'     i) eej_id     - exon-exon junction ID;
#'     ii) gene_id   - gene ID;
#'     iii) seqnames - name of chromosome or scaffold with prefix "chr";
#'     iv) start     - start coordinate of exon-exon junction (genomic
#'                     position of the last nucleotide in the upstream
#'                     exon);
#'     v) end        - end coordinate of exon-exon junction (genomic
#'                     position of the first nucleotide in the downstream
#'                     exon);
#'     vi) strand    - strand information about exon-exon junction
#'                     location;
#'     vii-...) ...  - (optionally) one or more samples with summarized
#'                     raw RNA-Seq reads spanning exon-exon junction.
#' @param eejDir character string specifying the name of the directory
#'     containing the tab-delimited TXT file(-s) with experimentally
#'     detected exon-exon junctions. NULL by default that mean the
#'     current working directory.
#' @param thr an integer argument. It is a threshold for minimal coverage
#'     (sequencing depth) of exon-exon junction (in raw reads). Default
#'     value is 5 but can be specified by the user.
#' @param workDir character string specifying the path to and name of
#'     working directory. NULL by default that means the current working
#'     directory.
#' @return object of class list containing two GRanges objects with
#'     genomic coordinates of 5' and 3' splice sites.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @examples
#' ex <- system.file("extdata", package = "huGSVspliceR")
#' extractSpliceSitesFromJunctions(
#'     x = "test_eejs.txt",
#'     eejDir = NULL,
#'     thr = 5,
#'     workDir = ex
#' )
#' @export
#' @importFrom GenomicRanges makeGRangesFromDataFrame start end strand
#'     start<- end<-
#' @importFrom methods is
extractSpliceSitesFromJunctions <- function(x,
    eejDir = NULL,
    thr = 5,
    workDir = NULL) {
    ### Setting the working directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    ### Full path to the file.
    if (is.null(x = eejDir)) {
        path <- workDir
    } else {
        path <- paste(workDir, eejDir, sep = "/")
    }
    ### Retrieving and validation of the file extension.
    frt <- tools::file_ext(x = x)
    if (!frt %in% "txt") {
        stop("Invalid file format")
    }
    ### Loading of exon-exon junctions as an object of class GRanges.
    EEJs <- read.table(
        file = paste(path, x, sep = "/"),
        sep = "\t",
        header = TRUE,
        quote = "\"",
        as.is = TRUE
    )
    if (ncol(x = EEJs) > 7 & !is.null(x = thr)) {
        EEJs <- EEJs[
            rowSums(x = EEJs[, -seq_len(7)] >= thr) >= 1,
        ]
    }
    rownames(x = EEJs) <- NULL
    EEJs <- makeGRangesFromDataFrame(
        df = EEJs,
        keep.extra.columns = TRUE
    )
    ### Converting of genomic coordinates of exon-exon junctions
    #   in genomic coordinates of splice sites.
    .eejToSpliceSites(EEJs)
}

#' Convert exon-exon junction coordinates to splice site coordinates
#' @description Internal helper for extractSpliceSitesFromJunctions() and
#'     extractSpliceSitesFromGtf(). Converts the genomic coordinates of
#'     exon-exon junctions into the genomic coordinates of 5' and 3'
#'     splice sites.
#' @param EEJs GRanges object with exon-exon junction coordinates.
#' @return list with fiveSSs and threeSSs GRanges objects.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @keywords internal
#' @noRd
.eejToSpliceSites <- function(EEJs) {
    fiveSSs <- EEJs
    start(x = fiveSSs[strand(x = fiveSSs) == "+", ]) <-
        start(x = fiveSSs[strand(x = fiveSSs) == "+", ]) - 2
    end(x = fiveSSs[strand(x = fiveSSs) == "+", ]) <-
        start(x = fiveSSs[strand(x = fiveSSs) == "+", ]) + 8
    start(x = fiveSSs[strand(x = fiveSSs) == "-", ]) <-
        end(x = fiveSSs[strand(x = fiveSSs) == "-", ]) - 6
    end(x = fiveSSs[strand(x = fiveSSs) == "-", ]) <-
        start(x = fiveSSs[strand(x = fiveSSs) == "-", ]) + 8
    threeSSs <- EEJs
    start(x = threeSSs[strand(x = threeSSs) == "+", ]) <-
        end(x = threeSSs[strand(x = threeSSs) == "+", ]) - 20
    end(x = threeSSs[strand(x = threeSSs) == "+", ]) <-
        start(x = threeSSs[strand(x = threeSSs) == "+", ]) + 22
    start(x = threeSSs[strand(x = threeSSs) == "-", ]) <-
        start(x = threeSSs[strand(x = threeSSs) == "-", ]) - 2
    end(x = threeSSs[strand(x = threeSSs) == "-", ]) <-
        start(x = threeSSs[strand(x = threeSSs) == "-", ]) + 22
    list(fiveSSs = fiveSSs, threeSSs = threeSSs)
}


#' Extract genomic coordinates of splice sites from annotations
#' @description Extraction of the genomic coordinates of splice sites
#'     using genomic/transcriptomic annotations.
#' @param x character string specifying the name of file with input data.
#'     Accepted formats: GFF2.5/GTF or GFF3 (the gz archive of GFF2.5/GTF
#'     or GFF3 file is also accepted). The file should include models of
#'     genes in general/generic feature format with mandatory field
#'     "transcript_id".
#' @param gtfDir character string specifying the name of the directory
#'     containing the file with input data. NULL by default that mean the
#'     current working directory.
#' @param workDir character string specifying the path to and name of
#'     working directory. NULL by default that means the current working
#'     directory.
#' @return object of class list containing two GRanges objects with
#'     genomic coordinates of 5' and 3' splice sites.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @examples
#' ex <- system.file("extdata", package = "huGSVspliceR")
#' extractSpliceSitesFromGtf(
#'     x = "test_annotation.gtf",
#'     gtfDir = NULL,
#'     workDir = ex
#' )
#' @export
#' @importFrom rtracklayer import
#' @importFrom GenomicRanges makeGRangesListFromDataFrame
#'     makeGRangesFromDataFrame
#' @importFrom GenomicRanges start end strand start<- end<-
#'     elementMetadata
#' @importFrom IRanges setdiff
#' @importFrom S4Vectors colnames
#' @importFrom methods as
extractSpliceSitesFromGtf <- function(x, gtfDir = NULL, workDir = NULL) {
    ### Setting the working directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    ### Full path to the file.
    if (is.null(x = gtfDir)) {
        path <- workDir
    } else {
        path <- paste(workDir, gtfDir, sep = "/")
    }
    ### Retrieving and validation of the file extension.
    frt <- tools::file_ext(x = x)
    if (!frt %in% c("gtf", "gff3", "gz")) {
        stop("Invalid file format")
    }
    ### Loading of exon-exon junctions as an object of class GRanges.
    EEJs <- import(con = paste(path, x, sep = "/"))
    EEJs <- .normalizeGtfExons(EEJs)
    ### Converting of genomic coordinates of exon-exon junctions
    #   in genomic coordinates of splice sites.
    SSs <- .eejToSpliceSites(EEJs)
    list(
        fiveSSs = sort(x = SSs$fiveSSs),
        threeSSs = sort(x = SSs$threeSSs)
    )
}

#' Normalize exon annotations from GTF
#' @description Internal helper for extractSpliceSitesFromGtf(). Extracts exon
#'     records from a GTF/GFF object, converts them to exon-exon junctions,
#'     and normalizes chromosome names to UCSC style.
#' @param EEJs GRanges object imported from GTF/GFF.
#' @return GRanges object with normalized exon-exon junctions.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @keywords internal
#' @noRd
.normalizeGtfExons <- function(EEJs) {
    EEJs <- EEJs[gsub(
        pattern = ".+exon",
        replacement = "exon",
        x = EEJs$type
    ) == "exon", ]
    if ("transcript_id" %in%
        colnames(x = elementMetadata(x = EEJs)) == "TRUE") {
        splitField <- "transcript_id"
    } else {
        splitField <- "Name"
    }
    EEJs <- makeGRangesListFromDataFrame(
        df = as.data.frame(x = EEJs),
        split.field = splitField,
        keep.extra.columns = FALSE
    )
    EEJs <- unlist(x = setdiff(x = range(x = EEJs), EEJs))
    start(x = EEJs) <- start(x = EEJs) - 1
    end(x = EEJs) <- end(x = EEJs) + 1
    EEJs$transcript_id <- names(x = EEJs)
    names(x = EEJs) <- NULL
    EEJs <- as.data.frame(EEJs, stringsAsFactors = FALSE)
    EEJs$seqnames <- as.character(x = EEJs$seqnames)
    if (length(x = unique(x = nchar(EEJs$seqnames) == 1)) == 2) {
        EEJs$seqnames <- paste("chr", EEJs$seqnames, sep = "")
        if ("chrMT" %in% EEJs$seqnames == "TRUE") {
            EEJs[EEJs$seqnames == "chrMT", ]$seqnames <- "chrM"
        }
        EEJs <- EEJs[
            EEJs$seqnames %in%
                c(paste("chr", c(seq_len(22), "X", "Y", "M"), sep = "")),
        ]
    } else {
        if ("chrMT" %in% EEJs$seqnames == "TRUE") {
            EEJs[EEJs$seqnames == "chrMT", ]$seqnames <- "chrM"
        }
        EEJs <- EEJs[
            EEJs$seqnames %in%
                c(paste("chr", c(seq_len(22), "X", "Y", "M"), sep = "")),
        ]
    }
    EEJs$strand <- as.character(x = EEJs$strand)
    EEJs <- EEJs[!duplicated(x = EEJs), ]
    rownames(x = EEJs) <- NULL
    makeGRangesFromDataFrame(df = EEJs, keep.extra.columns = TRUE)
}


#' Predict amino acid coding changes for single nucleotide variants
#' @description Prediction of amino acid coding changes for single
#'     nucleotide variants.
#' @param vcfDir character string giving the name (or path to and name) of
#'     directory with VCF file(-s). NULL by default, which means the
#'     current working directory will be used instead of the specified
#'     VCF directory.
#' @param vcfFile character string giving the name of input VCF file.
#' @param OrgDb character string giving the name of the OrgDb data package
#'     with genome wide annotations. Default value is package
#'     org.Hs.eg.db.
#' @param TxDb character string giving the name of the TxDb data package
#'     with transcriptome wide annotations. Default value is package
#'     TxDb.Hsapiens.UCSC.hg38.knownGene.
#' @param genome character string giving the name of the BSgenome data
#'     package to be used for reference sequence extraction. Default
#'     value is package BSgenome.Hsapiens.UCSC.hg38.
#' @param proteins character string giving the name of TXT file in
#'     tab-delimited format with protein coding annotations of Ensembl
#'     transcripts. This file must contains the following IDs: Ensembl
#'     transcript IDs, Ensembl gene IDs, Ensembl protein _IDs, PDB IDs,
#'     UniProtKB/Swiss-Prot IDs and UniProtKB/TrEMBL IDs.
#' @param workDir character string giving the path to and name of work
#'     directory. NULL by default that mean the current working directory.
#' @return object of class data frame with predicted and annotated amino
#'     acid coding changes for single nucleotide variants.
#' @author Vasily V. Grinev.
#' @examples
#' ready <- all(vapply(
#'     c(
#'         "BSgenome.Hsapiens.UCSC.hg38",
#'         "org.Hs.eg.db",
#'         "TxDb.Hsapiens.UCSC.hg38.knownGene"
#'     ),
#'     requireNamespace,
#'     logical(1),
#'     quietly = TRUE
#' ))
#' if (ready) {
#'     txdb <- getExportedValue(
#'         "TxDb.Hsapiens.UCSC.hg38.knownGene",
#'         "TxDb.Hsapiens.UCSC.hg38.knownGene"
#'     )
#'     genome <- getExportedValue(
#'         "BSgenome.Hsapiens.UCSC.hg38",
#'         "BSgenome.Hsapiens.UCSC.hg38"
#'     )
#'     cds <- GenomicFeatures::cdsBy(txdb, by = "tx")
#'     ok <- vapply(cds, function(gr) {
#'         as.character(BiocGenerics::strand(gr)[1]) == "+" &&
#'             sum(IRanges::width(gr)) >= 3
#'     }, logical(1))
#'     gr <- cds[[which(ok)[1]]]
#'     pos <- BiocGenerics::start(gr)[1]
#'     chr <- as.character(GenomicRanges::seqnames(gr)[1])
#'     ref <- as.character(BSgenome::getSeq(
#'         genome,
#'         GenomicRanges::GRanges(chr, IRanges::IRanges(pos, pos))
#'     ))
#'     alt <- paste(setdiff(c("A", "C", "G", "T"), ref), collapse = ",")
#'     workDir <- tempdir()
#'     writeLines(
#'         c(
#'             "##fileformat=VCFv4.2",
#'             sprintf("##contig=<ID=%s,length=%s>", chr, pos + 10),
#'             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
#'             paste(chr, pos, ".", ref, alt, "10", "PASS", ".", sep = "\t")
#'         ),
#'         file.path(workDir, "coding.vcf")
#'     )
#'     write.table(
#'         data.frame(
#'             transcript_id = "TX",
#'             gene_id = "GENE",
#'             protein_id = "PROT",
#'             pdb_id = NA_character_,
#'             swissprot = NA_character_,
#'             trembl = NA_character_
#'         ),
#'         file = file.path(workDir, "proteins.txt"),
#'         sep = "\t",
#'         quote = FALSE,
#'         row.names = FALSE
#'     )
#'     predictCodingChanges(
#'         vcfDir = NULL,
#'         vcfFile = "coding.vcf",
#'         proteins = "proteins.txt",
#'         workDir = workDir
#'     )
#' }
#' @export
#' @importFrom VariantAnnotation readVcf alt alt<- predictCoding
#' @importFrom SummarizedExperiment rowRanges
#' @importFrom Biostrings DNAStringSetList
#' @importFrom GenomicRanges start seqnames
#' @importFrom BiocGenerics "%in%" match
#' @importFrom AnnotationDbi mapIds
predictCodingChanges <- function(
      vcfDir = NULL,
      vcfFile,
      OrgDb = "org.Hs.eg.db",
      TxDb = "TxDb.Hsapiens.UCSC.hg38.knownGene",
      genome = "BSgenome.Hsapiens.UCSC.hg38",
      proteins,
      workDir = NULL
) {
    ### Checking of required packages.
    models <- .loadPreTrainedModels(OrgDb, TxDb, genome)
    ### Setting the working directory and VCF directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    if (is.null(x = vcfDir)) {
        vcfDir <- workDir
    } else {
        vcfDir <- paste(workDir, vcfDir, sep = "/")
    }
    ### Loading of the single nucleotide variations, filtered to canonical
    #   chromosomes and with multi-allelic ALT expanded.
    vcf <- .loadCodingVcf(vcfDir, vcfFile)
    ### Loading of the protein annotations as an object of class data frame.
    pr <- .loadProteinAnnotations(workDir, proteins)
    ### Prediction of amino acid coding changes.
    AAs <- predictCoding(
        query = vcf,
        subject = models$txDb,
        seqSource = models$genome
    )
    AAs <- AAs[AAs$CONSEQUENCE == "nonsynonymous", ]
    ### Annotation.
    .buildAaAnnotationFrame(AAs, models$txDb, models$orgDb, pr)
}

#' Load VCF for coding annotation
#' @description Internal helper for predictCodingChanges(). Reads the VCF,
#'     restricts it to canonical chromosomes, and expands multi-allelic
#'     ALT alleles into one record per allele.
#' @param vcfDir character string with the VCF directory.
#' @param vcfFile character string with the VCF file name.
#' @return CollapsedVCF object.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.loadCodingVcf <- function(vcfDir, vcfFile) {
    vcf <- readVcf(file = paste(vcfDir, vcfFile, sep = "/"))
    ALT <- as.character(x = unlist(x = rowRanges(x = vcf)$ALT))
    vcf <- vcf[
        rep(
            x = seq_along(vcf),
            times = lengths(x = rowRanges(x = vcf)$ALT)
        ),
    ]
    alt(x = vcf) <- DNAStringSetList(strsplit(x = ALT, split = ""))
    vcf
}

#' Load protein annotations
#' @description Internal helper for predictCodingChanges(). Reads the
#'     tab-delimited protein annotation table and uses its first column
#'     as row names.
#' @param workDir character string with the working directory.
#' @param proteins character string with the protein table file name.
#' @return data.frame with protein annotations.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.loadProteinAnnotations <- function(workDir, proteins) {
    pr <- read.table(
        file = paste(workDir, proteins, sep = "/"),
        sep = "\t",
        header = TRUE,
        quote = "\"",
        as.is = TRUE
    )
    rownames(x = pr) <- pr[, 1]
    pr
}

#' Load pre-trained annotation models
#' @description Internal helper for predictCodingChanges(). Checks that the
#'     required OrgDb, TxDb and BSgenome packages are installed and
#'     returns them as a list.
#' @param OrgDb character string giving the name of the OrgDb package.
#' @param TxDb character string giving the name of the TxDb package.
#' @param genome character string giving the name of the BSgenome package.
#' @return list with txDb, orgDb and genome objects.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.loadPreTrainedModels <- function(OrgDb, TxDb, genome) {
    for (pkg in c(genome, OrgDb, TxDb)) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            stop(
                "Package '", pkg, "' is required but not installed. ",
                "Install it with BiocManager::install('", pkg, "')."
            )
        }
    }
    list(
        txDb = get(x = TxDb, envir = asNamespace(TxDb)),
        orgDb = get(x = OrgDb, envir = asNamespace(OrgDb)),
        genome = get(x = genome, envir = asNamespace(genome))
    )
}

#' Build amino acid annotation data.frame
#' @description Internal helper for predictCodingChanges(). Adds gene and
#'     protein identifiers, codons, and amino acid substitutions to the
#'     predictCoding() output.
#' @param AAs data.frame from predictCoding().
#' @param txDb TxDb object with transcriptome annotations.
#' @param orgDb OrgDb object with genome-wide annotations.
#' @param pr data.frame with protein annotations.
#' @return data.frame with the final amino acid annotation.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.buildAaAnnotationFrame <- function(AAs, txDb, orgDb, pr) {
    AAs <- .addAaIdentifierColumns(AAs, txDb, orgDb)
    AAs <- .addAaCodonColumns(AAs)
    AAs <- .reorderAaColumns(AAs)
    AAs$seqnames <- as.character(x = AAs$seqnames)
    AAs$strand <- as.character(x = AAs$strand)
    idx <- AAs[, 13] %in% pr[, 1]
    AAs[idx, 17:20] <- pr[AAs[idx, 13], 3:6]
    AAs
}

#' Add identifier columns to the amino acid annotation
#' @description Internal helper for .buildAaAnnotationFrame(). Adds the
#'     SNV identifiers and the Ensembl/Entrez/HUGO gene and transcript
#'     identifiers via mapIds().
#' @param AAs data.frame from predictCoding().
#' @param txDb TxDb object with transcriptome annotations.
#' @param orgDb OrgDb object with genome-wide annotations.
#' @return data.frame with the added identifier columns.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.addAaIdentifierColumns <- function(AAs, txDb, orgDb) {
    AAs$snv_id <- names(x = AAs)
    AAs$snv_ref <- as.character(x = AAs$REF)
    AAs$snv_alt <- as.character(x = unlist(x = AAs$ALT))
    AAs$snv_qual <- AAs$QUAL
    AAs$Ensembl_gene_IDs <- mapIds(
        x = orgDb,
        keys = AAs$GENEID,
        column = "ENSEMBL",
        keytype = "ENTREZID",
        multiVals = "first"
    )
    AAs$Entrez_gene_IDs <- AAs$GENEID
    AAs$HUGO_gene_symbols <- mapIds(
        x = orgDb,
        keys = AAs$GENEID,
        column = "SYMBOL",
        keytype = "ENTREZID",
        multiVals = "first"
    )
    AAs$Ensembl_tx_names <- mapIds(
        x = txDb,
        keys = AAs$TXID,
        column = "TXNAME",
        keytype = "TXID",
        multiVals = "first"
    )
    AAs$Ensembl_tx_names <- substr(
        x = AAs$Ensembl_tx_names,
        start = 1,
        stop = 15
    )
    AAs
}

#' Add codon and amino acid columns
#' @description Internal helper for .buildAaAnnotationFrame(). Adds the
#'     SNV CDS location, reference and alternative codons, the empty
#'     protein/PDB/UniProt placeholders, and the amino acid substitutions.
#' @param AAs data.frame with the identifier columns already added.
#' @return data.frame with the added codon and amino acid columns.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.addAaCodonColumns <- function(AAs) {
    AAs$SNV_CDS_loc <- start(x = AAs$CDSLOC)
    AAs$ref_codon <- as.vector(x = as.character(x = AAs$REFCODON))
    AAs$alt_codon <- as.vector(x = as.character(x = AAs$VARCODON))
    AAs$protein_id <- ""
    AAs$pdb_id <- ""
    AAs$uniprot.swissprot_id <- ""
    AAs$uniprot.trembl_id <- ""
    AAs$SNV_prot_loc <- as.vector(x = unlist(x = AAs$PROTEINLOC))
    AAs$ref_aa <- as.vector(x = as.character(x = AAs$REFAA))
    AAs$alt_aa <- as.vector(x = as.character(x = AAs$VARAA))
    AAs
}

#' Reorder columns in the amino acid annotation
#' @description Internal helper for .buildAaAnnotationFrame(). Reorders the
#'     columns into the final layout expected by the downstream code.
#' @param AAs data.frame with all annotation columns.
#' @return data.frame with the reordered columns.
#' @author Vasily V. Grinev.
#' @keywords internal
#' @noRd
.reorderAaColumns <- function(AAs) {
    data.frame(AAs)[, c(
        seq(from = 25, to = 28),
        seq_len(5),
        seq(from = 29, to = 42)
    )]
}


#' Introduce single nucleotide variant(-s) to splice site(-s)
#' @description Introduction of single nucleotide variant(-s) into the
#'     splice site sequence(-s).
#' @param x genomic coordinates of 5' or 3' splice sites. It can be the
#'     name of object of class GRanges (as output of
#'     extractSpliceSitesFromJunctions() or extractSpliceSitesFromGtf() function) or
#'     tab-delimited TXT file with the following fields:
#'     i) seqnames - name of chromosome or scaffold with prefix "chr";
#'     ii) start   - start coordinate of splice site;
#'     iii) end    - end coordinate of splice site;
#'     iv) strand  - strand information about splice site;
#'     v-...) ...  - (optionally) any metadata.
#'     If TXT file, it should be in work directory.
#' @param vcfDir character string giving the name (or path to and name) of
#'     directory with VCF file(-s). NULL by default, which means the
#'     current working directory will be used instead of the specified
#'     VCF directory.
#' @param vcfFile character string giving the name of input VCF file.
#' @param genome character string giving the name of the BSgenome data
#'     package to be used for reference sequence extraction. Default
#'     value is package BSgenome.Hsapiens.UCSC.hg38.
#' @param workDir character string giving the path to and name of work
#'     directory. NULL by default that mean the current working directory.
#' @return object of class list containing extended data frame with
#'     splice sites and DNAStringSet with corrected splice site sequences.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @examples
#' if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
#'     genome <- getExportedValue(
#'         "BSgenome.Hsapiens.UCSC.hg38",
#'         "BSgenome.Hsapiens.UCSC.hg38"
#'     )
#'     pos <- 100000L
#'     ref <- as.character(BSgenome::getSeq(
#'         genome,
#'         GenomicRanges::GRanges("chr1", IRanges::IRanges(pos, pos))
#'     ))
#'     alt <- setdiff(c("A", "C", "G", "T"), ref)[1]
#'     workDir <- tempdir()
#'     writeLines(
#'         c(
#'             "##fileformat=VCFv4.2",
#'             "##contig=<ID=chr1,length=248956422>",
#'             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
#'             paste("chr1", pos, ".", ref, alt, "10", "PASS", ".", sep = "\t")
#'         ),
#'         file.path(workDir, "splice.vcf")
#'     )
#'     applySnvsToSpliceSites(
#'         x = GenomicRanges::GRanges(
#'             "chr1:99995-100010:+",
#'             ss_id = "ss1",
#'             gene_id = "GENE1",
#'             transcript_id = "TX1"
#'         ),
#'         vcfDir = NULL,
#'         vcfFile = "splice.vcf",
#'         workDir = workDir
#'     )
#' }
#' @export
#' @importFrom VariantAnnotation readVcf
#' @importFrom SummarizedExperiment rowRanges
#' @importFrom GenomicRanges makeGRangesFromDataFrame findOverlaps
#' @importFrom S4Vectors queryHits subjectHits
#' @importFrom GenomicRanges start end strand seqnames
#' @importFrom Biostrings DNAStringSet reverseComplement
applySnvsToSpliceSites <- function(x,
    vcfDir = NULL,
    vcfFile,
    genome = "BSgenome.Hsapiens.UCSC.hg38",
    workDir = NULL) {
    ### Setting the working directory and VCF directory.
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    if (is.null(x = vcfDir)) {
        vcfDir <- workDir
    } else {
        vcfDir <- paste(workDir, vcfDir, sep = "/")
    }
    ### Loading of the single nucleotide variations.
    vcf <- .loadSnvAltFromVcf(vcfDir, vcfFile)
    ### Loading of the genomic coordinates of splice sites.
    spl.sites <- .loadSpliceSites(x, workDir)
    ### Find overlaps between splice sites and SNVs.
    hits <- findOverlaps(
        query = spl.sites,
        subject = vcf,
        type = "any",
        ignore.strand = TRUE
    )
    if (length(x = hits) == 0) {
        warning("No matches were found between splice sites and SNVs.")
        return(invisible(NULL))
    }
    spl.sites <- spl.sites[queryHits(x = hits)]
    vcf <- vcf[subjectHits(x = hits)]
    ### Correction of the splice site sequences.
    spl.sites <- .correctSpliceSiteSequences(
        spl.sites, vcf, genome, workDir
    )
    ### Returning the final object.
    .buildIntroducedSpliceSiteResult(spl.sites)
}

#' Load splice site coordinates
#' @description Internal helper for applySnvsToSpliceSites(). Loads splice
#'     site coordinates from a GRanges object or a tab-delimited TXT file.
#' @param x GRanges object or character string with the file name.
#' @param workDir character string giving the path to working directory.
#' @return GRanges object with splice site coordinates.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @keywords internal
#' @noRd
.loadSpliceSites <- function(x, workDir) {
    if (is.object(x = x)) {
        return(x)
    }
    frt <- tools::file_ext(x = x)
    if (!frt %in% "txt") {
        stop("Invalid file format")
    }
    spl.sites <- read.table(
        file = paste(workDir, x, sep = "/"),
        sep = "\t",
        header = TRUE,
        quote = "\"",
        as.is = TRUE
    )
    makeGRangesFromDataFrame(df = spl.sites, keep.extra.columns = TRUE)
}

#' Build the result object for applySnvsToSpliceSites()
#' @description Internal helper for applySnvsToSpliceSites(). Reorders the
#'     corrected splice site annotation columns and builds the named
#'     DNAStringSet with corrected sequences.
#' @param spl.sites GRanges object with corrected splice site sequences.
#' @return list with annotation and sequences.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @keywords internal
#' @noRd
.buildIntroducedSpliceSiteResult <- function(spl.sites) {
    anno <- data.frame(spl.sites)
    anno <- anno[, c(
        seq_len(7),
        (ncol(x = anno) - 1):ncol(x = anno),
        seq(from = 8, to = ncol(x = anno) - 2)
    )]
    seqSSs <- DNAStringSet(x = anno$seq_corrected)
    names(x = seqSSs) <- paste(
        paste(seqnames(x = spl.sites),
            paste(start(x = spl.sites),
                end(x = spl.sites),
                sep = "-"
            ),
            sep = ":"
        ),
        strand(x = spl.sites),
        sep = "_str"
    )
    list(annotation = anno, sequences = seqSSs)
}

#' Load SNV ALT alleles from VCF
#' @description Internal helper for applySnvsToSpliceSites(). Loads the ALT
#'     alleles from a VCF file and expands multi-allelic records.
#' @param vcfDir character string giving the path to VCF directory.
#' @param vcfFile character string giving the name of input VCF file.
#' @return GRanges object with ALT alleles.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @keywords internal
#' @noRd
.loadSnvAltFromVcf <- function(vcfDir, vcfFile) {
    vcf <- rowRanges(x = readVcf(
        file = paste(vcfDir, vcfFile, sep = "/")
    ))[, "ALT"]
    ALT <- as.character(x = unlist(x = vcf$ALT))
    vcf <- vcf[rep(x = seq_along(vcf), times = lengths(x = vcf$ALT)), ]
    vcf$ALT <- ALT
    vcf
}

#' Correct splice site sequences
#' @description Internal helper for applySnvsToSpliceSites(). Extracts the
#'     reference splice site sequences, substitutes the ALT allele at the
#'     SNV position, and returns the corrected sequences.
#' @param spl.sites GRanges object with splice site coordinates.
#' @param vcf GRanges object with SNV ALT alleles.
#' @param genome character string giving the name of the BSgenome package.
#' @param workDir character string giving the path to working directory.
#' @return GRanges object with corrected splice site sequences.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @keywords internal
#' @noRd
.correctSpliceSiteSequences <- function(spl.sites, vcf, genome, workDir) {
    spl.sites$seq_original <- extractSpliceSiteSequences(
        x = spl.sites,
        genome = genome,
        workDir = workDir
    )
    spl.sites$seq_original <- as.character(x = spl.sites$seq_original)
    spl.sites$seq_corrected <- spl.sites$seq_original
    rev_compl <- as.character(x = strand(x = spl.sites)) == "-"
    spl.sites$seq_corrected[rev_compl] <-
        reverseComplement(
            x = DNAStringSet(x = spl.sites$seq_corrected[rev_compl])
        )
    if (length(x = spl.sites) != length(x = vcf)) {
        stop(
            "The list of splice sites to be corrected and the list ",
            "of relevant SNVs differ in length."
        )
    }
    substr(
        x = spl.sites$seq_corrected,
        start = start(x = vcf) - start(x = spl.sites) + 1,
        stop = start(x = vcf) - start(x = spl.sites) + 1
    ) <- vcf$ALT
    spl.sites$seq_corrected[rev_compl] <-
        reverseComplement(
            x = DNAStringSet(x = spl.sites$seq_corrected[rev_compl])
        )
    spl.sites
}


#' Score of splice sites
#' @description Scoring of the splice sites according to MaxEntScan
#'     models which are available at
#'     http://hollywood.mit.edu/burgelab/maxent or
#'     https://github.com/matthdsm/MaxEntScan.
#' @param x splice site sequences in FASTA format. It can be the name of
#'     object of class DNAStringSet (as output, for example, of
#'     extractSpliceSiteSequences() function) or standard FA/FASTA file.
#' @param type integer value 5 or 3 for define of donor or acceptor
#'     splice sites, respectively.
#' @param workDir character string giving the path to and name of work
#'     directory. NULL by default that mean the current working directory.
#' @return object of class data frame containing three fields: IDs of
#'     splice sites, splice site sequences and MaxEntScan scores.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @param alt Optional alternate-allele sequences of the same length as
#'     \code{x}. When supplied, the result also contains \code{score_alt}
#'     and \code{delta}
#' @examples
#' if (requireNamespace("VarCon", quietly = TRUE)) {
#'     donor <- Biostrings::DNAStringSet(c(donor = "CAGGTAAGT"))
#'     scoreSpliceSites(x = donor, type = 5)
#' }
#' @export
#' @importFrom Biostrings readDNAStringSet width uniqueLetters
#' @importFrom methods is
scoreSpliceSites <- function(x, type, alt = NULL, workDir = NULL) {
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    seqSSs <- .loadSpliceSiteSequences(x, workDir)
    .validateSpliceSiteSequences(seqSSs, type)
    scores <- .maxEntScan(seqSSs, type)
    table <- .assembleScoreTable(seqSSs, scores)
    if (is.null(alt)) {
        return(table)
    }
    altSeq <- .loadSpliceSiteSequences(alt, workDir)
    .validateSpliceSiteSequences(altSeq, type)
    if (length(altSeq) != length(seqSSs)) {
        stop("alt must contain one sequence for every reference sequence")
    }
    table$score_alt <- .maxEntScan(altSeq, type)
    table$delta <- table$score_alt - table$max.ent_score
    table
}

#' Load splice site sequences
#' @description Internal helper for scoreSpliceSites(). Loads splice site
#'     sequences from a DNAStringSet object or a FASTA file.
#' @param x DNAStringSet object or character string with the file name.
#' @param workDir character string with the working directory.
#' @return DNAStringSet object with splice site sequences.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @keywords internal
#' @noRd
.loadSpliceSiteSequences <- function(x, workDir) {
    if (is.object(x = x)) {
        return(x)
    }
    frt <- tools::file_ext(x = x)
    if (!frt %in% c("fa", "fasta")) {
        stop("Invalid file format")
    }
    readDNAStringSet(
        filepath = paste(workDir, x, sep = "/"),
        format = frt
    )
}

#' Validate splice site sequences
#' @description Internal helper for scoreSpliceSites(). Checks the splice site type
#'     and the length and content of the input sequences.
#' @param seqSSs DNAStringSet object with splice site sequences.
#' @param type integer value 5 or 3.
#' @return invisible(NULL). Stops on error.
#' @author Vasily V. Grinev, Nadzeya A. Boyeva.
#' @keywords internal
#' @noRd
.validateSpliceSiteSequences <- function(seqSSs, type) {
    if (!type %in% c(3, 5)) {
        stop(
            "Invalid type of splice sites. ",
            "The entered type of splice sites must be numeric value 3 ",
            "or 5."
        )
    }
    if (((type == 3) & (unique(x = width(x = seqSSs))) != 23)) {
        stop(
            "Incorrect length of splice sites. ",
            "Acceptor splice site sequences must be 23 in length."
        )
    }
    if (((type == 5) & (unique(x = width(x = seqSSs))) != 9)) {
        stop(
            "Incorrect length of splice sites. ",
            "Donor splice site sequences must be 9 in length."
        )
    }
    if (!all(uniqueLetters(x = seqSSs) %in%
        c("a", "c", "g", "t", "G", "C", "T", "A"))) {
        hasN <- grepl("[^acgtACGT]", as.character(seqSSs))
        if (any(hasN)) {
          stop(
            "Sequences contain invalid characters (N or other): ",
            paste(names(seqSSs)[hasN], collapse = ", "),
            ". Remove these sequences before scoring."
          )
        }
    }
    invisible(NULL)
}

#' Resolve a genome argument to an object getSeq can read
#'
#' @param genome A BSgenome, a DNAStringSet, or a BSgenome package name
#' @return The genome object
#' @keywords internal
#' @noRd
.resolveGenome <- function(genome) {
    if (is.character(genome) && length(genome) == 1L) {
        if (!requireNamespace(genome, quietly = TRUE)) {
            stop(
                "Package ", genome, " is not installed. ",
                "Install it with BiocManager::install('", genome, "')"
            )
        }
        genome <- get(genome, envir = asNamespace(genome))
    }
    if (!is(genome, "BSgenome") && !is(genome, "DNAStringSet")) {
        stop("genome must be a BSgenome, a DNAStringSet, or a BSgenome package name")
    }
    genome
}

#' Read splice-site sequences from a genome object
#'
#' @param genome A BSgenome or DNAStringSet
#' @param coords GRanges of the sites
#' @return A DNAStringSet
#' @keywords internal
#' @noRd
.sequenceFromGenome <- function(genome, coords) {
    if (is(genome, "DNAStringSet")) {
        chrom <- as.character(seqnames(coords))
        missing <- setdiff(unique(chrom), names(genome))
        if (length(missing) > 0L) {
            stop(
                "Genome has no sequence for: ",
                paste(missing, collapse = ", ")
            )
        }
        seqs <- as.character(genome[chrom])
        out <- substring(seqs, start(coords), end(coords))
        neg <- as.character(strand(coords)) == "-"
        if (any(neg)) {
            out[neg] <- as.character(reverseComplement(DNAStringSet(out[neg])))
        }
        out <- DNAStringSet(out)
    } else {
        out <- getSeq(genome, coords)
    }
    names(out) <- .spliceSiteSeqNames(coords)
    out
}

#' MaxEntScan scores from VarCon
#'
#' @param seqSSs DNAStringSet of donor or acceptor sequences
#' @param type 5 or 3
#' @return A numeric vector
#' @keywords internal
#' @noRd
.maxEntScan <- function(seqSSs, type) {
    if (!requireNamespace("VarCon", quietly = TRUE)) {
        stop(
            "Package VarCon is required for scoreSpliceSites. ",
            "Install it with BiocManager::install('VarCon')"
        )
    }
    as.numeric(VarCon::calculateMaxEntScanScore(as.character(seqSSs), type))
}

#' Assemble the MaxEntScan score table
#'
#' @param seqSSs DNAStringSet of sequences
#' @param scores Numeric scores
#' @return A data.frame with ss_id, ss_seq and max.ent_score
#' @keywords internal
#' @noRd
.assembleScoreTable <- function(seqSSs, scores) {
    scores <- cbind(
        names(seqSSs),
        as.vector(as.character(seqSSs)),
        scores
    )
    colnames(scores) <- c("ss_id", "ss_seq", "max.ent_score")
    scores <- data.frame(scores, stringsAsFactors = FALSE)
    scores[, 3] <- as.numeric(scores[, 3])
    scores[!duplicated(scores), ]
}

#' Summarise how called SNVs change splice-site strength
#'
#' Overlap called SNVs with donor and acceptor sites and report the
#' MaxEntScan score before and after the substitution.
#'
#' @details
#' \code{sites} is the list returned by \code{extractSpliceSitesFromGtf} or
#' \code{extractSpliceSitesFromJunctions}, or one \code{GRanges} of sites that
#' already have the MaxEnt width (9 for a donor, 23 for an acceptor).
#' A single \code{GRanges} is treated as a donor when every range has width
#' 9 and as an acceptor when every range has width 23.
#' \code{calls} is a \code{CollapsedVCF} or the path of a VCF file.
#' \code{genome} is a BSgenome, a DNAStringSet, or the name of a BSgenome
#' package. The human package name is only the default elsewhere.
#' The numeric score is calculated by \code{VarCon::calculateMaxEntScanScore}.
#'
#' @param calls A \code{CollapsedVCF} or a VCF path
#' @param sites Splice-site ranges, or a list with \code{fiveSSs} and
#'     \code{threeSSs}
#' @param genome A BSgenome, a DNAStringSet, or a BSgenome package name
#' @param workDir Directory used when \code{calls} or \code{sites} is a
#'     file name. \code{NULL} uses the current directory
#' @return A \code{GRanges} with \code{score_ref}, \code{score_alt} and
#'     \code{delta}. An empty range is returned when nothing overlaps
#' @examples
#' if (requireNamespace("VarCon", quietly = TRUE)) {
#'     genome <- Biostrings::DNAStringSet(c(chr1 = paste(rep("A", 30), collapse = "")))
#'     Biostrings::subseq(genome, start = 10, width = 9) <- "CAGGTAAGT"
#'     sites <- GenomicRanges::GRanges("chr1:10-18:+")
#'     vcf <- exportSnvsToVcf(makeSiteTable(data.frame(
#'         position = "chr1:12",
#'         reference = "G",
#'         A = 0L, C = 8L, G = 2L, T = 0L,
#'         entropy = 0.01,
#'         stringsAsFactors = FALSE
#'     )), score = "entropy", phred = FALSE)
#'     summarizeSnvEffects(vcf, sites, genome)
#' }
#' @export
summarizeSnvEffects <- function(calls, sites, genome,
    workDir = NULL) {
    if (is.null(workDir)) {
        workDir <- getwd()
    }
    groups <- .spliceSiteGroups(sites, workDir)
    vcfFile <- .callsToTempVcf(calls, workDir)
    pieces <- lapply(groups, function(group) {
        .effectForSites(group$sites, group$type, vcfFile$vcfFile, genome, vcfFile$workDir)
    })
    pieces <- pieces[!vapply(pieces, is.null, logical(1))]
    if (length(pieces) == 0L) {
        warning("No matches were found between splice sites and SNVs")
        return(GenomicRanges::GRanges())
    }
    unlist(GenomicRanges::GRangesList(pieces), use.names = FALSE)
}

#' Split splice sites into donor and acceptor groups
#'
#' @param sites A list or a GRanges
#' @param workDir Working directory for a file name
#' @return A list of lists with sites and type
#' @keywords internal
#' @noRd
.spliceSiteGroups <- function(sites, workDir) {
    if (is.list(sites) && !is(sites, "GRanges")) {
        groups <- list()
        if (!is.null(sites$fiveSSs)) {
            groups[[length(groups) + 1L]] <- list(sites = sites$fiveSSs, type = 5L)
        }
        if (!is.null(sites$threeSSs)) {
            groups[[length(groups) + 1L]] <- list(sites = sites$threeSSs, type = 3L)
        }
        if (length(groups) == 0L) {
            stop("sites must contain fiveSSs, threeSSs, or be a GRanges")
        }
        return(groups)
    }
    ranges <- .loadSpliceSites(sites, workDir)
    width <- unique(BiocGenerics::width(ranges))
    type <- if (identical(width, 9L)) {
        5L
    } else if (identical(width, 23L)) {
        3L
    } else {
        stop("A GRanges of splice sites must be all width 9 or all width 23")
    }
    list(list(sites = ranges, type = type))
}

#' Write a VCF object to a temporary file when needed
#'
#' @param calls A CollapsedVCF or a file path
#' @param workDir Working directory
#' @return A list with vcfFile and workDir
#' @keywords internal
#' @noRd
.callsToTempVcf <- function(calls, workDir) {
    if (is.character(calls) && length(calls) == 1L) {
        if (!file.exists(calls)) {
            stop("VCF file not found: ", calls)
        }
        return(list(
            vcfFile = basename(calls),
            workDir = dirname(normalizePath(calls, winslash = "/"))
        ))
    }
    if (!is(calls, "VCF")) {
        stop("calls must be a CollapsedVCF or a VCF path")
    }
    path <- tempfile(pattern = "huGSVspliceR_", fileext = ".vcf")
    VariantAnnotation::writeVcf(calls, path)
    path <- normalizePath(path, winslash = "/")
    list(vcfFile = basename(path), workDir = dirname(path))
}

#' Score one donor or acceptor set against a VCF file
#'
#' @param sites GRanges of splice sites
#' @param type 5 or 3
#' @param vcfFile VCF file name
#' @param genome Genome object or package name
#' @param workDir Directory containing the VCF file
#' @return A GRanges, or NULL when nothing overlaps
#' @keywords internal
#' @noRd
.effectForSites <- function(sites, type, vcfFile, genome, workDir) {
    spl.sites <- .loadSpliceSites(sites, workDir)
    vcf <- .loadSnvAltFromVcf(workDir, basename(vcfFile))
    hits <- GenomicRanges::findOverlaps(
        query = spl.sites,
        subject = vcf,
        type = "any",
        ignore.strand = TRUE
    )
    if (length(hits) == 0L) {
        return(NULL)
    }
    spl.sites <- .correctSpliceSiteSequences(
        spl.sites[S4Vectors::queryHits(hits)],
        vcf[S4Vectors::subjectHits(hits)],
        genome,
        workDir
    )
    ref <- DNAStringSet(spl.sites$seq_original)
    alt <- DNAStringSet(spl.sites$seq_corrected)
    scoreRef <- .maxEntScan(ref, type)
    scoreAlt <- .maxEntScan(alt, type)
    out <- GenomicRanges::GRanges(
        seqnames = GenomicRanges::seqnames(spl.sites),
        ranges = IRanges::IRanges(
            start = GenomicRanges::start(spl.sites),
            end = GenomicRanges::end(spl.sites)
        ),
        strand = GenomicRanges::strand(spl.sites)
    )
    S4Vectors::mcols(out) <- S4Vectors::DataFrame(
        site_type = ifelse(type == 5L, "donor", "acceptor"),
        score_ref = scoreRef,
        score_alt = scoreAlt,
        delta = scoreAlt - scoreRef
    )
    out
}
