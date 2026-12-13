<!-- README.md is generated from README.Rmd. Please edit that file -->

# huGSVspliceR

<!-- badges: start -->
[![R build status](https://github.com/TalvinStrannik/huGSVspliceR/actions/workflows/check-bioc.yml/badge.svg)](https://github.com/TalvinStrannik/huGSVspliceR/actions/workflows/check-bioc.yml)
[![GitHub issues](https://img.shields.io/github/issues/TalvinStrannik/huGSVspliceR)](https://github.com/TalvinStrannik/huGSVspliceR/issues)
[![GitHub pulls](https://img.shields.io/github/issues-pr/TalvinStrannik/huGSVspliceR)](https://github.com/TalvinStrannik/huGSVspliceR/pulls)
<!-- badges: end -->

`huGSVspliceR` calls single-nucleotide variants from A, C, G and T base
counts and reports how those variants change annotated splice sites.
The default caller is an entropy test. A classifier saved by
[SNPSimulatoR](https://github.com/TalvinStrannik/SNPSimulatoR) can be
loaded and used for calling. MaxEntScan scores are computed by
`VarCon`.

Read trimming, alignment, GATK preprocessing and the wider annotation
helpers are in
[huGSVcalleR](https://github.com/TalvinStrannik/huGSVcalleR).

## Installation instructions

Get the latest stable `R` release from [CRAN](http://cran.r-project.org/).
The package is on [GitHub](https://github.com/TalvinStrannik/huGSVspliceR)
while it is prepared for Bioconductor. Install it with:

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("TalvinStrannik/huGSVspliceR")
```

## Example

This example calls entropy p-values on the bundled count table. The
package vignette is the user's manual.

``` r
library("huGSVspliceR")
sites <- makeSiteTable(system.file(
    "extdata", "na12878_chr22.csv", package = "huGSVspliceR"
))
called <- callSnvs(sites, criteria = "entropy", adjust = "BH")
head(SummarizedExperiment::rowData(called))
```

## Citation

Below is the citation output from using `citation("huGSVspliceR")` in R. Please
run this yourself to check for any updates on how to cite __huGSVspliceR__.

``` r
print(citation("huGSVspliceR"), bibtex = TRUE)
```

Please note that `huGSVspliceR` was only made possible thanks to many other R and bioinformatics software authors, which are cited either in the vignettes and/or the paper(s) describing this package.

## Code of Conduct

Please note that the huGSVspliceR project is released with a [Contributor Code of Conduct](http://bioconductor.org/about/code-of-conduct/). By contributing to this project, you agree to abide by its terms.
