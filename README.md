<!-- README.md is generated from README.Rmd. Please edit that file -->

# snvSpliceR

<!-- badges: start -->
[![R build status](https://github.com/TalvinStrannik/snvSpliceR/actions/workflows/check-bioc.yml/badge.svg)](https://github.com/TalvinStrannik/snvSpliceR/actions/workflows/check-bioc.yml)
[![GitHub issues](https://img.shields.io/github/issues/TalvinStrannik/snvSpliceR)](https://github.com/TalvinStrannik/snvSpliceR/issues)
[![GitHub pulls](https://img.shields.io/github/issues-pr/TalvinStrannik/snvSpliceR)](https://github.com/TalvinStrannik/snvSpliceR/pulls)
<!-- badges: end -->

`snvSpliceR` calls single-nucleotide variants from A, C, G and T base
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
The package is on [GitHub](https://github.com/TalvinStrannik/snvSpliceR)
while it is prepared for Bioconductor. Install it with:

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("TalvinStrannik/snvSpliceR")
```

## Example

This example calls entropy p-values on the bundled count table. The
package vignette is the user's manual.

``` r
library("snvSpliceR")
sites <- asSiteTable(system.file(
    "extdata", "na12878_chr22.csv", package = "snvSpliceR"
))
called <- callSnvs(sites, criteria = "entropy", adjust = "BH")
head(SummarizedExperiment::rowData(called))
```

## Citation

Below is the citation output from using `citation("snvSpliceR")` in R. Please
run this yourself to check for any updates on how to cite __snvSpliceR__.

``` r
print(citation("snvSpliceR"), bibtex = TRUE)
```

Please note that `snvSpliceR` was only made possible thanks to many other R and bioinformatics software authors, which are cited either in the vignettes and/or the paper(s) describing this package.

## Code of Conduct

Please note that the snvSpliceR project is released with a [Contributor Code of Conduct](http://bioconductor.org/about/code-of-conduct/). By contributing to this project, you agree to abide by its terms.
