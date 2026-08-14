fMRS
================

# fMRS

<!-- badges: start -->
<!-- badges: end -->

Welcome to *fMRS*’s page!

*fMRS* implements the Functional Microbiome Risk Score (FMRS) and a
baseline Microbiome Risk Score (MRS) for microbiome-based disease
classification. FMRS combines differential abundance analysis,
functional similarity-based taxon set expansion, and community diversity
scoring to produce a robust, cross-validated risk score for case/control
classification from microbiome data.

## Installing *fMRS*

*fMRS* depends on several Bioconductor packages. Install these first:

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(c("phyloseq", "Maaslin2"))

# Optional, only required for DA.method = "ancombc" or "ALDEx2":
BiocManager::install(c("ANCOMBC", "ALDEx2"))
```

To install the development version from GitHub:

``` r
library(devtools)
install_github("chanw0/fMRS")
```

Once installed, the package can be loaded using:

``` r
library(fMRS)
```

## Getting Started

See the [Getting Started with fMRS](articles/fmrs-workflow.html)
vignette for a full walkthrough, or run:

``` r
vignette("fmrs-workflow", package = "fMRS")
```

A minimal example:

``` r
library(fMRS)
library(phyloseq)

# physeq_train, physeq_test: phyloseq objects with a group_status column
# (exactly two levels, e.g. "control"/"case") in their sample data
physeq_train <- validate_physeq(physeq_train)
physeq_test  <- validate_physeq(physeq_test)

list_similarity_matrices()

res <- run_fmrs_pipeline(
  physeq_train = physeq_train,
  physeq_test  = physeq_test,
  distance_method = "correlation",
  functional_profile = "ko"
)
head(res)
```

## Development team

### Authors/developers

*fMRS* is developed by:

- Chan Wang
- [Huilin Li](https://sites.google.com/site/huilinli09/)

### Maintainer

- Chan Wang
- [Huilin Li](https://sites.google.com/site/huilinli09/)
