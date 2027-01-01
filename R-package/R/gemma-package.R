#' gemma: Genome-Wide Efficient Mixed Model Association
#'
#' Runs the C++ code of the 'GEMMA' software in R: relatedness matrices
#' ([gemma_kinship()]), linear mixed model association tests ([gemma_lmm()]) and
#' Bayesian sparse linear mixed models ([gemma_bslmm()], [predict.gemma_bslmm()]).
#' Results equal those of the `gemma` command line on the same data and options.
#'
#' @references
#' Zhou X, Stephens M (2012). Genome-wide efficient mixed-model analysis for
#' association studies. Nature Genetics 44:821-824. \doi{10.1038/ng.2310}
#'
#' Zhou X, Carbonetto P, Stephens M (2013). Polygenic modeling with Bayesian sparse
#' linear mixed models. PLoS Genetics 9:e1003264. \doi{10.1371/journal.pgen.1003264}
#'
#' The CRAN package 'gemma2' (Boehm 2020) is an independent R implementation of the
#' multivariate LMM EM algorithm of GEMMA; this package instead compiles GEMMA's own
#' code.
#' @useDynLib gemma, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom coda mcmc mcmc.list
#' @keywords internal
"_PACKAGE"

# importFrom(coda): loading gemma loads coda and registers its S3 methods (as.matrix()
# of an mcmc.list), which summary() and plot() need also for fits read back with
# readRDS() in a new session.

#' GEMMA version
#'
#' @return The version of the GEMMA C++ code in the package.
#' @examples
#' gemma_version()
#' @export
gemma_version <- function() .gemma_version()

#' BXD mouse data
#'
#' The BXD recombinant inbred mouse example of GEMMA: mean genotypes of 198 strains at
#' 7320 SNPs, phenotypes, SNP annotation and covariates (GEMMA's `example/BXD_*`
#' files).
#'
#' @format A list with `geno` (198 x 7320 matrix, column names = SNP names; `NA` =
#'   missing), `pheno` (phenotype matrix; `NA` = missing), `snps` (data frame: rs, ps,
#'   chr, allele1, allele0), `covariates` (the two columns of `BXD_covariates2.txt`; no intercept
#'   column).
#' @source GEMMA, <https://github.com/genetics-statistics/GEMMA/tree/master/example>.
#' @name bxd
#' @docType data
#' @usage data(bxd)
#' @keywords datasets
NULL
