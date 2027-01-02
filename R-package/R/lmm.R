#' Relatedness matrix
#'
#' Computes the genetic relatedness matrix as `gemma -gk 1` (centred) or `-gk 2`
#' (standardised).
#'
#' @param geno Genotypes: a numeric matrix with one row per individual and one column
#'   per SNP (mean genotypes, i.e. allele-1 dosages in \[0, 2\]; `NA` = missing;
#'   column names are the SNP names), or a [gemma_geno()] object.
#' @param type `"centered"` (`-gk 1`) or `"standardized"` (`-gk 2`).
#' @param y Optional phenotype vector, or the path of a GEMMA phenotype file (see
#'   Details): as on the command line, individuals with a missing phenotype are left
#'   out of the SNP filters. By default all individuals count.
#' @param covariates Optional covariate matrix (n x c) or the path of a GEMMA
#'   covariate file (`-c`): GEMMA adds an intercept unless a column is all ones. For
#'   the relatedness matrix, covariates only matter through the `r2` filter and their
#'   missing values.
#' @param pheno_col Column of the phenotype file to analyse (`-n`) when `y` is a
#'   file path.
#' @param maf,miss SNP filters (`-maf`, `-miss`): minor allele frequency and missing
#'   rate.
#' @param r2,hwe Further SNP filters (`-r2`: maximum r-squared with the covariates;
#'   `-hwe`: minimum Hardy-Weinberg p-value, 0 = off).
#' @param snps Optional data frame with one row per column of a genotype matrix and
#'   columns `chr`, `ps`, `allele1`, `allele0` (any of them).
#' @param threads Number of threads (`-threads`).
#' @param verbose `FALSE` (quiet; GEMMA's warnings become R warnings), `1` (warnings
#'   as they occur) or `TRUE` (everything the command line prints).
#' @details Phenotypes and covariates given as R vectors or matrices are passed to
#'   GEMMA with the values R holds (as R parsed them if they were read from text, e.g.
#'   with [utils::read.table()]; R's parser can differ from the C library's by one
#'   unit in the last bit). Given as file paths (one value per line in the order of
#'   the genotypes, `NA` = missing, as for `gemma -p`/`-c`), they are read by GEMMA's
#'   own reader, so results equal those of the command line exactly.
#' @return The n x n relatedness matrix (all individuals, in input order).
#' @examples
#' data(bxd)
#' K <- gemma_kinship(bxd$geno)
#' dim(K)
#' @export
gemma_kinship <- function(geno, type = c("centered", "standardized"), y = NULL,
                          covariates = NULL, maf = 0.01, miss = 0.05, r2 = 0.9999,
                          hwe = 0, snps = NULL, threads = 1, verbose = FALSE,
                          pheno_col = 1) {
  type <- match.arg(type)
  g <- .geno_input(geno, snps)
  # Without y, a constant phenotype only marks every individual as analysed; GEMMA's
  # warning that it is constant is then expected and dropped.
  drop <- if (is.null(y)) "is constant" else NULL
  if (is.null(y)) y <- rep(1, g$n)
  py <- .pheno_arg(y, g$n, pheno_col, single = FALSE)
  pc <- .cvt_arg(covariates, g$n)
  mem <- c(g$mem, py$mem, pc$mem)
  args <- c(g$args, py$args, pc$args)
  args <- c(args, "-gk", if (type == "centered") "1" else "2", "-maf", .num(maf),
            "-miss", .num(miss), "-r2", .num(r2), "-hwe", .num(hwe),
            "-threads", .check_count(threads, "threads", 1))
  res <- .gemma(args, mem, verbose, drop = drop)
  K <- res$matrices[[if (type == "centered") "cXX" else "sXX"]]
  if (is.matrix(geno) && !is.null(rownames(geno)))
    dimnames(K) <- list(rownames(geno), rownames(geno))
  K
}

#' Linear mixed model association tests
#'
#' Tests each SNP for association with a phenotype in a univariate linear mixed model
#' (`gemma -lmm`), with the relatedness matrix as the random-effect covariance (Zhou
#' and Stephens 2012).
#'
#' @inheritParams gemma_kinship
#' @param y Phenotype vector, one value per individual (`NA` = missing; those
#'   individuals are left out), or the path of a GEMMA phenotype file (see
#'   [gemma_kinship()], Details).
#' @param K Relatedness matrix (n x n). If `NULL`, the centred matrix is computed
#'   with [gemma_kinship()] from the SNPs that pass the filters, with the same
#'   covariates (not used with `loco = TRUE`).
#' @param test `"wald"` (`-lmm 1`), `"lrt"` (`-lmm 2`), `"score"` (`-lmm 3`) or
#'   `"all"` (`-lmm 4`).
#' @param loco Leave one chromosome out (`-loco all`): each SNP is tested with a
#'   relatedness matrix from the SNPs on the other chromosomes. Needs chromosomes
#'   (`snps$chr`, or an annotated [gemma_geno()]).
#' @return A data frame of class `gemma_lmm` with the columns of GEMMA's `.assoc.txt`
#'   (chr, rs, ps, n_miss, allele1, allele0, af, beta, se, logl_H1, l_remle, l_mle,
#'   p_wald, p_lrt, p_score, as given by `test`). Attribute `"null"`: the null model
#'   (variance components, PVE, likelihoods, covariate effects) as in the log file;
#'   with `loco = TRUE` also attribute `"loco"`, the per-chromosome null models.
#' @examples
#' data(bxd)
#' fit <- gemma_lmm(bxd$pheno[, 1], bxd$geno, snps = bxd$snps)
#' head(fit[order(fit$p_wald), ])
#' attr(fit, "null")$pve_null
#' @export
gemma_lmm <- function(y, geno, K = NULL, covariates = NULL,
                      test = c("wald", "lrt", "score", "all"), loco = FALSE,
                      maf = 0.01, miss = 0.05, r2 = 0.9999, hwe = 0, snps = NULL,
                      threads = 1, verbose = FALSE, pheno_col = 1) {
  test <- match.arg(test)
  g <- .geno_input(geno, snps)
  py <- .pheno_arg(y, g$n, pheno_col)
  pc <- .cvt_arg(covariates, g$n)
  if (!is.null(K) && loco) stop("'K' is not used with loco = TRUE")
  if (is.null(K) && !loco)
    K <- gemma_kinship(geno, "centered", y = y, covariates = covariates, maf = maf,
                       miss = miss, r2 = r2, hwe = hwe, snps = snps, threads = threads,
                       verbose = verbose, pheno_col = pheno_col)
  mem <- c(g$mem, py$mem, pc$mem)
  args <- c(g$args, py$args)
  if (!is.null(K)) {
    mem[["mem:K"]] <- list(type = "matrix", x = .as_matrix(K, g$n, "K"))
    args <- c(args, "-k", "mem:K")
  }
  args <- c(args, pc$args)
  if (loco) args <- c(args, "-loco", "all")
  lmm <- c(wald = "1", lrt = "2", score = "3", all = "4")[[test]]
  args <- c(args, "-lmm", lmm, "-maf", .num(maf), "-miss", .num(miss), "-r2", .num(r2),
            "-hwe", .num(hwe), "-threads", .check_count(threads, "threads", 1))
  res <- .gemma(args, mem, verbose)
  out <- .snp_df(res$assoc)
  attr(out, "null") <- c(res$values, res$vecs)
  if (loco && nzchar(res$loco))
    attr(out, "loco") <- utils::read.table(text = res$loco, header = TRUE,
                                           stringsAsFactors = FALSE)
  class(out) <- c("gemma_lmm", "data.frame")
  out
}

#' @export
print.gemma_lmm <- function(x, n = 6, ...) {
  nul <- attr(x, "null")
  cat("GEMMA linear mixed model:", nrow(x), "SNPs tested")
  if (!is.null(nul$ni_test)) cat(",", nul$ni_test, "individuals")
  cat("\n")
  if (!is.null(nul$pve_null))
    cat(sprintf("null model: PVE = %.4g (se %.3g), vg = %.4g, ve = %.4g\n", nul$pve_null,
                nul$pve_se_null, nul$vg_remle_null, nul$ve_remle_null))
  p <- intersect(c("p_wald", "p_lrt", "p_score"), names(x))[1]
  if (!is.na(p) && nrow(x)) {
    cat("top SNPs by", p, ":\n")
    top <- as.data.frame(x)[order(x[[p]])[seq_len(min(n, nrow(x)))], , drop = FALSE]
    print(top, row.names = FALSE)
  }
  invisible(x)
}
