bxd_lmm <- function(threads = 1, test = "all") {
  d <- small_bxd()
  K <- gemma_kinship(d$all$geno, y = d$y, covariates = d$covariates)
  gemma_lmm(d$y, d$geno, K = K, covariates = d$covariates, test = test, maf = 0.1,
            snps = d$snps, threads = threads)
}

test_that("LMM equals the command line on every column (BXD, -lmm 4 -c)", {
  fit <- bxd_lmm()
  ref <- read_ref("lmm4_bxd_cov_head300.assoc.txt")
  ref <- ref[ref$rs %in% fit$rs, ]
  expect_true(nrow(ref) > 250)
  expect_equal(fit$rs, ref$rs)
  expect_identical(names(fit), names(ref))
  for (col in c("chr", "allele1", "allele0")) expect_identical(fit[[col]], ref[[col]])
  expect_equal(fit$ps, as.numeric(ref$ps))
  expect_equal(fit$n_miss, as.numeric(ref$n_miss))
  for (col in c("af", "beta", "se", "logl_H1", "l_remle", "l_mle", "p_wald", "p_lrt",
                "p_score"))
    expect_golden(fit[[col]], ref[[col]], col)
  nul <- attr(fit, "null")
  expect_equal(nul$ni_test, 67)
  expect_equal(nul$n_cvt, 3)
})

test_that("threads 1 and 2 give identical LMM results", {
  expect_identical(bxd_lmm(1, "wald"), bxd_lmm(2, "wald"))
})

test_that("a genotype file gives the same results as a matrix", {
  d <- small_bxd()
  data(bxd, package = "gemma")
  K <- gemma_kinship(bxd$geno, y = d$y)
  g <- gemma_geno(system.file("extdata", "BXD_geno.txt.gz", package = "gemma"), "bimbam",
                  anno = system.file("extdata", "BXD_snps.txt", package = "gemma"))
  expect_equal(g$n, 198L)
  f1 <- gemma_lmm(d$y, g, K = K)
  f2 <- gemma_lmm(d$y, bxd$geno, K = K, snps = bxd$snps)
  expect_identical(as.data.frame(f1), as.data.frame(f2))
})

test_that("missing genotypes and the -miss filter work as for files", {
  d <- small_bxd(200)
  x <- d$geno
  obs <- which(!is.na(d$y))
  x[obs[1:2], 1] <- NA   # 2 of 67 analysed individuals: kept (-miss 0.05)
  x[obs[1:20], 2] <- NA  # 20 of 67: removed
  K <- gemma_kinship(d$all$geno)
  fit <- gemma_lmm(d$y, x, K = K, snps = d$snps, miss = 0.05)
  expect_false(d$snps$rs[2] %in% fit$rs)
  expect_equal(fit$n_miss[fit$rs == d$snps$rs[1]], sum(is.na(x[!is.na(d$y), 1])))
})

test_that("LOCO gives one null model per chromosome", {
  d <- small_bxd()
  data(bxd, package = "gemma")
  keep <- bxd$snps$chr %in% c("1", "2", "3")
  fit <- gemma_lmm(d$y, bxd$geno[, keep], snps = bxd$snps[keep, ], loco = TRUE)
  expect_true(all(fit$chr %in% c("1", "2", "3")))
  expect_true(all(is.finite(fit$p_wald)))
  expect_false(is.null(attr(fit, "loco")))
})
