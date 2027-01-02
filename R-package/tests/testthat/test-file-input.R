# Phenotype and covariate files are read by GEMMA's own reader (as `gemma -p`/`-c`).

ext <- function(f) system.file("extdata", f, package = "gemma")

test_that("phenotype and covariate files give the command-line results", {
  d <- small_bxd()
  K <- gemma_kinship(d$all$geno, y = ext("BXD_pheno.txt"),
                     covariates = ext("BXD_covariates2.txt"))
  fit <- gemma_lmm(ext("BXD_pheno.txt"), d$geno, K = K,
                   covariates = ext("BXD_covariates2.txt"), test = "all", maf = 0.1,
                   snps = d$snps)
  ref <- read_ref("lmm4_bxd_cov_head300.assoc.txt")
  ref <- ref[ref$rs %in% fit$rs, ]
  expect_equal(fit$rs, ref$rs)
  for (col in c("beta", "se", "l_mle", "p_wald", "p_lrt", "p_score"))
    expect_golden(fit[[col]], ref[[col]], col)
  # the same analysis with R values agrees to the golden tolerance
  fit_r <- gemma_lmm(d$y, d$geno, K = K, covariates = d$covariates, test = "all",
                     maf = 0.1, snps = d$snps)
  for (col in c("beta", "se", "p_wald")) expect_golden(fit_r[[col]], fit[[col]], col)
})

test_that("pheno_col selects the column of a phenotype file", {
  d <- small_bxd()
  y <- readLines(ext("BXD_pheno.txt"))
  f2 <- tempfile(fileext = ".txt")
  writeLines(paste("1.5", y, sep = "\t"), f2)
  K <- gemma_kinship(d$all$geno)
  a <- gemma_lmm(ext("BXD_pheno.txt"), d$geno, K = K, snps = d$snps)
  b <- gemma_lmm(f2, d$geno, K = K, snps = d$snps, pheno_col = 2)
  expect_identical(as.data.frame(a), as.data.frame(b))
  expect_error(gemma_lmm(f2, d$geno, K = K, pheno_col = 0), "pheno_col")
})

test_that("missing phenotype or covariate files are R errors", {
  d <- small_bxd()
  expect_error(gemma_lmm("no_such_file.txt", d$geno), "phenotype file not found")
  expect_error(gemma_lmm(d$y, d$geno, covariates = "no_such_file.txt"),
               "covariate file not found")
})

test_that("BSLMM with a phenotype file predicts like the vector fit", {
  d <- small_bxd(400)
  y <- d$y
  obs <- which(!is.na(y))
  y[obs[1:10]] <- NA
  f <- tempfile(fileext = ".txt")
  writeLines(ifelse(is.na(y), "NA", format(y, digits = 17)), f)
  fit_f <- gemma_bslmm(f, d$geno, burnin = 100, iter = 500, chains = 1, seed = 11)
  fit_v <- gemma_bslmm(y, d$geno, burnin = 100, iter = 500, chains = 1, seed = 11)
  expect_equal(fit_f$param$gamma, fit_v$param$gamma)
  p_f <- suppressWarnings(predict(fit_f))
  p_v <- suppressWarnings(predict(fit_v))
  expect_equal(p_f, p_v, tolerance = 1e-6)
  expect_true(all(is.finite(p_f[obs[1:10]])))
})

test_that("all inputs as files (nothing passed in memory) work", {
  g <- gemma_geno(ext("BXD_geno.txt.gz"), "bimbam", anno = ext("BXD_snps.txt"))
  K_file <- gemma_kinship(g, y = ext("BXD_pheno.txt"))
  d <- small_bxd()
  K_vec <- gemma_kinship(g, y = d$y)
  expect_identical(dim(K_file), dim(K_vec))
  expect_golden(as.vector(K_file), as.vector(K_vec), "K")
  fit <- gemma_lmm(ext("BXD_pheno.txt"), g, K = K_file, test = "wald", maf = 0.1)
  expect_true(nrow(fit) > 0 && all(is.finite(fit$p_wald)))
})
