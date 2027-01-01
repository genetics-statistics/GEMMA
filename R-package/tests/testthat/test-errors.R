test_that("input errors are R errors", {
  d <- small_bxd(50)
  expect_error(gemma_lmm(d$y[-1], d$geno), "rows")
  expect_error(gemma_lmm(d$y, "geno.txt"), "numeric matrix")
  g <- d$geno
  colnames(g)[2] <- colnames(g)[1]
  expect_error(gemma_kinship(g), "unique")
})

test_that("GEMMA errors are R errors and later runs are unaffected", {
  d <- small_bxd(50)
  K <- gemma_kinship(d$geno)
  expect_error(gemma_lmm(rep(NA_real_, length(d$y)), d$geno, K = K))
  expect_error(gemma_lmm(d$y, d$geno, K = K[, -1]))
  expect_error(gemma_bslmm(d$y, d$geno, args = c("-nonsense-option")))
  f1 <- gemma_lmm(d$y, d$geno, K = K)
  f2 <- gemma_lmm(d$y, d$geno, K = K)
  expect_identical(f1, f2)
})

test_that("gemma_geno checks its files", {
  expect_error(gemma_geno(tempfile(), "bimbam"), "not found")
  expect_error(gemma_geno(tempfile(), "plink"), "not found")
  expect_error(gemma_geno(tempfile(), "pgen"), "not yet available")
})
