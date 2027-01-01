test_that("centred relatedness matrix equals the command line (BXD, -gk 1)", {
  d <- small_bxd()
  K <- gemma_kinship(d$all$geno, y = d$y, covariates = d$covariates)
  ref <- read.table(test_path("fixtures", "kin_bxd_gk1.summary.tsv"), header = TRUE,
                    colClasses = "character", sep = "\t")
  v <- setNames(ref$value, ref$stat)
  expect_equal(dim(K), c(198L, 198L))
  expect_golden(sum(diag(K)), v[["trace"]], "trace")
  expect_golden(sqrt(sum(K^2)), v[["frobenius"]], "frobenius")
  expect_lt(abs(sum(K)), 1e-6)
  cells <- grep("^K\\[", names(v), value = TRUE)
  ij <- do.call(rbind, lapply(regmatches(cells, gregexpr("[0-9]+", cells)), as.integer))
  expect_golden(K[ij], v[cells], "K entries")
})

test_that("centred relatedness matrix is X_c X_c' / p", {
  d <- small_bxd(500)
  K <- gemma_kinship(d$geno)
  X <- scale(d$geno, center = TRUE, scale = FALSE)
  keep <- apply(d$geno, 2, function(x) { f <- mean(x) / 2; min(f, 1 - f) >= 0.01 })
  X <- X[, keep]
  expect_equal(K, tcrossprod(X) / ncol(X), tolerance = 1e-10, ignore_attr = TRUE)
  Ks <- gemma_kinship(d$geno, "standardized")
  expect_equal(Ks, t(Ks))
})

test_that("threads do not change the relatedness matrix", {
  d <- small_bxd()
  expect_identical(gemma_kinship(d$geno, threads = 1), gemma_kinship(d$geno, threads = 2))
})
