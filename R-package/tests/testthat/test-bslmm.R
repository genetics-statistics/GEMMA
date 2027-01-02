small_fit <- function(chains = 1, seed = 5, model = "bslmm", y = NULL) {
  d <- small_bxd(400)
  if (is.null(y)) y <- d$y
  gemma_bslmm(y, d$geno, model = model, burnin = 100, iter = 500, thin = 10,
              chains = chains, seed = seed)
}

test_that("BSLMM is reproducible with the same seed; chain k uses seed + k - 1", {
  a <- small_fit(1, 5)
  b <- small_fit(1, 5)
  expect_identical(a$hyp, b$hyp)
  expect_identical(a$param, b$param)
  two <- small_fit(2, 5)
  expect_identical(as.matrix(two$hyp[[1]]), as.matrix(a$hyp[[1]]))
  expect_identical(two$chains[[1]]$param, a$param)
  c6 <- small_fit(1, 6)
  expect_identical(as.matrix(two$hyp[[2]]), as.matrix(c6$hyp[[1]]))
  expect_false(identical(as.matrix(c6$hyp[[1]]), as.matrix(a$hyp[[1]])))
})

test_that("BSLMM results have the expected structure", {
  fit <- small_fit(2, 7)
  expect_s3_class(fit$hyp, "mcmc.list")
  expect_equal(coda::nchain(fit$hyp), 2)
  expect_equal(coda::niter(fit$hyp), 50)
  expect_identical(coda::varnames(fit$hyp), c("h", "pve", "rho", "pge", "pi", "n_gamma"))
  expect_true(all(fit$param$gamma >= 0 & fit$param$gamma <= 1))
  expect_false(is.null(fit$rhat))
  s <- summary(fit)
  expect_true(all(c("pve", "pge") %in% rownames(s$hyper)))
  expect_output(print(s), "hyperparameters")
  expect_length(fit$bv, 198)
})

test_that("BVSR, LMM and probit models run", {
  expect_s3_class(small_fit(1, 3, "bvsr"), "gemma_bslmm")
  lmm <- small_fit(1, 3, "lmm")
  expect_null(lmm$hyp)
  expect_true(all(is.finite(lmm$param$beta)))
  d <- small_bxd(400)
  yb <- as.numeric(d$y > stats::median(d$y, na.rm = TRUE))
  pr <- small_fit(1, 3, "probit", y = yb)
  expect_s3_class(pr$hyp, "mcmc.list")
})

test_that("prediction fills in missing phenotypes and new individuals", {
  d <- small_bxd(400)
  y <- d$y
  obs <- which(!is.na(y))
  y[obs[1:10]] <- NA
  fit <- gemma_bslmm(y, d$geno, burnin = 100, iter = 500, chains = 1, seed = 11)
  # the kinship step of predict() uses a constant dummy phenotype; its warning is dropped
  w <- character()
  p <- withCallingHandlers(predict(fit), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  })
  expect_false(any(grepl("is constant", w)))
  expect_length(p, length(y))
  expect_true(all(is.finite(p[obs[1:10]])))
  expect_true(all(is.na(p[!is.na(y)])))
  pn <- predict(fit, d$geno[obs[1:10], ])
  expect_length(pn, 10)
  expect_true(all(is.finite(pn)))
})

test_that("summary() and plot() work on a fit read back in a new R session", {
  # readRDS() in a fresh session does not load coda by itself; loading gemma must
  fit <- small_fit(2, 7)
  f <- normalizePath(tempfile(fileext = ".rds"), winslash = "/", mustWork = FALSE)
  saveRDS(fit, f)
  code <- sprintf(paste0('library(gemma); x <- readRDS("%s"); s <- summary(x); ',
                         'stopifnot(is.numeric(s$hyper), nrow(s$hyper) == 6); ',
                         'grDevices::pdf(NULL); plot(x); cat("RELOAD-OK\\n")'), f)
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                  c("--vanilla", "-e", shQuote(code)),
                                  stdout = TRUE, stderr = TRUE))
  expect_true(any(grepl("RELOAD-OK", out)), info = paste(out, collapse = "\n"))
})
