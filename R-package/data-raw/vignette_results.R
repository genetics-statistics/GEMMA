# Computes the results shown by vignettes/gemma.Rmd on GEMMA's HS mouse example
# (example/ in the GEMMA repository; not part of the package) and stores them in
# inst/extdata/vignette_hs.rds, so that the vignette builds in seconds.
#
# Run from R-package/ with the package installed, one step per process (the chains
# and the cross-validation folds are independent and can run in parallel):
#   export GEMMA_EXAMPLE_DIR=../example VIGNETTE_WORK=<scratch dir>
#   Rscript data-raw/vignette_results.R lmm
#   for k in 1 2 3 4; do Rscript data-raw/vignette_results.R chain $k & done
#   for k in 1 2 3 4 5; do Rscript data-raw/vignette_results.R cv $k & done; wait
#   Rscript data-raw/vignette_results.R combine     # writes inst/extdata/vignette_hs.rds
#
# Chain k runs gemma_bslmm(chains = 1, seed = SEED + k - 1), which is chain k of
# gemma_bslmm(chains = 4, seed = SEED); `combine` pools the chains with the same
# formulas as gemma_bslmm() and computes R-hat on all draws. The stored hyperparameter
# draws are thinned further (every STORE_THIN-th recorded draw) to keep the package
# small.
suppressMessages(library(gemma))
args <- commandArgs(trailingOnly = TRUE)
step <- args[1]
k <- if (length(args) > 1) as.integer(args[2]) else NA_integer_
ex <- Sys.getenv("GEMMA_EXAMPLE_DIR")
work <- Sys.getenv("VIGNETTE_WORK", "vignette_work")
dir.create(work, showWarnings = FALSE, recursive = TRUE)
out_rds <- Sys.getenv("VIGNETTE_RDS", "inst/extdata/vignette_hs.rds")

SEED <- 2027
BURNIN <- 100000
ITER <- 2000000
THIN <- 10
STORE_THIN <- 100
CV_BURNIN <- 20000
CV_ITER <- 200000

read_bimbam <- function(file) {
  s <- strsplit(readLines(gzfile(file)), "[ ,\t]+")
  x <- vapply(s, function(v) suppressWarnings(as.numeric(v[-(1:3)])),
              numeric(length(s[[1]]) - 3))
  colnames(x) <- vapply(s, `[`, "", 1)
  x
}
load_data <- function() {
  geno <- read_bimbam(file.path(ex, "mouse_hs1940.geno.txt.gz"))
  pheno <- as.matrix(read.table(file.path(ex, "mouse_hs1940.pheno.txt"),
                                na.strings = "NA"))
  anno <- read.table(file.path(ex, "mouse_hs1940.anno.txt"),
                     col.names = c("rs", "ps", "chr", "cM"),
                     colClasses = c(chr = "character"))
  snps <- anno[match(colnames(geno), anno$rs), c("rs", "ps", "chr")]
  list(geno = geno, y = pheno[, 1], snps = snps)
}
timed <- function(expr) {
  t <- system.time(v <- expr)[["elapsed"]]
  list(value = v, seconds = t)
}
save_step <- function(x, name) saveRDS(x, file.path(work, paste0(name, ".rds")))

if (step == "lmm") {
  d <- load_data()
  K <- timed(gemma_kinship(d$geno, "centered", y = d$y, snps = d$snps))
  fit <- timed(gemma_lmm(d$y, d$geno, K = K$value, test = "all", snps = d$snps))
  loco <- timed(gemma_lmm(d$y, d$geno, test = "all", loco = TRUE, snps = d$snps))
  nul <- attr(fit$value, "null")
  keep <- c("chr", "rs", "ps", "n_miss", "allele1", "allele0", "af", "beta", "se",
            "l_remle", "p_wald", "p_lrt", "p_score")
  lmm <- as.data.frame(fit$value)[, keep]
  # the null-model summary without the large vectors (eigenvalues etc.)
  attr(lmm, "null") <- nul[vapply(nul, function(v) length(v) <= 50, TRUE)]
  class(lmm) <- c("gemma_lmm", "data.frame")
  save_step(list(
    dims = dim(d$geno), n_obs = sum(!is.na(d$y)), y_summary = summary(d$y),
    K_dim = dim(K$value), K_diag = summary(diag(K$value)),
    lmm = lmm,
    loco_null = attr(loco$value, "loco"),
    p_loco = as.data.frame(loco$value)[, c("rs", "p_wald")],
    seconds = c(kinship = K$seconds, lmm = fit$seconds, loco = loco$seconds)), "lmm")
} else if (step == "chain") {
  d <- load_data()
  f <- timed(gemma_bslmm(d$y, d$geno, burnin = BURNIN, iter = ITER, thin = THIN,
                         chains = 1, seed = SEED + k - 1, snps = d$snps))
  f$value$data <- NULL
  save_step(f, paste0("chain", k))
} else if (step == "cv") {
  d <- load_data()
  obs <- which(!is.na(d$y))
  set.seed(1)
  folds <- sample(rep(1:5, length.out = length(obs)))
  test <- obs[folds == k]
  y_train <- d$y
  y_train[test] <- NA
  f <- timed(gemma_bslmm(y_train, d$geno, burnin = CV_BURNIN, iter = CV_ITER,
                         chains = 1, seed = 100 + k, snps = d$snps))
  p <- predict(f$value)
  save_step(list(test = test, pred = p[test], y = d$y[test], seconds = f$seconds),
            paste0("cv", k))
} else if (step == "combine") {
  r <- readRDS(file.path(work, "lmm.rds"))
  ch <- lapply(1:4, function(i) readRDS(file.path(work, paste0("chain", i, ".rds"))))
  fits <- lapply(ch, `[[`, "value")
  # pool the chains as gemma_bslmm(chains = 4) does
  params <- lapply(fits, `[[`, "param")
  param <- params[[1]]
  A <- sapply(params, `[[`, "alpha")
  B <- sapply(params, `[[`, "beta")
  G <- sapply(params, `[[`, "gamma")
  param$alpha <- rowMeans(A)
  param$gamma <- rowMeans(G)
  wsum <- rowSums(G)
  param$beta <- ifelse(wsum > 0, rowSums(B * G) / wsum, 0)
  hyp_full <- coda::mcmc.list(lapply(fits, function(f) f$hyp[[1]]))
  keep <- c("h", "pve", "rho", "pge", "pi", "n_gamma")
  rhat <- coda::gelman.diag(hyp_full[, keep], autoburnin = FALSE,
                            multivariate = FALSE)$psrf
  hyper_full <- t(apply(as.matrix(hyp_full)[, keep], 2, function(v)
    c(mean = mean(v), median = stats::median(v),
      `2.5%` = unname(stats::quantile(v, 0.025)),
      `97.5%` = unname(stats::quantile(v, 0.975)))))
  hyper_full <- cbind(hyper_full, Rhat = rhat[keep, 1])
  # stored draws: every STORE_THIN-th recorded draw
  hyp <- coda::mcmc.list(lapply(hyp_full, function(m) {
    i <- seq(1, coda::niter(m), by = STORE_THIN)
    coda::mcmc(as.matrix(m)[i, , drop = FALSE], start = stats::start(m),
               thin = coda::thin(m) * STORE_THIN)
  }))
  bs <- structure(list(
    model = "bslmm", hyp = hyp, param = param, bv = NULL, rhat = rhat,
    pheno_mean = fits[[1]]$pheno_mean, seed = SEED, summary = fits[[1]]$summary,
    chains = NULL, call = quote(gemma_bslmm(y, geno, burnin = 1e5, iter = 2e6,
                                            chains = 4, seed = 2027, snps = snps)),
    data = NULL), class = "gemma_bslmm")
  cv <- lapply(1:5, function(i) readRDS(file.path(work, paste0("cv", i, ".rds"))))
  res <- list(
    created = format(Sys.time(), "%Y-%m-%d"),
    gemma_version = gemma_version(),
    settings = list(seed = SEED, burnin = BURNIN, iter = ITER, thin = THIN,
                    store_thin = STORE_THIN, cv_burnin = CV_BURNIN, cv_iter = CV_ITER),
    data = r[c("dims", "n_obs", "y_summary", "K_dim", "K_diag")],
    lmm = r$lmm, loco_null = r$loco_null, p_loco = r$p_loco,
    bslmm = bs, bslmm_hyper = hyper_full,
    cv = data.frame(test = unlist(lapply(cv, `[[`, "test")),
                    pred = unlist(lapply(cv, `[[`, "pred")),
                    y = unlist(lapply(cv, `[[`, "y"))),
    seconds = c(r$seconds,
                bslmm_chain = vapply(ch, `[[`, 0, "seconds"),
                cv_fold = vapply(cv, `[[`, 0, "seconds")))
  saveRDS(res, out_rds, compress = "xz")
  cat("wrote", out_rds, file.size(out_rds), "bytes\n")
  print(round(hyper_full, 4))
  cat("CV r =", cor(res$cv$pred, res$cv$y), "\n")
} else {
  stop("step must be lmm, chain, cv or combine")
}
