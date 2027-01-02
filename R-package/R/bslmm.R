#' Bayesian sparse linear mixed model
#'
#' Fits BSLMM (Zhou, Carbonetto and Stephens 2013) by Markov chain Monte Carlo, as
#' `gemma -bslmm`, running several independent chains.
#'
#' Chain k uses random seed `seed + k - 1`, so chain 1 equals the command line run
#' `gemma -bslmm ... -seed <seed>` and `chains = 1` reproduces it. Results are
#' reproducible with the same seed, the same number of BLAS threads and the same BLAS
#' library on the same CPU type.
#'
#' @inheritParams gemma_lmm
#' @param y Phenotype vector (`NA` = missing; for `model = "probit"`, 0/1), or the
#'   path of a GEMMA phenotype file (see [gemma_kinship()], Details).
#' @param model `"bslmm"` (linear BSLMM, `-bslmm 1`), `"bvsr"` (Bayesian variable
#'   selection regression: BSLMM with rho fixed at 1, `-bslmm 1 -rmin 1 -rmax 1`),
#'   `"lmm"` (ridge regression / LMM fitted by the standard method, `-bslmm 2`, no
#'   MCMC) or `"probit"` (probit BSLMM for case-control data, `-bslmm 3`).
#' @param burnin,iter Burn-in and sampling iterations per chain (`-w`, `-s`).
#' @param thin Record every `thin`-th draw of the hyperparameters (`-rpace`).
#' @param chains Number of chains.
#' @param seed Random seed of chain 1; by default drawn from R's random number
#'   generator (so [set.seed()] makes the fit reproducible).
#' @param K Optional relatedness matrix (`-k`); by default GEMMA's own.
#' @param args Further GEMMA options as a character vector, e.g.
#'   `c("-smax", "100", "-hmin", "0.1")`.
#' @return An object of class `gemma_bslmm`: a list with `hyp` (a [coda::mcmc.list]
#'   of the hyperparameter draws h, pve, rho, pge, pi, n_gamma), `param` (per-SNP
#'   alpha, beta and gamma (the posterior inclusion probability), averaged over
#'   chains; beta is averaged with weights gamma), `bv` (breeding values, averaged
#'   over chains), `rhat` (Gelman-Rubin potential scale reduction factors), `chains`
#'   (per-chain results) and the inputs needed by [predict.gemma_bslmm()].
#' @examples
#' data(bxd)
#' fit <- gemma_bslmm(bxd$pheno[, 1], bxd$geno, burnin = 200, iter = 1000,
#'                    chains = 2, seed = 1)
#' summary(fit)
#' @export
gemma_bslmm <- function(y, geno, model = c("bslmm", "bvsr", "lmm", "probit"),
                        burnin = 100000, iter = 1000000, thin = 10, chains = 4,
                        seed = NULL, K = NULL, maf = 0.01, miss = 0.05, r2 = 0.9999,
                        hwe = 0, snps = NULL, threads = 1, args = character(),
                        verbose = FALSE, pheno_col = 1) {
  model <- match.arg(model)
  g <- .geno_input(geno, snps)
  py <- .pheno_arg(y, g$n, pheno_col)
  .check_count(chains, "chains", 1)
  if (model == "lmm") chains <- 1
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max - chains, 1)
  .check_count(seed, "seed", 0)
  mem <- c(g$mem, py$mem)
  base <- c(g$args, py$args)
  if (!is.null(K)) {
    mem[["mem:K"]] <- list(type = "matrix", x = .as_matrix(K, g$n, "K"))
    base <- c(base, "-k", "mem:K")
  }
  mode <- c(bslmm = "1", bvsr = "1", lmm = "2", probit = "3")[[model]]
  base <- c(base, "-bslmm", mode, if (model == "bvsr") c("-rmin", "1", "-rmax", "1"),
            "-maf", .num(maf), "-miss", .num(miss), "-r2", .num(r2), "-hwe", .num(hwe),
            "-threads", .check_count(threads, "threads", 1))
  if (model != "lmm")
    base <- c(base, "-w", .check_count(burnin, "burnin"), "-s", .check_count(iter, "iter"),
              "-rpace", .check_count(thin, "thin", 1))
  base <- c(base, as.character(args))
  runs <- lapply(seq_len(chains), function(k)
    .gemma(c(base, "-seed", format(seed + k - 1, scientific = FALSE)), mem, verbose))

  params <- lapply(runs, function(r) .snp_df(r$param))
  param <- params[[1]]
  if (chains > 1) {
    A <- sapply(params, `[[`, "alpha")
    B <- sapply(params, `[[`, "beta")
    G <- sapply(params, `[[`, "gamma")
    param$alpha <- rowMeans(A)
    param$gamma <- rowMeans(G)
    wsum <- rowSums(G)
    param$beta <- ifelse(wsum > 0, rowSums(B * G) / wsum, 0)
  }
  hyp <- NULL
  rhat <- NULL
  if (model != "lmm") {
    hyp <- coda::mcmc.list(lapply(runs, function(r)
      coda::mcmc(r$hyp, start = burnin + thin, thin = thin)))
    if (chains > 1) {
      keep <- intersect(c("h", "pve", "rho", "pge", "pi"), colnames(hyp[[1]]))
      if (model == "bvsr") keep <- setdiff(keep, c("rho", "pge"))
      rhat <- tryCatch(
        coda::gelman.diag(hyp[, keep, drop = FALSE], autoburnin = FALSE,
                          multivariate = FALSE)$psrf,
        error = function(e) NULL)
    }
  }
  bv <- if (length(runs[[1]]$bv)) rowMeans(sapply(runs, `[[`, "bv")) else NULL
  structure(list(
    model = model, hyp = hyp, param = param, bv = bv, rhat = rhat,
    pheno_mean = runs[[1]]$values$pheno_mean, seed = seed,
    summary = runs[[1]][c("values", "vecs")],
    chains = lapply(runs, function(r) list(param = .snp_df(r$param), bv = r$bv,
                                           values = r$values)),
    call = match.call(),
    data = list(y = y, pheno_col = pheno_col, geno = geno, snps = snps, maf = maf,
                miss = miss, r2 = r2, hwe = hwe, threads = threads)),
    class = "gemma_bslmm")
}

#' @export
print.gemma_bslmm <- function(x, ...) {
  cat("GEMMA", toupper(x$model), "fit:", nrow(x$param), "SNPs")
  if (!is.null(x$hyp))
    cat(",", coda::nchain(x$hyp), "chain(s) of", coda::niter(x$hyp), "recorded draws")
  cat("\n")
  if (!is.null(x$hyp)) print(summary(x)$hyper, digits = 4)
  invisible(x)
}

#' @export
summary.gemma_bslmm <- function(object, ...) {
  hyper <- NULL
  if (!is.null(object$hyp)) {
    m <- as.matrix(object$hyp)
    cols <- intersect(c("h", "pve", "rho", "pge", "pi", "n_gamma"), colnames(m))
    hyper <- t(apply(m[, cols, drop = FALSE], 2, function(v)
      c(mean = mean(v), median = stats::median(v),
        `2.5%` = unname(stats::quantile(v, 0.025)),
        `97.5%` = unname(stats::quantile(v, 0.975)))))
    if (!is.null(object$rhat)) {
      hyper <- cbind(hyper, Rhat = NA_real_)
      r <- object$rhat[, 1]
      hyper[names(r), "Rhat"] <- r
    }
  }
  top <- object$param[order(-object$param$gamma), , drop = FALSE]
  structure(list(model = object$model, hyper = hyper,
                 top = utils::head(top, 10)), class = "summary.gemma_bslmm")
}

#' @export
print.summary.gemma_bslmm <- function(x, ...) {
  cat("GEMMA", toupper(x$model), "\n")
  if (!is.null(x$hyper)) {
    cat("hyperparameters (posterior mean, median, 95% interval, R-hat):\n")
    print(x$hyper, digits = 4)
  }
  cat("SNPs with the highest posterior inclusion probability (gamma):\n")
  print(x$top, row.names = FALSE, digits = 4)
  invisible(x)
}

#' Predict phenotypes from a BSLMM fit
#'
#' Predicts phenotypes as `gemma -predict` does, from the per-SNP effects and the
#' breeding values of a [gemma_bslmm()] fit (mean of the chains).
#'
#' @param object A `gemma_bslmm` fit (model `"bslmm"`, `"bvsr"` or `"probit"`).
#' @param newgeno Genotypes of new individuals (a matrix with the same SNP columns as
#'   the genotype matrix of the fit). If `NULL`, predicts the individuals of the fit
#'   whose phenotype is `NA`.
#' @param ... Not used.
#' @return Predicted phenotypes (for `"probit"`, probabilities), one per row of
#'   `newgeno` or per individual of the fit (`NA` for individuals with a phenotype).
#' @export
predict.gemma_bslmm <- function(object, newgeno = NULL, ...) {
  if (object$model == "lmm") stop("prediction needs a BSLMM, BVSR or probit fit")
  d <- object$data
  y_file <- if (.is_path(d$y)) d$y else NULL
  y <- if (is.null(y_file)) as.numeric(d$y) else
    suppressWarnings(as.numeric(utils::read.table(y_file, na.strings = "NA",
                                                  colClasses = "character")[[d$pheno_col]]))
  geno <- d$geno
  if (!is.null(newgeno)) {
    if (!is.matrix(geno))
      stop("'newgeno' needs a fit with a genotype matrix; for files, fit with NA ",
           "phenotypes for the individuals to predict and use newgeno = NULL")
    newgeno <- as.matrix(newgeno)
    if (ncol(newgeno) != ncol(geno)) stop("'newgeno' must have the SNP columns of the fit")
    if (!is.null(colnames(geno)) && !is.null(colnames(newgeno)) &&
        !identical(colnames(geno), colnames(newgeno)))
      stop("'newgeno' must have the SNP columns of the fit, in the same order")
    geno <- rbind(geno, newgeno)
    y <- c(y, rep(NA_real_, nrow(newgeno)))
    y_file <- NULL
  }
  if (!anyNA(y)) stop("no individual to predict (no NA phenotype)")
  g <- .geno_input(geno, d$snps)
  K <- gemma_kinship(geno, "centered", maf = d$maf, miss = d$miss, snps = d$snps,
                     threads = d$threads)
  p <- object$param
  epm <- c("chr\trs\tps\tn_miss\talpha\tbeta\tgamma",
           paste(p$chr, p$rs, p$ps, p$n_miss, .num(p$alpha), .num(p$beta),
                 .num(p$gamma), sep = "\t"))
  # with the fit's phenotype file, GEMMA reads it again (which individuals to predict)
  py <- if (is.null(y_file)) .pheno_arg(y, length(y)) else .pheno_arg(y_file, NULL, d$pheno_col)
  mem <- c(g$mem, py$mem, list(
    "mem:K" = list(type = "matrix", x = K),
    "mem:epm" = list(type = "lines", x = epm),
    "mem:emu" = list(type = "lines",
                     x = paste("## estimated mean =", .num(object$pheno_mean)))))
  args <- c(g$args, py$args, "-k", "mem:K", "-epm", "mem:epm",
            "-emu", "mem:emu", "-predict", if (object$model == "probit") "2" else "1")
  if (!is.null(object$bv)) {
    bv <- object$bv
    if (length(bv) < length(y)) bv <- c(bv, rep(NA_real_, length(y) - length(bv)))
    mem[["mem:ebv"]] <- list(type = "matrix", x = matrix(bv))
    args <- c(args, "-ebv", "mem:ebv")
  }
  res <- .gemma(args, mem, FALSE)
  pred <- res$prdt
  if (!is.null(newgeno)) pred <- utils::tail(pred, nrow(newgeno))
  pred
}
