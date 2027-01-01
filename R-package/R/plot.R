#' Plots of association results
#'
#' Manhattan plot (-log10 p-values along the genome) or QQ plot of the p-values of a
#' [gemma_lmm()] fit, in base graphics.
#'
#' @param x A `gemma_lmm` result.
#' @param type `"manhattan"` or `"qq"`.
#' @param p Name of the p-value column; by default the first of p_wald, p_lrt,
#'   p_score.
#' @param ... Further arguments to [graphics::plot()].
#' @return `x`, invisibly.
#' @export
plot.gemma_lmm <- function(x, type = c("manhattan", "qq"), p = NULL, ...) {
  type <- match.arg(type)
  if (is.null(p)) p <- intersect(c("p_wald", "p_lrt", "p_score"), names(x))[1]
  pv <- x[[p]]
  if (is.null(pv)) stop("no p-value column '", p, "'")
  if (type == "qq") {
    o <- sort(pv[is.finite(pv) & pv > 0])
    e <- stats::ppoints(length(o))
    graphics::plot(-log10(e), -log10(o), pch = 20, xlab = "expected -log10(p)",
                   ylab = paste("observed -log10", p), ...)
    graphics::abline(0, 1, col = "grey50")
    return(invisible(x))
  }
  .manhattan(x$chr, x$ps, -log10(pv), ylab = paste("-log10", p), ...)
  invisible(x)
}

.manhattan <- function(chr, ps, v, ylab, ...) {
  chr <- as.character(chr)
  ps <- suppressWarnings(as.numeric(ps))
  if (all(is.na(ps) | ps < 0) || all(chr %in% c("-9", "NA"))) {
    graphics::plot(seq_along(v), v, pch = 20, xlab = "SNP", ylab = ylab, ...)
    return(invisible())
  }
  num <- suppressWarnings(as.numeric(chr))
  lev <- unique(chr[order(is.na(num), num, chr)])
  f <- match(chr, lev)
  pos <- numeric(length(v))
  off <- 0
  mids <- numeric(length(lev))
  for (k in seq_along(lev)) {
    i <- which(f == k)
    r <- range(ps[i], na.rm = TRUE)
    pos[i] <- off + ps[i] - r[1]
    mids[k] <- off + (r[2] - r[1]) / 2
    off <- off + (r[2] - r[1]) * 1.02 + 1
  }
  graphics::plot(pos, v, pch = 20, col = c("grey20", "grey60")[(f %% 2) + 1],
                 xaxt = "n", xlab = "chromosome", ylab = ylab, ...)
  graphics::axis(1, at = mids, labels = lev, tick = FALSE, cex.axis = 0.8)
}

#' Plots of a BSLMM fit
#'
#' Trace and density plots of the hyperparameter draws (one colour per chain), or the
#' posterior inclusion probabilities of the SNPs along the genome.
#'
#' @param x A `gemma_bslmm` fit.
#' @param type `"trace"` (hyperparameters, with [coda::traceplot()] and
#'   [coda::densplot()]) or `"pip"`.
#' @param pars Hyperparameters to show.
#' @param ... Further arguments to the plotting functions.
#' @return `x`, invisibly.
#' @export
plot.gemma_bslmm <- function(x, type = c("trace", "pip"),
                             pars = c("pve", "pge", "pi", "n_gamma"), ...) {
  type <- match.arg(type)
  if (type == "pip") {
    .manhattan(x$param$chr, x$param$ps, x$param$gamma,
               ylab = "posterior inclusion probability", ...)
    return(invisible(x))
  }
  if (is.null(x$hyp)) stop("no MCMC draws (model 'lmm')")
  pars <- intersect(pars, coda::varnames(x$hyp))
  op <- graphics::par(mfrow = c(length(pars), 2), mar = c(4, 4, 2, 1))
  on.exit(graphics::par(op))
  for (v in pars) {
    coda::traceplot(x$hyp[, v, drop = FALSE], main = v, ...)
    coda::densplot(x$hyp[, v, drop = FALSE], main = v, ...)
  }
  invisible(x)
}
