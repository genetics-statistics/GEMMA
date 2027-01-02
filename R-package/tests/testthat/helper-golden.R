# Golden-test tolerance of GEMMA (CLAUDE.md): |new - ref| <= 1e-10 + 1e-6 |ref|, or at
# most one unit in the last printed digit of the reference token; the lambda columns
# l_mle and l_remle also pass with |new - ref| <= 1e-6 (decision 15).
last_digit_unit <- function(tok) {
  m <- sub("[eE].*$", "", tok)
  e <- ifelse(grepl("[eE]", tok), as.numeric(sub("^.*[eE]", "", tok)), 0)
  d <- ifelse(grepl("\\.", m), nchar(sub("^[^.]*\\.", "", m)), 0)
  10^(e - d)
}
expect_golden <- function(new, ref_tokens, label = "") {
  ref <- suppressWarnings(as.numeric(ref_tokens))
  ok_nan <- is.na(ref) & is.na(new)
  tol <- pmax(1e-10 + 1e-6 * abs(ref), last_digit_unit(ref_tokens) * (1 + 1e-9))
  if (label %in% c("l_mle", "l_remle")) tol <- pmax(tol, 1e-6)
  ok <- ok_nan | (!is.na(ref) & !is.na(new) & abs(new - ref) <= tol)
  expect(all(ok), sprintf("%s: %d of %d values outside the golden tolerance (first: %s vs %s)",
                          label, sum(!ok), length(ok), new[!ok][1], ref_tokens[!ok][1]))
}
read_ref <- function(file) {
  read.table(test_path("fixtures", file), header = TRUE, colClasses = "character",
             sep = "\t")
}
small_bxd <- function(p = 300) {
  data(bxd, package = "gemma", envir = environment())
  list(y = bxd$pheno[, 1], geno = bxd$geno[, seq_len(p)], snps = bxd$snps[seq_len(p), ],
       covariates = bxd$covariates, all = bxd)
}
