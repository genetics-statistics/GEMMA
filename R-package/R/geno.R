#' Genotypes in files
#'
#' Refers to genotype files that GEMMA reads directly (nothing is loaded into R), for
#' data sets too large for an R matrix. Use the result as the `geno` argument of
#' [gemma_kinship()], [gemma_lmm()] and [gemma_bslmm()].
#'
#' @param path For `"plink"` and `"pgen"`, the file prefix (`path.bed`, `.bim`,
#'   `.fam`; a trailing `.bed`/`.pgen` is removed); for `"bimbam"`, the mean genotype
#'   file (may be gzipped).
#' @param format `"plink"` (PLINK 1 binary) or `"bimbam"` (BIMBAM mean genotypes).
#'   `"pgen"` (PLINK 2) is not yet available in the R package: convert with
#'   `plink2 --pfile <prefix> --make-bed`.
#' @param anno For `"bimbam"`: optional SNP annotation file (SNP, position,
#'   chromosome), needed for `loco = TRUE` and Manhattan plots.
#' @return An object of class `gemma_geno`.
#' @examples
#' f <- system.file("extdata", "BXD_geno.txt.gz", package = "gemma")
#' g <- gemma_geno(f, "bimbam",
#'                 anno = system.file("extdata", "BXD_snps.txt", package = "gemma"))
#' g
#' @export
gemma_geno <- function(path, format = c("plink", "bimbam", "pgen"), anno = NULL) {
  format <- match.arg(format)
  if (format == "pgen")
    stop("PLINK 2 (pgen) input is not yet available in the R package; convert with ",
         "plink2 --pfile <prefix> --make-bed --out <prefix> and use format = \"plink\"")
  path <- path.expand(path)
  g <- list(format = format)
  if (format == "bimbam") {
    if (!file.exists(path)) stop("genotype file '", path, "' not found")
    if (!is.null(anno)) {
      anno <- path.expand(anno)
      if (!file.exists(anno)) stop("annotation file '", anno, "' not found")
    }
    con <- gzfile(path, "r")
    first <- readLines(con, n = 1)
    close(con)
    g$file <- normalizePath(path)
    g$anno <- if (is.null(anno)) NULL else normalizePath(anno)
    g$n <- length(strsplit(first, "[ ,\t]+")[[1]]) - 3L
  } else {
    if (!is.null(anno)) stop("'anno' applies to BIMBAM files only")
    ext <- if (format == "plink") "bed" else "pgen"
    prefix <- sub(paste0("\\.", ext, "$"), "", path)
    samples <- paste0(prefix, if (format == "plink") ".fam" else ".psam")
    if (!file.exists(paste0(prefix, ".", ext)))
      stop("genotype file '", prefix, ".", ext, "' not found")
    if (!file.exists(samples)) stop("sample file '", samples, "' not found")
    lines <- readLines(samples)
    if (format == "pgen") lines <- lines[!startsWith(lines, "#")]
    g$prefix <- normalizePath(prefix, mustWork = FALSE)
    g$n <- length(lines)
  }
  structure(g, class = "gemma_geno")
}

#' @export
print.gemma_geno <- function(x, ...) {
  cat("GEMMA genotypes (", x$format, "): ",
      if (x$format == "bimbam") x$file else x$prefix, "\n", sep = "")
  cat(x$n, "individuals\n")
  invisible(x)
}
