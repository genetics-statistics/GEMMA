# Internal: translate R inputs into GEMMA command-line options and in-memory files,
# and run GEMMA in-process (src/gemma_r.cpp). Every option means exactly what it
# means on the command line; in-memory inputs pass through the same parsers and
# filters as files.

# Number of individuals and the options for a genotype input.
.geno_input <- function(geno, snps = NULL) {
  if (inherits(geno, "gemma_geno")) {
    if (!is.null(snps))
      stop("'snps' applies to genotype matrices; for files use gemma_geno(anno = )")
    args <- switch(geno$format,
      bimbam = c("-g", geno$file, if (!is.null(geno$anno)) c("-a", geno$anno)),
      plink = c("-bfile", geno$prefix),
      pgen = c("-pfile", geno$prefix))
    return(list(args = args, mem = list(), n = geno$n, rs = NULL))
  }
  if (!is.matrix(geno) || !(is.numeric(geno) || is.logical(geno)))
    stop("'geno' must be a numeric matrix (individuals x SNPs) or a gemma_geno() object")
  if (ncol(geno) == 0 || nrow(geno) == 0)
    stop("'geno' has no individuals or no SNPs")
  storage.mode(geno) <- "double"
  p <- ncol(geno)
  rs <- colnames(geno)
  if (is.null(rs)) rs <- paste0("snp", seq_len(p))
  if (anyDuplicated(rs)) stop("SNP names (colnames(geno)) must be unique")
  if (any(grepl("[[:space:],]", rs)) || any(rs == ""))
    stop("SNP names (colnames(geno)) must be non-empty and contain no spaces or commas")
  a1 <- rep("A", p)
  a0 <- rep("B", p)
  mem <- list()
  args <- c("-g", "mem:geno")
  if (!is.null(snps)) {
    snps <- as.data.frame(snps)
    if (nrow(snps) != p) stop("'snps' must have one row per column of 'geno'")
    if (!is.null(snps$allele1)) a1 <- as.character(snps$allele1)
    if (!is.null(snps$allele0)) a0 <- as.character(snps$allele0)
    if (!is.null(snps$chr) || !is.null(snps$ps)) {
      chr <- if (is.null(snps$chr)) rep("-9", p) else as.character(snps$chr)
      ps <- if (is.null(snps$ps)) rep("-9", p) else format(snps$ps, scientific = FALSE, trim = TRUE)
      mem[["mem:anno"]] <- list(type = "lines", x = paste(rs, ps, chr, sep = "\t"))
      args <- c(args, "-a", "mem:anno")
    }
  }
  mem[["mem:geno"]] <- list(type = "bimbam", x = geno, rs = rs, allele1 = a1, allele0 = a0)
  list(args = args, mem = mem, n = nrow(geno), rs = rs)
}

.as_matrix <- function(x, n, what) {
  x <- as.matrix(x)
  if (!is.numeric(x) && !is.logical(x)) stop("'", what, "' must be numeric")
  storage.mode(x) <- "double"
  if (!is.null(n) && nrow(x) != n)
    stop("'", what, "' has ", nrow(x), " rows; the genotypes have ", n, " individuals")
  x
}

# Phenotypes and covariates: an R vector/matrix goes to GEMMA in memory (17 significant
# digits of the values as R holds them); a single character string is the path of a
# GEMMA phenotype (-p, column -n) or covariate (-c) file, parsed by GEMMA's own reader
# exactly as on the command line.
.is_path <- function(x) is.character(x) && length(x) == 1 && is.null(dim(x))

.file_path <- function(x, what) {
  if (!file.exists(x)) stop(what, " file not found: ", x)
  normalizePath(x)
}

.pheno_arg <- function(y, n, pheno_col = 1, single = TRUE) {
  if (.is_path(y))
    return(list(mem = list(), args = c("-p", .file_path(y, "phenotype"), "-n",
                                       .check_count(pheno_col, "pheno_col", 1))))
  y <- .as_matrix(y, n, "y")
  if (single && ncol(y) != 1) stop("'y' must be a single phenotype")
  list(mem = list("mem:pheno" = list(type = "matrix", x = y)), args = c("-p", "mem:pheno"))
}

.cvt_arg <- function(covariates, n) {
  if (is.null(covariates)) return(list(mem = list(), args = character()))
  if (.is_path(covariates))
    return(list(mem = list(), args = c("-c", .file_path(covariates, "covariate"))))
  list(mem = list("mem:cvt" = list(type = "matrix",
                                   x = .as_matrix(covariates, n, "covariates"))),
       args = c("-c", "mem:cvt"))
}

.check_count <- function(x, name, min = 0) {
  if (length(x) != 1 || is.na(x) || x < min || x != round(x))
    stop("'", name, "' must be a whole number >= ", min)
  format(x, scientific = FALSE)
}

.num <- function(x) format(x, digits = 17, scientific = FALSE, trim = TRUE)

# Runs GEMMA with options `args` and in-memory files `mem`; verbose: FALSE/0 = quiet,
# 1 = warnings as they occur, TRUE/2 = everything the command line prints. The
# distinct warnings of the run become R warnings.
# Warnings matching the regular expression `drop` are not passed on.
.gemma <- function(args, mem = list(), verbose = FALSE, drop = NULL) {
  v <- if (isTRUE(verbose)) 2L else if (identical(verbose, FALSE)) 0L else as.integer(verbose)
  res <- .gemma_run(as.character(args), mem, v)
  w <- res$warnings
  if (!is.null(drop)) w <- w[!grepl(drop, w)]
  if (v == 0L) for (x in w) warning(x, call. = FALSE)
  res
}

.snp_df <- function(t) {
  df <- as.data.frame(t, stringsAsFactors = FALSE)
  if (nrow(df) && all(is.na(df$af))) df$af <- NULL
  df
}
