# Builds data/bxd.rda from GEMMA's example/BXD_* files. Run from R-package/:
#   Rscript data-raw/bxd.R
ex <- "../example"
g <- read.table(gzfile(file.path(ex, "BXD_geno.txt.gz")), sep = ",", strip.white = TRUE,
                na.strings = c("NA", "na"), stringsAsFactors = FALSE)
geno <- t(as.matrix(g[, -(1:3)]))
dimnames(geno) <- list(NULL, g[[1]])
storage.mode(geno) <- "double"
pheno <- as.matrix(read.table(file.path(ex, "BXD_pheno.txt"), na.strings = "NA"))
dimnames(pheno) <- NULL
snps <- read.table(file.path(ex, "BXD_snps.txt"), col.names = c("rs", "ps", "chr"),
                   stringsAsFactors = FALSE)
snps <- snps[match(colnames(geno), snps$rs), ]
rownames(snps) <- NULL
snps$allele1 <- g[[2]]
snps$allele0 <- g[[3]]
covariates <- as.matrix(read.table(file.path(ex, "BXD_covariates2.txt")))
dimnames(covariates) <- NULL
bxd <- list(geno = geno, pheno = pheno, snps = snps, covariates = covariates)
save(bxd, file = "data/bxd.rda", compress = "xz")
