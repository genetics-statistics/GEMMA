---
title: GEMMA FAQ
---

# Frequently asked questions and troubleshooting

This page has the same content as the FAQ section of the
[user manual](https://github.com/genetics-statistics/GEMMA/blob/master/doc/manual.pdf),
which also shows the example outputs. Issue numbers refer to
[GitHub issues](https://github.com/genetics-statistics/GEMMA/issues).
Back to the [quick start](index.md).

## Why were SNPs (or whole chromosomes) removed?

The SNP filters remove SNPs with missingness above `-miss` (default 0.05),
minor allele frequency below `-maf` (default 0.01), monomorphic SNPs
(always), SNPs with Hardy–Weinberg p value below `-hwe` (off by default), SNPs
whose r² with the covariates is above `-r2` (default 0.9999) and SNPs not in
the `-snps` list. If every SNP of a chromosome fails a filter, the chromosome
disappears from the output. GEMMA 1.0 reports how many SNPs each filter
removed, in total and per chromosome, on screen and in the log. To switch
filters off use `-miss 1`, `-maf 0`, `-r2 1` (and leave `-hwe` at 0). [#267]

Example on the BXD data, run from the `example/` folder. The covariate file
needs an intercept column, so it is made from `BXD_covariates2.txt` first:

```sh
awk 'BEGIN{OFS="\t"} {print 1, $1, $2}' BXD_covariates2.txt > BXD_cov.txt
gemma -g BXD_geno.txt.gz -p BXD_pheno.txt -gk 1 -o BXD
gemma -g BXD_geno.txt.gz -p BXD_pheno.txt -c BXD_cov.txt -a BXD_snps.txt -k output/BXD.cXX.txt -lmm 4 -maf 0.05 -o BXD_lmm
```

Here the `-r2` filter removed 3 SNPs, all on chromosome 1, and no other filter
removed any.

## ERROR "the covariates are collinear", GSL error "matrix is singular", or a warning about collinear covariates

The covariates (`-c`) are collinear: one column is a linear combination of
others among the analysed individuals. The most common cause is a categorical
covariate coded with all k indicator columns next to the intercept column of
1s; use k−1 indicators. GEMMA 1.0 checks the rank of the covariates and warns,
naming the redundant column. When the covariate matrix W'W is singular, the
run then stops with `ERROR: the covariates are collinear ...`, naming the same
columns (0.98.5 stopped with a GSL error from the LU decomposition, such as
"matrix is singular" or "invalid pointer"). Nearly collinear covariates can run
but give unstable estimates. Remove the column named in the warning. [#270, #306] Example with a covariate column
that is twice another:

```sh
awk 'BEGIN{OFS="\t"} {print 1, $2, 2*$2}' BXD_cov.txt > BXD_collinear.txt
gemma -g BXD_geno.txt.gz -p BXD_pheno.txt -c BXD_collinear.txt -a BXD_snps.txt -k output/BXD.cXX.txt -lmm 1 -o BXD_collinear
```

In the multivariate LMM, "matrix is singular" can also mean that two
phenotypes are (almost) the same, or that there are too few individuals for
the number of phenotypes. GEMMA 1.0 warns about both. [#249, #252]

## `l_remle` or `l_mle` is 1e-5 or 1e5, or PVE is close to 0 or 1

GEMMA searches λ between `-lmin` and `-lmax` (defaults 1e-5 and 1e5). An
estimate at one of these bounds means the likelihood is largest at the edge:
almost no genetic variance (1e-5, PVE near 0) or almost no residual variance
(1e5, PVE near 1). This is common in small samples, where the likelihood is
flat; check `se(pve)` in the log. Other causes are a phenotype that mainly
reflects population or family structure, and duplicated or near-identical
individuals (GEMMA 1.0 warns about these). The tests remain valid given the
estimated variance components, but treat the PVE value itself as
uninformative in this case. [#271]

## What do "flagged" and "failed" in the `## checks` lines mean?

GEMMA 1.0 checks each result and counts the SNPs whose results are ok, flagged
(valid, but at the edge of what the method can say: λ at a bound, a p value
of exactly 0, or a phenotype or covariates that cost GEMMA's double-precision
arithmetic more than half its digits, for example a phenotype with mean 10^6 and
spread 1: subtract the mean and run again) and failed (nan in `beta`, `se` or a p value). The results
themselves do not change. Add `-checks` to get the status of each SNP in
`prefix.checks.txt`. The manual's section "Output checks" lists the rules and
what to do.

## How do I analyse a VCF or BCF file?

Build GEMMA with htslib (`make WITH_HTSLIB=1`; `gemma --version` then shows
`htslib`) and give the file with `-vcf`, the phenotypes with `-p` and, with
`-ids`, the VCF sample ID of each phenotype row (one per line, in row order;
`-ids vcf` if the phenotype rows are the VCF samples in header order). The
counted allele is ALT; GEMMA reads FORMAT/DS if the header defines it, else
GT. Split multi-allelic records first (`bcftools norm -m-`). For large data
sets PLINK files are faster. The manual's section "VCF and BCF input" has the
details.

## GEMMA stops: "the null model (without SNPs) could not be fitted"

Every SNP test depends on the null model, so GEMMA 1.0 stops when it cannot be
fitted. Check that the phenotype varies among the analysed individuals, that
the covariates are not collinear and do not explain the phenotype completely,
and that the relatedness matrix belongs to the same individuals, in the same
order. If the requested test does not use the failed fit (for example the ML
fit with `-lmm 1`), GEMMA warns and continues.

## A multivariate LMM run stops with "output range error" or "input domain error" (LUDecomp)

A multivariate LMM run (`-lmm` with `-n 1 2`) on a small sample that ends, after
the progress bar reaches 100%, with

```
ERROR: output range error
       (GEMMA source src/lapack.cpp line 309, LUDecomp)
```

or "input domain error" at the same place (GEMMA 0.98.5: "Enforce failed for
input domain error in src/lapack.cpp ... in LUDecomp"), has a degenerate
variance-matrix fit: the null-model Vg or Ve printed as 0 and an ML
log-likelihood of order ±1e9 or larger. This is common below about 200
individuals, especially at high heritability: in the v10 simulations 32–40 of 50
runs failed for unrelated individuals at n = 30 to 100. It is not a problem with
the input files. Use the Wald test (`-lmm 1`), expect some trait pairs to fail,
and analyse the traits one at a time with the univariate LMM (`-n-each`) when
they do. See "Small samples: multivariate LMM" in the manual.

## My case/control phenotype in a `.fam` file loses most individuals

PLINK codes case/control status as 1 = control, 2 = case and 0 = missing, and
`plink --make-bed` writes 0 as -9. GEMMA reads -9 and `NA` as missing, so a
0/1 trait loses its controls and becomes constant. Code the trait as 1/2 (this
changes only the intercept, not `beta`, `se` or the p values) or give it in a
separate `-p` file. GEMMA 1.0 warns when a phenotype is constant and explains
this coding. [#298]

## Which test should I use with a small sample?

Use `-lmm 1` (Wald) or `-lmm 3` (score). Their p values use an F(1, n−c−1)
distribution (n analysed individuals, c covariates including the intercept),
which accounts for the sample size. The likelihood ratio test (`-lmm 2`)
relies on a large-sample χ² approximation. Variance component estimates (PVE)
will be imprecise; check `se(pve)`. [#296] For two or more traits (multivariate
LMM) see "Small samples: multivariate LMM" in the manual: use the Wald test and
expect failed fits below about 200 individuals.

## Which allele does `beta` refer to?

`beta` is the effect per copy of `allele1`: column 5 of the `.bim` file
(PLINK's A1) or column 2 of the BIMBAM mean genotype file. `af` is the
frequency of `allele1`. GEMMA never recodes it, so `allele1` can be the major
allele; the log counts such SNPs. With `-lmm 1` or `-lmm 4`, `beta` is
adjusted for the covariates and the random effect, and `se` is its standard
error. [#240, #248]

## What scale is `beta` on for a binary trait?

GEMMA fits the LMM to the 0/1 values (a linear probability model), so `beta`
is on that 0/1 scale. Without `-c` the only fixed effect is the intercept.
[#250]

## How do I get residuals?

For the LMM, `-lmm 5` fits the null model only and writes
`prefix.residU.txt` (estimated random effect) and `prefix.residE.txt`
(residual), one value per analysed individual, at the REML estimates.

For the BSLMM, `-predict 1` predicts only individuals whose phenotype is `NA`:
ŷᵢ = μ̂ + Σⱼ (xᵢⱼ − x̄ⱼ)(α̂ⱼ + β̂ⱼγ̂ⱼ), with μ̂ the "estimated mean" of the BSLMM
log, `alpha`, `beta`, `gamma` from `prefix.param.txt`, and x̄ⱼ the mean
genotype of the training individuals. For in-sample residuals, compute the
same ŷᵢ for the training individuals and subtract it from the observed
phenotype. Do not add the `prefix.bv.txt` values as well: for the linear
BSLMM the `alpha` column already contains that polygenic part. [#300]

## `-predict` writes only NA, or stops with "no individuals to predict"

`-predict` predicts the phenotypes of the individuals whose phenotype is `NA`
in the phenotype file used to fit the BSLMM. Mark the individuals to predict
as `NA`. GEMMA 1.0 stops with a message if there are none. [#254]

## What does `-gxe` test?

With `-gxe`, GEMMA adds the environmental variable and the SNP as covariates
(next to the `-c` covariates), and `beta`, `se` and the p values are for the
SNP × environment interaction. Do not put the environmental variable in the
covariate file as well; that makes the covariates collinear. To test the SNP
main effect, run `-lmm` without `-gxe`. In GEMMA 1.0, `-gxe` also works with
BIMBAM input. [#286, #241]

## When should I use LOCO?

When a strongly associated region lies on a chromosome that also contributes
to the relatedness matrix, the LMM partly attributes the signal to the random
effect and loses power. Leave-one-chromosome-out avoids this. In GEMMA 1.0,
`-loco all` runs it for every chromosome in one run, with PLINK or BIMBAM
(`-a`) input; `-loco <chr>` with PLINK input is fixed. [#263]

```sh
gemma -bfile mouse_hs1940 -n 1 -loco all -lmm 4 -threads 4 -o mouse_hs1940_loco
```

## GEMMA crashes with a segmentation fault on an AMD EPYC 9004/9005 or Ryzen 7000/9000 CPU

With OpenBLAS 0.3.34 on AMD CPUs with AVX-512 (Zen 4/5), forcing a kernel
without AVX-512 through `OPENBLAS_CORETYPE` (for example `Haswell` or `Zen`)
makes OpenBLAS's matrix products crash. This is an OpenBLAS bug, fixed for
0.3.35. GEMMA 1.0 warns at start-up when it sees this combination. Any of
these avoids it: leave `OPENBLAS_CORETYPE` unset; set `OPENBLAS_L2_SIZE=2048`;
use OpenBLAS 0.3.33 (`conda install "libopenblas<0.3.34"`) or 0.3.35 and
later.

## Are `-d` and `-u` principal components?

No. `-d` and `-u` are the eigenvalues and eigenvectors of the relatedness
matrix, as written by `gemma -eigen`; they replace `-k`. If both are given,
GEMMA uses `-k`. To adjust for principal components, add them as columns of
the covariate file (with a first column of 1s). [#301]

## Why is the diagonal of the relatedness matrix not constant?

`-gk 1` computes the centred matrix from unstandardised genotypes, so each
diagonal element reflects that individual's deviation from the sample mean,
including inbreeding. `-gk 2` standardises each SNP and gives diagonal values
that average close to 1. Both are valid; the scale of the matrix is absorbed
by the variance component. [#277]

## Does BSLMM give p values?

No. Rank SNPs by their posterior inclusion probability, the `gamma` column of
`prefix.param.txt`. For p values, run the LMM. [#251]

## How do I use mvLMM results in a single-trait meta-analysis?

Use `beta_k` and √`Vbeta_k_k` as the effect and standard error of phenotype
k. They are estimated jointly with the other phenotypes, so the univariate LMM
of that phenotype is usually the cleaner input for a single-trait
meta-analysis. The mvLMM p value is a joint test across all phenotypes. [#244]

## Can I analyse repeated measures or several samples per individual?

Not directly: GEMMA's models have one observation per individual. Summarise
each individual (for example the mean, or the slope of a per-individual
regression) and analyse the summary, or analyse each tissue or time point
separately. For a paired control/treatment design, the within-individual
difference as the phenotype tests the SNP × treatment interaction. Replicated
designs are tracked in issue #292. [#256, #257, #305]

## Can I fit several random effects, or test dominance?

The association tests have one random effect (with covariance given by the
relatedness matrix) plus the residual. Variance component estimation (`-vc`)
accepts several relatedness matrices with `-mk`. [#284] To test dominance,
write a BIMBAM mean genotype file with a heterozygote indicator (1 for
heterozygotes, 0 otherwise) and run the LMM with `-notsnp`; this tests the
indicator alone, not adjusted for the additive effect. [#34]

## Where can I ask questions?

Use [GitHub Discussions](https://github.com/genetics-statistics/GEMMA/discussions).
Report bugs as GitHub issues with the GEMMA version (`gemma --version`), the
exact command, the full screen output and the `.log.txt` file.
