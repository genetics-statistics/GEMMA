---
title: GEMMA
---

# GEMMA: Genome-wide Efficient Mixed Model Association

GEMMA fits linear mixed models (LMM) and related models for genome-wide
association studies: univariate and multivariate LMM association tests, the
Bayesian sparse linear mixed model (BSLMM), and variance component estimation
from individual-level data or summary statistics. GEMMA is developed by
Xiang Zhou and maintained at
[github.com/genetics-statistics/GEMMA](https://github.com/genetics-statistics/GEMMA).

## Install

- Bioconda: `conda install gemma` (from the `bioconda` channel)
- GNU Guix: `guix install gemma`
- From source (needs a C++ compiler, GSL 2.x, OpenBLAS and zlib):

  ```sh
  git clone https://github.com/genetics-statistics/GEMMA.git
  cd GEMMA
  make -j 4        # writes bin/gemma
  make check
  ```

  For VCF/BCF input (`-vcf`), build with htslib: `make -j 4 WITH_HTSLIB=1`.

Packaged versions can be older than the latest release; check with
`gemma --version`. See
[INSTALL.md](https://github.com/genetics-statistics/GEMMA/blob/master/INSTALL.md)
for build options and known issues.

## Quick start

The example data are in the `example/` folder of the source. Run these
commands from that folder; results go to `output/`.

1. Relatedness matrix (BIMBAM genotypes):

   ```sh
   gemma -g mouse_hs1940.geno.txt.gz -p mouse_hs1940.pheno.txt -gk 1 -o mouse_hs1940
   ```

2. Univariate LMM, all three tests (Wald, likelihood ratio, score), 4 threads:

   ```sh
   gemma -g mouse_hs1940.geno.txt.gz -p mouse_hs1940.pheno.txt -n 1 -a mouse_hs1940.anno.txt -k output/mouse_hs1940.cXX.txt -lmm 4 -threads 4 -o mouse_hs1940_CD8_lmm
   ```

3. Leave-one-chromosome-out for every chromosome in one run (PLINK input, no
   `-k` needed):

   ```sh
   gemma -bfile mouse_hs1940 -n 1 -loco all -lmm 4 -threads 4 -o mouse_hs1940_loco
   ```

4. Multivariate LMM for phenotypes 1 and 6:

   ```sh
   gemma -g mouse_hs1940.geno.txt.gz -p mouse_hs1940.pheno.txt -n 1 6 -a mouse_hs1940.anno.txt -k output/mouse_hs1940.cXX.txt -lmm 1 -threads 4 -o mouse_hs1940_CD8MCH_mvlmm
   ```

5. VCF input (a GEMMA built with htslib): `-ids` gives the VCF sample ID of
   each phenotype row, in row order. `doc/examples/make_example_vcf.py` writes
   the mouse data as a VCF and its ID file:

   ```sh
   python3 ../doc/examples/make_example_vcf.py mouse_hs1940 mouse_hs1940.vcf.gz mouse_hs1940.ids.txt
   gemma -vcf mouse_hs1940.vcf.gz -ids mouse_hs1940.ids.txt -p mouse_hs1940.pheno.txt -n 1 -k output/mouse_hs1940.cXX.txt -lmm 4 -o mouse_vcf_lmm
   ```

Each run writes `output/<prefix>.log.txt` (settings, SNP filter counts,
null-model estimates, warnings) and its result files, for example
`output/<prefix>.assoc.txt` with one row per SNP. In the association files,
`beta` is the effect per copy of `allele1` (BIMBAM column 2, PLINK `.bim`
column 5, the ALT allele of a VCF). At the end of a run GEMMA prints
`## checks:` lines: how many SNP results are ok, flagged (for example
lambda at a bound) or failed (nan); add `-checks` for the status of each SNP
(`output/<prefix>.checks.txt`).

## Documentation and help

- User manual: [online](manual/) and [PDF](manual/GEMMA-manual.pdf)
  ([release PDF](https://github.com/genetics-statistics/GEMMA/blob/master/doc/manual.pdf)):
  models, input formats, every option, output columns and log keys, a
  practical guide (choice of test, threads and memory, LOCO, VCF input,
  output checks, covariates), how GEMMA is tested, and migration notes from
  0.98.
- [FAQ and troubleshooting](faq.md).
- `gemma -h` lists the help topics; `gemma -h 8` shows the LMM options,
  including `-threads`, `-blas-threads`, `-loco all` and `-mem-limit`.
- Questions: [GitHub Discussions](https://github.com/genetics-statistics/GEMMA/discussions).
  Bugs: [GitHub issues](https://github.com/genetics-statistics/GEMMA/issues), with
  the output of `gemma --version`, the exact command, the full screen output
  and the `.log.txt` file.

## Citing GEMMA

Xiang Zhou and Matthew Stephens (2012). Genome-wide efficient mixed-model
analysis for association studies. *Nature Genetics* 44: 821–824.
The manual lists the papers to cite for the multivariate LMM, BSLMM and
variance component estimation.
