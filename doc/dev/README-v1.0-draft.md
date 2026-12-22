<!--
DRAFT README for the GEMMA 1.0 release.
Lines marked TODO(1.0) describe planned features; keep, edit or delete each one
when the release is cut so the README lists only what actually shipped.
-->

[![Genetic associations identified in CFW mice using GEMMA (Parker et al, Nat. Genet., 2016)](cfw.gif)](cfw.gif)

# GEMMA: Genome-wide Efficient Mixed Model Association

<!-- TODO(1.0): update badge if the CI workflow file name changes -->
[![CI](https://github.com/genetics-statistics/GEMMA/actions/workflows/ci.yml/badge.svg)](https://github.com/genetics-statistics/GEMMA/actions/workflows/ci.yml)
[![Bioconda](https://anaconda.org/bioconda/gemma/badges/version.svg)](https://anaconda.org/bioconda/gemma)
[![Downloads](https://anaconda.org/bioconda/gemma/badges/downloads.svg)](https://anaconda.org/bioconda/gemma)
[![Debian](https://badges.debian.net/badges/debian/testing/gemma/version.svg)](https://packages.debian.org/search?keywords=gemma)

GEMMA is a software toolkit for fast application of linear mixed models (LMMs) and related
models to genome-wide association studies (GWAS) and other large-scale data sets. GEMMA is
actively developed and maintained in this repository.

## What's new in 1.0

<!-- Matches doc/manual-1.0/whatsnew.tex and RELEASE-NOTES.md; confirm before release. -->

- **Faster:** per-SNP tests of the univariate and multivariate LMM in parallel
  (`-threads N`), separate control of OpenBLAS threads (`-blas-threads N`), parallel
  genotype parsing, a kinship (`-gk`) memory leak fixed, and lower memory use with a
  configurable budget (`-mem-limit 8G`).
- **Built-in LOCO:** `-loco all` runs leave-one-chromosome-out association for every
  chromosome in one run (PLINK or BIMBAM input; `-loco-gk 2` for standardised matrices).
  `-loco <chr>` now works with PLINK input.
- **Many phenotypes:** `-n-each 1-100` runs the univariate LMM for each phenotype in one
  pass over the genotypes. <!-- TODO(1.0): pending Xiang's approval (needs-xiang) -->
- **VCF and BCF input:** `-vcf file.vcf.gz -ids ids.txt` (GEMMA built with
  `make WITH_HTSLIB=1`): samples matched by ID, DS or GT, multi-allelic records skipped and
  counted, haploid calls 0/1 (or 0/2). <!-- TODO(1.0): pending Xiang's approval (needs-xiang) -->
- **Output checks:** every association result is checked and counted as ok, flagged
  (e.g. lambda at a bound, p = 0) or failed (nan), at the end of the run and in the log;
  `-checks` writes the status of each SNP. <!-- TODO(1.0): design pending Xiang's approval (needs-xiang) -->
- **Binary relatedness matrices:** `-kbin` writes exact, smaller kinship files; `-k`
  reads text or binary.
- **Clearer messages:** a report of the SNPs removed by each filter (total and per
  chromosome), a note on which allele `beta` refers to (`allele1`, the counted allele),
  pre-flight warnings (collinear covariates, constant phenotypes, near-identical
  individuals, ...), an end-of-run warning summary, errors that name the file and line,
  `--help [topic]` and `--version`.
- **Bug fixes**, including Windows line endings, files without a final newline, gzipped
  annotation files, `-gxe` with BIMBAM input, and failed fits that previously reported
  values from another SNP. See [RELEASE-NOTES.md](RELEASE-NOTES.md) for the full list,
  including every fix that changes output values.
- **Backward compatible:** existing commands, input files and output columns work
  unchanged; results match 0.98.5 except for the documented fixes.

- **Tested:** golden tests against 0.98.5, thread identity, sanitizers, and a
  50-digit reference implementation of the univariate LMM on 21 hard cases (manual,
  "Correctness Testing").

<!-- TODO(1.0): BGEN and PLINK 2 (.pgen) input, and the R and Python wrappers, are in the
     1.0 scope (CLAUDE.md decision 5) but not implemented yet. Add them here only when
     they ship. -->

## Key features

1. **Univariate linear mixed model (LMM)** association tests that correct for population
   structure and sample non-exchangeability, with Wald, likelihood-ratio and score tests.
   GEMMA also estimates the proportion of phenotypic variance explained by the genotypes
   (PVE, "chip" or "SNP" heritability).
2. **Multivariate linear mixed model (mvLMM)** association tests for several correlated
   phenotypes jointly.
3. **Bayesian sparse linear mixed model (BSLMM)** for estimating PVE, phenotype
   prediction and multi-marker modelling.
4. **Variance component estimation** partitioned by SNP functional category, from
   individual-level data (HE regression or REML AI) or from summary statistics (MQS).

## Installation

Pick one:

| Method | Command |
|---|---|
| Bioconda | `conda install -c bioconda gemma` |
| Homebrew (macOS/Linux) <!-- TODO(1.0): check brewsci/bio tap is still active --> | `brew install brewsci/bio/gemma` |
| Debian/Ubuntu | `sudo apt install gemma` |
| GNU Guix | `guix install gemma` |
| Docker <!-- TODO(1.0): confirm image name --> | `docker run --rm -v "$PWD":/data -w /data ghcr.io/genetics-statistics/gemma gemma -h` |
| Pre-built binaries | Download from [Releases](https://github.com/genetics-statistics/GEMMA/releases) (Linux x86_64/aarch64, macOS arm64/x86_64) |

Package-manager versions may lag behind the latest release; check with `gemma --version`.

### Building from source

Dependencies: a C++11 compiler (GCC or Clang), GSL 2.x, OpenBLAS (or another
BLAS/LAPACK) and zlib. OpenMP is used for `-threads` when the compiler supports it
(`make WITH_OPENMP=0` to build without). <!-- TODO(1.0): add optional dependencies if VCF/BGEN input ships -->

```sh
# Ubuntu/Debian
sudo apt install build-essential gfortran libgsl-dev libopenblas-dev zlib1g-dev
# macOS
brew install gsl openblas zlib

git clone https://github.com/genetics-statistics/GEMMA.git
cd GEMMA
make -j          # binary is written to bin/gemma
make check       # run the test suite
```

For VCF/BCF input add htslib (`libhts-dev` on Ubuntu/Debian, `htslib` with Homebrew or
conda) and build with `make -j WITH_HTSLIB=1`.

See [INSTALL.md](INSTALL.md) for build options (static builds, alternative BLAS libraries)
and known issues (OpenBLAS 0.3.34 on AMD Zen 4/5).

## Quick start

The example data are in [`example/`](example/). Run from that folder; results go to
`output/`.

```sh
# 1. Relatedness (kinship) matrix
gemma -g mouse_hs1940.geno.txt.gz -p mouse_hs1940.pheno.txt -gk 1 -o mouse_hs1940

# 2. Univariate LMM, all three tests, 4 threads
gemma -g mouse_hs1940.geno.txt.gz -p mouse_hs1940.pheno.txt -n 1 -a mouse_hs1940.anno.txt -k output/mouse_hs1940.cXX.txt -lmm 4 -threads 4 -o mouse_hs1940_CD8_lmm

# 3. Leave-one-chromosome-out for every chromosome (PLINK input, no -k needed)
gemma -bfile mouse_hs1940 -n 1 -loco all -lmm 4 -threads 4 -o mouse_hs1940_loco

# 4. Multivariate LMM for phenotypes 1 and 6
gemma -g mouse_hs1940.geno.txt.gz -p mouse_hs1940.pheno.txt -n 1 6 -a mouse_hs1940.anno.txt -k output/mouse_hs1940.cXX.txt -lmm 1 -threads 4 -o mouse_hs1940_CD8MCH_mvlmm
```

Results are written to `output/`: `*.assoc.txt` holds one row per SNP (`beta` is the
effect per copy of `allele1`), and `*.log.txt` records the command, settings, filter
counts, null-model estimates and warnings.

Run `gemma -h` for the help topics and `gemma -h 8` for the LMM options (including
`-threads`, `-blas-threads`, `-loco all`, `-n-each` and `-mem-limit`).

## Documentation

- [User manual](doc/manual.pdf) (source `doc/manual.tex` and `doc/manual-1.0/`): models,
  input formats, every option, output columns and log keys, a practical guide (choice of
  test, threads and memory, LOCO, covariates, binary traits), FAQ and migration notes from
  0.98.
- Documentation website (GitHub Pages, from [`docs/`](docs/)): quick start and
  [FAQ](docs/faq.md). <!-- TODO(1.0): add the Pages URL once Pages is enabled -->
- [Detailed example with HS mouse data](example/demo.txt).
- [Tutorial on GEMMA for genome-wide association analysis](https://github.com/rcc-uchicago/genetic-data-analysis-2).

## Getting help

- **Questions** (how to run an analysis, interpret output, format input): please use
  [GitHub Discussions](https://github.com/genetics-statistics/GEMMA/discussions).
- **Bugs:** open an [issue](https://github.com/genetics-statistics/GEMMA/issues). Please include
  the GEMMA version, the exact command, the full screen output, the `.log.txt` file, and if
  possible a small data set that reproduces the problem.

Search existing issues and discussions first; many questions have been answered before.

## Citing GEMMA

If you use GEMMA in published work, please cite:

- Xiang Zhou and Matthew Stephens (2012). [Genome-wide efficient mixed-model analysis for association studies](https://doi.org/10.1038/ng.2310). *Nature Genetics* **44**, 821–824.

If you use the multivariate linear mixed model (mvLMM), please also cite:

- Xiang Zhou and Matthew Stephens (2014). [Efficient multivariate linear mixed model algorithms for genome-wide association studies](https://doi.org/10.1038/nmeth.2848). *Nature Methods* **11**, 407–409.

If you use the Bayesian sparse linear mixed model (BSLMM), please also cite:

- Xiang Zhou, Peter Carbonetto and Matthew Stephens (2013). [Polygenic modeling with Bayesian sparse linear mixed models](https://doi.org/10.1371/journal.pgen.1003264). *PLoS Genetics* **9**, e1003264.

If you use variance component estimation with summary statistics, please also cite:

- Xiang Zhou (2017). [A unified framework for variance component estimation with summary statistics in genome-wide association studies](https://doi.org/10.1214/17-AOAS1052). *Annals of Applied Statistics* **11**(4), 2027–2051.

A machine-readable citation is in [CITATION.cff](CITATION.cff). <!-- TODO(1.0): add file -->

## Contributing

Contributions are welcome. Please open an issue or discussion before starting a large
change. Pull requests must pass the test suite, including the regression tests that check
results against previous releases. See `doc/dev/` for the development roadmap and conventions.

## License

Copyright (C) 2012–2026, Xiang Zhou, Pjotr Prins and contributors.

GEMMA is free software, distributed under the [GNU General Public License v3](LICENSE).
It comes with **no warranty**, not even the implied warranty of merchantability or fitness
for a particular purpose.

Bundled third-party code: the [gzstream](http://www.cs.unc.edu/Research/compgeom/gzstream/)
zlib wrapper and the [shUnit2](https://github.com/kward/shunit2) test framework
(GNU LGPL 2.1 or later), and the [Catch](https://github.com/catchorg/Catch2) unit-test
framework (Boost Software License 1.0).
<!-- TODO(1.0): add licences of any new vendored libraries (e.g. BGEN reader, pgenlib) -->

## Credits

GEMMA is developed by [Xiang Zhou](https://xiangzhou.github.io/), Department of Statistics
and Data Science, Yale University.

Pjotr Prins (University of Tennessee Health Science Center) co-maintained GEMMA and led the
0.97 and 0.98 releases. Contributions from Peter Carbonetto, Tim Flutre,
Matthew Stephens and [many others](https://github.com/genetics-statistics/GEMMA/graphs/contributors).
