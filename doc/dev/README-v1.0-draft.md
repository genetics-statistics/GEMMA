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

<!-- TODO(1.0): confirm each bullet against RELEASE-NOTES.md before release -->

- **Faster:** multithreaded kinship and association tests (`-threads N`), faster file
  reading, and lower memory use. Results match 0.98.5 (within floating-point tolerance)
  except for documented bug fixes.
- **More input formats:** VCF/BCF, BGEN and PLINK 2 (`.pgen`), in addition to BIMBAM and PLINK 1 (`.bed`).
- **Built-in LOCO:** leave-one-chromosome-out analysis for all input formats in a single run.
- **Clearer messages:** input errors point to the file, line and column, and the log
  reports how many SNPs and individuals each filter removed.
- **Bug fixes:** including Windows line endings, files without a final newline, and
  failed fits that previously reported values from another SNP. See
  [RELEASE-NOTES.md](RELEASE-NOTES.md) for the full list, including every fix that changes output values.
- **R and Python wrappers** that run GEMMA and return data frames.
- **Fully backward compatible:** existing commands, input files and output columns work unchanged.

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

Package-manager versions may lag behind the latest release; check with `gemma -h`.

### Building from source

Dependencies: a C++17 compiler, GSL 2.x, OpenBLAS (or another BLAS/LAPACK) and zlib.
Optional: htslib for VCF/BCF input. <!-- TODO(1.0): confirm optional dependencies -->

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

See [INSTALL.md](INSTALL.md) for build options (static builds, alternative BLAS libraries,
optional input formats).

## Quick start

The example data are in [`example/`](example/).

```sh
# 1. Relatedness (kinship) matrix
gemma -g example/mouse_hs1940.geno.txt.gz -p example/mouse_hs1940.pheno.txt \
      -gk -o mouse_hs1940

# 2. Univariate LMM association test for phenotype 1
gemma -g example/mouse_hs1940.geno.txt.gz -p example/mouse_hs1940.pheno.txt -n 1 \
      -a example/mouse_hs1940.anno.txt -k output/mouse_hs1940.cXX.txt \
      -lmm 4 -o mouse_hs1940_CD8_lmm
```

Results are written to `output/`: `*.assoc.txt` holds one row per SNP, and `*.log.txt`
records the command, settings, filter counts and variance-component estimates.

With PLINK files, replace `-g ... -p ... -a ...` with `-bfile prefix`.

<!-- TODO(1.0): confirm final flag names for the new features below -->

```sh
# Use 8 threads
gemma -bfile mydata -k output/mydata.cXX.txt -lmm 4 -threads 8 -o run1

# Leave-one-chromosome-out in a single run
gemma -bfile mydata -lmm 4 -loco all -threads 8 -o run_loco

# VCF input (uses dosages from the DS field if present, otherwise GT)
gemma -vcf mydata.vcf.gz -p pheno.txt -lmm 4 -k output/mydata.cXX.txt -o run_vcf
```

Run `gemma -h` for an overview of options, or `gemma -h N` for help on a specific topic.

## Documentation

- [User manual](doc/manual.pdf): models, options, input and output formats.
- Documentation website: quick start, FAQ, output-column reference. <!-- TODO(1.0): add URL -->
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
zlib wrapper and the [shUnit2](https://github.com/genenetwork/shunit2) test framework
(GNU LGPL 2.1 or later), and the [Catch](https://github.com/catchorg/Catch2) unit-test
framework (Boost Software License 1.0).
<!-- TODO(1.0): add licences of any new vendored libraries (e.g. BGEN reader, pgenlib) -->

## Credits

GEMMA is developed by [Xiang Zhou](http://www.xzlab.org) at Yale University.
<!-- TODO: confirm department and lab URL -->

Pjotr Prins (University of Tennessee Health Science Center) co-maintained GEMMA and led the
0.97 and 0.98 releases. Contributions from Peter Carbonetto, Tim Flutre,
Matthew Stephens and [many others](https://github.com/genetics-statistics/GEMMA/graphs/contributors).
