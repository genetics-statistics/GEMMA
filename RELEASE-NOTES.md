For contributions
see
[contributors](https://github.com/genetics-statistics/GEMMA/graphs/contributors)
and
[commits](https://github.com/genetics-statistics/GEMMA/commits/master).

## ChangeLog v1.1.0 (unreleased)

Changes on master since v1.0.1. Result files are unchanged unless listed under
"Deliberate changes to output files".

### Deliberate changes to output files

- BVSR (`-bslmm 1 -rmin 1 -rmax 1`, and probit `-bslmm 3 -rmin 1 -rmax 1`) starts its
  chain from defined values, h = 0.1 and rho = 1, instead of uninitialised memory; the
  `rho` column of `.hyp.txt` is 1 (it was `-nan` with some builds), and the null-model
  lines of the log (log-likelihoods, pve, se(pve)) print `nan` because BVSR fits no null
  model. BVSR chains therefore differ from those of earlier versions (v0.98.5 to 1.0.1
  all read uninitialised memory here). See `test/golden/CHANGES.md`.

### New

- R package `gemma` (`R-package/`, built with `make rpkg`): GEMMA's C++ code in R, with
  R matrices and vectors (or PLINK and BIMBAM files) as input: `gemma_kinship()`
  (`-gk`), `gemma_lmm()` (`-lmm 1-4`, LOCO), `gemma_bslmm()` (`-bslmm 1-3`, several
  chains, coda output, Gelman-Rubin R-hat), `predict()` (`-predict`), plots; phenotype
  and covariate files read by GEMMA's own reader. Results equal the command line's.
  Installable from R-universe (built from the `r-package` branch, which CI updates from
  master). Manual chapter "Using GEMMA from R".
- Library layer for the R package (and a future Python module), with no change to the
  command line: fatal errors throw `gemma::Error` (same messages and exit codes), all
  messages go through one logging sink, inputs can be in memory, results can be
  returned as data, and `gemma::run()` runs GEMMA in-process (`src/gemma_api.h`).
- `make WITH_CBLAS_SHIM=1`: CBLAS from `src/cblas_shim.cpp` on top of the Fortran BLAS
  (as the R package uses R's BLAS).

### Fixes

(none yet)

## ChangeLog v1.0.1

Changes on master since v1.0.0. Result files are unchanged unless listed under
"Deliberate changes to output files".

### Deliberate changes to output files

(none: every result file of a valid input is byte-identical to 1.0.0; the fixes below
change behaviour only for invalid input, which now stops with an error, and add warnings)

### New

* `-precise-cov` (opt-in; univariate `-lmm 1-4` and `9`, also with `-n-each` and
  `-loco all`): centres the phenotype and the covariates when the covariates include the
  intercept, and uses an orthonormal basis of the covariates (QR) before the rotation.
  The same model and, in exact arithmetic, the same results; a phenotype with a large
  mean (1e6 + spread) or nearly collinear covariates no longer lose digits (the two
  oracle cases flagged in 1.0 are accurate with it). Without the flag nothing changes.
  With the flag a SNP numerically in the column space of the covariates gets `nan` for
  the score test, as without it. (v09 decision 8; needs-xiang)
* `-pfile PREFIX` reads PLINK 2 genotypes (`PREFIX.pgen` with `.pvar` or `.bim`, `.psam`
  or `.fam`) with the vendored pgenlib (`contrib/pgenlib/`, LGPL-3+; optional at build
  time: `make WITH_PGEN=1`; `--version` and the log report it; without it `-pfile` stops
  with an error). allele1 = ALT; the ALT dosage where stored, else the hard call;
  multi-allelic records and ALT `.` skipped and counted; rows of `-p` are the `.psam`
  samples in order; CHROM/POS from the `.pvar` (`-a` is an error); ID `.` becomes
  CHROM:POS:REF:ALT. Results are identical to the same values in a BIMBAM file; the
  golden PLINK cases pass with `-pfile` (`test/golden/pgen_golden.py`). (needs-xiang)

* `-ml-contrast` (opt-in; univariate `-lmm 2/3/4/9`, also with `-n-each` and `-loco all`):
  ML on contrasts. The directions of null(K) that the covariates span (the intercept with
  a centred K) are removed before the ML fits, which replaces n by n - r in the ML
  log-likelihood and the score statistic; the ML likelihood is then bounded. Changes
  `l_mle`, `logl_H1`, `p_lrt`, `p_score` and the null-model ML lines of the log; `beta`,
  `se`, `l_remle` and `p_wald` are unchanged. It does not fix the liberal small-sample LRT
  (A1 study), so `-lmm 1` remains the advice for small samples. (needs-xiang)

* The user manual is a Quarto book (`doc/manual/*.qmd`, converted from the LaTeX
  `doc/manual.tex`, which is retired): one source for the website (GitHub Pages,
  `/manual/`, published by `.github/workflows/manual.yml`) and the release PDF
  (`doc/manual.pdf`); same sections and example outputs as the LaTeX manual.
  `make -C doc html|pdf|release`.

### Fixes

* `-bfile`: a `.bed` file whose size does not match the `.bim` and `.fam`
  (3 + SNPs × ceil(individuals / 4) bytes), that lacks the magic bytes, or that is in
  individual-major mode now stops with an error naming the file, both sizes and the
  counts. Before, a truncated `.bed` ran to the end with exit status 0 and wrong results
  for the SNPs past the end of the file (or stopped later with an unrelated GSL error).
* Non-numeric values in the phenotype (`-p`, and the phenotype columns of the `.fam`
  file), covariate (`-c`), `-gxe`, `-widv` and annotation (`-a`: position and cM) files
  now stop with an error naming the file, line, column and value. Before, a value such as
  `male`, `case` or `6000kb` was read as 0, and `1.5x` as 1.5, with exit status 0; `nan`
  and `inf` made the results nan. `NA` (and `-9` in the `.fam` file) stays the missing
  value, and every finite number is read as before, so results of valid files are
  unchanged.
* `-check` now tests that the relatedness matrix given with `-k` is symmetric as read,
  before centring, and the warning names the file and the largest |K[i,j] - K[j,i]|
  (with `-strict`, GEMMA stops). Before, the test ran on the centred matrix, which the
  centring makes symmetric, so an asymmetric file was never reported. Results unchanged.
* mvLMM messages (#243, #288): the warnings about the null model (a nearly singular
  Vg or Ve) are printed right after the null fit, before the per-SNP tests (before, after
  the SNP loop: a run that stopped in the loop never showed them). A new warning names a
  phenotype with almost no residual variance (Ve / (Vg + Ve) below 1e-4, heritability
  at 1), which makes the per-SNP fits slow (#243). A fatal error in the per-SNP tests
  (a GSL error, or LUDecomp "generic failure" as in #288) now says that it occurred in
  the per-SNP tests of the multivariate LMM and gives the likely cause, instead of
  "outside the per-SNP tests". FAQ: the LUDecomp entry lists "generic failure". Results
  unchanged.
* Near-collinear covariates (#175): when the condition number of W'W (unit-length
  columns) is above 1e6, the end-of-run summary (stderr and log) has one informative line
  `## covariates: ...` that names the most collinear covariate columns. The
  numerical-conditioning check stays "ok" up to 1e8: in high-precision tests at the
  conditioning of #175 (about 5e7) and up to 5e9, every printed value of `-lmm 4` was
  accurate (largest relative error 1.3e-5, in `p_lrt` at 5.6e9). Results unchanged.

### Build, CI and documentation

* CI: a new push to a pull request cancels its superseded runs (workflow concurrency);
  `doc/dev/CI.md` lists the checks to require on `master` (#392).
* The development version is `1.0.1-dev` between releases (#391); ROADMAP ticks, the
  CLAUDE.md codebase map and a duplicate README sentence (#399).
* Manual: the `-pfile` section says how skipped records (multi-allelic, ALT `.`) are
  counted; the FAQ entry on LUDecomp errors lists "generic failure" (#288).

### Notes

* mvLMM with many phenotypes on few individuals: the null-model fit can stop at a
  different point than in 0.98.5. In the #288 simulation (90 individuals, 5 phenotypes)
  the null REML log-likelihood is -650.26 in 1.0.x and -654.33 in 0.98.5. The cause is a
  last-bit change in the EM update (1.0.0, -threads speed-up: a loop instead of one
  `dsyr` call per individual) on a degenerate, flat likelihood where the default EM
  stops before convergence: with `-emi 100000 -emp 1e-10` both versions reach about
  -650.2. With 2 to 4 of those phenotypes, and in every golden case, the results agree.
  GEMMA warns about such null models (see Fixes).
* `example/HLC.simu.pheno.txt` has 137 rows (of 427) in which columns 12 and 13 are
  joined without a separator (for example `-0.365192.69925`), so on those rows the
  columns after 11 are shifted by one. The file is kept unchanged because the golden
  case `mvlmm1_hlc_3tr` (`-n 4 6 14`) uses it as it is; with 1.0.1, `-n 12` on this file
  stops with an error naming the token.

## ChangeLog v1.0.0

Everything since 0.98.5 (ce5e778). Issue numbers refer to
https://github.com/genetics-statistics/GEMMA/issues.

### Deliberate changes to output files

Result files (`*.assoc.txt`, `*.param.txt`, kinship, ...) are unchanged except for the
bug fixes listed here; every change is recorded with its cases in
`test/golden/CHANGES.md`.

* `-widv` (residual weights): every result of a run with `-widv` changes; 0.98.5 rotated
  the data with the wrong matrix (see Fixes). Runs without `-widv` are unchanged.
* `-lmm` with a SNP whose likelihood fit fails: the row now has `nan` for the values of
  the failed fit instead of numbers carried over from the previous SNP (#308, #280).
* `-lmm` when Newton's method does not converge near the lower bound of lambda: the fit is
  refined from Brent's bracketed root instead of being discarded, so such SNPs get a fit
  instead of `nan` (#273; 2 SNPs in the BXD example with covariates).
* Standard errors whose variance estimate is negative beyond round-off (below -1e-12) are
  written as `nan` instead of the square root of the absolute value (#309).
* `-gxe` with BIMBAM genotypes now reads the genotype file and gives results (it failed in
  0.98.5) (#241, #261).
* Log files: values that were printed from uninitialised memory now print 0 or `nan`:
  the SNP counts and "number of total individuals in the reference" in `-vc` runs without
  genotypes or with summary statistics, and the null-model `vg`/`ve` lines of BSLMM.
* `-loco <chr>` with PLINK input (`-bfile`) now leaves chromosome `<chr>` out of the
  relatedness matrix (`-gk`) and tests only its SNPs (`-lmm`), as with BIMBAM input. In
  0.98.5 the matrix used all SNPs and the association file paired chromosome `<chr>`'s
  rows with the results of other SNPs. Chromosomes come from the `.bim` file; `-a` is no
  longer needed with `-bfile` (decision of 2026-12-20).
* Log files, additive only: a report of the SNPs removed by each filter and per
  chromosome after "number of analyzed SNPs/var" (#278, #266, #234, #267), the number of
  analysed SNPs whose allele1 has frequency above 0.5 (#240, #235, #248), and an
  end-of-run list of warnings ("## WARNING (N times): ..."), and elapsed time: after
  "total computation time" and after each "time on ..." line (processor time summed over
  threads, unchanged) a "total wall-clock time" / "wall-clock time, ..." line with the
  elapsed minutes of the same step (v10a; v09 decision 9). No existing log line changed.

### Fixes

* Residual weights `-widv` (v10a A5, `needs-xiang`; changes `-widv` results): the model is
  Var(y) = tau^-1 (lambda K + D), D = diag(w) (a high weight = a high residual variance).
  GEMMA whitened K (K* = D^-1/2 K D^-1/2) but multiplied the rows of its eigenvectors by
  sqrt(w_i) instead of dividing, so the rotated data were correlated and every `-widv`
  result was wrong unless all weights were equal. Now the rotation is (D^-1/2 U)'
  (unit test: the rotated covariance is lambda E + I; three weighted cases in the
  high-precision reference). A weight of 0 or below stopped nothing and silently dropped the
  individual; it is now an `ERROR:` (NA still leaves the individual out). `-widv` with
  `-gk`, `-eigen`, `-d/-u`, `-lm`, BSLMM, `-vc` and other modes that do not use the weights
  now stops with an `ERROR:` instead of ignoring them (with `-d/-u` the weights were never
  applied). The help examples used `-weight`, which is not an option; they use `-widv`.
  Runs without `-widv` are unchanged.

* Phenotypes on a tiny scale (v09, `needs-xiang`): the univariate LMM clamped y'Py at 1e-8
  (absolute) in the log-likelihoods, so a phenotype with y'Py below 1e-8 (e.g. values of
  order 1e-4 or smaller) got a flat likelihood, lambda at l_min and wrong tests. The floor
  is now min(1e-8, 1e-5 y'H^-1 y), so results do not depend on the phenotype's scale; for
  phenotypes with y'H^-1 y >= 1e-3 (all golden cases) the floor and the results are
  unchanged. Found by the high-precision reference (test/oracle, case pheno_tiny).
* `-loco <chr>` for a chromosome without tested SNPs (absent from the annotation or `.bim`
  file, or all its SNPs filtered out) stops with an ERROR. In 0.98.5 the empty SNP set
  meant "every SNP", so the relatedness matrix and the tests silently used all SNPs
  (#145; decision of 2026-12-20).
* CRLF line endings and a last line without newline are read correctly in every text
  input (#311, #310).
* Clear errors instead of crashes or silent garbage for NaN, non-numeric or missing
  BIMBAM genotypes (#141), short genotype lines (#282), a `.fam` or phenotype file without
  the column requested by `-n` (#279), no analysable individual (#262), missing input
  files, `-predict` without missing phenotypes (#254) and `-lmm 9` with more than one
  phenotype (#255). Errors start with `ERROR:`, name the file, line and field, and exit
  with status 1.
* GSL errors in single-SNP tests are counted and reported; a failed null model stops the
  run with a message, unless the requested test does not use it (#275, #274).
* No read past the end of a covariate, `-gxe` or weight file that is shorter than the
  phenotype file; a run whose analysed individuals lack a row stops with an error naming
  the file and both row counts.
* `-lmm` and multivariate `-lmm` with `-threads N`: the genotype lines (BIMBAM) or `.bed`
  rows (PLINK) of each block of 20,000 SNPs are converted to numbers in parallel (gzip
  decompression stays serial); the values are exactly those of the serial reader.
* Annotation files: blank lines are skipped and gzipped files are read (#190).
* Large matrix products are split into blocks that fit 32-bit BLAS integers (#120).
* Kinship (`-gk`) with BIMBAM input no longer leaks about 30 bytes per genotype (3.3 GB for
  1,000 individuals and 100,000 SNPs); memory is now the n x n matrix plus one 20,000-SNP
  block. PLINK `.bed` rows are decoded with a lookup table. The matrices are unchanged.
* macOS: the `feenableexcept` polyfill is restricted to x86_64, so GEMMA builds on Apple
  silicon (#307).

### VCF/BCF input (v09; `needs-xiang`: new input format)

* `-vcf FILE` reads VCF, bgzipped VCF and BCF genotypes with htslib (optional at build
  time: `make WITH_HTSLIB=1`; `--version` and the log report the htslib version; without
  it `-vcf` stops with an error). `-ids FILE` (one VCF sample ID per phenotype row, in row
  order; required) or `-ids vcf` (phenotype rows = VCF samples in header order); errors
  for count mismatches, duplicates and IDs with phenotypes that are not in the VCF.
  allele1 = ALT; FORMAT/DS if the header defines it (records without DS use GT), else GT;
  `-vcf-field DS|GT` forces one. Multi-allelic, symbolic-ALT and monomorphic records are
  skipped and counted; FILTER is ignored unless `-vcf-pass`; haploid calls 0/1, or 0/2 with
  `-vcf-haploid 2`; CHROM/POS from the records (`-a` is an error; POS 0 = unknown
  position). The VCF is converted to a temporary BIMBAM file in the output directory, so
  every analysis that reads genotypes works; GT and integer DS give byte-identical results
  to the same genotypes in PLINK/BIMBAM files (DS is float32 in htslib).

### New checks and messages (warnings only; runs that succeed in 0.98.5 still succeed)

* Output checks (v09; design `needs-xiang`): every LMM, LOCO, `-n-each` and mvLMM result
  is classified as ok, flagged (lambda at a bound, p = 0) or failed (nan in beta/se/p,
  lambda or se out of range); the relatedness matrix, its eigenvalues (below -1e-6 x the
  largest: flagged), the null-model lambda and mvLMM Vg/Ve (positive semi-definite) are
  checked too, and so is the numerical conditioning of each fit (covariates nearly
  collinear, or a phenotype with a large mean and a small spread: GEMMA's double-precision
  projections lose more than 8 digits, and every result of that fit is flagged; found by
  the high-precision tests). Counts at the end of the run on stderr and in the log
  (`## checks: 10,768 SNPs; ok 10,768; flagged 0; failed 0`); `-checks` also writes
  `prefix.checks.txt` (chr, rs, ps, status, reasons). Result files are unchanged.
* ML lambda at `-lmax` (v10a): the checks reason "lambda at bound" is split into
  "lambda at l_min" and "lambda at l_max", and a run whose null-model or per-SNP ML lambda
  is at `-lmax` (`-lmm 2/3/4/9`) ends with one note on stderr and in the log
  (`## checks: note: ML lambda at l_max (-lmax) for the null model and 19 of 20 SNPs. ...`).
  With a centred relatedness matrix and an intercept the ML likelihood can keep rising up to
  `-lmax`, so the LRT and score results are those at `-lmax`. A simulation study (v10a;
  n = 30-1,000, 500,000 null tests per setting and design) found the Wald test (`-lmm 1`, REML) closest
  to nominal in small samples (type I error at most 0.059 at 0.05), the LRT somewhat liberal
  (up to 0.071 at n = 30) and the score test conservative with less power; the manual
  section "Small samples: ML lambda at -lmax" gives the table and recommends `-lmm 1` for
  fewer than about 200 individuals. Result files are unchanged.
* Help text (v09): `-ksnps` and `-ldr` are no longer listed (never parsed: "unrecognized
  option"); the `-en` defaults are the code's (2 5 6 7, or 2 0 6 7 with `-ebv`; the help
  said 2 4 5 6 / 2 0 5 6). Every option in `gemma -h 1` to `-h 14` is now parsed (test).
* A covariate file whose columns are all constant (only the intercept) runs as without `-c`;
  it stopped with "input domain error" in `LUDecomp` (v09; found by the oracle's n = 5 case).
* Collinear covariates whose cross-product W'W is singular stop GEMMA with
  `ERROR: the covariates are collinear ...`, naming the redundant columns, instead of GSL's
  "invalid pointer" or "matrix is singular" (v09; error path only).
* Pre-flight checks: collinear covariates, naming the redundant columns (#306, #276, #175,
  #270); constant phenotypes, with the PLINK case/control hint for `.fam` files (#298);
  phenotype variance below 1e-6 (suggests rescaling); covariate, `-gxe` or weight files
  with fewer rows than the phenotype file; strongly correlated phenotypes in mvLMM (#252,
  #249); near-identical individuals in the relatedness matrix and rare SNPs in the
  standardized relatedness matrix (#72).
* `-loco all -loco-gk 2`: the per-chromosome relatedness matrices are standardised (as
  `-gk 2`) instead of centred (`-loco-gk 1`, the default, as `-gk 1`). Each chromosome's
  rows equal those of `-gk 2 -loco <chr>` followed by `-lmm -loco <chr> -k <prefix>.sXX.txt`
  (decision of 2026-12-20).
* `-nind` (a testing option that keeps the first N individuals) is applied to BIMBAM input
  only, as in 0.98.5; with `-bfile` it is ignored and a warning says so (also with
  `-loco all`). Results unchanged (decision of 2026-12-20).
* `-loco all`: leave-one-chromosome-out for every chromosome in one run (BIMBAM with `-a`,
  or PLINK). Each chromosome's relatedness matrix is (S - S_c)/(p - p_c) from per-SNP sums
  (as `-gk 1`), with one eigendecomposition per chromosome; one `.assoc.txt` and the
  per-chromosome null models in `<prefix>.loco.txt`. Chromosomes without tested SNPs are
  reported and skipped (#145). `-loco <chr>` for such a chromosome stops with an ERROR (see Fixes).
* mvLMM: warnings when the null estimate of Vg or Ve is nearly singular (smallest
  eigenvalue of its correlation matrix below 1e-6) and when there are not more analysed
  individuals than null-model parameters.
* A note with the number of SNPs whose allele1 is the major allele; the help text
  documents that `beta` is the effect per copy of allele1 (#240, #235, #248).
* All warnings are repeated in a summary at the end of the run and in the log.
* `-threads N`: the per-SNP tests (`-lmm`, `-loco`, `-gxe`, and multivariate `-lmm`) run in N OpenMP
  threads (default `OMP_NUM_THREADS`, else 1). Any N above 1 gives the same output; `-threads 1`
  uses the BLAS threads in the per-SNP tests too (as 0.98.5), so with one BLAS thread every N
  gives the same output (help text corrected in v09). Built
  with OpenMP when the compiler supports it (`make WITH_OPENMP=0` to disable).
  mvLMM: the n rank-1 updates of the EM step are no longer one BLAS call each, which
  serialised the threads on the OpenBLAS buffer lock (2x slower than one thread in the
  v05 benchmark); now 4.0x at 4 threads and 10% faster at 1 thread (n = 5,000).
* `-blas-threads N` (decision 8): number of OpenBLAS threads for the work outside the per-SNP
  tests (kinship, eigendecomposition, UtX, BSLMM); without it the environment's count is kept
  (`OPENBLAS_NUM_THREADS`, else OpenBLAS's default). `-threads` and the BLAS threads stay
  separate; inside the per-SNP tests BLAS runs in one thread when `-threads` > 1. GEMMA prints
  both counts at the start of a run (`## threads: per-SNP tests N (-threads), BLAS M (source)`);
  the log already has both (`threads`, `SNP threads`). BSLMM results depend on the BLAS count.
* Memory (v08): `-lmm` and multivariate `-lmm` free the relatedness matrix right after its
  eigendecomposition; the genotype blocks are no wider than the number of tested SNPs; BIMBAM
  text is converted in sub-blocks of a few hundred lines instead of holding a whole
  20,000-SNP block of raw lines. Same output.
* `-mem-limit SIZE` (v08): memory budget for the genotype blocks of `-lmm`, multivariate
  `-lmm` and `-loco all` (e.g. `8G`, `512M`; a plain number is GB). Block =
  (SIZE - 2 n^2 x 8 bytes) / (2 n x 8) SNPs, at most 20,000; without it the blocks get
  2 GB, so the block stays 20,000 SNPs up to n = 6,710. Results do not depend on the block.
  The log records it (`genotype block`).
* `-kbin` (v08): `-gk` writes the relatedness matrix as a binary file (`prefix.cXX.bin` /
  `prefix.sXX.bin`: exact doubles, lower triangle, 4 n^2 bytes or about a quarter of the
  text file (mouse_hs1940, n = 1,940: 15.1 MB vs 55.6 MB), no
  parsing); `-k` reads text or binary files. Results with a binary K can differ from those
  with the text K in the last digits (the text has 10 significant digits). Text stays the
  default.
* `-n-each COLS` (v08, needs Xiang's approval): univariate `-lmm 1/2/3/4` for many phenotypes
  in one run (`-n-each 1-100`; lists and ranges). The genotypes are read, K eigen-decomposed
  and UtX computed once; each phenotype gets its own null model and tests and its own
  `prefix.p<col>.assoc.txt`, byte-identical to a run with `-n <col>`; `prefix.pheno_null.txt`
  has the null models. The names are the same for one listed column (`-n-each 3` writes
  `prefix.p3.assoc.txt` and `prefix.pheno_null.txt`; fixed in v10c, earlier 1.0 development
  builds wrote `prefix.assoc.txt`). The phenotypes must have the same missing individuals. `-n 1 2`
  stays the multivariate LMM.
* `--help [topic]` and `--version`.

### Code

* Unused `Calcab`/`ab` code and `e_mode` removed from the univariate LMM (#94).
* `src/version.h` is generated from `VERSION` (1.0.0).
* `src/checks.cpp` (output checks), `src/lmm_each.cpp` (`-n-each`), `src/loco.cpp`
  (`-loco all`), `src/vcf.cpp` (VCF/BCF, optional htslib), `src/timing.h` (processor and
  wall-clock time), `src/widv.cpp` (residual weights).

### Testing and CI

* CI: GitHub Actions on Ubuntu (gcc, clang) and macOS arm64 (macos-15), on every pull
  request, with golden tests at 1 and 4 BLAS threads; Travis removed. Node 24 versions of
  `actions/checkout` and `actions/upload-artifact`.
* Golden-output tests against 0.98.5 (`make golden-check`): 67 cases (65 with 0.98.5
  references or deliberate changes recorded in `test/golden/CHANGES.md`, 2 new `-widv`
  cases with references from the fixed build), tolerance
  1e-10 + 1e-6 |ref| or one unit in the last printed digit; thread rules for BSLMM, mvLMM
  and the lambda columns (`test/golden/README.md`).
* Regression tests for every fixed issue (`make regression-check`; 47 test files, including
  `test_doc_paths.py`: every repository path the manual and the docs site name exists).
* High-precision reference (`test/oracle`, `make oracle-check`, v09/v10a): the univariate
  LMM recomputed in 50-digit arithmetic (mpmath) for 24 small cases, including
  ill-conditioned, tiny-sample, weighted (`-widv`) and two-maxima cases. GEMMA's lambda must
  lie in the interval where the likelihood is within 1e-6 of its maximum; se and p within
  2e-5 relative, beta within 1e-4 relative plus 1e-5 of its se, log-likelihoods within
  1e-6; results the output checks flag are allowed to miss.
* Benchmarks on simulated data (`make bench`, `test/bench/`).
* Unit tests: vendored Catch2 v2.13.10 single header (`contrib/catch2-2.13.10/`, Boost
  licence) replaces Catch 1.9.7, which no longer compiles with glibc >= 2.34; `make check`
  no longer needs a system Catch (offline/package builds).
* `test/dev_tests.rb` uses `Minitest::Test` (the `MiniTest` alias is gone in minitest >= 5.19).
* `make check` fails when a ruby integration test (`test/dev_tests.rb`) fails; their output
  was piped into `tee`, which hid the exit status. The ruby step is the new target
  `make ruby-check` (output also in `dev_test.log`).
* Start-up warning for a known OpenBLAS 0.3.34 bug: on AMD CPUs with AVX-512 (Zen 4/5), forcing
  a kernel without AVX-512 through `OPENBLAS_CORETYPE` crashes OpenBLAS' matrix products;
  workarounds in INSTALL.md (Known issues).

### Documentation

* README: GEMMA is maintained in this repository; support questions go to GitHub
  Discussions; which test to use for small samples.
* Manual for 1.0 (`doc/manual.pdf`, sources `doc/manual.tex` and `doc/manual-1.0/`): what
  is new, a practical guide (choosing the test, small samples and ML lambda at `-lmax`,
  threads, memory, LOCO, many phenotypes, residual weights, VCF, output checks, BSLMM
  reproducibility), a complete options and output reference checked against the help
  text, an FAQ, a migration guide from 0.98.5, and the testing chapter. Example outputs
  are produced by `doc/examples/run_examples.sh` on the release build.
* Manual and FAQ: the multivariate LMM in small samples (failed fits below about 200
  individuals, a liberal LRT among the finished runs; use the Wald test), and the GSL
  messages "output range error" / "input domain error" in `LUDecomp` that such runs end with.
* The simulation studies behind the small-sample advice, with their scripts, in
  `doc/dev/studies/` (`ml_bound_v10a.csv`, `ml_contrast_v10b.csv`, `conditioning_v10b.csv`;
  simulated data only).
* Developer documents in `doc/dev/` (roadmap, issue triage, environment, Slurm scripts,
  simulation studies).

## ChangeLog v0.98.6 (2021/--/--)

* Added github-CI: https://github.com/genetics-statistics/GEMMA/actions
* Removed travis-CI because it won't connect for some reason

## ChangeLog v0.98.5 (2021/08/25)

* Changed banner to show 'Copyright (C) 2012–2021, Xiang Zhou, Pjotr Prins and team'
* Fixed tests for new Debian stable release - mostly roundoff confusion
* Documented `-lmm 9` which adds additive effect to `-lmm 2`
* Fix of GSL ERROR: function value is not finite in brent.c at line 202 errno 9, see #210
* Added profiler support in Guix profile and make file. Profiling issue #243
* Added new test suite to replace shunit2 scripts - should make it more robust for different architectures, see github issues #242 and #247.
* Fixed iter could go out of bounds in CalcLambda, see 43bbfda6253d1c5b88cb4ef5c092eb8be716592f
* Make sure P_yy=0 does not fail

MD5SUM of static binary:

    f5e90535ff6a36867dcb5f6b0fb24135  gemma-0.98.5

## ChangeLog v0.98.4 (2021/01/29)

Maintenance release

* Fix error on free with randomizer that segfaulted, see #239
* Moved travis-ci.org to travis-ci.com
* GEMMA builds on ARM and other architectures, see #189 and https://buildd.debian.org/status/package.php?p=gemma (thanks @tillea)
* Fixed static build with 00480e8549987b6cae7100b28bcead2a2d501177 - requires gfortran path for OpenBLAS
* Updated README's and Manual
* Added `-lmm 9` switch which shows ~beta/se~ with ~lmle~ and ~plrt~, see #237

## ChangeLog v0.98.3 (2020/11/28)

Maintenance release

* Fix Travis build with gcc 5.5 (OpenBLAS related round-offs)
* Fix Travis build on OSX (brew related)
* GEMMA installs on FreeBSD (thanks @outpaddling)
* Added github issue templates to ascertain the github issue
  tracker is only used for reporting bugs
* Added more debug output creating the GRM
* Remove info on the floating point version (gemmaf).
* Sane randomization handling: GEMMA now honours the -seed option
  (mostly for bslmm). It also allows GSL_RNG_SEED and GSL_RNG_TYPE to
  be used. See the
  [docs](https://www.gnu.org/software/gsl/doc/html/rng.html).
* The tests now use a fixed seed for the randomizer

A docker binary that runs on Linux, MaxOS and Windows was made available
(gemma-0.98.3-AMD64-Guix-docker-release.tgz; the download link has been removed).

After loading the image into Docker, run with something like

    docker run -w /run -v ${PWD}:/run ed5bf7499691 gemma -gk -bfile example/mouse_hs1940


## ChangeLog v0.98.2 (2019/05/28)

GCC 10.1 fix release

* Fix build on gcc 10.1 (mostly BLAS include files)
* Removed Eigenlib dependencies and modifed test results to match openblas output
* Also tested with guix gcc-toolchain@8.4.0 gdb gsl openblas zlib bash ld-wrapper perl vim which

## ChangeLog v0.98.1 (2018/12/10)

Bug fix release

* Fixes regression on Plink analysis with missing data #188 (thank you @voichek)

To install the image, download and

```sh
md5sum gemma-0.98.1.gz
8e7eda8091e4c4e587d91cf9d94ed147  gemma-0.98.1.gz
gzip -d gemma-0.98.1.gz
chmod a+x gemma-0.98.1
./gemma-0.98.1

GEMMA 0.98.1 (2018-12-10) by Xiang Zhou and team (C) 2012-2018

type ./gemma -h [num] for detailed help
```

The binary images were reproducibly built on x86_64 with

```sh
Generation 1    Nov 03 2018 12:30:38    (current)
  guix ff34941
    repository URL: https://git.savannah.gnu.org/git/guix.git
    commit: ff349415b27cc764fd7168ef35ca76c3b8b05889

guix environment -C guix --ad-hoc gcc gdb gfortran:lib gsl eigen openblas zlib bash ld-wrapper perl
make clean && make -j 16 && make fast-check
for x in `ldd bin/gemma|cut -d ' ' -f 3` ; do realpath $x ; done
/gnu/store/kf8pva0pgwg6yrcpa52iri293j8fc56q-gsl-2.5/lib/libgsl.so.23.1.0
/gnu/store/fxiwj2wpp11sif613axdax7gmwzsg6kp-zlib-1.2.11/lib/libz.so.1.2.11
/gnu/store/zpm494j02m6snmvcjxcdqxkgwx43nkmj-openblas-0.3.2/lib/libopenblasp-r0.3.2.so
/gnu/store/4ik1aw34nxs4372xlimvnaq2ilhclwpw-gfortran-8.2.0-lib/lib/libgfortran.so.5.0.0
/gnu/store/bmaxmigwnlbdpls20px2ipq1fll36ncd-gcc-8.2.0-lib/lib/libquadmath.so.0.0.0
/gnu/store/bmaxmigwnlbdpls20px2ipq1fll36ncd-gcc-8.2.0-lib/lib/libstdc++.so.6.0.25
/gnu/store/l4lr0f5cjd0nbsaaf8b5dmcw1a1yypr3-glibc-2.27/lib/libm-2.27.so
/gnu/store/bmaxmigwnlbdpls20px2ipq1fll36ncd-gcc-8.2.0-lib/lib/libgcc_s.so.1
/gnu/store/l4lr0f5cjd0nbsaaf8b5dmcw1a1yypr3-glibc-2.27/lib/libpthread-2.27.so
/gnu/store/l4lr0f5cjd0nbsaaf8b5dmcw1a1yypr3-glibc-2.27/lib/libc-2.27.so
/gnu/store/1yym4xrvnlsvcnbzgxy967cg6dlb19gq-gfortran-5.5.0-lib/lib/libgfortran.so.3.0.0

# build static image
make clean && make WITH_GFORTRAN=1 static -j 16 && make check
```

## ChangeLog v0.98 (2018/09/28)

With the v0.98 release GEMMA has stabilized, is faster than ever, and
contains extensive error checking. This release contains quite a few
bug fixes, hardware-based floating point checking and speedups.

* GEMMA is faster than ever #136
* Fixes log standing 'GSL ERROR: matrix is singular in lu.c at line
  266' mvlmm regression with correlated phenotypes #179 with
  https://github.com/genetics-statistics/GEMMA/commit/99527865c00b74a3a48daa2e1e5eb7c71bd861b5 -
  (thank you @HannahVMeyer and @xiangzhou)
* Adds x86 hardware based floating point error checking #161, see 70f419673d5d3e49a3eada70c70c2d284b502d7b
* Provide a static release of GEMMA again for Linux #162
* Fixes clang++ build on MacOS #160
* Enforce failed for 0.00 in src/io.cpp at line 1431 in BimbamKin #149
* -no-check is default now
* Force SIGINT on error so debuggers can get a stack trace
* Improved CalcPab functions to not break on division by zero
  https://github.com/genetics-statistics/GEMMA/commit/8010061e8af476d66a0ca6fb6d509b36acdb9b9a
  (thank you @xiangzhou)
* Add Windows MingW compilation support (thanks @DannyArends)
* Fully utilizing GNU Guix containers for a build system (see INSTALL.md)
* Updated manual by @xiangzhou)

Note: This is the last purely C/C++ compilable release because we are
integrating faster-lmm-d code for new functionality in the next
version. Also we are working on a Python and R interface.

To install the image, download and

```sh
md5sum gemma-0.98.gz
875cde6d37fb96014356b15dc77ebf93  gemma-0.98.gz
gzip -d gemma-0.98.gz
chmod a+x gemma-0.98
./gemma-0.98

GEMMA 0.98 (2018-09-28) by Xiang Zhou and team (C) 2012-2018

type ./gemma -h [num] for detailed help
```

The binary images were reproducibly built on x86_64 with

```sh
guix pull -l
Generation 4    Sep 25 2018 10:16:39    (current)
  guix 932839f
    repository URL: https://git.savannah.gnu.org/git/guix.git
    branch: origin/master
    commit: 932839ff124ff3b0dd3070914fb1c5beec69bf32

guix environment -C guix --ad-hoc gcc gdb gfortran:lib gsl eigen openblas zlib bash ld-wrapper perl
make clean && make -j 16 && make fast-check
for x in `ldd bin/gemma|cut -d ' ' -f 3` ; do realpath $x ; done
  /gnu/store/kf8pva0pgwg6yrcpa52iri293j8fc56q-gsl-2.5/lib/libgsl.so.23.1.0
  /gnu/store/fxiwj2wpp11sif613axdax7gmwzsg6kp-zlib-1.2.11/lib/libz.so.1.2.11
  /gnu/store/zpm494j02m6snmvcjxcdqxkgwx43nkmj-openblas-0.3.2/lib/libopenblasp-r0.3.2.so
  /gnu/store/4ik1aw34nxs4372xlimvnaq2ilhclwpw-gfortran-8.2.0-lib/lib/libgfortran.so.5.0.0
  /gnu/store/bmaxmigwnlbdpls20px2ipq1fll36ncd-gcc-8.2.0-lib/lib/libquadmath.so.0.0.0
  /gnu/store/bmaxmigwnlbdpls20px2ipq1fll36ncd-gcc-8.2.0-lib/lib/libstdc++.so.6.0.25
  /gnu/store/l4lr0f5cjd0nbsaaf8b5dmcw1a1yypr3-glibc-2.27/lib/libm-2.27.so
  /gnu/store/bmaxmigwnlbdpls20px2ipq1fll36ncd-gcc-8.2.0-lib/lib/libgcc_s.so.1
  /gnu/store/l4lr0f5cjd0nbsaaf8b5dmcw1a1yypr3-glibc-2.27/lib/libpthread-2.27.so
  /gnu/store/l4lr0f5cjd0nbsaaf8b5dmcw1a1yypr3-glibc-2.27/lib/libc-2.27.so
  /gnu/store/1yym4xrvnlsvcnbzgxy967cg6dlb19gq-gfortran-5.5.0-lib/lib/libgfortran.so.3.0.0

# build static image
make clean && make FORCE_STATIC=1 -j 16 && make check
```


## ChangeLog v0.97 (2017/12/19)

This is a massive bug fix release with many improvements.

### Speedup of GEMMA by using optimized OpenBlas

* Binary release with OpenBlas optimization for generic x86_64 and for Intel Haswell
* Dropped using standard lapack and gslcblas libs
* Fixed NaN bug with GSL2 and made recent libraries the default
* Minimized use of Eigenlib libraries (single threaded and slow compilation)
* -legacy switch provides v0.96 behaviour (incl. eigenlib)

### Added Leave One Chromosome Out (LOCO) support for Bimbam (K and LMM)

* See 449d882a3b33ef81ef4f0127c3932b01fa796dbb
* -snps [filename] option allow selecting a subset of SNPs for analysis
* -loco [chr] option for K and LMM computations
* added [gemma-wrapper](https://github.com/genetics-statistics/gemma-wrapper) to make using LOCO easy
* LOCO examples in https://github.com/genetics-statistics/GEMMA/blob/master/test/dev_test_suite.sh

### Added checks for matrices

* #72 and #45 implements
  1. Fail if K has negative eigen values
  2. Fail if K is not symmetric
  3. Fail if K is not positive definite
  4. Warn in eigen values are very small
  5. Warn if K is ill conditioned
* Check for NaN values

### Added test framework and unit tests

* Added integration and unit tests, as well as
  Travis-CI support
* Improved debug information and testing of input files

### Other

* #81 printing out beta and se(beta) under -lmm 2 as well as logl_H1
* Improved README and INSTALL docs
* Added support info and code of conduct
* Reformatted the full source tree with 3935ba39d30666dd7d4a831155631847c77b70c4
* Merged LMM computation for Plink and Bimbam formats
* Fixed progressbar issues
* #46 removed support for Oxford format
* Got rid of all compiler warnings
* Updated copyright banner, info and license information for included software
* Started a [discussion list](https://groups.google.com/forum/#!forum/gemma-discussion)

See also [commits](https://github.com/genetics-statistics/GEMMA/commits/master).

## GEMMA 0.96.0

+ First stable release.

## GEMMA 0.95.2

+ Resolved Issue #36.

## GEMMA 0.95.1

+ Created first release of GEMMA 0.95a following request in Issue #33.

## GEMMA 0.94.1

+ Fixed a bug (the predict option for multiple phenotype imputation
was not recoginzed with PLINK files).

## GEMMA 0.94.0

+ Implemented the multivariate linear mixed model.

## GEMMA 0.93

+ Implemented the Bayesian sparse linear mixed model.

## GEMMA 0.92

+ Fixed a few typos.

+ Now allows for missing values in the covariates file.

+ Included REMLE estimate for lambda in the output .log file.

+ Added small GWAS example dataset

+ Added detailed user manual.

## GEMMA 0.91

+ Fixed a bug (BIMBAM annotation file not recognized).

## GEMMA 0.90

+ Initial pre-release.

See also https://github.com/genetics-statistics/GEMMA/releases
