# GEMMA: instructions for Claude Code

GEMMA (Genome-wide Efficient Mixed Model Association) is Xiang Zhou's software for linear
mixed models in GWAS. This repository (`genetics-statistics/GEMMA`) is the main, actively
maintained version. PanGEMMA is a separate project by Pjotr Prins: do not modify it, port
code from it, or refer users to it unless Xiang asks.

**Goal:** release GEMMA 1.0, a modernised, faster, easier-to-use GEMMA, with every open
issue addressed. Work plan: `doc/dev/ROADMAP.md`. Issue queue: `doc/dev/ISSUE_TRIAGE.md`.
Work arrives as `HANDOFF_gemma_<version>.md` files, one per phase or part of a phase; the
current handoff defines the scope and the stopping point of a session.

## Decisions already made by Xiang (do not ask again)

1. **Backward compatibility.** All existing flags, input formats, output file names and
   output columns keep working unchanged. New behaviour is opt-in through new flags.
2. **Numerical reproducibility.** Every change reproduces v0.98.5 results within the
   tolerance below on the golden tests. Only deliberate bug fixes may change results; each
   such change is recorded in `test/golden/CHANGES.md` and `RELEASE-NOTES.md` with the
   issue number and Xiang's approval.
3. **Version.** The next release is GEMMA 1.0.
4. **README.** Remove the "development has moved to PanGEMMA" note. GEMMA is maintained here.
5. **Scope of 1.0.** Bug fixes, speed, CI, documentation, plus: multithreading; VCF/BCF,
   BGEN and PLINK 2 (pgen) input; built-in LOCO. **R and Python** (2027-01-01, v14): for
   1.1 an R package (`R-package/`) that compiles GEMMA's own C++ via Rcpp (not a
   rewrite, not a wrapper around the binary), for smaller data (LMM and especially
   BSLMM); library layer first (`src/gemma_api.h`); GitHub + R-universe first, CRAN
   later; cite, do not reuse, CRAN `gemma2`. Python (pybind11) after the R package.
   R package (2027-01-02, v14b): name `gemma`; functions `gemma_kinship()`,
   `gemma_lmm()`, `gemma_bslmm()`, `predict()`, `gemma_geno()`; CI publishes the
   self-contained package from master to the orphan branch `r-package`, which
   R-universe builds; `R (>= 4.0)` only while a CI job on R 4.0 passes; authors as in
   `R-package/DESCRIPTION` (2027-01-03: Xiang `aut, cre, cph`; Zenodo names `ctb`;
   other copyright holders named in the `src/` headers `ctb, cph`; vendored code
   `cph`, `inst/COPYRIGHTS`). The Python package needs a name other than `gemma` on PyPI.
6. **Golden references** (2026-12-16): at most 20 MB gzipped in the repo. Association,
   BSLMM, VC and filtered log files in full; kinship and eigenvector matrices as a
   deterministic summary (dimensions, trace, sum, Frobenius norm, max |entry|, fixed
   row/column subsample) or on `-nind`/`-snps` subsets. Eigenvalues compared directly;
   eigenvectors only after fixing each column's sign (or via U·diag(D)·Uᵀ).
7. **Tooling** (2026-12-16): Catch2 v2.13.10 single header vendored in `contrib/` (no
   download in CI, so offline package builds work). The old stale/support bots are not
   activated (deleted); questions go to GitHub Discussions (enabled).
8. **Repository settings** (2026-12-16): ruleset on `master`: PR required (0 approvals),
   squash merges only, no force pushes or deletions. Required status checks are added by
   Xiang once the new CI has run.
9. **BSLMM and threads** (2026-12-16, v02): MCMC output depends on floating-point results
   through the accept/reject step, so BSLMM cases (`-bslmm 1/2/3`) are compared exactly
   at 1 BLAS thread only; at more threads they run (crash check) but are not compared.
   For users: BSLMM results are reproducible with the same `-seed`, the same number
   of BLAS threads and the same OpenBLAS build on the same CPU type (decision 16).
10. **mvLMM and threads** (2026-12-16, v02): at more than 1 thread, mvLMM association
    columns use relative tolerance 1e-5 (per-SNP optimiser convergence precision).
    1-thread comparisons are unchanged.
11. **Printed precision** (2026-12-16, v02): a numeric value also passes if it differs
    from the reference by at most one unit in the last printed digit of the reference
    token (`6.345426e-01`: 1e-7), at every thread count.
12. **Uninitialised log values** (2026-12-16, v02) are fixed in 1.0: `ns_test` prints 0
    in `-vc` runs without genotypes; the BSLMM null-model `vg`/`ve` lines print `nan`
    (lines kept). Their keys then leave the `ignore` column of `test/golden/cases.tsv`.
13. **λ and threads** (2026-12-17, v04): at more than 1 thread, the `l_mle` and `l_remle`
    columns of LMM/GxE `*.assoc.txt` use relative tolerance 1e-3 (the likelihood can be
    flat in λ). Everything else and all 1-thread comparisons are unchanged.
14. **mvLMM golden case** (2026-12-17, v04): the 3-trait case uses a well-conditioned
    trait combination; the old degenerate input is a regression test for a warning.
15. **λ absolute tolerance** (2026-12-18, v06): the `l_mle` and `l_remle` columns of
    LMM/GxE `*.assoc.txt` also pass when |new − ref| ≤ 1e-6 (one tenth of l_min), at
    every thread count and platform. The rtol 1e-3 rule of decision 13 stays.
16. **MCMC cases across toolchains** (2026-12-20, v07): BSLMM chains depend on the
    OpenBLAS kernel/library (CPU model), not only on the thread count. `bslmm1_mouse`,
    `bslmm1_mouse_k`, `bslmm3_mouse` and `predict1_mouse` are compared exactly only with
    `GEMMA_GOLDEN_REFERENCE=1` (Bouchet `envs/gemma-dev`, 1 BLAS thread); elsewhere they
    get the summary checks of `test/golden/mcmc_rules.tsv` (linear BSLMM: chain columns
    exact, pve/pge means within 0.01, breeding values r >= 0.995; prediction r >= 0.995;
    probit bslmm3: structure, NA rows, finite values, [0, 1] ranges only). `bslmm2_mouse`
    stays exact everywhere.

## Codebase map (master de2ecca, 1.0.1-dev)

| Path | Contents |
|---|---|
| `src/gemma.cpp` (152 KB) | Command-line parsing, help text (`-h 1` to `-h 14`), dispatch to analyses |
| `src/main.cpp` | Entry point; `--help`, `--version` |
| `src/param.cpp/.h` | Parameters, checks, SNP/individual filtering (`CheckParam`, `ProcessCvtPhen`), filter report |
| `src/gemma_io.cpp/.h` | Readers/writers: BIMBAM, PLINK, phenotype, covariate, annotation, kinship |
| `src/geno_reader.cpp/.h` | Streaming genotype-block interface (BIMBAM and PLINK), parallel decoding |
| `src/vcf.cpp/.h` | `-vcf` VCF/BCF input via htslib (optional, `make WITH_HTSLIB=1`) |
| `src/pgen.cpp/.h` | `-pfile` PLINK 2 input via vendored pgenlib (optional, `make WITH_PGEN=1`) |
| `src/checks.cpp/.h` | Pre-flight checks and output checks (`-checks`, `## checks:` lines) |
| `src/lmm.cpp/.h` | Univariate LMM (Zhou & Stephens 2012): eigendecomposition, λ optimisation (Brent/Newton), Wald/LRT/score tests, `-gxe`, threaded per-SNP loop |
| `src/loco.cpp/.h` | `-loco all` (per-chromosome K from partial sums) |
| `src/lmm_each.cpp/.h` | `-n-each` (one univariate LMM per phenotype column) |
| `src/precise_cov.cpp/.h` | `-precise-cov` |
| `src/widv.cpp/.h` | `-widv` residual weights (whitened rotation) |
| `src/mvlmm.cpp/.h` (167 KB) | Multivariate LMM (Zhou & Stephens 2014) |
| `src/bslmm.cpp`, `bslmmdap.cpp` | BSLMM MCMC (Zhou, Carbonetto & Stephens 2013) |
| `src/vc.cpp/.h` | Variance components: HE regression, REML AI, MQS with summary statistics (Zhou 2017) |
| `src/lm.cpp`, `logistic.cpp`, `prdt.cpp`, `ldr.cpp`, `varcov.cpp` | Linear model, logistic, prediction, LDR (not reachable from the CLI), LD/var-cov |
| `src/mathfunc.cpp`, `lapack.cpp`, `fastblas.cpp` | Numerical helpers (`safe_sqrt`, BLAS/LAPACK wrappers, int32-safe blocked products) |
| `src/debug.cpp/.h` | `enforce` macros, `ERROR:`/warning messages, end-of-run warning summary |
| `src/gzstream.*` | gzip stream reading (LGPL, vendored) |
| `src/gemma_api.*`, `gemma_error.*`, `gemma_log.*`, `gemma_memfs.*`, `gemma_results.h`, `cblas_shim.cpp` | Library layer (1.1): in-process runs, errors as `gemma::Error`, logging sink, in-memory inputs, results as data, CBLAS over a Fortran BLAS |
| `R-package/` | R package (Rcpp glue `src/gemma_r.cpp`, R code, tests, vignette); `make rpkg` copies `src/` in and builds the tarball |
| `contrib/` | Catch2 v2.13.10, pgenlib (plink-ng, LGPL-3), shunit2 |
| `test/golden/` | Golden harness: `cases.tsv`, `expected/` (v0.98.5 references), `CHANGES.md` (deliberate changes), `compare.py`, `run.py`, thread/MCMC rules, `vcf_golden.py`, `pgen_golden.py`, `thread_identity.py` |
| `test/regression/` | Python regression tests, one module per issue or feature (`make regression-check`) |
| `test/oracle/` | High-precision reference values (`make oracle-check`) |
| `test/src/`, `test/dev_tests.rb` | Catch2 unit tests and Ruby integration tests (`make check`) |
| `test/bench/` | Benchmark simulation and driver (`make bench`) |
| `test/data/` | Fixtures (issues 26, 188, 243, correlated phenotypes, pgen, ...) |
| `example/` | mouse_hs1940 (BIMBAM + PLINK), BXD, HLC |
| `Makefile` | GSL 2.x, OpenBLAS, zlib; `-std=gnu++11`; targets `release`, `debug`, `static`, `check`, `golden-check`, `regression-check`, `oracle-check`, `bench`; options `WITH_HTSLIB=1`, `WITH_PGEN=1`, `WITH_OPENMP=0`, `TESTING=1` |
| `.github/workflows/ci.yml` | CI: ubuntu-gcc, ubuntu-clang, macOS arm64; golden-4threads; vcf-htslib; pgen |
| `.github/workflows/manual.yml` | Renders the Quarto manual and publishes it to GitHub Pages |
| `doc/manual/` | User manual (Quarto book, `*.qmd`); online at https://genetics-statistics.github.io/GEMMA/manual/ |
| `doc/manual.pdf` | PDF of the manual |
| `doc/dev/` | ROADMAP, ISSUE_TRIAGE, CI notes, `push_prs.sh`, `check_doc_paths.py`, `studies/` (simulation tables) |

## Non-negotiable rules

**Golden tests before any change to `src/`.** Phase 0 builds a golden-output harness from
the v0.98.5 code (commit ce5e778). No PR that changes `src/` merges unless
`make golden-check` passes.

**Tolerance.** Rows and row order must match exactly; string and integer columns must
match exactly. Numeric columns: `|new − ref| ≤ 1e-10 + 1e-6·|ref|`, or at most one unit
in the last printed digit of the reference token (decision 11; not applied to
integer-form tokens or to scientific tokens with a zero mantissa). `nan` must match
`nan`. Columns are compared by name, and a missing or renamed column is a hard failure,
never a skip. BSLMM with a fixed `-seed` must give identical output at 1 BLAS thread as
long as the sequence of random-number calls is unchanged; any change that alters RNG
consumption needs Xiang's approval and a documented looser comparison of posterior
summaries (decision 16: exact only on the reference toolchain). Thread rules (decisions 9, 10, 13 and 15) live in `test/golden/thread_rules.tsv`
(by mode, not by case): at more than 1 BLAS thread, BSLMM cases and the cases that read
their outputs run without comparison, mvLMM `*.assoc.txt` use relative tolerance
1e-5, and the LMM/GxE `l_mle`/`l_remle` columns use 1e-3; at every thread count those
two λ columns also pass when |new − ref| ≤ 1e-6. Log files are compared on their numeric lines except the build, version, BLAS,
date and timing keys (exact list `LOG_IGNORE_KEYS` in `test/golden/compare.py`). Any
other difference above tolerance, including a new thread-count dependence, is reported
to Xiang; never loosen the tolerance on your own.

**Threads must not change results.** Per-SNP parallel loops give output identical to
the single-threaded run, in the same row order. Parallel reductions (e.g. kinship) use a
fixed block order so results are within tolerance for any thread count. Golden tests run
with 1 and 4 threads.

**Small, single-purpose PRs.** One issue or one coherent change per PR. Never mix
reformatting or refactoring with behaviour changes. A refactor PR must pass the golden
tests unchanged.

**Bug fixes are test-first.** Commit a failing regression test (minimal synthetic fixture),
then the fix. Use `Fixes #NNN` in the PR body.

**Statistical changes need Xiang.** Label the PR `needs-xiang` and do not merge it
without his approval if it touches: likelihoods, optimisers or their settings, test
statistics, estimators, defaults, RNG usage, or any change to golden outputs. Write the
math in the PR description. Items already known to need this: #308, #309, #94, #292,
PR #269, the built-in LOCO design, and any optimiser change in mvLMM.

**Dependencies.** No new required dependencies. New input formats are optional at build
time (e.g. `make WITH_HTSLIB=1`) or use small vendored libraries with GPL-3-compatible
licences, recorded in `LICENSE`/`README`. The `Makefile` must keep working because
Debian, Guix and Bioconda build with it.

**GitHub etiquette.** Do not push to `master`; open PRs (or queue them, see below). Do not
comment on or close issues until Xiang has approved the reply batch in `ISSUE_TRIAGE.md`
section 4. Before posting any reply, verify every technical claim against the source
code. Never commit user data from issues unless it is small, already public, and needed
for a regression test; prefer synthetic fixtures.

**Merge policy.** Xiang merges all PRs.
Low-risk auto-merge: **off**. *(If Xiang changes this to "on", Claude Code may merge PRs
that touch only `doc/`, `.github/`, `test/` or `README.md` once CI is green.)*

**Keep records current.** Add every user-visible change to the unreleased section at
the top of `RELEASE-NOTES.md` (now `## ChangeLog v1.1.0 (unreleased)`). Tick boxes in `ROADMAP.md` as
items land (in the PR that lands them).

## Running on Bouchet (Yale YCRC)

### Layout

Everything for this project lives under one folder, and sessions start there, so the YCRC
module (which only exposes the working directory) can see all of it.

| What | Path (relative to the project folder) |
|---|---|
| Project folder (start sessions here) | `~/project_pi_xz735/xz735/claude_work/gemma/` |
| Handoffs from Xiang | `HANDOFF_gemma_<version>.md` |
| Git clone | `GEMMA/` |
| Session state, dated entries | `PROJECT_STATUS.md` |
| Log of files created outside git | `CHANGES_gemma.md` |
| Job runs (one folder per run, never reused) | `runs/<tag>/` |
| Return zips for Xiang | `returns/return_gemma_<version>.zip` |
| Conda environment | `envs/gemma-dev` (+ `envs/gemma-dev.export.yml`) |
| Simulated benchmark data | `data/bench/` |

Scratch (`palmer_scratch`) is purged after 30 days; use it only for regenerable
intermediates and copy anything needed into project space.

### Where work runs

- **Agent session** (1 CPU, 8 GB): editing, `git`, reading files, incremental builds after
  small changes, a single GEMMA run on the example data, unit tests. Anything over about
  5 CPU-minutes goes to a job.
- **`devel`** (dev runs ≤ 2 h, ≤ 4 CPU / 60 GB): clean builds, `make check`,
  `make golden-check`, sanitizer builds. The QOS allows **one submitted job per user
  across all of Xiang's sessions** (other projects use it too). Check
  `squeue --me -p devel -h` once before submitting; if a job is already there, submit to
  `day` with a small request instead (e.g. `-c 4 --mem=16G -t 01:00:00`).
- **`day`**: benchmarks and thread-scaling tests. Throttle arrays with `%8`.
- Size `--time` and `--mem` at about 2× what `sacct` reported for the dev run.
- Job scripts live in `GEMMA/doc/dev/slurm/` and activate
  the project's `envs/gemma-dev` by absolute path.

### Job discipline

- **Freeze what a job runs.** At submission, build from a snapshot of a specific commit
  (`git archive <sha>` into `runs/<tag>/src/`) or copy the binary to
  `runs/<tag>/gemma_<shortsha>`, and copy the scripts into `runs/<tag>/`. Jobs never
  read the live working tree, because you keep editing it.
- **No polling.** After submitting, also submit
  `sbatch --dependency=afterany:<ids>` that writes `runs/<tag>/STATUS_<tag>.txt` (state,
  exit codes, `sacct` runtime and memory, pass/fail summary). Then continue with other
  independent work and read the STATUS file when you need the result. If nothing
  independent is left, record the job IDs in `PROJECT_STATUS.md` and stop. Never leave
  the session watching `squeue`; maintenance reservations can hold jobs for days.
- **Dev mode first for anything heavy.** Benchmarks and long runs start at the smallest
  size; report runtime and memory from `sacct`, then stop and ask Xiang before scaling up.
- **Failures don't abort a run.** Test/benchmark drivers skip a failed case, write tables
  incrementally, and keep the `.out`/`.err` of every failure.
- **Never overwrite.** Run tags and return versions are numeric (`v01`, `v02`, …; parts as
  `v03_bench`). Never distinguish two tags by letter case only (Xiang's files sync to a
  case-insensitive filesystem).
- **Data rules.** Commercial coding agents are approved for low-risk data only. Use only
  GEMMA's public example data, data attached to public GitHub issues, and simulated data.
  Never read UKB, All of Us, MVP or any other individual-level data on the cluster.
- Large downloads run as jobs, not in the agent session.

### GitHub from inside the YCRC module

The module hides SSH keys and strips token environment variables. Cloning and fetching
the public repo over HTTPS works without credentials (including
`git fetch origin pull/<n>/head:pr-<n>`), and issues can be read through the public
GitHub API. Pushing and `gh` will probably not work: test once with
`git push --dry-run origin HEAD` and `gh auth status`. If pushing fails, commit to local
branches and queue each PR as a file in `GEMMA/pr-queue/` (excluded from git via
`.git/info/exclude`): line 1 `branch: <name>`, line 2 `title: <title>`, line 3
`labels: <comma-separated or empty>`, optional line 4 `base: <branch>` (default
`master`; for stacked PRs the parent PR's branch), a blank line, then the PR body.
Stacked PRs are merged with merge commits; head branches are deleted automatically, so
GitHub retargets the children. The script updates existing remote branches with
`--force-with-lease`; for a PR that already exists it updates the base, replaces the body
with the queue file's body and adds the labels, so a queue file can also carry an updated
description. Xiang runs
`doc/dev/push_prs.sh` from a normal shell to push them all and open the PRs.

### Session records

- At the end of every session, add a dated entry to `PROJECT_STATUS.md`: what was done,
  branches and queued PRs, running job IDs, what is next, decisions waiting for Xiang.
- Log every file created outside git (environments, data, runs, returns) in
  `CHANGES_gemma.md`.
- At the end of each handoff, build `returns/return_gemma_<version>.zip` as the handoff
  specifies: `REPORT_<version>.md` (numbers first, then caveats), CSV tables, STATUS files,
  logs of every failed job, `CHANGES_gemma.md`, the list of branches/PRs, and the
  environment export.
- Claude Code keys history by absolute path; each handoff is self-contained, so start a
  fresh conversation for a new handoff rather than resuming an old one.

## Workflow

- Build: `make -j` (release), `make debug`. Tests: `make check`; after Phase 0 also `make golden-check`.
- Branch names: `fix/311-crlf`, `perf/kinship-blocked`, `feat/threads`, `docs/faq`, `ci/matrix`.
- PR description: what and why; issues; golden-test result (pass, or the list of
  deliberate changes); benchmark table for performance PRs; risks.
- When blocked on a decision, record it in `PROJECT_STATUS.md`, label the PR
  `needs-xiang`, and continue with the next independent item.

## Methods references

- Zhou X, Stephens M (2012). Genome-wide efficient mixed-model analysis for association studies. *Nat Genet* 44:821–824.
- Zhou X, Carbonetto P, Stephens M (2013). Polygenic modeling with Bayesian sparse linear mixed models. *PLoS Genet* 9:e1003264.
- Zhou X, Stephens M (2014). Efficient multivariate linear mixed model algorithms for genome-wide association studies. *Nat Methods* 11:407–409.
- Zhou X (2017). A unified framework for variance component estimation with summary statistics in genome-wide association studies. *Ann Appl Stat* 11(4):2027–2051.

Read the relevant paper's algorithm section before changing `lmm.cpp`, `mvlmm.cpp`,
`bslmm.cpp` or `vc.cpp`, and cite the equation numbers you rely on in the PR.
