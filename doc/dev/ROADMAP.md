# GEMMA 1.0 roadmap

Phases run in order; items within a phase can run in parallel. Issue numbers refer to
`ISSUE_TRIAGE.md`. Items marked **[X]** need a decision or approval from Xiang; everything
else Claude Code does on its own and submits (or queues) as PRs.

Work is delivered through the Bouchet handoff/return cycle. Each handoff covers one phase
(Phase 3 and 4 in parts), ends with `return_gemma_<version>.zip`, and the next handoff is
written after that return has been reviewed:

| Handoff | Scope |
|---|---|
| v01 | Bouchet setup + Phase 0 |
| v02 | Phase 1 (correctness) |
| v03 | Phase 2 (usability) |
| v04 | Phase 3 dev-mode benchmarks and profiling (stop for approval) |
| v05 | Phase 3 optimisation and full benchmarks |
| v06–v08 | Phase 4 features (threads + reader interface; formats + LOCO; wrappers and smaller features) |
| v09 | Phase 5 docs and issue closure; Phase 6 release preparation |

## Phase 0: Foundations

Goal: a safety net that catches any change in results, and CI that works.

- [x] **[X] One-time GitHub settings:** enable Discussions; add branch protection on
      `master` requiring CI to pass. (Two clicks each in repo Settings.)
- [x] Bouchet setup: clone over HTTPS into `claude_work/gemma/GEMMA`; test push access
      (`git push --dry-run origin HEAD`, `gh auth status`; otherwise use `pr-queue/` +
      `doc/dev/push_prs.sh`); create the conda environment from `environment.yml` in a
      Slurm job; write `doc/dev/slurm/build.sbatch`, `check.sbatch` and `golden.sbatch`;
      confirm `make` and `make check` on the unmodified code (record any failures).
- [x] GitHub labels `needs-xiang`, `post-1.0`: created by `push_prs.sh` on first use, or
      directly if `gh` works in the module.
- [x] Review PR #307 (macOS arm64 build; closes #287) and recommend it to Xiang for merging.
- [x] Fix CI, which is failing on `master`. New workflow matrix: Ubuntu gcc, Ubuntu clang,
      Ubuntu aarch64, macOS arm64 (Homebrew deps). `actions/checkout@v4`.
      *(1.0: ubuntu-gcc, ubuntu-clang and macOS arm64, plus golden-4threads, vcf-htslib and
      pgen jobs; Ubuntu aarch64 not added.)*
- [ ] Add a sanitizer job (ASan + UBSan) on the fast tests.
      *(Not in CI: ASan + UBSan, TSan and pattern-init run in the Bouchet release gates.)*
- [x] Remove `.travis.yml` and Travis references in `INSTALL.md`.
- [x] Interim README edit: remove the PanGEMMA note; say GEMMA is actively maintained and
      1.0 is in development; point questions to Discussions (#291). Update issue
      templates and the support bots in `.github/`, which still point to Google Groups.
- [x] **Golden-output harness** (`test/golden/`):
  - Build the reference binary from commit ce5e778 (v0.98.5 code), on Bouchet in the
    conda environment and in the CI container; report the largest difference between the
    two sets of outputs (different OpenBLAS builds).
  - Modes that already fail on v0.98.5 (e.g. `-gxe` with BIMBAM input, #241) are recorded
    as expected failures and become real golden cases after their fix.
  - Command matrix covering every mode on the example data:
    - kinship: `-gk 1`, `-gk 2` (BIMBAM and PLINK); `-eigen`
    - linear model: `-lm 1–4`
    - LMM: `-lmm 1, 2, 3, 4, 9` (BIMBAM and PLINK, with and without `-c`), `-loco`, `-gxe`, `-notsnp`
    - mvLMM: `-n 1 2` and 3 traits, `-lmm 1–4`
    - BSLMM: `-bslmm 1, 2, 3` with fixed `-seed` and short chains; `-predict 1`
    - variance components: `-vc` (HE, REML), `-mk`, summary-statistics MQS
    - filter variations: `-maf`, `-miss`, `-r2`, `-hwe`
  - Store expected outputs in the repo (small) and write `compare.py`, which applies the
    tolerance in `CLAUDE.md` column by column.
  - Add `make golden-check` and a CI job that runs it with 1 and 4 threads (the thread
    run becomes meaningful in Phase 3).
- [ ] Move to `-std=c++17` (golden tests must still pass).

**Done when:** CI is green on all platforms and the golden harness passes against the
reference binary.

## Phase 1: Correctness

Goal: no silent wrong answers, no crashes on valid or slightly malformed input.
Every item: failing test first, then fix.

Silent wrong results (P0):
- [x] #311 CRLF line endings: strip `\r` in every text reader (genotype, phenotype,
      covariate, annotation, kinship, SNP list).
- [x] #310 missing trailing newline drops the last line (all text readers).
- [x] **[X]** #308 + #280 `-bfile` carry-over of previous SNP's results; write `nan`
      on failed fits; make BIMBAM consistent (deliberate output change).
- [x] **[X]** #309 `safe_sqrt` of negative variance (deliberate output change).
- [x] #241 + #261 `-gxe` BIMBAM typo (`file_gene` → `file_geno`).

Crashes and robustness (P1):
- [x] #275 + #274 custom GSL error handler; per-SNP failures become `nan` plus a warning
      count; failure in the null model gives an actionable message.
- [x] #273 + #184 `nan` in `-lmm 2` (use the attached reproduction from #273).
- [x] #255 reject `-lmm 9` with mvLMM with a clear message.
- [x] #141 empty columns segfault.
- [x] #120 chunk large BLAS products so every dimension fits int32.

Investigations (report findings in the PR or `PROJECT_STATUS.md` before fixing):
- [x] #301 p-value gaps at extreme significance.
- [x] #267 linkage groups dropped (non-numeric chromosome names).
- [x] #298 binary 0/1 coding in `.fam`.
- [x] #254 BSLMM `-predict` SNP matching.
- [x] #190 annotation "Bad RS format" (likely line endings).
- [x] **[X]** #94 `Calcab()` never called: is `ab` used uninitialised?

**Done when:** every item above has a regression test, and each deliberate output change
is listed in `test/golden/CHANGES.md` and approved by Xiang.

## Phase 2: Usability and validation

- [x] Rewrite error messages: every failure says what went wrong, where (file, line,
      column, token), why, and how to fix it (#262, #279, #282, #141). Non-zero exit codes.
- [x] Pre-flight checks (one module):
  - covariate rank via pivoted QR, naming collinear columns (#306, #276, #175, #270);
  - phenotype checks (constant, all missing, suspicious binary coding);
  - mvLMM checks: number of traits vs n, phenotype correlation, Vg/Ve conditioning (#252, #249);
  - finish the K checks: related pairs, MAF problems (#72);
  - report of sample-ID matching.
- [x] Filter report in stdout and the log: total SNPs, then the number removed by each
      filter (MAF, missingness, HWE, r², monomorphic), and per-chromosome counts
      (#278, #266, #234, #267). Document how to disable each filter.
- [x] Effect allele: documented explicitly; warning when `allele1` has frequency > 0.5;
      no change to default coding (#240, #235, #248).
- [x] End-of-run summary of warnings (e.g. "12 SNPs had failed fits; see log").
- [x] Log file records: full command, version, build info, threads, BLAS, time per stage.
- [x] Help text reorganised by analysis. Add `--help` and `--version` as aliases
      (existing flags unchanged).

## Phase 3: Performance

Goal: substantially faster on realistic data, with identical results.

- [x] Benchmark harness: `test/bench/simulate.py` (n ∈ {1k, 5k, 20k}, p ∈ {100k, 1M},
      traits ∈ {1, 2, 5}) and `make bench` reporting time per stage and peak memory.
      Record v0.98.5 baseline in `doc/dev/BENCHMARKS.md`. Simulated data only, generated
      with a fixed seed into the project folder's `data/bench/`. Dev mode first: run the
      smallest size, report `sacct` runtime and memory, and stop for Xiang's approval
      before the large sizes (arrays on `day`, throttled `%8`, frozen binaries).
- [x] Profile first (the Makefile has a gperftools `profile` target; also `perf`). Rank
      hotspots and optimise the biggest first.
- [x] Candidates, to be confirmed by profiling:
  1. **Input parsing:** fast tokeniser (`std::from_chars`); PLINK `.bed` decoding through
     a lookup table; avoid re-reading the genotype file between the filtering and
     analysis passes.
  2. **Kinship** (#265, #127): blocked accumulation with `dsyrk`, parallel decoding, and a
     fast buffered writer with a progress message; optional binary/gz output.
  3. **LMM per-SNP loop:** batch the Uᵀx products with dgemm, then parallelise the
     per-SNP λ optimisation over SNPs with OpenMP (per-thread workspaces, ordered output).
  4. **mvLMM** (#243, #288): per-SNP parallelism; profile iteration counts. Any change
     to optimiser settings or starting values is **[X]**.
  5. **Eigendecomposition:** check which LAPACK routine is used; `dsyevd`/`dsyevr` if faster.
  6. **BSLMM:** optimise inner loops only; RNG sequence must stay identical.
  7. **VC:** profile and optimise hotspots.
- [x] Single-threaded runtime is never slower than v0.98.5 on any benchmark.
- [ ] Publish before/after tables in `doc/dev/BENCHMARKS.md`.

## Phase 4: New features

- [x] **Threads:** `-threads N` flag. Default honours `OMP_NUM_THREADS`, otherwise 1.
      Document the interaction with OpenBLAS threads.
- [x] **Genotype reader interface** (pure refactor; golden tests unchanged): BIMBAM and
      PLINK behind one streaming interface, so new formats plug in.
- [x] **[X]** Approve the CLI design for the new formats (one short design note from
      Claude Code covering flags, sample-ID alignment with phenotype files, and dosage vs
      hard-call handling).
- [x] **VCF/BCF** via htslib (optional build flag); uses DS if present, else GT.
- [ ] **BGEN** v1.2/1.3 (vendored reader with a GPL-compatible licence).
- [x] **PLINK 2 pgen** via pgenlib (LGPL-3, GPL-compatible).
- [x] **[X]** **Built-in LOCO** for all formats in one run: per-chromosome partial
      kinship sums give K₋c = (S − S_c)/(p − p_c), consistent with the `-gk` definitions;
      eigendecompose per chromosome; one output file. Fixes #145. Xiang approves the
      design note first.
- [ ] **[X]** #292 accept positive semi-definite K (λK + I stays positive definite);
      optional Z mapping file for replicate samples.
      *(v11: a positive semi-definite K already runs in 1.0.0, with a warning; the Z mapping
      file remains.)*
- [ ] #209 covariance matrix of VC estimates (new output file).
- [ ] #163 `-qnorm` rank-based inverse-normal transform (off by default).
- [ ] #156 per-environment MAF filter for `-gxe` (off by default).
- [ ] **[X]** PR #269: Claude Code summarises the math, rebases and tests it; Xiang decides.
- [x] **R package** (`R-package/`, 1.1; replaces the binary-wrapper plan, Xiang
      2027-01-01): compiles GEMMA's C++ via Rcpp on a library layer (errors as
      exceptions, one logging sink, in-memory inputs, results as data, in-process run
      API, CBLAS shim over R's BLAS). Functions: kinship, lmm (LOCO), bslmm (chains,
      R-hat), predict. GitHub + R-universe first (CI publishes the `r-package`
      branch), CRAN later. Decided (Xiang, 2027-01-02): name `gemma`; functions
      `gemma_kinship()`, `gemma_lmm()`, `gemma_bslmm()`, `predict()`, `gemma_geno()`;
      R >= 4.0 (CI job on R 4.0); Xiang is maintainer (`aut, cre, cph`).
- [ ] R package: `gemma_vc()`, mvLMM; interrupting a run; numeric genotype source
      (no text round trip); pgen support.
- [ ] **Python module** (pybind11, same functions as the R package; numpy in, pandas
      out; Bioconda/conda-forge first, PyPI wheels later). After the R package; design
      note in the v14 return. PyPI's `gemma` is Google DeepMind's Gemma LLM library, so
      the Python package needs another name (e.g. `gemma-gwas`).

## Phase 5: Documentation and issue closure

- [x] Update `doc/manual.tex` for 1.0: new flags, output-column reference for every mode,
      input-format reference, filters.
- [x] Documentation website (GitHub Pages): quick start, installation, input formats,
      output columns, FAQ built from the support issues, migration notes for 0.98 → 1.0.
      (v10b: the Quarto manual under `/manual/` next to the quick start in `docs/`.)
- [ ] `CITATION.cff`.
- [x] **[X]** Approve the reply batch in `ISSUE_TRIAGE.md` section 4; then Claude Code
      verifies, posts, labels and closes.
- [x] Replace README with the 1.0 version (`README-v1.0-draft.md`), keeping only
      features that actually shipped.

## Phase 6: Release 1.0

- [x] `VERSION` → 1.0.0; finalise `RELEASE-NOTES.md`, including the list of deliberate
      output changes (release/1.0.0, v09).
- [ ] Release workflow: static Linux x86_64/aarch64 and macOS arm64/x86_64 binaries,
      Docker image on ghcr.io, SHA-256 checksums.
- [x] **[X]** Tag and publish the release.
- [ ] Bioconda recipe PR; Homebrew (brewsci/bio) formula PR; notify Debian and Guix packagers.
      Bioconda: exclude libopenblas 0.3.34 (`libopenblas !=0.3.34`) unless 0.3.35 is out by
      then (crash with forced non-AVX-512 kernels on AMD Zen 4/5; INSTALL.md, Known issues).
- [x] Zenodo DOI through the GitHub integration.

## After 1.0 (post-1.0)

- [ ] `-ksnps FILE` (relatedness matrix from a subset of SNPs): listed in the 0.98.5 help but
      never parsed ("unrecognized option"); removed from the help in v09 (v08 decision 7).
      `-snps` with `-gk` already restricts the SNPs used for K. Implement only on request.
- [ ] `-ldr` (LDR in `ldr.cpp`): listed in the 0.98.5 help but never parsed and not reachable
      from the command line; removed from the help in v09.
- [ ] mvLMM null fit fragile in `-Og` builds (v08 decision 4): with `make debug` the
      multivariate fit (ASan build, -Og) fails in `LUDecomp` ("output range error") on 8 of 12 small
      simulated fixtures (n = 60; release build: 1 of 12), in v07 and v08 alike. Investigate
      the optimiser's sensitivity to floating-point contraction/ordering after 1.0.
- [ ] mvLMM in small samples (v10 study, `doc/dev/studies/ml_bound_v10a.csv`, block `mvlmm`;
      documented in the 1.0 manual, "Small samples: multivariate LMM" and the FAQ): below
      about 200 individuals many two-trait runs end with a degenerate null fit (Vg or Ve 0,
      |ML log-likelihood| ~1e9) and stop in `LUDecomp` ("output range error", "input domain
      error"; 32-40 of 50 runs at n = 30-100 unrelated); among finished runs the LRT reaches
      a type I error of 0.71. Same in 0.98.5. Two separate items: (1) a clearer error message
      that names the degenerate variance-matrix fit and points to the manual (no change to
      results); (2) small-sample robustness of the mvLMM fit (bounds or reparametrisation of
      Vg/Ve, a fallback when the fit degenerates). Any optimiser change needs Xiang.
      (1) done in 1.0.1: the null-model warnings come right after the null fit, a
      phenotype with near-zero Ve is named (#243), and an error in the per-SNP tests names
      that stage and points to the FAQ (#288). (2) stays open.
- [ ] **1.2 research: λ range of the BSLMM proposal LRTs** (Xiang, 2027-01-03: keep as is
      for now). BSLMM ranks SNPs for its γ proposals with per-SNP LRTs (`MatrixCalcLR`),
      and passes its h range as their λ range (`bslmm.cpp` `CopyFromParam`:
      `l_min = h_min`, `l_max = h_max`, since 0.95alpha). With the default h range [0, 1]
      the λ grid starts at 0, later grid points are `nan`, and `CalcLambda` falls back to
      the better of λ = 0 and λ = 1. Study whether the LMM's λ range (1e-5 to 1e5) gives
      better proposals (mixing, R-hat, effective sample size) on the example and simulated
      data. Any change alters every BSLMM chain, so it needs Xiang and new golden
      references.
- [ ] Numerical conditioning of the LMM projections (found by the v09 high-precision tests):
      a phenotype with a large mean (y + 1e6) or nearly collinear covariates loses ~12 of 16
      digits in `CalcPab` (errors of 1e-2 in lambda and p). 1.0 flags these fits (output
      checks, "numerical conditioning"). A fix that changes no model: centre y when W has
      the intercept, and orthogonalise W (QR) before the rotation; it changes the last digits
      of every default output, so it needs Xiang's approval (and new golden references).
- [x] Log time lines are processor time (`clock()`, summed over threads), not elapsed time
      (S2, 64 threads: "time on eigen-decomposition = 1375 min" for a 45-minute run;
      documented in the manual in v09). Report elapsed time (`omp_get_wtime` or
      `std::chrono::steady_clock`), perhaps with CPU time next to it; changes log values only.

## Decisions waiting for Xiang (summary)

| When | Decision |
|---|---|
| Phase 0 | Enable Discussions and branch protection; optionally turn on low-risk auto-merge in `CLAUDE.md` |
| Phase 1 | Approve deliberate output changes (#308, #309); review #94 findings |
| Phase 3 | Any mvLMM optimiser change |
| Phase 4 | New-format CLI design; LOCO design; #292; PR #269; R package name (v14) |
| Phase 5 | Reply batch for support issues |
| Phase 6 | Tag the release |
