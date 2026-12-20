# Golden-output tests

Safety net for GEMMA 1.0 work: every mode is run on the example data and its outputs are
compared with reference outputs produced by v0.98.5 (commit `ce5e778`).

    make golden-check                    # 1 BLAS thread
    make golden-check GOLDEN_THREADS=4

- `cases.tsv`: the command matrix (id, mode, input format, expect, gemma arguments,
  ignore).
  `{ex}` = `example/`, `{data}` = `test/golden/data/`, `{out}` = the run's output root;
  a case that reads `{out}/<id>/...` depends on case `<id>` and is skipped if it failed.
  `expect = xfail` marks modes that fail on v0.98.5 (e.g. BIMBAM `-gxe`, #241); once fixed,
  such a case reports `XPASS` and must be promoted to a real golden case. XPASS does not
  fail the run unless `run.py --strict-xfail` is given, because `lmm1_bxd_cov` and
  `lmm4_bxd_cov` fail on v0.98.5 inside GSL (`beta_inc`: "too many iterations", seen with
  GSL 2.9) and may pass with another GSL version.
  `ignore` lists `;`-separated log keys that v0.98.5 never initialises, so their values
  are memory garbage and differ between runs: `number of analyzed SNPs/var` in `-vc`
  runs without genotypes (`ns_test`), and `vg`/`ve estimate in the null model` in BSLMM
  logs (`vg_remle_null`, `ve_remle_null`). They are dropped from both sides; nothing else
  is skipped.
- `expected/<id>/`: gzipped reference outputs, one directory per case. Association,
  BSLMM, VC, prediction and log files are stored in full. Kinship matrices (`*.cXX.txt`,
  `*.sXX.txt`) and eigenvectors (`*.eigenU.txt`) are stored as a deterministic summary
  `<file>.summary.tsv.gz` (`compare.py --summary FILE` prints it): dimensions, trace,
  sum, Frobenius norm, max |entry| and an 8 x 8 grid of entries for kinship;
  for eigenvectors the Frobenius norm, the 5 leading eigenvectors on 8 rows after fixing
  each column's sign (largest-|entry| element positive), and U diag(D) U^T on the 8 x 8
  grid. Eigenvalues (`*.eigenD.txt`) are compared in full. Budget: 20 MB gzipped.
- `compare.py REF NEW`: compares by column name. Rows and row order must match; string and
  integer columns exactly; numeric columns within `|new - ref| <= 1e-10 + 1e-6*|ref|`,
  or within one unit in the last printed digit of the reference token, at every thread
  count. The last-digit rule applies only to scientific-notation tokens (`6.345426e-01`:
  1e-7) and to log values, which GEMMA writes with `%g` (`pve estimate = 0.342`: 1e-3).
  Fixed-point table columns (e.g. `af` with 3 decimals) use the plain tolerance only.
  The rule never applies to integer-form tokens (`400`) or to scientific tokens with a
  zero mantissa (`0.000000e+00`). `nan` must match `nan`, `inf` must match `inf` of the same sign, `NA`
  must match `NA`; comma-separated list fields (`-calccor`) are compared element by
  element. A missing or renamed column or file is a hard failure. Log files are compared
  on their numeric `## key = value` lines; the build, version, BLAS, date and timing keys
  GEMMA writes are ignored by exact name (`LOG_IGNORE_KEYS` in `compare.py`), and
  `run.py` prints the keys it ignored for each case.
  `compare.py --diff REF NEW` prints the max abs/rel difference per column.
- `thread_rules.tsv`: rules by mode, applied from `min_threads` BLAS threads on
  (`make golden-check GOLDEN_THREADS=4`):
  - `bslmm` (`-bslmm 1/2/3`): run but not compared. The MCMC accept/reject step depends
    on floating-point results, so chains differ between thread counts; BSLMM results are
    reproducible with the same `-seed` and the same number of BLAS threads. Cases that
    read BSLMM outputs (`-predict`) are run-only as well.
  - `mvlmm`: `*.assoc.txt` columns use relative tolerance 1e-5 (the per-SNP optimiser's
    convergence precision).
  - `lmm`, `gxe`: the `l_mle` and `l_remle` columns of `*.assoc.txt` use relative
    tolerance 1e-3 (decision 1, v04). Where the likelihood is flat in λ (λ ≈ 2.7e-4 in
    `lmm2_bxd_cov`), the optimum moves by up to 1e-4 relative with the BLAS thread count
    while `logl_H1` and the p-values do not. All other columns keep 1e-6.
  - `lmm`, `gxe`, every thread count (`atol=1e-6`, Xiang, v06): `l_mle` and `l_remle`
    also pass when |new − ref| ≤ 1e-6, one tenth of the lower bound l_min = 1e-5. Where
    λ sits at that bound the optimum differs across platforms and BLAS builds
    (`lmm1_bxd_cov`/`lmm4_bxd_cov` `l_remle` 1.470935e-05 on macOS CI vs reference
    1.477904e-05) while every other column agrees.
  A `files` glob of the form `*.assoc.txt:l_mle,l_remle` limits a rule to those columns;
  an `atol` rule adds to the other rules (a value passes if any of them passes). Apart
  from the λ `atol` rule, 1-thread comparisons are unchanged. `results.csv` records the rule applied per case.
- `mcmc_rules.tsv` (decision 16, 2026-12-20): BSLMM chains also depend on the OpenBLAS
  kernel and library versions (CPU model of the machine), so `bslmm1_mouse`,
  `bslmm1_mouse_k`, `bslmm3_mouse` and `predict1_mouse` are compared exactly only when
  `GEMMA_GOLDEN_REFERENCE=1` is set (the reference toolchain: Bouchet `envs/gemma-dev`,
  1 BLAS thread; set by `doc/dev/slurm/env_setup.sh`). Elsewhere (CI, other machines) they
  get summary checks (`compare.compare_mcmc`):
  - `bslmm-linear` (`bslmm1_mouse`, `bslmm1_mouse_k`): log, `param.txt`, `gamma.txt` and
    the `hyp.txt` chain columns h, rho, pi, n_gamma at the normal tolerance; the posterior
    means of `pve` and `pge` within 0.01; `bv.txt` with the same NA rows, finite, and
    Pearson r >= 0.995 with the reference;
  - `predict` (`predict1_mouse`): log normal; `prdt.txt` same NA rows, finite, r >= 0.995;
  - `bslmm-structure` (`bslmm3_mouse`, probit): same files, columns, rows and NA positions,
    finite values, `hyp.txt` h/pve/rho/pge in [0, 1]; log normal except the chain values
    "estimated mean" (finite) and "acceptance ratio" (in [0, 1]); no correlation threshold.
  Observed across 5 non-reference kernel/library combinations: pve/pge means within
  0.0012, bv r >= 0.9991, prediction r >= 0.9993. `bslmm2_mouse` is deterministic and
  compared exactly everywhere. From 2 BLAS threads on the `bslmm` thread rule (run-only)
  still applies.
- `test_compare.py`, `test_mcmc_policy.py`: unit tests for the comparator, thread rules and
  MCMC policy (run first by `make golden-check`).
- `run.py`: runs the matrix, writes `results.csv` (runtime, peak RSS, status, thread rule,
  ignored log keys) and keeps
  stdout/stderr of every case in `<out>/_logs/`.
- `CHANGES.md`: deliberate, approved changes to golden outputs (issue number, approval).

To keep the reference small, mouse cases use `-nind 400` and association cases use
`example/mouse_hs1940_snps.txt` (1000 SNPs); HLC cases use every 200th SNP
(`data/HLC_snps.txt`). `data/mouse_env.txt` is a synthetic 0/1 environment for `-gxe`
(1940 rows, PLINK; `-nind` does not apply to `-bfile`), `data/mouse_env400.txt` its first
400 rows (BIMBAM with `-nind 400`). `data/mouse_pheno400.txt` holds the first 400 rows
of the mouse phenotypes: `-predict` requires the phenotype file to have as many rows as
the breeding-value file written by `-bslmm ... -nind 400`.

Regenerate references only from the reference binary, never from a modified build:

    python3 test/golden/run.py --gemma <ce5e778 binary> --out /tmp/g --update
