# High-precision reference for the univariate LMM ("oracle")

`oracle.py` recomputes everything `gemma -lmm 4` reports (null and per-SNP REML/ML lambda as
the global maximum over [l_min, l_max], beta, se, logl_H1, Wald, LRT and score p values)
with 50-digit arithmetic (Python `mpmath`). The definitions are in its docstring.

- `make_cases.py` writes the 21 hard cases in `cases/` (simulated with fixed seeds;
  `about.txt` says what each case tests).
- `oracle.py CASE_DIR KINSHIP ASSOC OUT.tsv` writes the reference values (needs `mpmath`
  and `numpy`; seconds to 20 minutes per case on one core).
- `compare.py CASE OUTDIR ORACLE.tsv` classifies every value GEMMA printed as accurate
  (se and p within 2e-5 relative, beta within 1e-4 relative plus 1e-5 of its se, log-likelihoods within 1e-6, lambda in the interval
  where the log-likelihood is within 1e-6 of its maximum; each plus one unit in the last
  printed digit), flagged (not accurate, but the output checks flagged the SNP) or failed.
- `expected/CASE.tsv` are the stored reference values; `make oracle-check` (CI) runs GEMMA
  on every case that has one and fails on any value that is neither accurate nor flagged.
  It needs only `python3`. `compare.py --csv` also writes each value's relative error
  (`rel_err`), the headroom against the tolerance; `test_tolerances.py` tests the tolerances.

To add a case: add it to `make_cases.py`, run it, run `oracle.py` on it, copy the output to
`expected/`, and check that `make oracle-check` passes (or explain the failure).

## Extending to other models

- **Multivariate LMM** (`-lmm` with several `-n`): the same eigen-rotation; the
  variance components are the d x d matrices Vg and Ve instead of a scalar lambda, so the
  global maximum needs a multi-start optimiser over the positive semi-definite cone in
  mpmath (feasible for d = 2 and small n). Beta, se and the test statistics then follow the
  formulas of Zhou and Stephens (2014).
- **BSLMM** (`-bslmm`): the MCMC chain cannot be compared digit by digit with an
  independent implementation. The oracle would check the pieces that are deterministic:
  the per-step log-likelihood and proposal ratios for a fixed chain state, and the
  posterior summaries computed from a fixed chain. Small cases can also be checked against
  the exact posterior by enumerating the models.
