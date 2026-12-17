# Deliberate changes to golden outputs

Each entry: case ids, issue number, what changed and why, Xiang's approval (PR link).

## lmm1_bxd_cov, lmm4_bxd_cov: xfail -> pass (N1, #308)

- Files: `lmm1_bxd_cov.assoc.txt`, `lmm4_bxd_cov.assoc.txt` and their logs (new
  references; all columns).
- Before (v0.98.5 with GSL 2.9): abort in GSL `beta_inc` ("too many iterations") at
  rs50259190, whose REML fit fails (lambda nan), because the Wald F statistic computed
  at lambda = nan is nan. With GSL 2.7 the same binary finishes and writes nan for
  rs50259190 and rs33872015.
- After: both SNPs have `beta`, `se`, `l_remle`, `p_wald` (and with `-lmm 1`
  `logl_H1`) = nan, e.g. `-lmm 4` rs50259190: `beta nan  se nan  logl_H1 -4.313733e+01
  l_remle nan  l_mle 3.294502e-02  p_wald nan  p_lrt 7.404031e-01  p_score 7.454299e-01`.
- Check: the new references agree with v0.98.5 (ce5e778) built against GSL 2.7 in
  every row and column within the golden tolerance (`compare.py`, 0 differences;
  runs/v02_n1b). Reference made with the fixed build (10ecb3b).
- Approval: pending (PR fix/308-280-failed-fit-nan, needs-xiang).

## lmm1_bxd_cov, lmm4_bxd_cov: 2 rows nan -> fit (#273, N1)

- Files: `lmm1_bxd_cov.assoc.txt`, `lmm4_bxd_cov.assoc.txt`; rows rs50259190 and
  rs33872015 only (every other row and both logs unchanged).
- Before: the REML fit of both SNPs failed because the Newton refinement in
  `CalcLambda` cycled next to l_min = 1e-5, so `beta`, `se`, `l_remle`, `p_wald` (and
  with `-lmm 1` `logl_H1`) were nan.
- After: Brent's bracketed root is refined instead of discarded. `-lmm 4` rs50259190:
  `beta -3.989870e-02  se 1.197469e-01  l_remle 1.477904e-05  p_wald 7.400958e-01`
  (p_lrt 7.404031e-01, p_score 7.454299e-01 unchanged); rs33872015: `beta
  5.507966e-02  se 1.252704e-01  l_remle 1.515828e-04  p_wald 6.616690e-01` (p_lrt
  6.563288e-01). The Wald p-values agree with the LRT and score tests of the same SNPs.
- Reference rows taken from the fix/273-newton-fallback build (6c8ea0b, runs/v03_gen273);
  the rest of each file compared with that build's output: 0 differences.
- Approval: Xiang, decision 1 of HANDOFF v03 (2026-12-17); PR fix/273-newton-fallback.
