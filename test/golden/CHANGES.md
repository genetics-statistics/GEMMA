# Deliberate changes to golden outputs

Each entry: case ids, issue number, what changed and why, Xiang's approval (PR link).

## lmm1_mouse_gxe: xfail -> pass (#241, #261)

- Files: `lmm1_mouse_gxe.assoc.txt`, `lmm1_mouse_gxe.log.txt` (new references; all columns).
- Before (v0.98.5): no output; the run stops with "Parsing input file '' failed in
  function AnalyzeBimbamGXE" because the BIMBAM `-gxe` path opened the `-ge` file name.
- After: 1000 rows, e.g. `rs13475722  beta -7.880415e-03  se 1.471535e-01
  l_remle 9.791909e+00  p_wald 9.573358e-01`; no `nan`.
- Reference made with the fixed build (e8a1187) because v0.98.5 cannot run this case;
  `test/regression/test_241_gxe_bimbam.py` checks that BIMBAM and PLINK input give the
  same p-values.
- Approval: pending (PR fix/241-gxe-bimbam).
## mvLMM 3-trait case replaced (decision 2, v04, 2026-12-17)

- Removed: `mvlmm1_mouse_3tr` (`mouse_hs1940`, `-nind 400 -n 1 4 6`). Only 118 of the
  400 individuals have all three phenotypes, phenotype 4 is a 0/1 split of phenotype 1,
  and the ML null fit is degenerate: the ML estimate of Ve is singular (smallest
  eigenvalue of its correlation matrix -2.2e-6; se(Ve) 1e-13 to 1e-16) and the "MLE
  log-likelihood in the null model" was +1.01892e+07 on Bouchet but -4.364e+07 on Ubuntu
  CI, with betas differing by up to 1.4e-3 and `Vbeta_2_3` by 3%. It is not a stable
  reference. The input is kept as a regression test for the new degenerate-fit warning
  (`test/regression/test_mvlmm_fit_checks.py`, branch feat/mvlmm-fit-checks).
- Added: `mvlmm1_hlc_3tr` (`-bfile HLC -p HLC.simu.pheno.txt -snps HLC_snps.txt -n 4 6 14
  -k kin_hlc_gk2.sXX.txt -lmm 1`): three continuous simulated traits, all 427
  individuals analysed, 1387 SNPs. Null fit: REMLE / MLE log-likelihood -1986.53 /
  -1988.28; smallest eigenvalue of the correlation matrix of Vg 0.647 and of Ve 0.512
  (REML and ML). The mouse data have no third continuous trait (phenotypes 2 and 3 are
  copies of phenotype 1, 4 and 5 are binary). References generated with v0.98.5
  (ce5e778, `run.py --update --only kin_hlc_gk2,mvlmm1_hlc_3tr`).
- Approval: Xiang's decision 2 (HANDOFF v04); PR test/golden-lambda-mvlmm.
