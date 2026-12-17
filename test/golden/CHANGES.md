# Deliberate changes to golden outputs

Each entry: case ids, issue number, what changed and why, Xiang's approval (PR link).

## Uninitialised log values (decision 4, 2026-12-16)

- Cases and files: `vc1_bxd`, `vc2_bxd`, `vc1_bxd_mk` (`*.log.txt`, key `number of
  analyzed SNPs/var`); `bslmm1_mouse`, `bslmm2_mouse`, `bslmm3_mouse`, `bslmm1_mouse_k`
  (`*.log.txt`, keys `vg estimate in the null model`, `ve estimate in the null model`).
- Before (v0.98.5): uninitialised memory, e.g. `number of analyzed SNPs/var =
  7093013486256942639`, `vg estimate in the null model = 1.26481e-321`; these keys were
  in the `ignore` column of `cases.tsv`.
- After: `number of analyzed SNPs/var = 0` (`-vc` without genotypes) and `vg/ve estimate
  in the null model = nan` (BSLMM does not fit this null model); the `ignore` column is
  now empty, so nothing is skipped. All other outputs of these cases are identical.
- Also `number of total SNPs/var` (`ns_total`) in the same `-vc` runs: uninitialised in
  v0.98.5 as well, but 0 on Bouchet by chance, so the references already hold `0`; Ubuntu
  CI printed 2676586395008836901 and 8588208794388821362 (v04). Now initialised to 0;
  references unchanged.
- Approval: Xiang's decision 4 (HANDOFF v02); PR fix/uninit-log-values.
