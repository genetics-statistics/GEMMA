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
