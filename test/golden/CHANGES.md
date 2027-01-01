# Deliberate changes to golden outputs

Each entry: case ids, issue number, what changed and why, Xiang's approval (PR link).

(none yet)

## BVSR (-bslmm 1/3 -rmin 1 -rmax 1): defined start values (1.1, needs-xiang)

- No golden case changes: the golden set has no BVSR case (golden 67/67 unchanged,
  byte comparison with the previous head: 0 differing files). The change is covered by
  `test/regression/test_bslmm_start_values.py`.
- BVSR fits no null linear mixed model, so `pve_null`, `pve_se_null`, `trace_G` and
  the null-model log-likelihoods were never set (and not initialised). MCMC started
  from `h = pve_null`, i.e. memory garbage (6.95e-310 in a 1.1-dev build, 1.26e-321 in
  v0.98.5, 0 in the 1.0.0 static release), and `rho = PVE_LM / h` was `-nan` on some
  builds (the `rho` column of `.hyp.txt`), 1 on others. Present in v0.98.5, 1.0.0 and
  1.0.1 (same code).
- Now: these values are initialised (`nan`, `trace_G` 0), so BVSR starts from the
  fallbacks `InitialMCMC` already has for "no null model": `h = 0.1` (then clamped to
  `-hmin`/`-hmax`), `sigma_a2` without `trace_G`, `rho = 1`. The `rho` column is 1 in
  every draw. The BVSR log prints `nan` for the REMLE/MLE log-likelihood, pve and
  se(pve) of the null model (as for vg/ve, decision 12).
- Output change: BVSR chains differ from v0.98.5's (which effectively started at
  h ~ 0); they equal those of builds that happened to read 0 (the 1.0.0 static release).
  BSLMM with rho not fixed at 1, `-bslmm 2`, LMM and all other analyses are unchanged.
- Approval: Xiang, REPLY_gemma_v14_1 decision 6 (fix as its own `needs-xiang` PR).

## lmm4_bxd_widv, mvlmm4_mouse_2tr_widv: new cases (v10a A5, -widv fix, needs-xiang)

- New references (no earlier ones): `-lmm 4` on BXD with covariates and residual weights
  (test/golden/data/bxd_widv.txt: 1/replicates, 1-10 replicates, seed 20261224) and the
  two-trait mvLMM on the mouse HS subset (test/golden/data/mouse_widv.txt: log-normal,
  400 rows for the 400 individuals of -nind 400).
- Written by the fixed build (fix/widv-rotation) on the reference toolchain at 1 thread.
  v0.98.5 gives different values for both (wrong rotation: rows of U times sqrt(w_i)
  instead of divided); the univariate values agree with the high-precision reference on
  the weighted oracle cases. Approval: Xiang at the merge of fix/widv-rotation.

## All cases that read genotypes: SNP filter report added to the logs (#278, #266, #234, #267)

- Files: 47 `*.log.txt` references (every case that reads a genotype file); v04: the
  same lines for `mvlmm1_hlc_3tr`, which replaced `mvlmm1_mouse_3tr` (decision 2), and for
  the logs of `lmm1_bxd_cov`, `lmm4_bxd_cov` (fix/308-280, fix/273) and `lmm1_mouse_gxe`
  (fix/241), which this branch now contains (merge plan v04).
- Additive only: after `## number of analyzed SNPs/var = N`, the new lines
  `## SNPs removed by each filter ...`, one `##   <filter> = count` line per active
  filter, `##   analyzed after filtering = N`, and one `##   chr <name> = total, -snps,
  -miss, -maf, monomorphic, -hwe, -r2, analyzed` line per chromosome. No existing line
  changed (checked line by line); the inserted lines were taken from the
  feat/filter-report build (9b4a57a, runs/v03_fr) and spliced into the v0.98.5
  references (runs/v03_scripts/splice_log_lines.py).
- Additive log lines: no `needs-xiang` (HANDOFF v03).

## All cases that read genotypes: allele1 frequency count added to the logs (#240, #235, #248)

- Files: the same 47 `*.log.txt` references, and `mvlmm1_hlc_3tr`, `lmm1_bxd_cov`,
  `lmm4_bxd_cov`, `lmm1_mouse_gxe` (v04).
- Additive only: one line `## analyzed SNPs with allele1 frequency above 0.5 = N` after
  `##   analyzed after filtering`. No existing line changed; spliced from the
  feat/effect-allele build (a75802e, runs/v03_ea).
- Additive log line: no `needs-xiang` (HANDOFF v03).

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
- Also `number of total individuals in the reference` (`ni_ref`) in `vc_mqs_mouse`
  (`-beta -cor -vc 1`): uninitialised, found by the `-ftrivial-auto-var-init=pattern`
  build (v04); now 0, as in the reference. `ni_study` and `ns_study`, printed in the same
  log blocks, are initialised to 0 as well. References unchanged.
- Approval: Xiang's decision 4 (HANDOFF v02); PR fix/uninit-log-values.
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

## Built-in LOCO cases added (v06, 2026-12-18)

- Added: `lmm4_mouse_loco_all` (BIMBAM, `-lmm 4 -loco all`, mouse_hs1940 with `-nind 400
  -snps`) and `lmm1_mouse_plink_loco_all` (PLINK, `-lmm 1 -loco all`). Outputs:
  `.assoc.txt`, `.loco.txt` (per-chromosome null models) and the log.
- References generated with the feat/loco-all binary (`run.py --update --only ...`, job
  v06_loco1). They are not v0.98.5 outputs (v0.98.5 has no `-loco all`); instead, every
  chromosome's rows were checked against the two-step v0.98.5 workflow (`-gk 1 -loco c`,
  then `-lmm -loco c -k`) with the golden comparator: BIMBAM mouse 19/19 chromosomes
  equal, simulated n=5000 p=10k 10/10 (loco_equality_v06.csv).
- No existing reference changes. Approval pending (needs-xiang, built-in LOCO design).

## -loco <chr> with PLINK input: new cases (v07, 2026-12-20)

- Added: `kin_mouse_plink_loco` (`-bfile -snps -loco 1 -gk 1`) and `lmm1_mouse_plink_loco`
  (`-bfile -snps -n 1 -loco 1 -k <that matrix> -lmm 1`). No existing reference changes.
- These modes gave wrong results in v0.98.5 (relatedness matrix over all SNPs; association
  rows of chromosome 1 paired with the results of other SNPs), so the references are
  generated by the fixed branch `fix/loco-plink` (`run.py --update --only ...`). Gate (job
  v07_loco_plink): every chromosome's rows equal the `-loco all` rows (PLINK) and the BIMBAM
  two-step rows on a BIMBAM copy of the `.bed` (loco_plink_gate.py).
- Approval: Xiang's decision 3 of 2026-12-20 (fix it; needs-xiang PR fix/loco-plink).

## -loco all -loco-gk 2: new case (v07, 2026-12-20)

- Added: `lmm4_mouse_loco_all_gk2` (as `lmm4_mouse_loco_all`, with the standardised
  relatedness matrices). References generated by `feat/loco-all-gk2`; the regression test
  test_loco_all_gk2.py checks every chromosome against `-gk 2 -loco c` + `-lmm -loco c -k`.
  No existing reference changes (`lmm4_mouse_loco_all` regenerated identically).
- Approval: Xiang's decision 6 of 2026-12-20 (option for the standardised kinship).

## Human-like simulated case set: new cases (v07, 2026-12-20)

- Added: `kin_human_gk1`, `lmm4_human` (covariates, trait 2), `mvlmm1_human_2tr` (traits 2
  and 3), `lmm4_human_loco_all` (10 chromosomes), `bslmm1_human` (short chain, -seed 2026;
  MCMC policy `bslmm-structure`, mcmc_rules.tsv: under the CI kernels SkylakeX/Haswell/Sandybridge
  its bv.txt correlation with the reference is 0.990, below MCMC_CORR_MIN 0.995, while hyp
  means, param.txt and gamma.txt pass `bslmm-linear`; exact on the reference toolchain). Data: `test/golden/data/human1000.*`
  (test/bench/simulate_human.py --n 1000 --p 5000 --no-bimbam, seed 20261220; PLINK, 1.3 MB).
- References: generated by this branch (`run.py --update --only ...`) so that the logs carry
  the v1.0 additive lines; master b1a1aa1 gives the same result files (assoc, kinship
  summary, mvLMM, BSLMM param/hyp/gamma/bv) with the exact comparison
  (GEMMA_GOLDEN_REFERENCE=1); its logs differ only by the additive filter-report lines and
  the uninitialised BSLMM null-model vg/ve (fixed on 1.0). `lmm4_human_loco_all` (no
  `-loco all` in master): every row equals master's two-step workflow (-gk 1 -loco c, -lmm 4
  -loco c -k) on the BIMBAM copy of the same genotypes (4991 SNPs, 39928 values, 0 outside
  tolerance; max rel. 3.5e-7, lambda 1e-7).
- No existing reference changes. Xiang's request (HANDOFF v07 task 6).

## bslmm1_human: longer chain, bslmm-linear rule (v08, 2026-12-21)

- Changed: `bslmm1_human` runs `-w 200 -s 5000` (was `-s 1000`) and its MCMC rule is
  `bslmm-linear` (was `bslmm-structure`). With the longer chain the breeding values under the
  CI kernels SkylakeX/Haswell/Sandybridge correlate 0.9977-0.9979 with the reference (0.990
  with `-s 1000`, below MCMC_CORR_MIN 0.995); pve/pge posterior means within 1e-4; hyp chain
  columns, param.txt and gamma.txt pass (job v08_bslmm_chain; `-w 1000 -s 5000` gives
  0.9973-0.9975, no better). Exact on the reference toolchain as before.
- References regenerated (`run.py --update --only bslmm1_human`, GEMMA_GOLDEN_REFERENCE=1, 1
  thread); identical to the same run on the unchanged v07 tree in the job.
- Cost: 3.2 s -> 3.6 s per run of the case (+0.4 s per golden run on CI).
- Approval: Xiang's decision 4 of 2026-12-21 (HANDOFF v08).
