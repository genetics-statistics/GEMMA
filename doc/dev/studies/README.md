# GEMMA 1.0 simulation studies (v10)

The tables behind the manual's sections "Small samples: ML lambda at -lmax" and "Small
samples: multivariate LMM", and behind the opt-in flags `-ml-contrast` and `-precise-cov`
(1.0.1 development). **Simulated data only**: phenotypes are simulated; genotypes are the
repository's public examples (BXD, mouse HS) or simulated by `test/bench/simulate_human.py`.

## Files

| File | Contents |
|---|---|
| `ml_bound_v10a.csv` | v10a: type I error, power and lambda at the bounds of GEMMA's LMM tests in small samples (block `lmm`), and of the two-trait multivariate LMM (block `mvlmm`) |
| `ml_contrast_v10b.csv` | v10b: the `lmm` cells of `ml_bound_v10a.csv` plus the same cells re-run with GEMMA `-ml-contrast`, compared with the Python prototype |
| `conditioning_v10b.csv` | v10b: `-precise-cov` (centre y, QR of the covariates); part `prototype` (Python), `oracle` (GEMMA vs high-precision references, per test case), `study` (the `lmm` cells re-run with the flag) |
| `ml_study.py` | one univariate setting: genotypes, kinship (GEMMA `-gk`), null and power phenotypes, GEMMA `-lmm 4 -n-each`, the Python "ML on contrasts" prototype, per-cell statistics |
| `ml_mvlmm.py` | one multivariate setting: two traits, intercept only, GEMMA `-lmm 2` and `-lmm 4` |
| `ml_table.py` | merges the per-setting outputs into `ml_bound_v10a.csv` |
| `b5_study_tables.py` | builds `ml_contrast_v10b.csv` and `conditioning_v10b.csv` from the v10b runs (paths are those of the Bouchet run folders) |

## Design

- Settings: BXD (all 198 strains, `-gk 1` and `-gk 2`); random subsets of mouse HS
  (n = 50, 100, 200, 500, 1,000; `-gk 1`); simulated unrelated humans (n = 30, 60, 100,
  200, 500, 1,000; 10,000 independent SNPs; `-gk 1`).
- Univariate (block `lmm`): heritability 0, 0.2, 0.5, 0.8 through the kinship matrix;
  covariates `int` (intercept) or `cov2` (intercept, N(0,1), 0/1); 250 null phenotypes
  per cell tested on 2,000 SNPs (500,000 null tests per cell and test); 100 power
  phenotypes per cell and effect size (one causal SNP explaining q = 5% or 10%).
  Tests: `wald` (`-lmm 1`), `lrt` (`-lmm 2`), `score` (`-lmm 3`), and the Python
  prototype's `lrt_contrast` / `score_contrast` ("ML on contrasts", the likelihood with
  the directions of null(K) spanned by the covariates removed).
- Multivariate (block `mvlmm`): two traits, intercept only, 50 replicate phenotype pairs
  per setting and heritability, 200 SNPs; `failed_runs` = GEMMA runs that stopped
  (`LUDecomp`, "output range error" / "input domain error"); the type I errors are over
  the finished runs only, a selected subset.

## Columns (main ones)

- `null_ml_at_lmax`, `snp_ml_at_lmax` (and `_lmin`, `_reml_`): share of null-model / per-SNP
  fits with lambda at the bound.
- `t1e_<alpha>`: rejection rate of null tests at alpha; `_cp_lo/_cp_hi` Clopper-Pearson
  95% interval over tests (too narrow: the SNPs of a phenotype are not independent tests),
  `_boot_lo/_boot_hi` bootstrap over phenotypes (1,000 resamples).
- `lambda_gc`: genomic control factor of the null p-values.
- `power_q<q>_1e-4`: power at 1e-4 for a causal SNP explaining q; `power_q<q>_n` phenotypes.
- `ml_contrast_v10b.csv`: `method` (GEMMA default, Python prototype, GEMMA `-ml-contrast`),
  `agree_with` / `agree_max_dlog10p` / `agree_median_dlog10p` (agreement of GEMMA
  `-ml-contrast` with the prototype), `prototype_null_k_test` (see the correction below).

## Correction (v10b, applied here)

The Python prototype's test for "covariate direction in null(K)" used an absolute tolerance
on singular values. With the intercept-only design and a kinship matrix read back from
text it missed the intercept in **bxd_gk1, bxd_gk2, hs_n200, hs_n500, hs_n1000**
(covariates `int`) and fell back to plain ML. `ml_study.py` here has the scale-free rule
GEMMA `-ml-contrast` uses.

- `ml_contrast_v10b.csv` keeps those 40 original prototype rows (marked
  `prototype_null_k_test = missed`) and adds the re-run rows next to them.
- `ml_bound_v10a.csv` here has those cells' `lrt_contrast` and `score_contrast` rows
  **replaced** by the re-run rows (same phenotypes and SNPs, every column recomputed;
  bootstrap intervals are new draws), and the cells' `null_ml_contrast_at_lmax` /
  `snp_ml_contrast_at_lmax` corrected on all their rows. Column `contrast_rows_corrected`
  is `v10b` on the changed rows. The change is small: type I error at 0.05 moves by at
  most 0.0011 (hs_n200, h2 = 0.8, LRT: 0.0533 -> 0.0522); the share of null fits at -lmax
  with ML on contrasts drops where plain ML had hit the bound (hs_n200, h2 = 0.8: 0.512 ->
  0.008). No number quoted in the manual changes (they come from the GEMMA rows, and the
  "ML on contrasts" figures quoted, n = 30, are from an unaffected setting).

## Reproduce

```sh
# one univariate setting (Bouchet: 4 cores, ~0.1-2 h per setting)
python3 doc/dev/studies/ml_study.py hs_n200 OUT --gemma bin/gemma --example example \
    --simhuman test/bench/simulate_human.py --reps 250 --powreps 100
# one multivariate setting
python3 doc/dev/studies/ml_mvlmm.py hs_n200 OUT_MV --gemma bin/gemma --example example \
    --simhuman test/bench/simulate_human.py
python3 doc/dev/studies/ml_table.py OUT OUT_MV TABLES
```

Settings: `bxd_gk1 bxd_gk2 hs_n50 hs_n100 hs_n200 hs_n500 hs_n1000 hu_n30 hu_n60 hu_n100
hu_n200 hu_n500 hu_n1000`. Seeds are fixed per setting. v10b re-ran the `lmm` cells with
`--gemma-flags -ml-contrast` and `--gemma-flags -precise-cov` (GEMMA 1.0.1-dev). Needs
Python 3 with numpy and scipy.
