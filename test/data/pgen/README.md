Synthetic PLINK 2 fixtures for test/regression/test_pgen.py (v10b B4). Made with
runs/v10b_scripts/b4_fixtures.py (seed 20261224) and plink2 v2.0.0-b.1.4 from VCFs:

- hc.pgen/.pvar/.psam: 40 samples, 26 records on chromosomes 1-2, hard calls with ~5%
  missing; rs6 has ID '.'; rs10 is multi-allelic (ALT G,T). hc_geno.txt/hc_anno.txt: the
  25 bi-allelic records as BIMBAM (allele1 = ALT), the same values.
- ds.pgen/.pvar/.psam: 40 samples, 20 records with dosages in steps of 0.25 (exact in
  decimal and in pgen's 1/16384), ~5% missing; ds_geno.txt/ds_anno.txt: the same as BIMBAM.
- pheno.txt (2 columns), cov.txt (intercept + 1 covariate).
