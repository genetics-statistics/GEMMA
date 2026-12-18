# GEMMA open issue and PR triage

Snapshot: **2026-12-16**, `genetics-statistics/GEMMA` at commit `ce5e778` (VERSION 0.98.5).
Open items: **68 issues + 2 pull requests = 70**.

This file is the work queue for the v1.0 modernization. Claude Code works through it in
the order given in `ROADMAP.md`. Section 4 holds draft replies; Xiang approves them once
(as a batch), then Claude Code verifies each technical claim against the source, posts,
labels and closes.

## 1. Summary by category

| Category | Count | Issues |
|---|---:|---|
| A. Bug: silent wrong results (P0) | 5 | #311, #310, #309, #308, #280 |
| B. Bug: crash, failure or robustness (P1) | 12 | #287, #275, #274, #273, #261, #255, #241, #184, #145, #141, #120, N1 |
| C. Needs reproduction or investigation | 6 | #301, #298, #267, #254, #190, #94 |
| D. Performance (P1) | 4 | #288, #265, #243, #127 |
| E. Usability: error messages, validation, filter reporting (P2) | 12 | #306, #282, #279, #278, #276, #266, #262, #252, #249, #234, #175, #72 |
| F. Infrastructure: support channel | 1 | #291 |
| G. Feature, in scope for v1.0 | 6 | #292, #240, #235, #209, #163, #156 |
| H. Feature, deferred to post-1.0 | 4 | #284, #238, #165, #34 |
| I. Support question: reply and close | 16 | #305, #302, #300, #296, #286, #281, #277, #271, #270, #263, #257, #256, #251, #250, #248, #244 |
| J. Out of scope (gemma-wrapper) | 2 | #272, #260 |
| K. Insufficient information | 1 | #259 |
| **Pull requests** | 2 | #307 (merge), #269 (needs Xiang's statistical review) |

Several support questions (I) also point to documentation or validation gaps. Those are
cross-referenced to the matching work item so the fix and the reply go out together.

## 2. Full table

Priority: P0 = silent wrong results; P1 = crash/failure/major slowness; P2 = usability;
P3 = nice to have. Phase refers to `ROADMAP.md`.

| # | Title (shortened) | Cat. | Pri. | Phase | Action |
|---|---|---|---|---|---|
| 311 | `-g` with CRLF line ends: last-column `NA` read as genotype 0 | A | P0 | 1 | Strip `\r` in every text reader; CRLF fixtures for all input file types |
| 310 | Last SNP dropped when genotype file lacks trailing newline | A | P0 | 1 | Fix read loop; fixture without trailing newline (all text inputs) |
| 309 | `safe_sqrt` returns sqrt(\|x\|) for negative x, so se(pve) looks valid | A | P0 | 1 | Return NaN (warn) for negative variance; 0 only for round-off negatives. Documented output change |
| 308 | `-lmm 1/4` with `-bfile`: failed REML SNP inherits previous SNP's p/beta/se | A | P0 | 1 | Reset per-SNP results every iteration; write `nan` on failure; make BIMBAM path consistent (currently 0). Documented output change |
| 307 | PR: Fix macOS arm64 build (fenv polyfill only on x86_64) | PR | P0 | 0 | Review and merge first; closes #287 |
| 306 | GSL "matrix is singular" after adding Breed covariate | E | P2 | 2 | Covariate rank check that names collinear columns; reply (categorical coding, see #270) |
| 305 | `-gxe` input format for paired measurements | I | P3 | 5 | Reply (draft below); link #292 |
| 302 | GWAS validity when batch fully confounded with phenotype | I | P3 | 5 | Reply (design issue, not software) |
| 301 | Discontinuous extreme p-values (gap in Manhattan plot) | C | P1 | 1 | Reproduce with simulated strong signals; check tail-probability precision and lambda optimisation |
| 300 | How to get residuals (BSLMM) | I | P3 | 5 | Reply after checking `prdt.cpp`; consider `-output-residuals` (post-1.0) |
| 298 | Binary trait 0/1: controls treated as missing | C | P2 | 1 | Likely PLINK 0 = missing in `.fam`; verify `ReadFile_fam`; document coding |
| 296 | LMM with very small samples (~60) | I | P3 | 5 | Reply and close (already labelled notabug) |
| 292 | Allow PSD K / loading matrix Z (replicates per strain) | G | P2 | 4 | Accept PSD K (zero eigenvalues are fine because λK+I stays PD); optional Z mapping. Needs Xiang |
| 291 | Google group not accessible | F | P1 | 0 | Enable GitHub Discussions; update README, issue templates and bots |
| 288 | Multi-trait (mvLMM) extremely slow (n=90, 5 traits) | D | P1 | 3 | Same work item as #243 |
| 287 | macOS incompatibility (fenv `__control`) | B | P0 | 0 | Closed by PR #307 |
| 286 | `-gxe` output: which effect is the p-value for? | I | P3 | 5 | Reply; document `-gxe` output columns |
| 284 | Random effects (U in mvLMM) | H | P3 | post-1.0 | Reply; multiple random effects in association = post-1.0 |
| 282 | Parsing failure in `ReadFile_geno` (CSV input) | E | P2 | 2 | Parser errors report line, column, token and expected format; detect CSV/header |
| 281 | Why is BIMBAM format preferred? | I | P3 | 5 | Reply; add FAQ entry |
| 280 | Identical p-values at end of run | A | P0 | 1 | Probably the same root cause as #308 (`-bfile` carry-over); confirm and close together |
| 279 | "phenotypes do not match geno file" in `ReadFile_fam` | E | P2 | 2 | Explicit message when `-n k` exceeds the number of `.fam` phenotype columns |
| 278 | Too many SNPs filtered | E | P2 | 2 | Log per-filter removal counts; document filters and how to disable them |
| 277 | Diagonal of relatedness matrix not constant | I | P3 | 5 | Reply; FAQ entry |
| 276 | "Brent did not converge" with dummy covariates | E | P2 | 2 | Covariate rank check (#175); clearer warning text |
| 275 | GSL "function value is not finite" in brent.c | B | P1 | 1 | Custom GSL error handler; per-SNP failure becomes `nan` + warning; null-model failure gives actionable message |
| 274 | GSL newton.c "function value is not finite" (n=19, pve≈1) | B | P1 | 1 | Same work item as #275 |
| 273 | `nan` in `-lmm 2` results for one SNP (repro data attached) | B | P1 | 1 | Use attached zip as regression test; fix likelihood evaluation at boundary |
| 272 | gemma-wrapper error | J | — | 5 | Reply: report to gemma-wrapper repo; close |
| 271 | PVE = 0.999 | I | P3 | 5 | Reply (boundary estimate, small n) |
| 270 | Categorical covariates | I | P3 | 5 | Reply (k−1 dummies + intercept); documentation |
| 269 | PR: strain-specific residual variance option (mvLMM) | PR | P2 | 4 | **Xiang decides.** Changes mvLMM math; needs statistical review, rebase, tests |
| 267 | 26 linkage groups in `.bim`, only 22 in output | C | P2 | 1 | Reproduce with non-numeric chromosome names (lg01–lg26, scaffold); log per-chromosome counts |
| 266 | Very low number of analysed SNPs (17k of 4.2M) | E | P2 | 2 | Same work item as #278 |
| 265 | Kinship run-time (2,904 × 260k) very slow | D | P1 | 3 | Fast `.bed` decoding, blocked multithreaded dgemm; benchmark |
| 263 | Long haplotype absorbed as population structure | I | P3 | 5 | Reply (proximal contamination, use LOCO) |
| 262 | "number of analyzed individuals equals 0" | E | P2 | 2 | Report why individuals were dropped (missing phenotype, missing covariate, ID mismatch) |
| 261 | Parsing input file '' failed in `AnalyzeBimbamGXE` | B | P1 | 1 | Same bug as #241; close together |
| 260 | gemma-wrapper permutation output | J | — | 5 | Reply: report to gemma-wrapper repo; close |
| 259 | "FAILED error" (empty template) | K | — | 5 | Reply and close |
| 257 | Phenotype format for eQTL with multiple samples per individual | I | P3 | 5 | Reply; link #292 |
| 256 | Longitudinal phenotype data | I | P3 | 5 | Reply; link #292 |
| 255 | `-lmm 9` missing in mvLMM, garbled output | B | P1 | 1 | Reject `-lmm 9` with mvLMM with a clear error (compatible) |
| 254 | BSLMM `-predict`: all SNPs missing, predictions NA | C | P2 | 1 | Reproduce on mouse example; fix or add clear SNP-matching error |
| 252 | GSL "matrix is singular" (mvLMM, 71 ind., 9 traits) | E | P2 | 2 | mvLMM pre-flight checks (d vs n, phenotype correlation, Vg/Ve conditioning) |
| 251 | How to find significant SNPs from BSLMM | I | P3 | 5 | Reply (use PIP); FAQ entry |
| 250 | Fixed effect for binary traits | I | P3 | 5 | Reply |
| 249 | GSL "matrix is singular" (mvLMM, 2 traits) | E | P2 | 2 | Same work item as #252 |
| 248 | Is `beta` the allelic effect size? | I | P3 | 5 | Reply; document effect allele (#240) |
| 244 | Which beta to use for meta-analysis from mvLMM | I | P3 | 5 | Reply |
| 243 | Multivariate GEMMA hangs forever (bug, test data in repo) | D | P1 | 3 | Profile with `test/data/issue243`; per-SNP parallelism, warm starts |
| 241 | GXE BIMBAM read typo: `file_gene` should be `file_geno` | B | P0 | 1 | One-line fix + `-gxe` regression test |
| 240 | Major-allele coding flips additive effect sign | G | P2 | 2 | Document effect allele explicitly; warn when allele1 frequency > 0.5 (no default change) |
| 238 | Correct for X chromosome | H | P3 | post-1.0 | Keep open, label post-1.0 |
| 235 | Additive effect documentation | G | P2 | 2 | Documentation (with #240) |
| 234 | Options for disabling filters | E | P2 | 2 | Same work item as #278 |
| 209 | Output Cov(σ²) for summary-statistics VC model | G | P3 | 4 | Add covariance matrix output (new file, additive) |
| 190 | "Bad RS format" in `ReadFile_anno` with example data (v0.98.1) | C | P2 | 1 | Retest with current build; probably line endings (#311); close if not reproducible |
| 184 | `nan` results in 0.98 but not 0.96 (`-lmm 2`) | B | P1 | 1 | Same work item as #273 |
| 175 | Identify correlated covariates/phenotypes | E | P2 | 2 | Rank and correlation checks (shared with #306, #276, #252) |
| 165 | Genome-browser output | H | P3 | post-1.0 | GeneNetwork-specific; close as not planned |
| 163 | Quantile normalisation of phenotypes | G | P3 | 4 | New optional flag (e.g. `-qnorm`); off by default |
| 156 | MAF filter per environment with `-gxe` | G | P3 | 4 | New optional per-environment MAF filter; off by default |
| 145 | LOCO computes all SNPs if no markers on a chromosome | B | P1 | 4 | Fix inside built-in LOCO work |
| 141 | Segfault with empty (NaN) genotype columns | B | P1 | 1 | Robust token parsing; clear error |
| 127 | Writing large kinship matrix very slow | D | P1 | 3 | Fast buffered writer; progress message; optional binary/gz output |
| 120 | BSLMM: 32-bit integer overflow in `cblas_dgemm` | B | P1 | 1 | Chunk large products so every BLAS dimension fits int32; test |
| 94 | `Calcab()` never invoked | C | P2 | 1 | Determine whether `param0->ab` is used uninitialised (would be a bug) or is dead code. Needs Xiang |
| 72 | Check matrix properties (5 of 7 done) | E | P2 | 2 | Add remaining checks (related pairs, MAF problems) as warnings |
| N1 | BXD `-lmm 1`/`-lmm 4` with covariates aborts in GSL `beta_inc` ("too many iterations", GSL 2.9); found by the golden harness, no GitHub issue | B | P1 | 1 | Check GSL-version dependence (2.7 vs 2.9); find the SNP and F statistic / df; GSL error handler (#275) writes `nan` for that SNP; promote `lmm1_bxd_cov`, `lmm4_bxd_cov` to golden cases |
| 34 | Dominance effects | H | P3 | post-1.0 | Reply: recode genotypes as a workaround; keep open as post-1.0 |

## 3. Notes on bugs and investigations

**Silent wrong results (A).** These go first because they change published-style output
without any warning. Each fix gets (1) a minimal fixture that reproduces the problem on
the current code, (2) the fix, and (3) a golden-output update recorded in
`test/golden/CHANGES.md` with the issue number. #308 and #309 deliberately change output
values (`nan` instead of a wrong number), so they need the `needs-xiang` label before merge.

**#301 (p-value gaps).** Hypotheses, in order: (a) loss of precision in the tail
probability for very large test statistics; (b) the λ optimisation hitting a bound under
strong signal; (c) output formatting. Plan: simulate SNPs with very large effects,
recompute p-values from the reported statistics at high precision (e.g. in R with
`log.p = TRUE`), and compare.

**#298 (binary 0/1).** PLINK treats phenotype 0 as missing and `plink --make-bed`
rewrites it as −9, which would explain the drop from 624 to 107 individuals. Check
`ReadFile_fam` to see whether GEMMA itself also treats 0 as missing, then document the
coding clearly for `.fam` versus `-p` phenotype files.

**#94 (`Calcab`).** If `ab` is read anywhere in `CalcLambda` or the likelihood code without
being set, this is a correctness bug affecting results. If it is never read, remove the
dead code. Report findings to Xiang before changing anything.

**N1 (BXD `-lmm 1/4` abort).** Items numbered N*n* were found during the 1.0 work and
have no GitHub issue. N1: `-lmm 1` and `-lmm 4` on BXD with `BXD_covariates2.txt` and
`-maf 0.1` stop in GSL's incomplete beta function (`gsl_sf_beta_inc`, "too many
iterations") with GSL 2.9; `-lmm 2/3/9` on the same data run. The p-value of the Wald
(and score) F test is computed with `gsl_cdf_fdist_Q`, which calls `beta_inc`. Golden
cases `lmm1_bxd_cov`, `lmm4_bxd_cov` are `xfail` until fixed (together with #275).

**v02 findings (2026-12-16, details in the v02 report).**
- N1 / #273: root cause is the Newton refinement in `CalcLambda` cycling next to
  l_min = 1e-5; the whole fit is then returned as nan (GSL 2.9 aborts on the nan
  statistic, GSL 2.7 writes nan). Fixes: no test at λ = nan (#308 branch), Brent
  fallback (#273 branch, needs Xiang).
- #301: GEMMA's p-values equal the exact tail probabilities of its statistics
  (|Δlog10 p| ≤ 4.3e-5 down to 1e-263); no precision, formatting or λ-bound cause found.
- #267: not reproduced (non-numeric chromosome names are kept); likely filters.
- #298: GEMMA reads 0 in `.fam` as a value; PLINK turns 0 into missing for
  case/control traits. Documentation item.
- #254: no NA phenotype → nobody to predict (fixed: clear error).
- #190: blank line in the `-a` file (fixed: skipped; gzip supported).
- #94: `ab` is never read (all `e_mode` = 0): dead code.

**#269 (PR).** External contribution from 2023 that changes the mvLMM likelihood. Claude
Code should summarise the math change, rebase it, run the golden tests and report.
Whether to accept it is Xiang's decision.

## 4. Draft replies (approve as a batch, then post)

Before posting, Claude Code checks every technical statement against the current source
and the manual, adjusts if needed, and adds a link to the relevant documentation page once
it exists. Items marked *(verify)* contain claims that particularly need checking.

**#305 (paired `-gxe`).** GEMMA's LMM assumes one phenotype value per individual, with K
describing relatedness among those rows; `-gxe` takes one environment value per row. For a
paired control/treatment design, the simplest valid approach is to use the
within-individual difference (treatment − control) as the phenotype in a standard `-lmm`
run; a SNP effect on the difference is the SNP×treatment interaction. A long format with
duplicated individuals would need an observation-level relatedness matrix (ZKZᵀ) plus an
individual-level random effect, which GEMMA 0.98 does not support. Support for replicated
designs is tracked in #292.

**#302 (batch = phenotype).** When sequencing batch is completely confounded with the
phenotype, no method can separate genetic effects from batch effects: any batch-specific
genotyping artefact looks like association and inflates SNP-heritability estimates, and
adding batch as a covariate is impossible because it is collinear with the phenotype.
Mitigations are strict QC for differential missingness and allele-frequency differences
between batches, re-genotyping a subset on both platforms, and replication in an
unconfounded sample. Results from this design should be interpreted with great caution.
Closing as this is a design question rather than a software issue.

**#300 (residuals).** *(verify against `prdt.cpp`)* `-predict` returns predicted phenotypes
for individuals whose phenotype is missing (the test set). For in-sample residuals, combine
the estimated fixed effects with the breeding values in `.bv.txt` and subtract from the
observed phenotype. We are considering a direct residual output option for a future release.

**#296 (n ≈ 60).** GEMMA's LMM computes exact test statistics, so there is no
approximation issue at small sample sizes. With n ≈ 60, though, variance-component (PVE)
estimates will be imprecise (check `se(pve)` in the log) and power is limited. The
likelihood-ratio test (`-lmm 2`) or all tests (`-lmm 4`) are appropriate.

**#286 (`-gxe` output).** *(verify against `lmm.cpp`)* With `-gxe`, the reported p-value
tests the SNP×environment interaction, with the SNP main effect included in both null and
alternative models. Include the environmental variable in your covariate file so its main
effect is also adjusted for. To test the SNP main effect itself, run a standard `-lmm`
without `-gxe`. The v1.0 documentation will describe every output column for `-gxe`.

**#284 (random effects).** In the manual, U is the polygenic random effect whose
covariance is given by the relatedness matrix K (an n×d matrix in the multivariate model).
GEMMA's association tests support one such random effect plus residual error.
*(verify)* Variance-component estimation (`-vc`) supports multiple relatedness matrices
via `-mk`. Multiple random effects in association testing is on the post-1.0 list.

**#281 (BIMBAM).** BIMBAM mean-genotype format stores dosages (expected allele counts
between 0 and 2), so imputed genotypes with uncertainty can be used directly; PLINK `.bed`
stores hard calls only. For hard-called genotypes both formats give identical results.
"Preferred" refers to that flexibility, not to accuracy.

**#277 (kinship diagonal).** With `-gk 1`, GEMMA computes the centred relatedness matrix
K = (1/p) Σⱼ (xⱼ − x̄ⱼ)(xⱼ − x̄ⱼ)ᵀ from unstandardised genotypes, so each diagonal element
reflects that individual's genotype deviation from the sample mean (including inbreeding)
and is not constant. `-gk 2` standardises each SNP, giving diagonal values that average
close to 1. Both are valid for the LMM; the overall scale of K is absorbed by the variance
component.

**#271 (PVE = 0.999).** A PVE near 1 at small sample size usually means the likelihood is
flat and the estimate sits at the boundary; check `se(pve)` in the log, and if it is large
the data cannot pin PVE down. Other common causes are a phenotype that mainly reflects
population or family structure, and duplicated or near-identical individuals. The
association tests remain valid given the estimated variance components, but treat the PVE
value itself as uninformative here.

**#270 (categorical covariates).** GEMMA treats every covariate column as numeric. For a
categorical covariate with k levels, include k−1 indicator (0/1) columns together with
the intercept column of 1s (the first column of the `-c` file). Including all k indicators
plus the intercept makes the covariate matrix singular, a common cause of "matrix is
singular" errors (#306). v1.0 will check covariate rank and name collinear columns.

**#263 (long haplotype).** If an associated region lies on a long haplotype shared by
related individuals, the SNPs in that region also contribute to K, so the LMM partly
attributes the signal to the polygenic random effect ("proximal contamination") and loses
power. The standard remedy is leave-one-chromosome-out (LOCO): build K without the
chromosome being tested. GEMMA supports `-loco` for BIMBAM input now; v1.0 adds built-in
LOCO for all input formats in one run.

**#257 (eQTL, multiple samples per individual).** GEMMA needs one row per individual in
the phenotype and genotype files. Options: analyse each tissue or location separately, or
average samples within individual. Designs with replicate samples per individual are
tracked in #292.

**#256 (longitudinal).** GEMMA models one observation per individual, so repeated
measures are not modelled directly. A common two-stage approach is to summarise each
individual's trajectory (mean, or slope from a per-individual regression) and use the
summary as the phenotype in `-lmm`. Replicated and repeated-measures designs are tracked
in #292.

**#251 (BSLMM significance).** BSLMM does not produce p-values. Rank SNPs by their
posterior inclusion probability (PIP), the `gamma` column of the `.param.txt` output (for
example, PIP > 0.5 or the top-ranked SNPs). For p-values with multiple-testing correction,
run the LMM (`-lmm`) instead.

**#250 (fixed effect for binary traits).** Without `-c`, the only fixed effect is the
intercept. For binary traits GEMMA fits the LMM to the 0/1 values (a linear
probability model), so `beta` is on that 0/1 scale.

**#248 (`beta` as allelic effect).** Yes. With `-lmm 1` or `-lmm 4`, `beta` is the
estimated effect per copy of the allele listed as `allele1` in the output, adjusted for
covariates and the random effect, and `se` is its standard error. `-lmm 9` reports
`beta`/`se` alongside the likelihood-ratio test.

**#244 (mvLMM beta for meta-analysis).** *(verify column names)* mvLMM reports one beta per
phenotype plus their variance–covariance entries, and the p-value is a joint test across
all phenotypes. For single-trait meta-analysis (e.g. METAL), use that phenotype's beta and
the square root of its variance entry as the SE, or run the univariate LMM for that trait.

**#301 (p-value gaps).** *(v02/v03 findings)* We simulated SNPs with smoothly increasing
effect sizes and recomputed every p-value from GEMMA's own test statistics at 50-digit
precision: GEMMA's p-values agree with the exact tail probabilities down to about
1e-263 (|Δlog10 p| ≤ 4.3e-5), and the p-values of the simulated SNPs are continuous. So
the gap does not come from precision loss, output formatting or the λ optimisation. Gaps
between the top hits are expected when only a few loci are strongly associated: the
p-values of the SNPs in each locus cluster together, and nothing lies between two loci.
One note on the command: `-d plink_pca.eigenval -u plink_pca.eigenvec` are read as the
eigenvalues and eigenvectors **of the relatedness matrix K**, not as principal
components; they must come from `gemma -eigen` on the same K. Because `-k` was also
given, GEMMA used K and ignored `-d`/`-u`, so the analysis did not adjust for the PCs. To
adjust for PCs, add them as columns of a covariate file (`-c`, with a first column of 1s).

**#267 (linkage groups missing).** *(v02/v03 findings)* We could not reproduce this:
non-numeric chromosome names (lg01–lg26, scaffold names, X/Y/MT) are all kept in the
output. The most likely cause is the default SNP filters (minor allele frequency
`-maf 0.01` and missingness `-miss 0.05`): if every SNP on lg23–lg26 fails one of
them, those groups disappear from the output. v1.0 reports how many SNPs each filter
removed, per chromosome, on screen and in the log; with the current release, rerun with
`-maf 0 -miss 1` to check. Each filter can be disabled: `-maf 0`, `-miss 1`, `-hwe 0`,
`-r2 1`.

**#298 (binary 0/1).** *(v02/v03 findings)* GEMMA itself reads 0 in the sixth column of
a `.fam` file as a phenotype value; only `-9` and `NA` mean missing. The drop from 624
to 107 individuals comes from PLINK: for case/control traits PLINK uses 1 = control,
2 = case and treats 0 as missing, so `plink --make-bed` writes the controls as `-9`.
With only cases left the phenotype is constant and the model cannot be fitted (hence
`se(pve) = -nan` and "Brent did not converge"). Coding the trait as 1/2 is correct for
GEMMA: the LMM is fitted to the numeric values, and shifting 0/1 to 1/2 changes only the
intercept, not `beta`, `se` or the p-values. Alternatively give the phenotype in a
separate `-p` file. v1.0 stops with a clear message when the phenotype is constant and
points to this coding issue.

**#190 (`Bad RS format`).** *(v02 finding)* The message is caused by a blank (or
whitespace-only) line in the annotation file given with `-a`, for example an empty line
at the end of the file, or by a gzipped `-a` file, which the current release does not
decompress. Remove the blank line or decompress the file. v1.0 skips blank lines and
reads gzipped annotation files.

**#254 (`-predict` gives NA).** *(v02 finding)* `-predict` predicts the phenotype of
individuals whose phenotype is `NA` in the phenotype file used for the BSLMM fit (the
test set). If no phenotype is `NA`, there is nobody to predict; the current release then
prints "will be ignored" for every SNP and writes NA. Mark the individuals to predict as
`NA` in the phenotype file. v1.0 stops with a clear message in this case.

**#94 (`Calcab`).** *(v02 finding)* We checked every use: `ab` is only read when
`e_mode` is non-zero, and every caller sets `e_mode = 0`, so `Calcab()` not being called
has no effect on any result. The unused code is removed in v1.0 (no change in output).

**#291 (Google group).** The Google group is no longer reachable. Support has moved to
GitHub Discussions: <link once enabled>. Please post questions there.

**#272, #260 (gemma-wrapper).** This concerns gemma-wrapper, a separate project at
https://github.com/genetics-statistics/gemma-wrapper; please report it there. GEMMA v1.0
will include built-in LOCO, which removes the need for the wrapper for that use case.

**#259 (empty report).** Closing because the report contains no description or output. If
the problem persists with the latest release, please open a new issue with the command,
the full output and the `.log.txt` file.

**#34 (dominance), #238 (X chromosome).** Keep open with label `post-1.0`; for #34 add a
note that dominance can be tested now by recoding genotypes (heterozygote indicator) in a
BIMBAM file.

**#165 (genome browser).** Close as not planned: GEMMA's output is plain text and can be
loaded by any browser or plotting tool.
