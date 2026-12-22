# Benchmarks on simulated data

`simulate.py` writes genotypes and phenotypes for `n` individuals and `p` SNPs with a fixed
seed (BIMBAM mean genotypes, annotation and phenotypes, plus the same data as PLINK
`.bed/.bim/.fam`). Genotypes follow a Balding-Nichols model with 5 subpopulations
(Fst 0.05); phenotypes are polygenic (100 causal SNPs, h2 = 0.5 per trait, genetic
correlation 0.5, residual correlation 0.2). 2% of genotypes are missing (PLINK) or
mean-imputed (BIMBAM).

`run_bench.py` runs one binary over the benchmark modes and appends wall time and peak
memory (the child's `ru_maxrss`) to `<out>/bench.csv`:

| mode | GEMMA options |
|---|---|
| `gk` | `-gk 1` |
| `lmm` | `-n 1 -k <gk output> -lmm 4` |
| `mvlmm` | `-n 1 2 -k <gk output> -lmm 1` |
| `bslmm` | `-n 1 -bslmm 1 -w 500 -s 1000 -seed 1` |
| `vc` | `-n 1 -k <gk output> -vc 1` (phenotypes and kinship only) |

`run_bench.py --out B --compare A` compares one output file per mode of run `B` with run
`A` using the golden tolerance (`test/golden/compare.py`, including the thread rules).

```sh
make bench                                   # bin/gemma, dev sizes, 1 BLAS thread
make bench BENCH_THREADS=8 BENCH_OUT=/tmp/b8
```

Dev sizes (`n = 1000`, `p = 10,000` and `100,000`) are the default; data go to
`../data/bench` (outside the repository) unless `BENCH_DATA` is set. Larger sizes need
Xiang's approval first (see `CLAUDE.md`, dev mode).

## Human-like data (v07)

`simulate_human.py` writes unrelated individuals and independent SNPs (genotypes
~ Binomial(2, maf), maf ~ Uniform(0.01, 0.5), about 1% missing, 10 chromosomes), two
covariates, and three traits: a null trait, a trait with h2 = 0.3 (polygenic plus 10 causal
SNPs, listed in `<prefix>.causal.txt`) and a second trait correlated with it (mvLMM). Fixed
seed, numpy's legacy `RandomState`. PLINK and BIMBAM files:

    python3 test/bench/simulate_human.py --n 5000 --p 100000 --out data/bench/human_n5000_p100000

The golden case set `*_human*` uses `--n 1000 --p 5000` (PLINK only, `test/golden/data/`).

Genotypes are written by chunks of 10,000 SNPs, so memory grows with n only (about
0.5 GB per 1,000 individuals; n = 20,000 needs ~10 GB whatever p is). Use `--no-bimbam`
for stress-test sizes. `test_simulate_human.py` checks that the output bytes do not change
(the hashes of the v07 version, which held the n x p matrix in memory) and the memory bound.
