#!/usr/bin/env python3
"""Hard small inputs for the high-precision reference ("oracle") of the univariate LMM.

  make_cases.py OUTDIR      (needs numpy; never overwrites an existing case directory)

Writes one directory per case with BIMBAM files and the GEMMA arguments:
  geno.txt    test SNPs (BIMBAM mean genotypes, NA = missing)
  anno.txt    their annotation
  kgeno.txt   SNPs for the relatedness matrix (gemma -gk 1), or
  k.txt       the relatedness matrix itself (case two_maxima)
  pheno.txt   one phenotype column (NA = missing)
  cov.txt     covariates, first column the intercept
  args.txt    extra arguments of the -lmm run (one line, may be empty)
  widv.txt    residual weights, one per individual (-widv; weighted cases only, v10a)
  about.txt   one line: what the case tests

The data are simulated (numpy RandomState, fixed seeds), so the cases are the same on
every run. The cases are committed (test/oracle/cases/); this script documents how they
were made.
"""
import os
import sys

import numpy as np

CASES = []


def case(fn):
    CASES.append(fn)
    return fn


def genotypes(rs, n, m, maf_lo=0.05, maf_hi=0.5):
    f = rs.uniform(maf_lo, maf_hi, m)
    return rs.binomial(2, f, size=(n, m)).astype(float)


def kinship_snps(rs, n, m=200):
    return genotypes(rs, n, m)


def polygenic(rs, G):
    Z = G - G.mean(axis=0)
    s = Z.std(axis=0)
    s[s == 0] = 1
    Z = Z / s
    g = Z @ rs.normal(0, 1, Z.shape[1])
    return (g - g.mean()) / (g.std() or 1)


def phenotype(rs, W, g, h2, alpha=None):
    n = W.shape[0]
    e = rs.normal(0, 1, n)
    y = np.sqrt(h2) * g + np.sqrt(1 - h2) * e
    if alpha is None:
        alpha = np.r_[0.5, 0.3 * np.ones(W.shape[1] - 1)]
    return W @ alpha + y


def write_case(out, name, about, X, Kg=None, K=None, y=None, W=None, args='',
               fmt='%.6g', yfmt='%.10g', rs_prefix='rs', wts=None):
    d = os.path.join(out, name)
    if os.path.exists(d):
        sys.exit(d + ' exists')
    os.makedirs(d)
    n, m = X.shape

    def gline(rs, j, col):
        vals = ['NA' if np.isnan(v) else (fmt % v) for v in col]
        return '%s%d, A, G, %s\n' % (rs, j + 1, ', '.join(vals))

    with open(os.path.join(d, 'geno.txt'), 'w') as f:
        for j in range(m):
            f.write(gline(rs_prefix, j, X[:, j]))
    with open(os.path.join(d, 'anno.txt'), 'w') as f:
        for j in range(m):
            f.write('%s%d, %d, %d\n' % (rs_prefix, j + 1, 1000 * (j + 1), 1 + (j >= m // 2)))
    if Kg is not None:
        with open(os.path.join(d, 'kgeno.txt'), 'w') as f:
            for j in range(Kg.shape[1]):
                f.write(gline('k', j, Kg[:, j]))
    if K is not None:
        with open(os.path.join(d, 'k.txt'), 'w') as f:
            for row in K:
                f.write('\t'.join('%.17g' % v for v in row) + '\n')
    with open(os.path.join(d, 'pheno.txt'), 'w') as f:
        for v in y:
            f.write(('NA' if np.isnan(v) else yfmt % v) + '\n')
    with open(os.path.join(d, 'cov.txt'), 'w') as f:
        for row in W:
            f.write('\t'.join('%.10g' % v for v in row) + '\n')
    if wts is not None:
        with open(os.path.join(d, 'widv.txt'), 'w') as f:
            for v in wts:
                f.write(('NA' if np.isnan(v) else '%.10g' % v) + '\n')
    with open(os.path.join(d, 'args.txt'), 'w') as f:
        f.write(args + '\n')
    with open(os.path.join(d, 'about.txt'), 'w') as f:
        f.write(about + '\n')


def base(seed, n, m=20, mk=200, ncov=1):
    rs = np.random.RandomState(seed)
    Kg = kinship_snps(rs, n, mk)
    X = genotypes(rs, n, m)
    W = np.c_[np.ones(n), rs.normal(0, 1, (n, ncov))]
    g = polygenic(rs, Kg)
    return rs, Kg, X, W, g


@case
def baseline(out):
    rs, Kg, X, W, g = base(101, 100)
    y = phenotype(rs, W, g, 0.5)
    y += 0.4 * (X[:, 0] - X[:, 0].mean())
    write_case(out, 'baseline', 'n = 100, h2 = 0.5, one SNP with an effect', X, Kg, y=y, W=W)


@case
def h2_zero(out):
    rs, Kg, X, W, g = base(102, 100)
    y = phenotype(rs, W, g, 0.0)
    write_case(out, 'h2_zero', 'no genetic variance: lambda at l_min', X, Kg, y=y, W=W)


@case
def h2_one(out):
    rs, Kg, X, W, g = base(103, 100)
    y = W @ np.r_[0.5, 0.3] + g + 1e-4 * rs.normal(0, 1, 100)
    write_case(out, 'h2_one', 'almost no residual variance: lambda at l_max', X, Kg, y=y, W=W)


@case
def duplicates(out):
    rs = np.random.RandomState(104)
    n0, k = 50, 10
    Kg = kinship_snps(rs, n0)
    X = genotypes(rs, n0, 20)
    Kg = np.r_[Kg, Kg[:k]]
    X = np.r_[X, X[:k]]
    n = n0 + k
    W = np.c_[np.ones(n), rs.normal(0, 1, n)]
    y = phenotype(rs, W, polygenic(rs, Kg), 0.5)
    write_case(out, 'duplicates', '10 duplicated individuals: singular K, tiny negative '
               'eigenvalues', X, Kg, y=y, W=W)


@case
def low_rank_k(out):
    rs, Kg, X, W, g = base(105, 80, mk=3)
    y = phenotype(rs, W, g, 0.3)
    write_case(out, 'low_rank_k', 'K from 3 SNPs (rank <= 3)', X, Kg, y=y, W=W)


@case
def near_collinear_cov(out):
    rs, Kg, X, W, g = base(106, 100)
    W = np.c_[W, W[:, 1] + 1e-7 * rs.normal(0, 1, 100)]
    y = phenotype(rs, W, g, 0.5)
    write_case(out, 'near_collinear_cov', 'covariate 3 = covariate 2 + 1e-7 noise', X, Kg,
               y=y, W=W)


@case
def snp_collinear_cov(out):
    rs, Kg, X, W, g = base(107, 100)
    W = np.c_[W, X[:, 0]]  # the first test SNP is also a covariate
    y = phenotype(rs, W, g, 0.5)
    write_case(out, 'snp_collinear_cov', 'SNP 1 equals covariate 3 (-r2 1 keeps it)', X, Kg,
               y=y, W=W, args='-r2 1')


@case
def near_monomorphic(out):
    rs, Kg, X, W, g = base(108, 100)
    X[:, 0] = 0
    X[3, 0] = 1  # one heterozygote
    X[:, 1] = 2
    X[7, 1] = 1  # one heterozygote of the other allele
    y = phenotype(rs, W, g, 0.5)
    write_case(out, 'near_monomorphic', 'SNPs with one heterozygote (-maf 0)', X, Kg, y=y,
               W=W, args='-maf 0')


def scaled(name, seed, scale, shift, about):
    def f(out):
        rs, Kg, X, W, g = base(seed, 100)
        y = phenotype(rs, W, g, 0.5)
        y += 0.4 * (X[:, 0] - X[:, 0].mean())
        write_case(out, name, about, X, Kg, y=y * scale + shift, W=W, yfmt='%.12g')
    f.__name__ = name
    return case(f)


scaled('pheno_tiny', 109, 1e-8, 0.0, 'phenotype scaled by 1e-8')
scaled('pheno_huge', 110, 1e8, 0.0, 'phenotype scaled by 1e8')
scaled('pheno_shift', 111, 1.0, 1e6, 'phenotype shifted by 1e6')


@case
def outlier(out):
    rs, Kg, X, W, g = base(112, 100)
    y = phenotype(rs, W, g, 0.5)
    y[17] += 50.0
    write_case(out, 'outlier', 'one phenotype 50 sd away', X, Kg, y=y, W=W)


@case
def missing_pheno(out):
    rs, Kg, X, W, g = base(113, 120)
    y = phenotype(rs, W, g, 0.5)
    y[rs.rand(120) < 0.5] = np.nan
    write_case(out, 'missing_pheno', 'half of the phenotypes missing', X, Kg, y=y, W=W)


@case
def missing_geno(out):
    rs, Kg, X, W, g = base(114, 100)
    y = phenotype(rs, W, g, 0.5)
    X[rs.rand(*X.shape) < 0.3] = np.nan
    write_case(out, 'missing_geno', '30% of the test genotypes missing (-miss 1)', X, Kg,
               y=y, W=W, args='-miss 1')


@case
def n5(out):
    rs = np.random.RandomState(115)
    n = 5
    Kg, X = kinship_snps(rs, n), genotypes(rs, n, 10, 0.3, 0.5)
    W = np.ones((n, 1))
    y = phenotype(rs, W, polygenic(rs, Kg), 0.5, alpha=np.r_[0.5])
    write_case(out, 'n5', 'n = 5, intercept only', X, Kg, y=y, W=W, args='-maf 0')


@case
def n10(out):
    rs = np.random.RandomState(116)
    n = 10
    Kg, X = kinship_snps(rs, n), genotypes(rs, n, 15, 0.2, 0.5)
    W = np.c_[np.ones(n), rs.normal(0, 1, n)]
    y = phenotype(rs, W, polygenic(rs, Kg), 0.5)
    write_case(out, 'n10', 'n = 10, two covariates', X, Kg, y=y, W=W, args='-maf 0')


@case
def huge_effect(out):
    rs, Kg, X, W, g = base(117, 200)
    y = phenotype(rs, W, g, 0.5)
    y += 8.0 * (X[:, 0] - X[:, 0].mean()) + 40.0 * (X[:, 1] - X[:, 1].mean())
    write_case(out, 'huge_effect', 'SNP effects with p near underflow', X, Kg, y=y, W=W)


@case
def long_digits(out):
    rs, Kg, X, W, g = base(118, 100)
    X = X + rs.uniform(-0.3, 0.3, X.shape)
    X = np.clip(X, 0, 2)
    y = phenotype(rs, W, g, 0.5) + 0.3 * X[:, 0]
    write_case(out, 'long_digits', 'dosages with 15 significant digits', X, Kg, y=y, W=W,
               fmt='%.15g', yfmt='%.15g')


@case
def two_maxima(out):
    """A relatedness matrix and phenotype whose null ML log-likelihood in lambda has two
    local maxima: K = Q diag(0, d) Q' with 1/sqrt(n) as the eigenvector of eigenvalue 0 (so
    K is centred), the other eigenvalues in 2-4 groups of random size and scale, and the
    phenotype's rotated components z of random scale per group. The first seed (from
    0) whose likelihood on a 4001-point log grid over [1e-5, 1e5] has two local maxima
    within 5 log-likelihood units is used. K is given (k.txt)."""
    n = 40
    lam = np.logspace(-5, 5, 4001)
    for seed in range(100000):
        rs = np.random.RandomState(seed)
        g = rs.randint(2, 5)
        sizes = rs.multinomial(n - 1, np.ones(g) / g)
        d = np.concatenate([np.full(s, 10 ** rs.uniform(-6, 4)) for s in sizes])
        z = np.concatenate([rs.normal(0, 10 ** rs.uniform(-2, 2), s) for s in sizes])
        h = 1.0 / (1.0 + np.outer(lam, d))
        f = -0.5 * np.log(1.0 + np.outer(lam, d)).sum(axis=1) - 0.5 * n * np.log((h * z ** 2).sum(axis=1))
        peaks = [i for i in range(1, len(f) - 1) if f[i] > f[i - 1] and f[i] > f[i + 1]]
        if len(peaks) >= 2 and abs(f[peaks[0]] - f[peaks[1]]) < 5:
            A = np.random.RandomState(seed).normal(0, 1, (n, n))
            A[:, 0] = 1.0
            Q, _ = np.linalg.qr(A)
            K = Q @ np.diag(np.r_[0.0, d]) @ Q.T
            K = (K + K.T) / 2
            y = Q @ np.r_[0.0, z] + 1.0
            X = genotypes(rs, n, 10, 0.2, 0.5)
            W = np.ones((n, 1))
            write_case(out, 'two_maxima', 'null ML log-likelihood with two local maxima '
                       '(seed %d, lambda %.3g and %.3g on the grid)' % (seed, lam[peaks[0]],
                                                                         lam[peaks[1]]),
                       X, K=K, y=y, W=W)
            return
    sys.exit('two_maxima: no seed found')


@case
def moderate_two_cov(out):
    rs, Kg, X, W, g = base(119, 200, ncov=2)
    y = phenotype(rs, W, g, 0.3)
    y += 0.25 * (X[:, 2] - X[:, 2].mean())
    write_case(out, 'moderate_two_cov', 'n = 200, h2 = 0.3, two covariates', X, Kg, y=y, W=W)


@case
def tiny_maf_large_n(out):
    rs, Kg, X, W, g = base(120, 200)
    X[:, 0] = 0
    X[rs.choice(200, 3, replace=False), 0] = 1  # three heterozygotes (maf 0.0075)
    y = phenotype(rs, W, g, 0.5)
    write_case(out, 'tiny_maf_large_n', 'SNP with 3 heterozygotes in 200 (-maf 0)', X, Kg,
               y=y, W=W, args='-maf 0')


# Residual weights (-widv, v10a A5): Var(y) = tau^-1 (lambda K + diag(w)); the phenotypes
# are simulated from that model, so the weighted fit is the right one.
def weighted(rs, W, g, h2, w, alpha=None):
    n = W.shape[0]
    e = rs.normal(0, 1, n) * np.sqrt(w)
    if alpha is None:
        alpha = np.r_[0.5, 0.3 * np.ones(W.shape[1] - 1)]
    return W @ alpha + np.sqrt(h2) * g + np.sqrt(1 - h2) * e


@case
def weighted_baseline(out):
    rs, Kg, X, W, g = base(121, 100)
    w = rs.uniform(0.5, 3.0, 100)
    y = weighted(rs, W, g, 0.5, w)
    write_case(out, 'weighted_baseline', 'n = 100, h2 = 0.5, residual weights in [0.5, 3] '
               '(-widv)', X, Kg, y=y, W=W, wts=w)


@case
def weighted_strain_means(out):
    # strain means of 1-10 replicates: residual variance 1 / replicates
    rs, Kg, X, W, g = base(122, 60)
    reps = rs.randint(1, 11, 60)
    w = 1.0 / reps
    y = weighted(rs, W, g, 0.6, w)
    write_case(out, 'weighted_strain_means', 'n = 60 strain means of 1-10 replicates '
               '(-widv 1/replicates), h2 = 0.6', X, Kg, y=y, W=W, wts=w)


@case
def weighted_two_cov(out):
    rs, Kg, X, W, g = base(123, 150, ncov=2)
    w = np.exp(rs.normal(0, 0.7, 150))
    y = weighted(rs, W, g, 0.3, w)
    y += 0.3 * (X[:, 4] - X[:, 4].mean())
    w[7] = np.nan  # an individual without a weight is not analysed
    write_case(out, 'weighted_two_cov', 'n = 150, two covariates, log-normal residual '
               'weights, one missing weight, one causal SNP', X, Kg, y=y, W=W, wts=w)


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    only = sys.argv[2:]  # optional: names of the cases to write
    for f in CASES:
        if not only or f.__name__ in only:
            f(out)
    print(len(CASES), 'cases in', out)


if __name__ == '__main__':
    main()
