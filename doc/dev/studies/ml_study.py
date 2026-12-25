#!/usr/bin/env python3
"""v10a A1: calibration of GEMMA's LMM tests when the ML lambda can sit at -lmax.

One genotype setting per call (one Slurm array task):
  bxd_gk1, bxd_gk2          BXD example, all 198 strains, -gk 1 / -gk 2
  hs_n{50,100,200,500,1000} mouse HS example (PLINK), random subsample of n mice, -gk 1
  hu_n{30,60,100,200,500,1000} simulate_human.py (p = 10,000 independent SNPs), -gk 1

For each setting and each covariate design (intercept only; intercept + N(0,1) + 0/1):
  * null phenotypes: y = g + e (+ W b), g ~ N(0, s_g^2 K) drawn through K's eigendecomposition
    (U sqrt(D) z), with K the matrix GEMMA itself computed (-gk), s_g^2 = h2 / (trace K / n),
    e ~ N(0, 1 - h2); h2 in {0, 0.2, 0.5, 0.8}; R phenotypes per h2. The LMM null holds
    exactly for every SNP. Tested on up to 2,000 SNPs spread over the genome (-snps).
  * power phenotypes: the same plus one causal SNP (one of 20 candidates with MAF >= 0.1)
    explaining q = 5% or 10% of the variance (var(x b) = q / (1 - q) x var(y without it));
    Rp phenotypes per (h2, q); each is tested on the 20 candidates and its own is used.
  GEMMA: `-lmm 4 -n-each` (Wald at REML lambda = -lmm 1, LRT at ML = -lmm 2, score at the null
  ML lambda = -lmm 3; -lmm 9 = the score and LRT columns; checked in the dev run).
  Python (this file): the same tests with "ML on contrasts" (the directions of null(K) that
  col(W) spans are removed; ML of the remaining n - s coordinates with c - s covariates);
  and, as a validation, GEMMA's own LRT recomputed for the first VAL phenotypes per cell.

Outputs in OUT/<setting>/: cells.csv (one row per cell x test), pvals_<cell>.npz (float32
p-values), validation.csv, timing. Never overwrites (exits if OUT/<setting>/cells.csv exists).

usage: ml_study.py SETTING OUT --gemma BIN --example DIR --simhuman PY [--reps 100]
       [--powreps 100] [--nsnp 2000] [--threads 4] [--val 3] [--keep-gemma-output]
"""
import argparse
import gzip
import os
import shutil
import subprocess
import sys
import time

import numpy as np
from scipy import linalg, stats

H2S = (0.0, 0.2, 0.5, 0.8)
QS = (0.05, 0.10)
ALPHAS = (0.05, 0.01, 1e-3, 1e-4)
L_MIN, L_MAX = 1e-5, 1e5
GRID = np.logspace(-5, 5, 301)
TESTS = ('wald', 'lrt', 'score', 'lrt_contrast', 'score_contrast')


def settings():
    s = {'bxd_gk1': ('bxd', 198, 1), 'bxd_gk2': ('bxd', 198, 2)}
    for n in (50, 100, 200, 500, 1000):
        s['hs_n%d' % n] = ('hs', n, 1)
    for n in (30, 60, 100, 200, 500, 1000):
        s['hu_n%d' % n] = ('hu', n, 1)
    return s


def run(cmd, log):
    with open(log, 'a') as f:
        f.write('$ ' + ' '.join(cmd) + '\n')
        f.flush()
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode:
        sys.exit('command failed (rc %d), see %s' % (r.returncode, log))


# ---------------------------------------------------------------- genotypes
def read_bimbam(path, keep=None):
    """BIMBAM mean genotypes -> (rs list, matrix SNPs x individuals, NaN for missing)."""
    op = gzip.open if path.endswith('.gz') else open
    rs, rows = [], []
    with op(path, 'rt') as f:
        for line in f:
            t = [x.strip() for x in line.replace('\t', ',').split(',')]
            if len(t) < 4:
                t = line.split()
            if keep is not None and t[0] not in keep:
                continue
            rs.append(t[0])
            rows.append([np.nan if v in ('NA', '') else float(v) for v in t[3:]])
    return rs, np.array(rows)


def read_bed(prefix):
    """PLINK .bed (SNP-major) -> (rs, a1, a0, matrix SNPs x individuals of A1 counts, NaN)."""
    bim = [l.split() for l in open(prefix + '.bim')]
    n = sum(1 for _ in open(prefix + '.fam'))
    raw = np.fromfile(prefix + '.bed', dtype=np.uint8)
    assert raw[0] == 0x6c and raw[1] == 0x1b and raw[2] == 1
    nb = (n + 3) // 4
    raw = raw[3:].reshape(len(bim), nb)
    codes = np.zeros((len(bim), nb * 4), dtype=np.uint8)
    for k in range(4):
        codes[:, k::4] = (raw >> (2 * k)) & 3
    codes = codes[:, :n]
    # 00 hom A1 -> 2, 10 het -> 1, 11 hom A2 -> 0, 01 missing (GEMMA counts allele 1)
    g = np.choose(codes, [2.0, np.nan, 1.0, 0.0])
    return [b[1] for b in bim], [b[4] for b in bim], [b[5] for b in bim], g


def write_bimbam(path, rs, a1, a0, g):
    with open(path, 'w') as f:
        for j in range(len(rs)):
            v = ['NA' if np.isnan(x) else ('%g' % x) for x in g[j]]
            f.write('%s, %s, %s, %s\n' % (rs[j], a1[j], a0[j], ', '.join(v)))


def prep_genotypes(kind, n, d, a):
    """Writes d/geno.txt (BIMBAM, exactly the n analysed individuals); returns its path."""
    rng = np.random.default_rng({'bxd': 11, 'hs': 23, 'hu': 37}[kind] * 100003 + n)
    if kind == 'bxd':
        src = os.path.join(a.example, 'BXD_geno.txt.gz')
        dst = os.path.join(d, 'geno.txt.gz')
        shutil.copyfile(src, dst)
        return dst
    if kind == 'hs':
        rs, a1, a0, g = read_bed(os.path.join(a.example, 'mouse_hs1940'))
        idx = np.sort(rng.choice(g.shape[1], n, replace=False))
        np.savetxt(os.path.join(d, 'individuals.txt'), idx, fmt='%d')
        dst = os.path.join(d, 'geno.txt')
        write_bimbam(dst, rs, a1, a0, g[:, idx])
        return dst
    pre = os.path.join(d, 'hu')
    run([sys.executable, a.simhuman, '--n', str(n), '--p', '10000', '--out', pre,
         '--seed', str(20261224 + n)], os.path.join(d, 'prep.log'))
    return pre + '.geno.txt.gz'


# ---------------------------------------------------------------- LMM pieces (rotated data)
def lik_parts(Hi, Wt, yt, Xt):
    """For weights Hi (m x n): null yPy0, logdet(W'HiW); per SNP xPy, xPx (m x p).
    Wt may have zero columns."""
    m = Hi.shape[0]
    c = Wt.shape[1]
    Xy = (Hi * yt) @ Xt
    XX = Hi @ (Xt * Xt)
    yy = Hi @ (yt * yt)
    if c == 0:
        return yy, np.zeros(m), Xy, XX
    A = np.einsum('gi,ij,ik->gjk', Hi, Wt, Wt)
    b = (Hi * yt) @ Wt
    Ai = np.linalg.inv(A)
    s0 = np.einsum('gjk,gk->gj', Ai, b)
    yPy0 = yy - (b * s0).sum(1)
    XW = np.stack([(Hi * Wt[:, j]) @ Xt for j in range(c)], axis=2)  # m x p x c
    xPy = Xy - np.einsum('gpj,gj->gp', XW, s0)
    t = np.einsum('gjk,gpk->gpj', Ai, XW)
    xPx = XX - (XW * t).sum(2)
    return yPy0, np.linalg.slogdet(A)[1], xPy, xPx


def ml_const(n):
    return 0.5 * n * (np.log(n) - np.log(2 * np.pi) - 1.0)


def null_ml(D, Wt, yt, lam):
    lam = np.atleast_1d(lam)
    Hi = 1.0 / (np.outer(lam, D) + 1.0)
    n = len(D)
    yPy0, _, _, _ = lik_parts(Hi, Wt, yt, np.zeros((n, 0)))
    return ml_const(n) - 0.5 * np.log(1.0 / Hi).sum(1) - 0.5 * n * np.log(yPy0)


def snp_ml_at(D, Wt, yt, Xt, lam):
    """ML log-likelihood of each SNP model at its own lambda (vector, length p)."""
    n = len(D)
    Hi = 1.0 / (np.outer(lam, D) + 1.0)          # p x n
    c = Wt.shape[1]
    yy = (Hi * yt * yt).sum(1)
    Xy = (Hi * Xt.T * yt).sum(1)
    XX = (Hi * Xt.T * Xt.T).sum(1)
    if c:
        A = np.einsum('pi,ij,ik->pjk', Hi, Wt, Wt)
        b = (Hi * yt) @ Wt
        xw = np.einsum('pi,ip,ij->pj', Hi, Xt, Wt)
        Ai = np.linalg.inv(A)
        s0 = np.einsum('pjk,pk->pj', Ai, b)
        yy = yy - (b * s0).sum(1)
        Xy = Xy - (xw * s0).sum(1)
        XX = XX - (xw * np.einsum('pjk,pk->pj', Ai, xw)).sum(1)
    yPy1 = yy - Xy * Xy / XX
    return ml_const(n) - 0.5 * np.log(1.0 / Hi).sum(1) - 0.5 * n * np.log(yPy1)


def golden_max(f, lo, hi, it=40):
    """Vectorised golden-section maximisation of f over log(lambda) in [lo, hi]."""
    a, b = np.log(lo), np.log(hi)
    g = (np.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(np.exp(c)), f(np.exp(d))
    for _ in range(it):
        left = fc > fd
        b = np.where(left, d, b)
        a = np.where(left, a, c)
        nc = np.where(left, b - g * (b - a), d)
        nd = np.where(left, c, a + g * (b - a))
        fnew = f(np.exp(np.where(left, nc, nd)))
        fd = np.where(left, fc, fnew)
        fc = np.where(left, fnew, fc)
        c, d = nc, nd
    x = np.where(fc > fd, c, d)
    return np.exp(x), np.maximum(fc, fd)


def ml_max(grid_vals, refine):
    """Global maximum over [L_MIN, L_MAX]: grid argmax, refined between its neighbours;
    the bounds themselves are grid points (so a maximum at a bound is kept exactly)."""
    k = np.argmax(grid_vals, axis=0)
    best = grid_vals[k, np.arange(grid_vals.shape[1])] if grid_vals.ndim == 2 else grid_vals[k]
    lam = GRID[k]
    interior = (k > 0) & (k < len(GRID) - 1)
    if np.any(interior):
        kk = np.atleast_1d(k)[np.atleast_1d(interior)]
        lo, hi = GRID[kk - 1], GRID[kk + 1]
        l2, v2 = refine(np.atleast_1d(interior), lo, hi)
        lam = np.atleast_1d(lam).astype(float)
        best = np.atleast_1d(best).astype(float)
        better = v2 > best[np.atleast_1d(interior)]
        idx = np.where(np.atleast_1d(interior))[0]
        lam[idx[better]] = l2[better]
        best[idx[better]] = v2[better]
    return lam, best


def contrast_transform(D, Wt, yt, Xt, tol=1e-8):
    """Removes the directions of null(K) (D == 0) that col(W) spans. Returns the reduced
    (D, Wt, yt, Xt) and s = the number of coordinates removed. A covariate direction w counts
    as in null(K) when mu = w'Dw / (d_max w'w) < tol for the column-normalised rotated W
    (scale-free; GEMMA -ml-contrast uses the same rule). v10a/v10b used an absolute
    tolerance on singular values, which missed the intercept in 5 intercept-only settings
    (see README.md)."""
    N = D == 0
    if not N.any() or Wt.shape[1] == 0:
        return D, Wt, yt, Xt, 0
    nrm = np.linalg.norm(Wt, axis=0)
    Wn = Wt / nrm
    G = Wn.T @ Wn
    M = (Wn * D[:, None]).T @ Wn / D.max()
    mu, V = linalg.eigh(M, G)
    A = V[:, mu < tol] / nrm[:, None]          # coefficient vectors for W (not Wn)
    s = A.shape[1]
    if s == 0:
        return D, Wt, yt, Xt, 0
    B = V[:, mu >= tol] / nrm[:, None]
    VN = Wt[N] @ A
    Q, _ = np.linalg.qr(VN, mode='complete')
    Qc = Q[:, s:]

    def red(Mx):
        Mx = Mx.reshape(len(D), -1)
        return np.vstack([Mx[~N], Qc.T @ Mx[N]])
    D2 = np.concatenate([D[~N], np.zeros(Qc.shape[1])])
    return D2, red(Wt @ B), red(yt)[:, 0], red(Xt), s


def tests_for_phenotype(D, Wt, yt, Xt, contrast):
    """LRT and score p-values (GEMMA's definitions) for every SNP; with contrast=True on
    the reduced data. Returns p_lrt, p_score, null ML lambda, per-SNP ML lambda."""
    n_full, c_full = len(D), Wt.shape[1]
    if contrast:
        D, Wt, yt, Xt, _ = contrast_transform(D, Wt, yt, Xt)
    n, c = len(D), Wt.shape[1]
    Hi = 1.0 / (np.outer(GRID, D) + 1.0)
    ldH = np.log(1.0 / Hi).sum(1)
    yPy0, _, xPy, xPx = lik_parts(Hi, Wt, yt, Xt)
    ml0_grid = ml_const(n) - 0.5 * ldH - 0.5 * n * np.log(yPy0)
    lam0, ml0 = ml_max(ml0_grid, lambda m, lo, hi: golden_max(
        lambda l: null_ml(D, Wt, yt, l), lo, hi))
    lam0, ml0 = float(np.atleast_1d(lam0)[0]), float(np.atleast_1d(ml0)[0])
    ml1_grid = ml_const(n) - 0.5 * ldH[:, None] - 0.5 * n * np.log(yPy0[:, None] - xPy ** 2 / xPx)

    def ref1(mask, lo, hi):
        return golden_max(lambda l: snp_ml_at(D, Wt, yt, Xt[:, mask], l), lo, hi)
    lam1, ml1 = ml_max(ml1_grid, ref1)
    p_lrt = stats.chi2.sf(np.maximum(2.0 * (ml1 - ml0), 0.0), 1)
    # score at the null ML lambda (GEMMA CalcRLScore): F = n Pxy^2 / (Pyy Pxx), F(1, df)
    Hs = 1.0 / (lam0 * D + 1.0)
    y0, _, xy, xx = lik_parts(Hs[None, :], Wt, yt, Xt)
    df = n_full - c_full - 1
    p_score = stats.f.sf(n * xy[0] ** 2 / (y0[0] * xx[0]), 1, df)
    return p_lrt, p_score, lam0, lam1


# ---------------------------------------------------------------- statistics
def at_bound(l, b):
    return np.abs(np.asarray(l, float) - b) <= 1e-5 * b


def cp_ci(k, n):
    lo = stats.beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
    hi = stats.beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
    return lo, hi


def boot_ci(P, alpha, rng, B=1000):
    """95% CI of the rejection rate, resampling phenotypes (rows of P; NaN = not tested)."""
    hits = np.nansum(P < alpha, axis=1)
    tot = np.sum(~np.isnan(P), axis=1)
    idx = rng.integers(0, len(hits), (B, len(hits)))
    r = hits[idx].sum(1) / np.maximum(tot[idx].sum(1), 1)
    return np.quantile(r, 0.025), np.quantile(r, 0.975)


def lambda_gc(p):
    p = p[~np.isnan(p)]
    p = np.clip(p, 1e-300, 1.0)
    return float(np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1))


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('setting')
    ap.add_argument('out')
    ap.add_argument('--gemma', required=True)
    ap.add_argument('--example', required=True)
    ap.add_argument('--simhuman', required=True)
    ap.add_argument('--reps', type=int, default=100)
    ap.add_argument('--powreps', type=int, default=100)
    ap.add_argument('--nsnp', type=int, default=2000)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--val', type=int, default=3)
    ap.add_argument('--keep-gemma-output', action='store_true')
    # v10b B5: extra GEMMA flags for the association runs (e.g. -ml-contrast, -precise-cov);
    # the validation then compares GEMMA with the matching python model
    ap.add_argument('--gemma-flags', default='')
    a = ap.parse_args()
    kind, n, gk = settings()[a.setting]
    d = os.path.join(a.out, a.setting)
    if os.path.exists(os.path.join(d, 'cells.csv')):
        sys.exit(d + '/cells.csv exists')
    os.makedirs(d, exist_ok=True)
    log = os.path.join(d, 'gemma.log')
    T = {'start': time.time()}
    # fixed seed per setting (python's hash() is salted, so not used)
    rng = np.random.default_rng(sum(ord(ch) * 7919 ** i for i, ch in enumerate(a.setting)) % (2 ** 32))
    geno = prep_genotypes(kind, n, d, a)
    rs_all, G = read_bimbam(geno)
    n_ind = G.shape[1]
    assert n_ind == n, (n_ind, n)
    # kinship by GEMMA (dummy phenotype, all present)
    np.savetxt(os.path.join(d, 'pheno_dummy.txt'), np.ones(n), fmt='%g')
    run([a.gemma, '-g', geno, '-p', os.path.join(d, 'pheno_dummy.txt'), '-gk', str(gk),
         '-outdir', d, '-o', 'k'], log)
    K = np.loadtxt(os.path.join(d, 'k.%s.txt' % ('cXX' if gk == 1 else 'sXX')))
    T['kinship'] = time.time()
    Dk, U = np.linalg.eigh(K)
    Dk[Dk < 1e-10] = 0.0          # GEMMA zeroes |eval| < 1e-10 (negative ones are tiny)
    tau = Dk.sum() / n
    sqrtD = np.sqrt(Dk)
    # test SNPs: up to nsnp evenly spaced; MAF and missingness as GEMMA's defaults
    Gi = np.where(np.isnan(G), np.nanmean(G, axis=1, keepdims=True), G)
    maf = np.nanmean(G, axis=1) / 2
    maf = np.minimum(maf, 1 - maf)
    ok = (maf >= 0.01) & (np.isnan(G).mean(1) <= 0.05) & (Gi.std(1) > 0)
    cand = np.where(ok)[0]
    test = cand[np.linspace(0, len(cand) - 1, min(a.nsnp, len(cand))).astype(int)]
    test = np.unique(test)
    with open(os.path.join(d, 'snps_test.txt'), 'w') as f:
        f.write('\n'.join(rs_all[j] for j in test) + '\n')
    causal = rng.choice(test[maf[test] >= 0.1], 20, replace=False)
    with open(os.path.join(d, 'snps_causal.txt'), 'w') as f:
        f.write('\n'.join(rs_all[j] for j in causal) + '\n')
    covs = {'int': np.ones((n, 1)),
            'cov2': np.column_stack([np.ones(n), rng.normal(0, 1, n),
                                     rng.binomial(1, 0.5, n).astype(float)])}
    rows, val_rows = [], []
    boot_rng = np.random.default_rng(1)
    for cv, W in covs.items():
        cov_file = os.path.join(d, 'cov_%s.txt' % cv)
        np.savetxt(cov_file, W, fmt='%.10g', delimiter='\t')
        bW = np.array([0.5, 0.3, 0.2])[:W.shape[1]]
        cols, meta = [], []          # null: (h2, None, None); power: (h2, q, causal index)
        for h2 in H2S:
            for r in range(a.reps):
                g = U @ (sqrtD * rng.normal(0, 1, n)) * np.sqrt(h2 / tau) if h2 > 0 else 0.0
                cols.append(g + rng.normal(0, np.sqrt(1 - h2), n) + W @ bW)
                meta.append((h2, None, None))
        n_null = len(cols)
        for h2 in H2S:
            for q in QS:
                for r in range(a.powreps):
                    g = U @ (sqrtD * rng.normal(0, 1, n)) * np.sqrt(h2 / tau) if h2 > 0 else 0.0
                    y0 = g + rng.normal(0, np.sqrt(1 - h2), n)
                    j = causal[r % len(causal)]
                    x = Gi[j] - Gi[j].mean()
                    b = np.sqrt(q / (1 - q) * y0.var() / x.var())
                    cols.append(y0 + b * x + W @ bW)
                    meta.append((h2, q, j))
        Y = np.column_stack(cols)
        pf = os.path.join(d, 'pheno_%s.txt' % cv)
        np.savetxt(pf, Y, fmt='%.8g', delimiter='\t')
        base = [a.gemma, '-g', geno, '-p', pf, '-k', os.path.join(d, 'k.%s.txt' % ('cXX' if gk == 1 else 'sXX')),
                '-lmm', '4', '-threads', str(a.threads), '-outdir', d] + a.gemma_flags.split()
        if cv != 'int':
            base += ['-c', cov_file]
        run(base + ['-n-each', '1-%d' % n_null, '-snps', os.path.join(d, 'snps_test.txt'),
                    '-o', 'null_' + cv], log)
        run(base + ['-n-each', '%d-%d' % (n_null + 1, len(cols)), '-snps',
                    os.path.join(d, 'snps_causal.txt'), '-o', 'pow_' + cv], log)
        T['gemma_' + cv] = time.time()
        # rotated data for the python tests
        Wt = U.T @ W
        rs_test = None

        def read_assoc(f):
            h, body = None, []
            for line in open(f):
                t = line.rstrip('\n').split('\t')
                if h is None:
                    h = {x: i for i, x in enumerate(t)}
                    continue
                body.append(t)
            return h, body

        def null_table(prefix):
            t = {}
            for line in open(os.path.join(d, prefix + '.pheno_null.txt')):
                x = line.split()
                if x[0] == 'pheno':
                    continue
                t[int(x[0])] = (float(x[2]), float(x[3]))
            return t
        nt = null_table('null_' + cv)
        for h2 in H2S:
            js = [k for k, m in enumerate(meta[:n_null]) if m[0] == h2]
            P = {t: [] for t in TESTS}
            lrem, lmle, l0rem, l0mle, l0c, lc1 = [], [], [], [], [], []
            for ji, j in enumerate(js):
                h, body = read_assoc(os.path.join(d, 'null_%s.p%d.assoc.txt' % (cv, j + 1)))
                rs = [b[h['rs']] for b in body]
                if rs_test is None:
                    rs_test = rs
                    ix = [rs_all.index(r) for r in rs]
                    Xt = U.T @ Gi[ix].T
                assert rs == rs_test
                for t, col in (('wald', 'p_wald'), ('lrt', 'p_lrt'), ('score', 'p_score')):
                    P[t].append(np.array([float(b[h[col]]) for b in body]))
                lrem.append([float(b[h['l_remle']]) for b in body])
                lmle.append([float(b[h['l_mle']]) for b in body])
                l0rem.append(nt[j + 1][0])
                l0mle.append(nt[j + 1][1])
                yt = U.T @ Y[:, j]
                pl, ps, lam0, lam1 = tests_for_phenotype(Dk, Wt, yt, Xt, contrast=True)
                P['lrt_contrast'].append(pl)
                P['score_contrast'].append(ps)
                l0c.append(lam0)
                lc1.append(lam1)
                if ji < a.val:      # validation: GEMMA's LRT/score recomputed in python
                    vl, vs, v0, v1 = tests_for_phenotype(Dk, Wt, yt, Xt,
                                                         contrast='-ml-contrast' in a.gemma_flags.split())
                    for t, mine in (('lrt', vl), ('score', vs)):
                        g_ = P[t][-1]
                        okm = (g_ > 0) & (mine > 0)
                        dl = np.abs(np.log10(mine[okm]) - np.log10(g_[okm]))
                        val_rows.append((a.setting, cv, h2, j + 1, t, len(g_),
                                         float(dl.max()), float(np.median(dl)),
                                         float(v0), nt[j + 1][1]))
            P = {t: np.array(v) for t, v in P.items()}
            np.savez_compressed(os.path.join(d, 'pvals_%s_h%g.npz' % (cv, h2)),
                                **{t: v.astype(np.float32) for t, v in P.items()},
                                l_remle=np.array(lrem, np.float32), l_mle=np.array(lmle, np.float32),
                                null_l_remle=np.array(l0rem), null_l_mle=np.array(l0mle),
                                null_l_mle_contrast=np.array(l0c),
                                l_mle_contrast=np.array(lc1, np.float32))
            # power
            hp, bp = None, None
            powp = {t: {q: [] for q in QS} for t in TESTS}
            for k, m in enumerate(meta):
                if k < n_null or m[0] != h2:
                    continue
                hp, bp = read_assoc(os.path.join(d, 'pow_%s.p%d.assoc.txt' % (cv, k + 1)))
                rsp = [b[hp['rs']] for b in bp]
                row = bp[rsp.index(rs_all[m[2]])]
                for t, col in (('wald', 'p_wald'), ('lrt', 'p_lrt'), ('score', 'p_score')):
                    powp[t][m[1]].append(float(row[hp[col]]))
                xt = (U.T @ Gi[m[2]])[:, None]
                pl, ps, _, _ = tests_for_phenotype(Dk, Wt, U.T @ Y[:, k], xt, contrast=True)
                powp['lrt_contrast'][m[1]].append(float(pl[0]))
                powp['score_contrast'][m[1]].append(float(ps[0]))
            L = np.array(lmle)
            R_ = np.array(lrem)
            base_row = {
                'setting': a.setting, 'kind': kind, 'n': n, 'gk': gk, 'covariates': cv,
                'h2': h2, 'phenotypes': len(js), 'snps': len(rs_test),
                'null_ml_at_lmax': float(at_bound(l0mle, L_MAX).mean()),
                'null_ml_at_lmin': float(at_bound(l0mle, L_MIN).mean()),
                'null_reml_at_lmax': float(at_bound(l0rem, L_MAX).mean()),
                'null_reml_at_lmin': float(at_bound(l0rem, L_MIN).mean()),
                'snp_ml_at_lmax': float(at_bound(L, L_MAX).mean()),
                'snp_ml_at_lmin': float(at_bound(L, L_MIN).mean()),
                'snp_reml_at_lmax': float(at_bound(R_, L_MAX).mean()),
                'snp_reml_at_lmin': float(at_bound(R_, L_MIN).mean()),
                'null_ml_contrast_at_lmax': float(at_bound(l0c, L_MAX).mean()),
                'snp_ml_contrast_at_lmax': float(at_bound(np.array(lc1), L_MAX).mean()),
            }
            for t in TESTS:
                M = P[t]
                v = M[~np.isnan(M)]
                r = dict(base_row, test=t, tests=int(v.size), lambda_gc=lambda_gc(M.ravel()))
                for al in ALPHAS:
                    k_ = int((v < al).sum())
                    lo, hi = cp_ci(k_, v.size)
                    blo, bhi = boot_ci(M, al, boot_rng)
                    r['t1e_%g' % al] = k_ / v.size
                    r['t1e_%g_cp_lo' % al], r['t1e_%g_cp_hi' % al] = lo, hi
                    r['t1e_%g_boot_lo' % al], r['t1e_%g_boot_hi' % al] = blo, bhi
                for q in QS:
                    pp = np.array(powp[t][q])
                    r['power_q%g_1e-4' % q] = float((pp < 1e-4).mean()) if pp.size else np.nan
                    r['power_q%g_n' % q] = int(pp.size)
                rows.append(r)
        T['python_' + cv] = time.time()
        if not a.keep_gemma_output:
            for f in os.listdir(d):
                if (f.startswith('null_' + cv + '.p') or f.startswith('pow_' + cv + '.p')) \
                        and f.endswith('.assoc.txt'):
                    os.remove(os.path.join(d, f))
    keys = list(rows[0].keys())
    with open(os.path.join(d, 'cells.csv.tmp'), 'w') as f:
        f.write(','.join(keys) + '\n')
        for r in rows:
            f.write(','.join(('%.6g' % r[k]) if isinstance(r[k], float) else str(r[k])
                             for k in keys) + '\n')
    with open(os.path.join(d, 'validation.csv'), 'w') as f:
        f.write('setting,covariates,h2,pheno,test,snps,max_abs_dlog10p,median_abs_dlog10p,'
                'python_null_l_mle,gemma_null_l_mle\n')
        for v in val_rows:
            f.write(','.join(str(x) for x in v) + '\n')
    T['end'] = time.time()
    with open(os.path.join(d, 'timing.txt'), 'w') as f:
        prev = T['start']
        for k, v in T.items():
            f.write('%s %.1f\n' % (k, v - prev))
            prev = v
    os.rename(os.path.join(d, 'cells.csv.tmp'), os.path.join(d, 'cells.csv'))


if __name__ == '__main__':
    main()
