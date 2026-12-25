#!/usr/bin/env python3
"""High-precision reference ("oracle") for GEMMA's univariate LMM (v09 task 3; test code only).

  oracle.py CASE_DIR KINSHIP ASSOC OUT.tsv [--dps 50] [--lmin 1e-5] [--lmax 1e5]
            [--ml-contrast]

Recomputes, with mpmath at DPS significant digits (default 50), everything that
`gemma -lmm 4` reports for the SNPs listed in ASSOC (GEMMA's *.assoc.txt of the case):
the eigendecomposition of the relatedness matrix, the null-model and per-SNP lambda
(REML and ML, the global maximum over [l_min, l_max]), beta, se, logl_H1, and the Wald,
likelihood-ratio and score p-values. Model and definitions as in Zhou & Stephens (2012,
Nat Genet 44:821, supplementary sections 1-3) and src/lmm.cpp:

  y = W a + x b + u + e,  u ~ N(0, lambda tau^-1 K),  e ~ N(0, tau^-1 I)
  K: the KINSHIP rows/columns of the analysed individuals, centred (CenterMatrix)
  x: the genotypes, missing values replaced by the mean over the analysed individuals
  K = U D U';  H = lambda D + I;  for X = W (null) or (W, x):
    P_X = H^-1 - H^-1 X (X' H^-1 X)^-1 X' H^-1   (in the rotated coordinates U'.)
  ML:   l(lambda)  = n/2 (log n - log 2pi - 1) - 1/2 log|H| - n/2 log(y' P_X y)
  REML: lR(lambda) = df/2 (log df - log 2pi - 1) - 1/2 log|H| - 1/2 (log|X'H^-1X| - log|X'X|)
                     - df/2 log(y' P_X y),   df = n - cols(X)
  Wald (at the REML lambda of (W, x)), with df = n - c - 1, c = cols(W):
    beta = x'P_W y / x'P_W x;  tau = df / y'P_(W,x) y;  se = sqrt(1 / (tau x'P_W x))
    F = (y'P_W y - y'P_(W,x) y) tau;  p_wald = P(F(1, df) > F)
  LRT:   p_lrt = P(chi2_1 > 2 (l_H1 - l_H0)) with the ML maxima
  score (at the null ML lambda): F = n (x'P_W y)^2 / (y'P_W y  x'P_W x);
         p_score = P(F(1, df) > F)
  logl_H1 as printed by -lmm 4: the ML maximum with x.

lambda: the likelihood is evaluated in double precision on a 4001-point grid in
log(lambda); every local maximum of the grid (endpoints included) is refined in mpmath
by golden-section search in log(lambda) to 1e-30, and the largest is the global maximum.
If the double-precision grid has more than NOISY_GRID local maxima, rounding errors
dominate it (y shifted by 1e6, nearly collinear covariates), and the grid is evaluated
again in mpmath.
The output also gives the number of local maxima and the "flat interval": the lambdas
whose log-likelihood is within 1e-6 of the maximum (where any lambda is as good).

Residual weights (-widv; v10a, cases with a widv.txt): Var(y) = tau^-1 (lambda K + D),
D = diag(w) of the analysed individuals (a high weight = a high residual variance). The
oracle whitens with D^-1/2 and then proceeds as above: K <- D^-1/2 K D^-1/2 (after the
centring), y <- D^-1/2 y, every covariate column and every genotype column (after the mean
imputation) <- D^-1/2 times itself. The log-likelihoods are those of the whitened data
(the full-data ones differ by the constant -1/2 sum log w_i, which cancels in the LRT).

ML on contrasts (--ml-contrast; GEMMA -ml-contrast, v10b B5.1): the r directions of
null(K) that col(W) spans are removed before the ML fits, r = cols(W) - rank(W restricted
to the rotated coordinates with eigenvalue != 0). Removing them is an isometry onto the
complement of those directions in the H metric (H = I on null(K)), so y'P_X y, log|H| and
x'P_W x are unchanged and the ML log-likelihood (null and with x) becomes
  l(lambda) = m/2 (log m - log 2pi - 1) - 1/2 log|H| - m/2 log(y' P_X y),  m = n - r,
and the score statistic F = m (x'P_W y)^2 / (y'P_W y  x'P_W x) (df unchanged). REML, beta,
se and the Wald test do not change. Eigenvalues with |e| <= 1e-25 max|e| count as 0 here
(exact zeros of the centred K computed at 50 digits).

GEMMA differs from these definitions on purpose in two places, which the oracle does not
copy: eigenvalues below 1e-10 are set to 0, and y'Py is clamped at 1e-8 (P_YY_MIN).

Output: one row per (snp, quantity): rs, quantity, value (25 significant digits), and for
lambdas lo/hi of the flat interval and the number of local maxima.
"""
import argparse
import math
import os
import sys

import mpmath as mp
import numpy as np

NULL = '(null)'


def read_table(path):
    rows = []
    with open(path) as f:
        for ln in f:
            t = ln.replace(',', ' ').split()
            if t:
                rows.append(t)
    return rows


def load_case(case, kinship):
    pheno = [r[0] for r in read_table(case + '/pheno.txt')]
    cov = read_table(case + '/cov.txt')
    wfile = case + '/widv.txt'
    wts = [r[0] for r in read_table(wfile)] if os.path.exists(wfile) else None
    keep = [i for i, v in enumerate(pheno)
            if v != 'NA' and all(c != 'NA' for c in cov[i]) and (wts is None or wts[i] != 'NA')]
    K = read_table(kinship)
    geno = {}
    for r in read_table(case + '/geno.txt'):
        geno[r[0]] = r[3:]
    return pheno, cov, keep, K, geno, wts


class Model:
    """Rotated data of one case at working precision; float64 copies for the grid."""

    def __init__(self, Kc, W, y, ml_contrast=False):
        self.n = len(y)
        E, Q = mp.eigsy(Kc)
        self.e = [E[i] for i in range(self.n)]
        self.Q = Q
        self.Wt = [self.rot(col) for col in W]
        self.yt = self.rot(y)
        self.e64 = np.array([float(v) for v in self.e])
        self.drop = self.null_directions() if ml_contrast else 0
        self.n_ml = self.n - self.drop  # n of the ML log-likelihood and the score

    def null_directions(self):
        """r = cols(W) - rank(W~ on the coordinates with eigenvalue != 0), from the
        eigenvalues of the Gram matrix of those rows, scaled by the full column norms."""
        k = len(self.Wt)
        if k == 0:
            return 0
        emax = max(abs(v) for v in self.e)
        plus = [i for i in range(self.n) if abs(self.e[i]) > mp.mpf('1e-25') * emax]
        G = mp.matrix(k, k)
        full = [mp.fsum(v * v for v in col) for col in self.Wt]
        for a in range(k):
            for b in range(k):
                G[a, b] = (mp.fsum(self.Wt[a][i] * self.Wt[b][i] for i in plus) /
                           mp.sqrt(full[a] * full[b]))
        ev, _ = mp.eigsy(G)
        return sum(1 for i in range(k) if ev[i] < mp.mpf('1e-20'))

    def rot(self, v):
        n = self.n
        return [mp.fsum(self.Q[k, i] * v[k] for k in range(n)) for i in range(n)]

    # cross-products of the rotated columns, weighted by h = 1 / (1 + lambda e)
    def cross(self, cols, lam, ones=False):
        n = self.n
        h = [mp.mpf(1)] * n if ones else [1 / (1 + lam * self.e[i]) for i in range(n)]
        k = len(cols)
        M = mp.matrix(k, k)
        for a in range(k):
            for b in range(a, k):
                s = mp.fsum(h[i] * cols[a][i] * cols[b][i] for i in range(n))
                M[a, b] = s
                M[b, a] = s
        return M

    def proj(self, M, nx):
        """y'P_X y with X the first nx columns of M (y last), and log|X'H^-1X|."""
        if nx == 0:
            return M[-1, -1], mp.mpf(0)
        A = M[0:nx, 0:nx]
        b = M[0:nx, nx]
        sol = mp.lu_solve(A, b)
        pyy = M[nx, nx] - mp.fsum(b[i] * sol[i] for i in range(nx))
        return pyy, mp.log(mp.det(A))

    def logdet_h(self, lam):
        return mp.fsum(mp.log(abs(1 + lam * ei)) for ei in self.e)

    def collinear(self, xt, tol=mp.mpf('1e-30')):
        """True if x is (numerically) a linear combination of the covariates: the residual
        of x after projecting out W (unweighted) is below tol relative to |x|."""
        M = self.cross(self.Wt + [xt], 0, ones=True)
        pxx, _ = self.proj(M, len(self.Wt))
        return pxx <= tol * M[len(self.Wt), len(self.Wt)]

    def logdet_xtx(self, xt):
        """log|X'X| of X = W or (W, x); does not depend on lambda."""
        X = self.Wt + ([xt] if xt is not None else [])
        return mp.log(mp.det(self.cross(X, 0, ones=True)))

    def loglik(self, lam, xt, reml, ldi=None):
        """ldi: log|X'X| (logdet_xtx), needed for REML; computed once per SNP by the
        caller."""
        X = self.Wt + ([xt] if xt is not None else [])
        cols = X + [self.yt]
        M = self.cross(cols, lam)
        pyy, ld = self.proj(M, len(X))
        n = self.n
        if not reml:
            m = self.n_ml
            c = mp.mpf(m) / 2 * (mp.log(m) - mp.log(2 * mp.pi) - 1)
            return c - self.logdet_h(lam) / 2 - mp.mpf(m) / 2 * mp.log(pyy)
        df = n - len(X)
        c = mp.mpf(df) / 2 * (mp.log(df) - mp.log(2 * mp.pi) - 1)
        return c - self.logdet_h(lam) / 2 - (ld - ldi) / 2 - mp.mpf(df) / 2 * mp.log(pyy)

    def loglik64(self, lams, xt, reml):
        """The same in float64 for a vector of lambdas (grid only)."""
        X = [np.array([float(v) for v in c]) for c in self.Wt + ([xt] if xt is not None else [])]
        y = np.array([float(v) for v in self.yt])
        n, k = self.n, len(X)
        A = np.array(X + [y])  # (k+1) x n
        out = np.empty(len(lams))
        XtX = A[:k] @ A[:k].T
        for j, lam in enumerate(lams):
            h = 1.0 / (1.0 + lam * self.e64)
            M = (A * h) @ A.T
            Ax, b = M[:k, :k], M[:k, k]
            try:
                pyy = M[k, k] - b @ np.linalg.solve(Ax, b)
                ld = np.linalg.slogdet(Ax)[1]
            except np.linalg.LinAlgError:
                out[j] = -np.inf
                continue
            ldh = np.log(np.abs(1.0 + lam * self.e64)).sum()
            if pyy <= 0:
                out[j] = -np.inf
            elif not reml:
                m = self.n_ml
                out[j] = m / 2 * (np.log(m) - np.log(2 * np.pi) - 1) - ldh / 2 - m / 2 * np.log(pyy)
            else:
                df = n - k
                out[j] = (df / 2 * (np.log(df) - np.log(2 * np.pi) - 1) - ldh / 2
                          - (ld - np.linalg.slogdet(XtX)[1]) / 2 - df / 2 * np.log(pyy))
        return out

    def maximise(self, xt, reml, lmin, lmax):
        """Global maximum: (lambda, loglik, number of local maxima, flat lo, flat hi)."""
        t = np.linspace(math.log(lmin), math.log(lmax), 4001)
        ldi = self.logdet_xtx(xt) if reml else None
        g = lambda s: self.loglik(mp.exp(s), xt, reml, ldi)
        f = self.loglik64(np.exp(t), xt, reml)
        cand = grid_maxima(f)
        if len(cand) > NOISY_GRID:
            f = [g(mp.mpf(ti)) for ti in t]
            cand = grid_maxima(f)
        best = []
        for i in cand:
            a = mp.mpf(t[max(i - 1, 0)])
            b = mp.mpf(t[min(i + 1, len(t) - 1)])
            s, fs = golden(g, a, b)
            best.append((fs, s))
        best.sort(key=lambda z: z[0], reverse=True)
        fmax, smax = best[0]
        tol = mp.mpf('1e-6')
        lo = edge(g, fmax - tol, smax, mp.mpf(t[0]))
        hi = edge(g, fmax - tol, smax, mp.mpf(t[-1]))
        n_local = len({mp.nstr(s, 8) for fs, s in best})  # distinct local maxima
        return mp.exp(smax), fmax, n_local, mp.exp(lo), mp.exp(hi)


NOISY_GRID = 20


def grid_maxima(f):
    """Indices of the local maxima of the grid values f (endpoints included); plateaus
    give runs of candidates, of which the first is kept."""
    m = len(f)
    finite = lambda v: v != -np.inf and v == v
    cand = [i for i in range(m)
            if (i == 0 or f[i] >= f[i - 1]) and (i == m - 1 or f[i] >= f[i + 1])
            and finite(f[i])]
    return [i for k, i in enumerate(cand) if k == 0 or cand[k - 1] != i - 1]


def golden(g, a, b, tol=mp.mpf('1e-30')):
    """Maximum of g on [a, b] (golden-section search; endpoints included)."""
    r = (mp.sqrt(5) - 1) / 2
    c, d = b - r * (b - a), a + r * (b - a)
    fc, fd = g(c), g(d)
    while b - a > tol:
        if fc >= fd:
            b, d, fd = d, c, fc
            c = b - r * (b - a)
            fc = g(c)
        else:
            a, c, fc = c, d, fd
            d = a + r * (b - a)
            fd = g(d)
    pts = [(g(a), a), (g(b), b), (fc, c), (fd, d)]
    pts.sort(key=lambda z: z[0], reverse=True)
    return pts[0][1], pts[0][0]


def edge(g, level, s0, s1):
    """The point between s0 (g >= level) and s1 where g crosses level (bisection); s1 if
    g(s1) >= level."""
    if g(s1) >= level:
        return s1
    a, b = s0, s1
    for _ in range(120):
        m = (a + b) / 2
        if g(m) >= level:
            a = m
        else:
            b = m
    return (a + b) / 2


def fdist_q(F, df):
    """P(F(1, df) > F)."""
    if F <= 0:
        return mp.mpf(1)
    return mp.betainc(mp.mpf(df) / 2, mp.mpf(1) / 2, 0, mp.mpf(df) / (df + F), regularized=True)


def chisq1_q(x):
    if x <= 0:
        return mp.mpf(1)
    return mp.erfc(mp.sqrt(x / 2))


def pab(model, xt, lam):
    """y'P_W y, x'P_W x, x'P_W y, y'P_(W,x) y at lambda."""
    W = model.Wt
    M = model.cross(W + [xt, model.yt], lam)
    c = len(W)
    if c:
        A = M[0:c, 0:c]
        sx = mp.lu_solve(A, M[0:c, c])
        sy = mp.lu_solve(A, M[0:c, c + 1])
        Pxx = M[c, c] - mp.fsum(M[i, c] * sx[i] for i in range(c))
        Pxy = M[c, c + 1] - mp.fsum(M[i, c + 1] * sx[i] for i in range(c))
        Pyy = M[c + 1, c + 1] - mp.fsum(M[i, c + 1] * sy[i] for i in range(c))
    else:
        Pxx, Pxy, Pyy = M[0, 0], M[0, 1], M[1, 1]
    Pxyy = Pyy - Pxy * Pxy / Pxx
    return Pyy, Pxx, Pxy, Pxyy


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('kinship')
    ap.add_argument('assoc')
    ap.add_argument('out')
    ap.add_argument('--dps', type=int, default=50)
    ap.add_argument('--lmin', type=float, default=1e-5)
    ap.add_argument('--lmax', type=float, default=1e5)
    ap.add_argument('--ml-contrast', action='store_true',
                    help='ML on contrasts (GEMMA -ml-contrast)')
    a = ap.parse_args()
    mp.mp.dps = a.dps
    lmin, lmax = mp.mpf(a.lmin), mp.mpf(a.lmax)
    pheno, cov, keep, K, geno, wts = load_case(a.case, a.kinship)
    n = len(keep)
    Kc = mp.matrix(n, n)
    for i, ii in enumerate(keep):
        for j, jj in enumerate(keep):
            Kc[i, j] = mp.mpf(K[ii][jj])
    rm = [mp.fsum(Kc[i, j] for j in range(n)) / n for i in range(n)]
    gm = mp.fsum(rm) / n
    for i in range(n):
        for j in range(n):
            Kc[i, j] = Kc[i, j] - rm[i] - rm[j] + gm
    # whitening factors D^-1/2 (all 1 without -widv)
    s = [1 / mp.sqrt(mp.mpf(wts[i])) if wts is not None else mp.mpf(1) for i in keep]
    if wts is not None:
        for i in range(n):
            for j in range(n):
                Kc[i, j] = Kc[i, j] * s[i] * s[j]
    W = [[mp.mpf(cov[i][k]) * s[t] for t, i in enumerate(keep)] for k in range(len(cov[0]))]
    y = [mp.mpf(pheno[i]) * s[t] for t, i in enumerate(keep)]
    model = Model(Kc, W, y, ml_contrast=a.ml_contrast)
    c = len(W)
    df = n - c - 1

    assoc = [ln.rstrip('\n').split('\t') for ln in open(a.assoc)]
    hdr, rows = assoc[0], assoc[1:]
    out = open(a.out, 'w')
    out.write('rs\tquantity\tvalue\tflat_lo\tflat_hi\tn_local_max\n')

    def put(rs, q, v, lo='', hi='', nl=''):
        f = lambda z: mp.nstr(z, 25) if not isinstance(z, str) else z
        out.write('%s\t%s\t%s\t%s\t%s\t%s\n' % (rs, q, f(v), f(lo), f(hi), nl))
        out.flush()

    lr0, fr0, nr0, lor0, hir0 = model.maximise(None, True, lmin, lmax)
    lm0, fm0, nm0, lom0, him0 = model.maximise(None, False, lmin, lmax)
    put(NULL, 'l_remle', lr0, lor0, hir0, nr0)
    put(NULL, 'logl_remle', fr0)
    put(NULL, 'l_mle', lm0, lom0, him0, nm0)
    put(NULL, 'logl_mle', fm0)
    put(NULL, 'eigen_min', min(model.e))
    put(NULL, 'eigen_max', max(model.e))
    if a.ml_contrast:
        put(NULL, 'ml_contrast_r', mp.mpf(model.drop))

    for r in rows:
        rs = r[hdr.index('rs')]
        g = geno[rs]
        xs = [g[i] for i in keep]
        obs = [mp.mpf(v) for v in xs if v != 'NA']
        mean = mp.fsum(obs) / len(obs)
        x = [(mp.mpf(v) if v != 'NA' else mean) * s[t] for t, v in enumerate(xs)]
        xt = model.rot(x)
        if model.collinear(xt):
            # x is a linear combination of the covariates: (W, x) is not of full rank, so
            # beta, se, the REML fit and the Wald and score tests are undefined (nan); the
            # ML fit with x is the null fit (x adds nothing), so p_lrt = 1
            nan = 'nan'
            for q in ('beta', 'se'):
                put(rs, q, nan)
            put(rs, 'logl_H1', fm0)
            put(rs, 'l_remle', nan, nan, nan, '')
            put(rs, 'l_mle', lm0, lom0, him0, nm0)
            put(rs, 'p_wald', nan)
            put(rs, 'p_lrt', mp.mpf(1))
            put(rs, 'p_score', nan)
            continue
        lr, fr, nr, lor, hir = model.maximise(xt, True, lmin, lmax)
        lm, fm, nm, lom, him = model.maximise(xt, False, lmin, lmax)
        Pyy, Pxx, Pxy, Pxyy = pab(model, xt, lr)
        beta = Pxy / Pxx
        tau = df / Pxyy
        se = mp.sqrt(1 / (tau * Pxx))
        p_wald = fdist_q((Pyy - Pxyy) * tau, df)
        p_lrt = chisq1_q(2 * (fm - fm0))
        Pyy0, Pxx0, Pxy0, _ = pab(model, xt, lm0)
        p_score = fdist_q(model.n_ml * Pxy0 * Pxy0 / (Pyy0 * Pxx0), df)
        put(rs, 'beta', beta)
        put(rs, 'se', se)
        put(rs, 'logl_H1', fm)
        put(rs, 'l_remle', lr, lor, hir, nr)
        put(rs, 'l_mle', lm, lom, him, nm)
        put(rs, 'p_wald', p_wald)
        put(rs, 'p_lrt', p_lrt)
        put(rs, 'p_score', p_score)
    out.close()
    return 0


if __name__ == '__main__':
    sys.exit(main())
