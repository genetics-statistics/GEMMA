#!/usr/bin/env python3
"""v10a A1, mvLMM part (report only): two traits, -lmm 2 and -lmm 4, small n.

How often does the null-model Ve (ML and REML) go to 0 (near-singular) or Vg to a bound,
and what is the type I error of the LRT / Wald? Phenotypes as in ml_study.py:
Y = G + E, vec(G) ~ N(0, Vg (x) K) drawn through K's eigendecomposition, E ~ N(0, Ve (x) I),
Vg = h2 C, Ve = (1 - h2) C, C = [[1, 0.5], [0.5, 1]]; intercept only. One GEMMA run per
replicate (mvLMM has no -n-each); 200 evenly spaced test SNPs.

Usage: ml_mvlmm.py <setting> <outdir> --gemma G --example DIR --simhuman PY [--reps R]
Writes <outdir>/<setting>/mv_cells.csv.
"""
import argparse
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ml_study import cp_ci, prep_genotypes, read_bimbam, run, settings  # noqa: E402

H2S = (0.0, 0.2, 0.5, 0.8)
C = np.array([[1.0, 0.5], [0.5, 1.0]])
SING = 1e-3       # min eigenvalue / trace below this: "near-singular"


def read_matrix_after(lines, head):
    """The 2x2 matrix printed after the log line `head` (lower triangle, tab-separated)."""
    for i, ln in enumerate(lines):
        if ln.startswith(head):
            r1 = [float(x) for x in lines[i + 1].replace('##', '').split()]
            r2 = [float(x) for x in lines[i + 2].replace('##', '').split()]
            return np.array([[r1[0], r2[0]], [r2[0], r2[1]]])
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('setting')
    ap.add_argument('out')
    ap.add_argument('--gemma', required=True)
    ap.add_argument('--example', required=True)
    ap.add_argument('--simhuman', required=True)
    ap.add_argument('--reps', type=int, default=50)
    ap.add_argument('--nsnp', type=int, default=200)
    ap.add_argument('--threads', type=int, default=4)
    a = ap.parse_args()
    kind, n, gk = settings()[a.setting]
    d = os.path.join(a.out, a.setting)
    if os.path.exists(os.path.join(d, 'mv_cells.csv')):
        sys.exit(d + '/mv_cells.csv exists')
    os.makedirs(d, exist_ok=True)
    log = os.path.join(d, 'gemma.log')
    t0 = time.time()
    rng = np.random.default_rng(sum(ord(ch) * 104729 ** i for i, ch in enumerate(a.setting)) % (2 ** 32))
    geno = prep_genotypes(kind, n, d, a)
    rs_all, G = read_bimbam(geno)
    assert G.shape[1] == n
    np.savetxt(os.path.join(d, 'pheno_dummy.txt'), np.ones(n), fmt='%g')
    run([a.gemma, '-g', geno, '-p', os.path.join(d, 'pheno_dummy.txt'), '-gk', str(gk),
         '-outdir', d, '-o', 'k'], log)
    kf = os.path.join(d, 'k.%s.txt' % ('cXX' if gk == 1 else 'sXX'))
    K = np.loadtxt(kf)
    Dk, U = np.linalg.eigh(K)
    Dk[Dk < 1e-10] = 0.0
    tau = Dk.sum() / n
    maf = np.nanmean(G, axis=1) / 2
    maf = np.minimum(maf, 1 - maf)
    cand = np.where((maf >= 0.05) & (np.isnan(G).mean(1) <= 0.05))[0]
    test = np.unique(cand[np.linspace(0, len(cand) - 1, min(a.nsnp, len(cand))).astype(int)])
    sf = os.path.join(d, 'snps_test.txt')
    with open(sf, 'w') as f:
        f.write('\n'.join(rs_all[j] for j in test) + '\n')
    Lc = np.linalg.cholesky(C)
    rows = []
    for h2 in H2S:
        acc = {m: {'ve_sing': 0, 've_sing_reml': 0, 'fits': 0, 'fail': 0, 'p': []}
               for m in ('2', '4')}
        for r in range(a.reps):
            Zg = rng.normal(0, 1, (n, 2))
            g = (U @ (np.sqrt(Dk)[:, None] * Zg)) @ Lc.T * np.sqrt(h2 / tau)
            e = rng.normal(0, 1, (n, 2)) @ Lc.T * np.sqrt(1 - h2)
            pf = os.path.join(d, 'pheno.txt')
            np.savetxt(pf, g + e, fmt='%.8g', delimiter='\t')
            for m in ('2', '4'):
                o = 'mv%s_h%g_r%d' % (m, h2, r)
                cmd = [a.gemma, '-g', geno, '-p', pf, '-k', kf, '-lmm', m, '-n', '1', '2',
                       '-snps', sf, '-threads', str(a.threads), '-outdir', d, '-o', o]
                with open(log, 'a') as f:
                    rc = __import__('subprocess').run(cmd, stdout=f, stderr=f).returncode
                A = acc[m]
                if rc:
                    A['fail'] += 1
                    # keep the phenotype of a failed run (simulated) to reproduce it
                    __import__('shutil').copyfile(pf, os.path.join(d, 'pheno_failed_%s.txt' % o))
                    continue
                lines = open(os.path.join(d, o + '.log.txt')).read().splitlines()
                A['fits'] += 1
                for head, key in (('## MLE estimate for Ve', 've_sing'),
                                  ('## REMLE estimate for Ve', 've_sing_reml')):
                    V = read_matrix_after(lines, head)
                    if V is not None:
                        ev = np.linalg.eigvalsh(V)
                        if not np.all(np.isfinite(ev)) or ev[0] / max(ev.sum(), 1e-300) < SING:
                            A[key] += 1
                hdr, body = None, []
                for ln in open(os.path.join(d, o + '.assoc.txt')):
                    t = ln.split()
                    if hdr is None:
                        hdr = t
                        continue
                    body.append(t)
                col = 'p_lrt' if m == '2' else 'p_wald'
                j = hdr.index(col)
                A['p'] += [float(t[j]) for t in body]
                for ext in ('.assoc.txt', '.log.txt'):
                    os.remove(os.path.join(d, o + ext))
        for m, A in acc.items():
            p = np.array(A['p'])
            p = p[np.isfinite(p)]
            row = {'setting': a.setting, 'n': n, 'h2': h2, 'lmm': m,
                   'test': 'lrt' if m == '2' else 'wald', 'reps': a.reps, 'fits': A['fits'],
                   'failed_runs': A['fail'],
                   'frac_ve_ml_near_singular': A['ve_sing'] / max(A['fits'], 1),
                   'frac_ve_reml_near_singular': A['ve_sing_reml'] / max(A['fits'], 1),
                   'n_tests': len(p)}
            for al in (0.05, 0.01):
                k = int((p < al).sum())
                lo, hi = cp_ci(k, len(p)) if len(p) else (np.nan, np.nan)
                row['t1e_%g' % al] = k / max(len(p), 1)
                row['t1e_%g_lo' % al], row['t1e_%g_hi' % al] = lo, hi
            rows.append(row)
    keys = list(rows[0].keys())
    with open(os.path.join(d, 'mv_cells.csv'), 'w') as f:
        f.write(','.join(keys) + '\n')
        for r in rows:
            f.write(','.join(('%.6g' % r[k]) if isinstance(r[k], float) else str(r[k])
                             for k in keys) + '\n')
    with open(os.path.join(d, 'mv_timing.txt'), 'w') as f:
        f.write('total_s %.1f\n' % (time.time() - t0))


if __name__ == '__main__':
    main()
