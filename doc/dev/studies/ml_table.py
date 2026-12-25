#!/usr/bin/env python3
"""v10a A1: build ml_bound_v10a.csv from the study outputs (pure Python, no numpy).

  ml_table.py STUDY_OUT MVLMM_OUT OUT_DIR

Block "lmm": every row of STUDY_OUT/<setting>/cells.csv (one row per setting x covariates x
h2 x test; tests wald = -lmm 1, lrt = -lmm 2 (and -lmm 9's LRT), score = -lmm 3 (-lmm 9's
score), lrt_contrast / score_contrast = "ML on contrasts" in Python).
Block "mvlmm": every row of MVLMM_OUT/<setting>/mv_cells.csv.
Columns: block + the union of both headers (empty where a block has no such column).
Also writes summary.txt with the numbers the guide, FAQ and checks note are worded from.
Never overwrites.
"""
import csv
import os
import sys


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def main():
    study, mv, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=False)
    lmm = []
    for s in sorted(os.listdir(study)):
        p = os.path.join(study, s, 'cells.csv')
        if os.path.exists(p):
            lmm += rows(p)
    mvr = []
    for s in sorted(os.listdir(mv)):
        p = os.path.join(mv, s, 'mv_cells.csv')
        if os.path.exists(p):
            mvr += rows(p)
    cols = ['block'] + list(lmm[0].keys())
    for k in mvr[0].keys():
        if k not in cols:
            cols.append(k)
    with open(os.path.join(out, 'ml_bound_v10a.csv'), 'x', newline='') as f:
        w = csv.DictWriter(f, cols, lineterminator='\n')
        w.writeheader()
        for r in lmm:
            w.writerow(dict(r, block='lmm'))
        for r in mvr:
            w.writerow(dict(r, block='mvlmm'))

    f = lambda r, k: float(r[k])
    lines = ['ml_bound_v10a.csv: %d lmm rows (%d settings), %d mvlmm rows' %
             (len(lmm), len({r['setting'] for r in lmm}), len(mvr))]
    tests = sorted({int(r['tests']) for r in lmm})
    lines.append('null tests per lmm cell: %d - %d' % (tests[0], tests[-1]))
    order = ['hu_n30', 'hu_n60', 'hs_n50', 'hu_n100', 'hs_n100', 'hu_n200', 'hs_n200',
             'bxd_gk1', 'bxd_gk2', 'hu_n500', 'hs_n500', 'hu_n1000', 'hs_n1000']
    lines.append('\nper setting (max over covariates and h2): null ML at lmax | SNP ML at lmax | '
                 't1e@0.05 wald / lrt / score / lrt_contrast | t1e@1e-4 wald / lrt / score / '
                 'lrt_contrast | lambda_gc lrt max | power q0.05 wald / lrt')
    for s in order:
        rs = [r for r in lmm if r['setting'] == s]
        if not rs:
            continue
        by = lambda t: [r for r in rs if r['test'] == t]
        mx = lambda t, k: max(f(r, k) for r in by(t))
        mn = lambda t, k: min(f(r, k) for r in by(t))
        lines.append('%-9s n=%-4s nullML@lmax %.2f-%.2f snpML@lmax %.2f-%.2f | 0.05: %.4f %.4f %.4f %.4f '
                     '| 1e-4: %.1e %.1e %.1e %.1e | gc %.3f | pow5%% %.2f-%.2f %.2f-%.2f' % (
                         s, rs[0]['n'], min(f(r, 'null_ml_at_lmax') for r in rs),
                         max(f(r, 'null_ml_at_lmax') for r in rs),
                         min(f(r, 'snp_ml_at_lmax') for r in rs), max(f(r, 'snp_ml_at_lmax') for r in rs),
                         mx('wald', 't1e_0.05'), mx('lrt', 't1e_0.05'), mx('score', 't1e_0.05'),
                         mx('lrt_contrast', 't1e_0.05'),
                         mx('wald', 't1e_0.0001'), mx('lrt', 't1e_0.0001'), mx('score', 't1e_0.0001'),
                         mx('lrt_contrast', 't1e_0.0001'), mx('lrt', 'lambda_gc'),
                         mn('wald', 'power_q0.05_1e-4'), mx('wald', 'power_q0.05_1e-4'),
                         mn('lrt', 'power_q0.05_1e-4'), mx('lrt', 'power_q0.05_1e-4')))
    # cells whose upper CI at 0.05 is below or lower CI above the level
    lines.append('\ncells whose 95% CI at alpha excludes alpha (by test; anti = below, liberal = above):')
    for t in ('wald', 'lrt', 'score', 'lrt_contrast', 'score_contrast'):
        for a in ('0.05', '0.01', '0.001', '0.0001'):
            lib = [r for r in lmm if r['test'] == t and f(r, 't1e_%s_cp_lo' % a) > float(a)]
            anti = [r for r in lmm if r['test'] == t and f(r, 't1e_%s_cp_hi' % a) < float(a)]
            lines.append('  %-15s %-7s liberal %3d  conservative %3d  of %d   worst liberal %s' % (
                t, a, len(lib), len(anti), len([r for r in lmm if r['test'] == t]),
                max(((f(r, 't1e_%s' % a), r['setting'], r['covariates'], r['h2']) for r in lib),
                    default='-')))
    with open(os.path.join(out, 'summary.txt'), 'x') as g:
        g.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
