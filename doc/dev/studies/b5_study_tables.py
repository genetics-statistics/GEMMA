"""v10b B5: tables from the A1 study cells re-run with GEMMA's opt-in flags.

Usage: envs/oracle/bin/python -I b5_study_tables.py <project> <outdir> [<protofix dir>]

With <protofix dir> (runs/v10b_b5proto/out, from b5_proto_fix.py): the prototype's null(K)
test missed the intercept in bxd_gk1, bxd_gk2, hs_n200, hs_n500, hs_n1000 (int) and fell back
to plain ML there. For those cells GEMMA is compared with the re-run prototype (scale-free
test), rows 'ML on contrasts (Python prototype, scale-free null(K) test)' are added, and
every row gets prototype_null_k_test = ok / missed.

Inputs:
  runs/v10a_mlstudy/out/<setting>/      A1 (GEMMA default, 7169129), cells.csv + pvals_*.npz
  runs/v10b_b5study/out-ml-contrast/    same phenotypes/SNPs, GEMMA 75ccdad -ml-contrast
  runs/v10b_b5study/out-precise-cov/    same, GEMMA 75ccdad -precise-cov
  runs/v10b_b5/ml_contrast/ml_contrast_v10b.csv      (A1-based rows, Python prototype)
  runs/v10b_b5/conditioning/conditioning_v10b.csv    (prototype on the oracle cases)
  runs/v10b_b5/*/oracle_*_summary.csv                (oracle, per case)
Outputs (new files in <outdir>; nothing is overwritten):
  ml_contrast_v10b.csv   the A1-based rows + rows "GEMMA -ml-contrast (75ccdad)" for wald, lrt,
                         score, with agreement columns: max/median |d log10 p| against the
                         Python contrast prototype (lrt, score) or against A1's Wald (wald);
                         null/SNP ML lambda at -lmax with the flag
  conditioning_v10b.csv  part=prototype (the earlier rows), part=oracle (per case, default vs
                         -precise-cov), part=study (per cell and test: type I error default vs
                         flag, max |d log10 p| flag vs A1 default, share of p-values identical
                         in float32)
  study_summary.txt      the numbers for the report
"""
import csv
import os
import sys

import numpy as np

P, OUT = sys.argv[1:3]
PF = sys.argv[3] if len(sys.argv) > 3 else None
AFFECTED = {('bxd_gk1', 'int'), ('bxd_gk2', 'int'), ('hs_n200', 'int'), ('hs_n500', 'int'),
            ('hs_n1000', 'int')} if PF else set()
A1 = os.path.join(P, 'runs/v10a_mlstudy/out')
S = os.path.join(P, 'runs/v10b_b5study')
SETTINGS = ['bxd_gk1', 'bxd_gk2', 'hs_n50', 'hs_n100', 'hs_n200', 'hs_n500', 'hs_n1000',
            'hu_n30', 'hu_n60', 'hu_n100', 'hu_n200', 'hu_n500', 'hu_n1000']
L_MAX = 1e5
os.makedirs(OUT, exist_ok=True)
for f in ('ml_contrast_v10b.csv', 'conditioning_v10b.csv', 'study_summary.txt'):
    if os.path.exists(os.path.join(OUT, f)):
        sys.exit(os.path.join(OUT, f) + ' exists')


def dlog(a, b):
    """|log10 a - log10 b| over the entries where both are finite and > 0"""
    ok = np.isfinite(a) & np.isfinite(b) & (a > 0) & (b > 0)
    if not ok.any():
        return np.nan, np.nan, 0
    d = np.abs(np.log10(a[ok].astype(np.float64)) - np.log10(b[ok].astype(np.float64)))
    return float(d.max()), float(np.median(d)), int(ok.sum())


def cells(path):
    return list(csv.DictReader(open(path)))


def key(r):
    return (r['setting'], r['covariates'], r['h2'], r['test'])


summary = []
# ---------------------------------------------------------------- ML on contrasts
old = cells(os.path.join(P, 'runs/v10b_b5/ml_contrast/ml_contrast_v10b.csv'))
cols = list(old[0].keys())
extra = ['agree_with', 'agree_max_dlog10p', 'agree_median_dlog10p', 'flag_null_ml_at_lmax',
         'flag_snp_ml_at_lmax', 'prototype_null_k_test']
rows = [dict(r, **{k: '' for k in extra}) for r in old]
for r in rows:
    if r['method'].startswith('ML on contrasts'):
        r['prototype_null_k_test'] = ('missed: plain ML, see the scale-free rows'
                                      if (r['setting'], r['covariates']) in AFFECTED else 'ok')
fixed_rows = []
missing = []
for s in SETTINGS:
    f = os.path.join(S, 'out-ml-contrast', s, 'cells.csv')
    if not os.path.exists(f):
        missing.append('ml-contrast ' + s)
        continue
    for r in cells(f):
        if r['test'] not in ('wald', 'lrt', 'score'):
            continue
        cv, h2 = r['covariates'], r['h2']
        new = np.load(os.path.join(S, 'out-ml-contrast', s, 'pvals_%s_h%s.npz' % (cv, h2)))
        a1 = np.load(os.path.join(A1, s, 'pvals_%s_h%s.npz' % (cv, h2)))
        if r['test'] == 'wald':
            mx, md, _ = dlog(new['wald'], a1['wald'])
            ag = 'A1 Wald (GEMMA default)'
        else:
            if (s, cv) in AFFECTED:
                pf = np.load(os.path.join(PF, s, 'proto_fixed_int_h%s.npz' % h2))
                mx, md, _ = dlog(new[r['test']], pf[r['test'] + '_contrast'])
                ag = 'Python contrast prototype (scale-free null(K) test)'
                pp = pf[r['test'] + '_contrast'].astype(np.float64).ravel()
                fr = {c: '' for c in cols + extra}
                fr.update(setting=s, kind=r.get('kind', ''), n=r.get('n', ''), gk=r.get('gk', ''),
                          covariates=cv, h2=h2, phenotypes=r.get('phenotypes', ''),
                          snps=r.get('snps', ''), test=r['test'] + '_contrast',
                          method='ML on contrasts (Python prototype, scale-free null(K) test)',
                          prototype_null_k_test='ok (re-run)')
                for al in ('0.05', '0.01', '0.001', '0.0001'):
                    fr['t1e_' + al] = '%.6g' % float(np.mean(pp < float(al)))
                fr['null_ml_contrast_at_lmax'] = '%.4g' % float(
                    (pf['null_l_mle_contrast'] >= L_MAX * (1 - 1e-6)).mean())
                fixed_rows.append(fr)
            else:
                mx, md, _ = dlog(new[r['test']], new[r['test'] + '_contrast'])
                ag = 'Python contrast prototype'
        L0 = new['null_l_mle'].astype(np.float64)
        L = new['l_mle'].astype(np.float64)
        out = {c: r.get(c, '') for c in cols}
        out.update(method='GEMMA -ml-contrast (75ccdad)', agree_with=ag,
                   agree_max_dlog10p='%.3g' % mx, agree_median_dlog10p='%.3g' % md,
                   flag_null_ml_at_lmax='%.4g' % float((L0 >= L_MAX * (1 - 1e-6)).mean()),
                   flag_snp_ml_at_lmax='%.4g' % float((L >= L_MAX * (1 - 1e-6)).mean()))
        rows.append(out)
rows += fixed_rows
with open(os.path.join(OUT, 'ml_contrast_v10b.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=cols + extra)
    w.writeheader()
    w.writerows(rows)
g = [r for r in rows if r['method'].startswith('GEMMA -ml')]
for t in ('wald', 'lrt', 'score'):
    gt = [r for r in g if r['test'] == t]
    if gt:
        summary.append('ml-contrast %s: %d cells; max |dlog10 p| vs %s %.3g; max t1e@0.05 %.4f'
                       % (t, len(gt), 'A1 Wald (GEMMA default)' if t == 'wald' else 'Python contrast prototype',
                          max(float(r['agree_max_dlog10p']) for r in gt),
                          max(float(r['t1e_0.05']) for r in gt)))

# ---------------------------------------------------------------- conditioning (-precise-cov)
proto = cells(os.path.join(P, 'runs/v10b_b5/conditioning/conditioning_v10b.csv'))
orc = cells(os.path.join(P, 'runs/v10b_b5/conditioning/oracle_precise_cov_summary.csv'))
fields = (['part'] + list(proto[0].keys()) + [c for c in orc[0].keys() if c != 'case'] +
          ['setting', 'covariates', 'h2', 'test', 'tests', 't1e_0.05_default', 't1e_0.05_flag',
           't1e_0.0001_default', 't1e_0.0001_flag', 'max_abs_dlog10p', 'median_abs_dlog10p',
           'share_identical_float32', 'null_l_remle_max_rel_diff'])
crow = [dict(r, part='prototype') for r in proto] + [dict(r, part='oracle') for r in orc]
worst = {}
for s in SETTINGS:
    f = os.path.join(S, 'out-precise-cov', s, 'cells.csv')
    if not os.path.exists(f):
        missing.append('precise-cov ' + s)
        continue
    a1c = {key(r): r for r in cells(os.path.join(A1, s, 'cells.csv'))}
    for r in cells(f):
        if r['test'] not in ('wald', 'lrt', 'score'):
            continue
        cv, h2, t = r['covariates'], r['h2'], r['test']
        new = np.load(os.path.join(S, 'out-precise-cov', s, 'pvals_%s_h%s.npz' % (cv, h2)))
        a1 = np.load(os.path.join(A1, s, 'pvals_%s_h%s.npz' % (cv, h2)))
        mx, md, nn = dlog(new[t], a1[t])
        same = float(np.mean((new[t] == a1[t]) | (np.isnan(new[t]) & np.isnan(a1[t]))))
        l0n, l0a = new['null_l_remle'], a1['null_l_remle']
        rel = float(np.max(np.abs(l0n - l0a) / np.abs(l0a)))
        b = a1c[key(r)]
        crow.append({'part': 'study', 'setting': s, 'covariates': cv, 'h2': h2, 'test': t,
                     'tests': r['tests'], 't1e_0.05_default': b['t1e_0.05'],
                     't1e_0.05_flag': r['t1e_0.05'], 't1e_0.0001_default': b['t1e_0.0001'],
                     't1e_0.0001_flag': r['t1e_0.0001'], 'max_abs_dlog10p': '%.3g' % mx,
                     'median_abs_dlog10p': '%.3g' % md, 'share_identical_float32': '%.6f' % same,
                     'null_l_remle_max_rel_diff': '%.3g' % rel})
        worst[t] = max(worst.get(t, 0.0), mx)
with open(os.path.join(OUT, 'conditioning_v10b.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=fields)
    w.writeheader()
    w.writerows(crow)
st = [r for r in crow if r['part'] == 'study']
for t in ('wald', 'lrt', 'score'):
    tt = [r for r in st if r['test'] == t]
    if tt:
        summary.append('precise-cov %s: %d cells; max |dlog10 p| vs A1 default %.3g; min share '
                       'identical (float32) %.4f; max |t1e@0.05 flag - default| %.2g'
                       % (t, len(tt), worst[t], min(float(r['share_identical_float32']) for r in tt),
                          max(abs(float(r['t1e_0.05_flag']) - float(r['t1e_0.05_default']))
                              for r in tt)))
summary.append('missing: ' + (', '.join(missing) if missing else 'none'))
open(os.path.join(OUT, 'study_summary.txt'), 'w').write('\n'.join(summary) + '\n')
print('\n'.join(summary))
