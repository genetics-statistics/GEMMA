#!/usr/bin/env python3
"""Compare GEMMA's -lmm 4 output with the high-precision reference (v09 task 3).

  compare.py CASE OUTDIR ORACLE.tsv [--csv OUT.csv]

OUTDIR holds GEMMA's lmm.assoc.txt, lmm.checks.txt and lmm.log.txt for the case; ORACLE.tsv
is oracle.py's output (or the stored expected file, test/oracle/expected/CASE.tsv). Pure
Python, no numpy or mpmath (used by the CI test test_oracle.py).

Each GEMMA value is
  accurate  within the tolerance below,
  flagged   not accurate, but the output checks (-checks) flagged or failed that SNP
            (or, for the null model, the null-model check line),
  failed    not accurate and not flagged.
Tolerances (GEMMA prints 7 significant digits; "unit" = one unit in its last digit):
  se, p_wald, p_lrt, p_score        |g - o| <= 2e-5 |o| + unit (v10a; 1e-4 in v09)
  beta                              |g - o| <= 1e-4 |o| + 1e-5 se + unit (se: the oracle's;
                                    the se term since v10a A5: GEMMA's lambda is only known to
                                    the flat interval, which moves beta by a fraction of its se,
                                    not of beta, so a beta near 0 needs an absolute term)
  logl_H1, null logl               |g - o| <= 1e-6 |o| + unit
  l_remle, l_mle (SNP and null)     g in the oracle's flat interval (log-likelihood within
                                    1e-6 of the global maximum), widened by 1e-6 relative + unit
rel_err (CSV column) is |g - o| / |o| (empty when either is nan or o = 0): the headroom
against the tolerance.
The quantities whose GEMMA value is not in the oracle's flat interval and whose likelihood
has more than one local maximum are noted as "local maximum?".
"""
import argparse
import csv
import re
import sys

RTOL = {'beta': 1e-4, 'se': 2e-5, 'p_wald': 2e-5, 'p_lrt': 2e-5, 'p_score': 2e-5,
        'logl_H1': 1e-6, 'logl_remle': 1e-6, 'logl_mle': 1e-6}
COLUMNS = ['beta', 'se', 'logl_H1', 'l_remle', 'l_mle', 'p_wald', 'p_lrt', 'p_score']
NULL = '(null)'


def unit(tok):
    """One unit in the last printed digit of a GEMMA token."""
    m = re.match(r'^[-+]?(\d+)(?:\.(\d*))?(?:[eE]([-+]?\d+))?$', tok.strip())
    if not m:
        return 0.0
    dec = len(m.group(2) or '')
    exp = int(m.group(3) or 0)
    return 10.0 ** (exp - dec)


def read_oracle(path):
    o = {}
    with open(path) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            o[(r['rs'], r['quantity'])] = r
    return o


def null_values(log):
    """GEMMA's null-model values: lambdas from the '## checks' lines (6 digits), logls."""
    v, flag = {}, {}
    for ln in open(log):
        m = re.match(r'## checks: null model lambda \((REML|ML)\): (\w+) \(([^,)]+)', ln)
        if m:
            k = 'l_remle' if m.group(1) == 'REML' else 'l_mle'
            v[k], flag[k] = m.group(3), m.group(2)
        m = re.match(r'## (REMLE|MLE) log-likelihood in the null model = (\S+)', ln)
        if m:
            k = 'logl_remle' if m.group(1) == 'REMLE' else 'logl_mle'
            v[k] = m.group(2)
    return v, flag


BETA_SE_TOL = 1e-5


def accurate(q, gtok, orow, se=None):
    try:
        g = float(gtok)
    except ValueError:
        return False
    if g != g:  # nan: accurate only if the oracle's value is undefined too
        return orow['value'] == 'nan'
    if orow['value'] == 'nan':  # undefined (e.g. a SNP collinear with the covariates)
        return g != g
    o = float(orow['value'])
    u = unit(gtok)
    if q in ('l_remle', 'l_mle'):
        lo, hi = float(orow['flat_lo']), float(orow['flat_hi'])
        return lo * (1 - 1e-6) - u <= g <= hi * (1 + 1e-6) + u
    tol = RTOL[q] * abs(o) + u
    if q == 'beta' and se is not None and se == se:
        tol += BETA_SE_TOL * se
    return abs(g - o) <= tol


def oracle_se(o, rs):
    """The oracle's se of SNP rs (None when absent or undefined)."""
    row = o.get((rs, 'se'))
    if row is None or row['value'] == 'nan':
        return None
    return float(row['value'])


def compare(case, outdir, oracle_tsv):
    """Rows: case, rs, quantity, gemma, oracle, status, note."""
    o = read_oracle(oracle_tsv)
    rows = []
    nv, nflag = null_values(outdir + '/lmm.log.txt')
    for q in ('l_remle', 'logl_remle', 'l_mle', 'logl_mle'):
        if (NULL, q) not in o:
            continue
        g = nv.get(q, 'missing')
        ok = accurate(q, g, o[(NULL, q)])
        lam_q = q if q.startswith('l_') else ('l_remle' if 'remle' in q else 'l_mle')
        flagged = nflag.get(lam_q, 'ok') != 'ok'
        rows.append(status_row(case, NULL, q, g, o[(NULL, q)], ok, flagged))
    checks = {}
    with open(outdir + '/lmm.checks.txt') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            checks[r['rs']] = (r['status'], r['reasons'])
    with open(outdir + '/lmm.assoc.txt') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            rs = r['rs']
            st = checks.get(rs, ('missing', ''))
            for q in COLUMNS:
                if (rs, q) not in o:
                    continue
                ok = accurate(q, r[q], o[(rs, q)], oracle_se(o, rs))
                rows.append(status_row(case, rs, q, r[q], o[(rs, q)], ok, st[0] != 'ok',
                                       st[1]))
    return rows


def status_row(case, rs, q, g, orow, ok, flagged, reasons=''):
    note = ''
    if not ok and q in ('l_remle', 'l_mle') and orow.get('n_local_max') not in ('', '1', None):
        note = 'local maximum? (%s local maxima)' % orow['n_local_max']
    if not ok and flagged and reasons:
        note = (note + '; ' if note else '') + 'checks: ' + reasons
    status = 'accurate' if ok else 'flagged' if flagged else 'failed'
    return {'case': case, 'rs': rs, 'quantity': q, 'gemma': g, 'oracle': orow['value'],
            'status': status, 'rel_err': rel_err(g, orow['value']), 'note': note}


def rel_err(g, o):
    try:
        g, o = float(g), float(o)
    except ValueError:
        return ''
    if g != g or o != o or o == 0:
        return ''
    return '%.3g' % (abs(g - o) / abs(o))


FIELDS = ['case', 'rs', 'quantity', 'gemma', 'oracle', 'status', 'rel_err', 'note']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('outdir')
    ap.add_argument('oracle')
    ap.add_argument('--csv', default='')
    a = ap.parse_args()
    rows = compare(a.case, a.outdir, a.oracle)
    w = csv.DictWriter(open(a.csv, 'w', newline='') if a.csv else sys.stdout, FIELDS)
    w.writeheader()
    w.writerows(rows)
    n = {s: sum(1 for r in rows if r['status'] == s) for s in ('accurate', 'flagged', 'failed')}
    print('%s: %d accurate, %d flagged, %d failed' % (a.case, n['accurate'], n['flagged'],
                                                     n['failed']), file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
