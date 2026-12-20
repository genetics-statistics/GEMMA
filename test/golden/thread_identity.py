#!/usr/bin/env python3
"""Byte-identity of association output across -threads (v05).

Runs the golden matrix (run.py, 1 BLAS thread) once with `-threads 1` and once with
`-threads N` appended to every GEMMA call, then compares every *.assoc.txt byte by byte.
Writes CASE,threads,identical rows to --csv and exits 1 if any file differs.

  thread_identity.py --gemma bin/gemma --out /tmp/ti --threads 8 [--only a,b] [--modes lmm,gxe,mvlmm]
"""
import argparse
import csv
import filecmp
import os
import stat
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def wrapper(path, gemma, threads):
    with open(path, 'w') as f:
        f.write('#!/bin/sh\nexec "%s" "$@" -threads %d\n' % (os.path.abspath(gemma), threads))
    os.chmod(path, os.stat(path).st_mode | stat.S_IEXEC)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--gemma', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--example', default=os.path.join(HERE, '..', '..', 'example'))
    ap.add_argument('--only', default='')
    ap.add_argument('--modes', default='lmm,gxe,mvlmm',
                    help='case modes (cases.tsv) whose *.assoc.txt are compared')
    ap.add_argument('--csv', default=None)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    runs = {}
    for t in (1, a.threads):
        w = wrapper(os.path.join(a.out, 'gemma_t%d.sh' % t), a.gemma, t)
        out = os.path.join(a.out, 'threads_%d' % t)
        cmd = [sys.executable, '-B', os.path.join(HERE, 'run.py'), '--gemma', w,
               '--example', a.example, '--out', out, '--threads', '1']
        if a.only:
            cmd += ['--only', a.only]
        with open(out + '.log', 'w') as log:
            subprocess.call(cmd, stdout=log, stderr=subprocess.STDOUT)
        runs[t] = out
    modes = set(a.modes.split(','))
    with open(os.path.join(HERE, 'cases.tsv')) as f:
        cases = [r for r in csv.DictReader(f, delimiter='\t') if r['id'] and r['mode'] in modes]
    rows, bad = [], 0
    for c in cases:
        if a.only and c['id'] not in a.only.split(','):
            continue
        d1, dn = (os.path.join(runs[t], c['id']) for t in (1, a.threads))
        name = c['id'] + '.assoc.txt'
        f1, fn = os.path.join(d1, name), os.path.join(dn, name)
        if not (os.path.exists(f1) and os.path.exists(fn)):
            ident = 'missing'
        else:
            ident = 'y' if filecmp.cmp(f1, fn, shallow=False) else 'n'
        bad += ident != 'y'
        rows.append([c['id'], c['mode'], a.threads, ident])
    out_csv = a.csv or os.path.join(a.out, 'thread_identity.csv')
    with open(out_csv, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['case', 'mode', 'threads', 'identical'])
        w.writerows(rows)
    for r in rows:
        print('%-28s %-6s threads=%d identical=%s' % tuple(r))
    print('summary: %d cases, %d not identical' % (len(rows), bad))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
