#!/usr/bin/env python3
"""Compare GEMMA output files against golden reference outputs.

Rules (from CLAUDE.md):
  * rows and row order must match exactly;
  * columns are matched by name; a missing or renamed column is a hard failure;
  * string and integer columns must match exactly;
  * numeric columns: |new - ref| <= ATOL + RTOL * |ref|; nan must match nan.

Files without a header line (kinship, eigen, prediction, ...) get column names
col1, col2, ...  Log files (*.log.txt) are compared on their numeric
"## key = value" lines; timing, date, version and machine lines are ignored.
Reference files may be gzipped (name + ".gz").

Usage:
  compare.py REF NEW                 compare two files or two directories
  compare.py --diff REF NEW          print max abs/rel difference per column (CSV)
Exit status: 0 if everything matches, 1 otherwise.
"""
import argparse
import gzip
import math
import os
import re
import sys

ATOL = 1e-10
RTOL = 1e-6

INT_RE = re.compile(r'^[+-]?\d+$')
NAN_TOKENS = {'nan', '-nan', '+nan'}
# log lines whose values legitimately change between runs or machines
LOG_IGNORE = re.compile(
    r'time|date|version|thread|command|openblas|arch|profile|gsl|core|'
    r'parallel|seed', re.I)


class Mismatch(Exception):
    pass


def open_text(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path)


def to_float(tok):
    t = tok.lower()
    if t in NAN_TOKENS:
        return math.nan
    return float(tok)


def is_number(tok):
    try:
        to_float(tok)
        return True
    except ValueError:
        return False


def read_table(path):
    """Return (column names, rows); rows are lists of string tokens."""
    with open_text(path) as f:
        lines = [ln.rstrip('\r\n') for ln in f]
    while lines and not lines[-1].strip():
        lines.pop()
    rows = [re.split(r'[\t ,]+', ln.strip()) if ln.strip() else [] for ln in lines]
    if rows and rows[0] and not all(is_number(t) for t in rows[0]):
        header, body = rows[0], rows[1:]
    else:
        ncol = max((len(r) for r in rows), default=0)
        header, body = ['col%d' % (i + 1) for i in range(ncol)], rows
    return header, body


def read_log(path):
    """Numeric values of a GEMMA log as {key: [tokens]}."""
    values = {}
    section = ''
    count = 0
    with open_text(path) as f:
        for ln in f:
            ln = ln.strip()
            if not ln.startswith('##'):
                continue
            body = ln.lstrip('#').strip()
            if not body:
                continue
            if '=' in body:
                key, _, val = body.partition('=')
                key = key.strip()
                toks = val.split()
                if toks and all(is_number(t) for t in toks) and not LOG_IGNORE.search(key):
                    k = key
                    while k in values:
                        k += "'"
                    values[k] = toks
            elif body.endswith(':'):
                section, count = body[:-1].strip(), 0
            else:
                toks = body.split()
                if toks and all(is_number(t) for t in toks) and section \
                        and not LOG_IGNORE.search(section):
                    count += 1
                    values['%s [%d]' % (section, count)] = toks
    return values


def column_kind(tokens):
    if all(INT_RE.match(t) for t in tokens):
        return 'int'
    if all(is_number(t) for t in tokens):
        return 'num'
    return 'str'


def close(r, n):
    if math.isnan(r) or math.isnan(n):
        return math.isnan(r) and math.isnan(n)
    if math.isinf(r) or math.isinf(n):
        return r == n
    return abs(n - r) <= ATOL + RTOL * abs(r)


def col_diff(rtoks, ntoks):
    """(max abs diff, max rel diff) over a numeric column; nan pairs ignored."""
    mabs = mrel = 0.0
    for a, b in zip(rtoks, ntoks):
        try:
            r, n = to_float(a), to_float(b)
        except ValueError:
            return math.inf, math.inf
        if math.isnan(r) and math.isnan(n):
            continue
        if math.isnan(r) or math.isnan(n) or math.isinf(r) or math.isinf(n):
            if r != n:
                return math.inf, math.inf
            continue
        d = abs(n - r)
        mabs = max(mabs, d)
        if d > 0:
            mrel = max(mrel, d / abs(r) if r != 0 else math.inf)
    return mabs, mrel


def columns(path):
    """{name: list of tokens} for a table or log file, plus row count."""
    if re.search(r'\.log\.txt(\.gz)?$', path):
        vals = read_log(path)
        return {k: v for k, v in vals.items()}, None
    header, body = read_table(path)
    for i, row in enumerate(body):
        if len(row) != len(header):
            raise Mismatch('%s: row %d has %d fields, header has %d'
                           % (path, i + 2, len(row), len(header)))
    if len(set(header)) != len(header):
        header = ['%s#%d' % (h, i + 1) if header.count(h) > 1 else h
                  for i, h in enumerate(header)]
    return {h: [row[i] for row in body] for i, h in enumerate(header)}, len(body)


def compare_files(ref, new, errors, diffs=None, label=None):
    label = label or os.path.basename(new)
    try:
        rcols, rrows = columns(ref)
        ncols, nrows = columns(new)
    except Mismatch as e:
        errors.append(str(e))
        return
    if rrows is not None and rrows != nrows:
        errors.append('%s: %d rows, expected %d' % (label, nrows, rrows))
        return
    missing = [c for c in rcols if c not in ncols]
    extra = [c for c in ncols if c not in rcols]
    if missing:
        errors.append('%s: MISSING column(s) %s' % (label, ', '.join(missing)))
    if extra:
        errors.append('%s: unexpected column(s) %s' % (label, ', '.join(extra)))
    for c, rtoks in rcols.items():
        if c not in ncols:
            continue
        ntoks = ncols[c]
        if len(ntoks) != len(rtoks):
            errors.append('%s: %s has %d values, expected %d' % (label, c, len(ntoks), len(rtoks)))
            continue
        kind = column_kind(rtoks)
        if diffs is not None and kind != 'str':
            mabs, mrel = col_diff(rtoks, ntoks)
            diffs.append((label, c, mabs, mrel))
        bad = []
        for i, (a, b) in enumerate(zip(rtoks, ntoks)):
            if kind == 'num':
                try:
                    ok = close(to_float(a), to_float(b))
                except ValueError:
                    ok = False
            else:
                ok = a == b
            if not ok:
                bad.append((i, a, b))
        if bad:
            i, a, b = bad[0]
            errors.append('%s: column %s (%s): %d value(s) differ; first at row %d: '
                          'expected %s, got %s' % (label, c, kind, len(bad), i + 1, a, b))


def strip_gz(name):
    return name[:-3] if name.endswith('.gz') else name


def compare_dirs(ref, new, errors, diffs=None):
    rfiles = {strip_gz(f): f for f in os.listdir(ref)}
    nfiles = {strip_gz(f): f for f in os.listdir(new)} if os.path.isdir(new) else {}
    for name in sorted(rfiles):
        if name not in nfiles:
            errors.append('%s: MISSING output file' % name)
            continue
        compare_files(os.path.join(ref, rfiles[name]), os.path.join(new, nfiles[name]),
                      errors, diffs, name)
    for name in sorted(set(nfiles) - set(rfiles)):
        errors.append('%s: unexpected output file' % name)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--diff', action='store_true',
                    help='print max abs/rel difference per numeric column as CSV')
    ap.add_argument('ref')
    ap.add_argument('new')
    a = ap.parse_args()
    errors, diffs = [], ([] if a.diff else None)
    if os.path.isdir(a.ref):
        compare_dirs(a.ref, a.new, errors, diffs)
    else:
        compare_files(a.ref, a.new, errors, diffs)
    if a.diff:
        print('file,column,max_abs_diff,max_rel_diff')
        for f, c, mabs, mrel in diffs:
            print('%s,%s,%.3e,%.3e' % (f, c, mabs, mrel))
    for e in errors:
        print('FAIL ' + e, file=sys.stderr)
    return 1 if errors else 0


if __name__ == '__main__':
    sys.exit(main())
