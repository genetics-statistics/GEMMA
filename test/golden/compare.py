#!/usr/bin/env python3
"""Compare GEMMA output files against golden reference outputs.

Rules (from CLAUDE.md):
  * rows and row order must match exactly;
  * columns are matched by name; a missing or renamed column is a hard failure;
  * string and integer columns must match exactly;
  * numeric columns: |new - ref| <= ATOL + RTOL * |ref|; nan must match nan.

Files without a header line (eigenD, prediction, ...) get column names col1, col2, ...
Fields are separated by tabs/spaces; a field holding a comma-separated list (e.g. the
`cor` column of -calccor) is compared element by element.  Log files (*.log.txt) are
compared on their numeric "## key = value" lines; timing, date, version and machine
lines are ignored, and keys listed with --ignore-log-key (cases.tsv column `ignore`:
values that v0.98.5 never initialises) are dropped from both sides.
Reference files may be gzipped (name + ".gz").

Large matrices are stored as a deterministic summary (REF named <file>.summary.tsv):
  * kinship (*.cXX.txt, *.sXX.txt): dimensions, trace, sum, Frobenius norm, max |entry|
    and the entries on a fixed 8 x 8 grid of rows/columns;
  * eigenvectors (*.eigenU.txt, with the eigenD file next to it): dimensions, Frobenius
    norm, the 5 columns with the largest eigenvalues on 8 fixed rows after fixing each
    column's sign (largest-|entry| element positive), and U diag(D) U^T on the 8 x 8 grid.
The NEW matrix is summarised the same way and the summaries are compared as a table.
Two raw eigenU files are likewise compared through their summaries.

Usage:
  compare.py REF NEW                 compare two files or two directories
  compare.py --diff REF NEW          per column: max abs/rel difference and number of
                                     values outside the tolerance (CSV)
  compare.py --summary MATRIX        print the summary of a matrix file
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
NA = 'NA'  # missing value written by GEMMA; must match NA exactly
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
    rows = [re.split(r'[\t ]+', ln.strip()) if ln.strip() else [] for ln in lines]
    if rows and rows[0] and not all(is_number(t) for t in rows[0]):
        header, body = rows[0], rows[1:]
    else:
        ncol = max((len(r) for r in rows), default=0)
        header, body = ['col%d' % (i + 1) for i in range(ncol)], rows
    return header, body


def read_log(path, ignore=()):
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
                if toks and all(is_number(t) for t in toks) and not LOG_IGNORE.search(key) \
                        and key not in ignore:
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
    if any(',' in t for t in tokens):
        return 'list'
    if all(INT_RE.match(t) for t in tokens):
        return 'int'
    if all(is_number(t) or t == NA for t in tokens) and any(t != NA for t in tokens):
        return 'num'
    return 'str'


def close(r, n):
    if math.isnan(r) or math.isnan(n):
        return math.isnan(r) and math.isnan(n)
    if math.isinf(r) or math.isinf(n):
        return r == n
    return abs(n - r) <= ATOL + RTOL * abs(r)


def list_pairs(rtoks, ntoks):
    """Element pairs of comma-separated list fields; None if the lengths differ."""
    pairs = []
    for a, b in zip(rtoks, ntoks):
        ra, nb = a.split(','), b.split(',')
        if len(ra) != len(nb):
            return None
        pairs.extend(zip(ra, nb))
    return pairs


def tokens_match(a, b):
    """Numeric tokens within tolerance, anything else (NA, integers, strings) exactly."""
    if is_number(a) and is_number(b) and not INT_RE.match(a):
        return close(to_float(a), to_float(b))
    return a == b


def col_diff(rtoks, ntoks):
    """(max abs diff, max rel diff, values outside tolerance) over a numeric column."""
    mabs = mrel = 0.0
    nbad = 0
    pairs = zip(rtoks, ntoks)
    if any(',' in t for t in rtoks):
        pairs = list_pairs(rtoks, ntoks)
        if pairs is None:
            return math.inf, math.inf, len(rtoks)
    pairs = [(a, b) for a, b in pairs if not (a == NA and b == NA)]
    for a, b in pairs:
        if not (is_number(a) and is_number(b)):  # NA or text inside a list: exact
            if a != b:
                mabs = mrel = math.inf
                nbad += 1
            continue
        r, n = to_float(a), to_float(b)
        if not close(r, n):
            nbad += 1
        if math.isnan(r) or math.isnan(n) or math.isinf(r) or math.isinf(n):
            if not close(r, n):
                mabs = mrel = math.inf
            continue
        d = abs(n - r)
        mabs = max(mabs, d)
        if d > 0:
            mrel = max(mrel, d / abs(r) if r != 0 else math.inf)
    return mabs, mrel, nbad


SUMMARY_SUFFIX = '.summary.tsv'
SYM_RE = re.compile(r'\.(cXX|sXX)\.txt$')
EIGENU_RE = re.compile(r'\.eigenU\.txt$')
GRID = 8      # rows/columns sampled from each matrix
TOP_EIGEN = 5  # eigenvectors (largest eigenvalues) compared entry-wise


def summarised(name):
    """True if output file `name` is stored as a summary rather than in full."""
    name = strip_gz(name)
    return bool(SYM_RE.search(name) or EIGENU_RE.search(name))


def read_matrix(path):
    with open_text(path) as f:
        return [[float(t) for t in ln.split()] for ln in f if ln.strip()]


def grid(n):
    """Fixed, evenly spaced 0-based indices into a dimension of size n."""
    if n <= GRID:
        return list(range(n))
    return sorted({round(i * (n - 1) / (GRID - 1)) for i in range(GRID)})


def fmt(x):
    return '%.17g' % x


def matrix_summary(path):
    """Deterministic summary of a matrix file as [(stat, value)]."""
    m = read_matrix(path)
    nr, nc = len(m), (len(m[0]) if m else 0)
    if any(len(r) != nc for r in m):
        raise Mismatch('%s: ragged matrix' % path)
    out = [('n_rows', str(nr)), ('n_cols', str(nc))]
    flat = [x for r in m for x in r]
    if EIGENU_RE.search(strip_gz(path)):
        dpath = re.sub(r'eigenU(\.txt(\.gz)?)$', r'eigenD\1', path)
        if not os.path.exists(dpath) and os.path.exists(dpath + '.gz'):
            dpath += '.gz'
        d = [r[0] for r in read_matrix(dpath)]
        if len(d) != nc:
            raise Mismatch('%s: %d eigenvalues for %d eigenvectors' % (dpath, len(d), nc))
        out.append(('frobenius', fmt(math.sqrt(math.fsum(x * x for x in flat)))))
        order = sorted(range(nc), key=lambda k: (-d[k], k))[:TOP_EIGEN]
        rows = grid(nr)
        for rank, k in enumerate(order, 1):
            col = [m[i][k] for i in range(nr)]
            imax = max(range(nr), key=lambda i: (abs(col[i]), -i))
            sign = -1.0 if col[imax] < 0 else 1.0
            out.append(('top%d_eigenvalue' % rank, fmt(d[k])))
            for i in rows:
                out.append(('top%d_U[%d]' % (rank, i + 1), fmt(sign * col[i])))
        for i in rows:
            for j in rows:
                v = math.fsum(m[i][k] * d[k] * m[j][k] for k in range(nc))
                out.append(('UDUt[%d,%d]' % (i + 1, j + 1), fmt(v)))
        return out
    if nr == nc:
        out.append(('trace', fmt(math.fsum(m[i][i] for i in range(nr)))))
    out.append(('sum', fmt(math.fsum(flat))))
    out.append(('frobenius', fmt(math.sqrt(math.fsum(x * x for x in flat)))))
    out.append(('max_abs', fmt(max((abs(x) for x in flat), default=0.0))))
    for i in grid(nr):
        for j in grid(nc):
            out.append(('K[%d,%d]' % (i + 1, j + 1), fmt(m[i][j])))
    return out


def summary_text(matrix_path):
    """Summary of a matrix file as the TSV stored in expected/."""
    return 'stat\tvalue\n' + ''.join('%s\t%s\n' % kv for kv in matrix_summary(matrix_path))


def summary_columns(rows):
    return {'stat': [k for k, _ in rows], 'value': [v for _, v in rows]}, len(rows)


def columns(path, ignore=()):
    """{name: list of tokens} for a table or log file, plus row count."""
    if re.search(r'\.log\.txt(\.gz)?$', path):
        vals = read_log(path, ignore)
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


def compare_files(ref, new, errors, diffs=None, label=None, ignore=()):
    """Compare NEW with REF; if REF is a matrix summary, NEW is the matrix itself."""
    label = label or os.path.basename(new)
    try:
        rcols, rrows = columns(ref, ignore)
        if strip_gz(ref).endswith(SUMMARY_SUFFIX) and not \
                strip_gz(new).endswith(SUMMARY_SUFFIX):
            ncols, nrows = summary_columns(matrix_summary(new))
        elif EIGENU_RE.search(strip_gz(ref)):
            # two raw eigenvector files: compare sign-fixed summaries, never raw columns
            rcols, rrows = summary_columns(matrix_summary(ref))
            ncols, nrows = summary_columns(matrix_summary(new))
        else:
            ncols, nrows = columns(new, ignore)
    except (Mismatch, ValueError) as e:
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
            diffs.append((label, c) + col_diff(rtoks, ntoks))
        bad = []
        for i, (a, b) in enumerate(zip(rtoks, ntoks)):
            if kind == 'num':
                if NA in (a, b):
                    ok = a == b
                else:
                    try:
                        ok = close(to_float(a), to_float(b))
                    except ValueError:
                        ok = False
            elif kind == 'list':
                ra, nb = a.split(','), b.split(',')
                ok = len(ra) == len(nb) and all(tokens_match(x, y) for x, y in zip(ra, nb))
            else:
                ok = a == b
            if not ok:
                bad.append((i, a, b))
        if bad:
            i, a, b = bad[0]
            where = 'row %d' % (i + 1)
            if c == 'value' and 'stat' in rcols:  # matrix summary: name the statistic
                where += ' (%s)' % rcols['stat'][i]
            errors.append('%s: column %s (%s): %d value(s) differ; first at %s: '
                          'expected %s, got %s' % (label, c, kind, len(bad), where, a, b))


def strip_gz(name):
    return name[:-3] if name.endswith('.gz') else name


def output_name(ref_name):
    """Output file a reference file stands for (drops .gz and .summary.tsv)."""
    name = strip_gz(ref_name)
    if name.endswith(SUMMARY_SUFFIX):
        name = name[:-len(SUMMARY_SUFFIX)]
    return name


def compare_dirs(ref, new, errors, diffs=None, ignore=()):
    rfiles = {output_name(f): f for f in os.listdir(ref)}
    nfiles = {output_name(f): f for f in os.listdir(new)} if os.path.isdir(new) else {}
    for name in sorted(rfiles):
        if name not in nfiles:
            errors.append('%s: MISSING output file' % name)
            continue
        compare_files(os.path.join(ref, rfiles[name]), os.path.join(new, nfiles[name]),
                      errors, diffs, name, ignore)
    for name in sorted(set(nfiles) - set(rfiles)):
        errors.append('%s: unexpected output file' % name)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--diff', action='store_true',
                    help='print max abs/rel difference per numeric column as CSV')
    ap.add_argument('--ignore-log-key', action='append', default=[], metavar='KEY',
                    help='drop this "## KEY = value" log line from both sides (repeatable)')
    ap.add_argument('--summary', action='store_true',
                    help='print the summary of matrix file REF and exit')
    ap.add_argument('ref')
    ap.add_argument('new', nargs='?')
    a = ap.parse_args()
    if a.summary:
        for k, v in matrix_summary(a.ref):
            print('%s\t%s' % (k, v))
        return 0
    if a.new is None:
        ap.error('NEW is required')
    errors, diffs = [], ([] if a.diff else None)
    ignore = tuple(a.ignore_log_key)
    if os.path.isdir(a.ref):
        compare_dirs(a.ref, a.new, errors, diffs, ignore)
    else:
        compare_files(a.ref, a.new, errors, diffs, ignore=ignore)
    if a.diff:
        print('file,column,max_abs_diff,max_rel_diff,n_outside_tolerance')
        for f, c, mabs, mrel, nbad in diffs:
            print('%s,"%s",%.3e,%.3e,%d' % (f, c, mabs, mrel, nbad))
    for e in errors:
        print('FAIL ' + e, file=sys.stderr)
    return 1 if errors else 0


if __name__ == '__main__':
    sys.exit(main())
