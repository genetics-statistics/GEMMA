#!/usr/bin/env python3
"""Compare GEMMA output files against golden reference outputs.

Rules (from CLAUDE.md):
  * rows and row order must match exactly;
  * columns are matched by name; a missing or renamed column is a hard failure;
  * string and integer columns must match exactly;
  * numeric columns: |new - ref| <= ATOL + RTOL * |ref|, or |new - ref| at most one unit
    in the last printed digit of the reference token (e.g. 1e-7 for 6.345426e-01); nan
    must match nan, inf must match inf of the same sign.  The last-digit rule applies only
    to scientific-notation tokens and to log values (written with %g, e.g. 1e-3 for a
    log value 0.342); fixed-point table columns (e.g. `af`, 3 decimals) use the plain
    tolerance only (decision 4, v03).  It never applies to integer-form tokens ("400") or
    to scientific tokens with a zero mantissa ("0.000000e+00"), whose last digit says
    nothing about the precision.

Files without a header line (eigenD, prediction, ...) get column names col1, col2, ...
Fields are separated by tabs/spaces; a field holding a comma-separated list (e.g. the
`cor` column of -calccor) is compared element by element.  Log files (*.log.txt) are
compared on their numeric "## key = value" lines; the build, version, timing and BLAS
keys GEMMA writes (LOG_IGNORE_KEYS, exact names) are ignored, and keys listed with --ignore-log-key (cases.tsv column `ignore`:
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
  compare.py --rtol GLOB=RTOL ...    relative tolerance RTOL for files matching GLOB
                                     (the thread rules in thread_rules.tsv use this)
  compare.py --atol GLOB=ATOL ...    values matching GLOB also pass when
                                     |new - ref| <= ATOL (thread_rules.tsv atol=X)
Exit status: 0 if everything matches, 1 otherwise.
"""
import argparse
import decimal
import fnmatch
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
# "## key = value" lines and "## section:" headers of the log (WriteLog, gemma.cpp) whose
# values describe the build, the machine or the run time rather than the results
LOG_IGNORE_KEYS = frozenset([
    'GEMMA Version', 'Build profile', 'GCC version', 'GSL Version', 'OpenBlas', 'arch',
    'threads', 'SNP threads', 'parallel type', 'genotype block', 'Command Line Input',
    'htslib',
    'Date',
    'Computation Time', 'total computation time', 'computation time break down',
    'time on calculating relatedness matrix', 'time on eigen-decomposition',
    'time on calculating UtX', 'time on optimization', 'time on proposal',
    'time on mcmc', 'time on Omega', 'time on predicting phenotypes',
    # v10a: elapsed time next to each processor-time line
    'total wall-clock time', 'wall-clock time, calculating relatedness matrix',
    'wall-clock time, eigen-decomposition', 'wall-clock time, calculating UtX',
    'wall-clock time, optimization', 'wall-clock time, proposal', 'wall-clock time, mcmc',
    'wall-clock time, Omega', 'wall-clock time, predicting phenotypes',
])
LOG_RE = re.compile(r'\.log\.txt(\.gz)?$')
NUM_TOKEN_RE = re.compile(r'^[+-]?(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d+))?$')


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


def read_log(path, ignore=(), dropped=None):
    """Numeric values of a GEMMA log as {key: [tokens]}.

    Keys in LOG_IGNORE_KEYS or `ignore` are skipped and, if `dropped` is a set, added to it.
    """
    values = {}
    section = ''
    count = 0
    if dropped is None:
        dropped = set()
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
                if key in LOG_IGNORE_KEYS or key in ignore:
                    dropped.add(key)
                    continue
                if toks and all(is_number(t) for t in toks):
                    k = key
                    while k in values:
                        k += "'"
                    values[k] = toks
            elif body.endswith(':'):
                section, count = body[:-1].strip(), 0
                if section in LOG_IGNORE_KEYS:
                    dropped.add(section)
            else:
                toks = body.split()
                if toks and all(is_number(t) for t in toks) and section \
                        and section not in LOG_IGNORE_KEYS:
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


def close(r, n, rtol=RTOL):
    if math.isnan(r) or math.isnan(n):
        return math.isnan(r) and math.isnan(n)
    if math.isinf(r) or math.isinf(n):
        return r == n
    return abs(n - r) <= ATOL + rtol * abs(r)


def last_digit_unit(tok):
    """One unit in the last printed digit of a numeric token, as a Decimal; None if the
    token is integer-form, a scientific token with a zero mantissa, or not a number."""
    m = NUM_TOKEN_RE.match(tok)
    if not m or (m.group(2) is None and m.group(3) is None):
        return None
    digits = (m.group(1) or '') + (m.group(2) or '')
    if not digits:
        return None
    if m.group(3) is not None and not digits.strip('0'):
        return None
    return decimal.Decimal(1).scaleb(int(m.group(3) or 0) - len(m.group(2) or ''))


def last_digit_applies(tok, log=False):
    """The last-digit rule covers scientific-notation tokens and, in log files (%g
    values), fixed-point tokens too; fixed-point table columns are excluded."""
    m = NUM_TOKEN_RE.match(tok)
    return bool(m) and (log or m.group(3) is not None)


def within_last_digit(a, b):
    """True if token b differs from reference token a by at most one unit in a's last
    printed digit (exact decimal arithmetic)."""
    unit = last_digit_unit(a)
    if unit is None:
        return False
    try:
        d = abs(decimal.Decimal(b) - decimal.Decimal(a))
    except decimal.InvalidOperation:
        return False
    return d.is_finite() and d <= unit


def num_tokens_match(a, b, rtol=RTOL, log=False, atol=None):
    """Reference token a and new token b of a numeric column: NA exactly, else within
    the tolerance, or within atol (if given; finite values only), or (scientific tokens,
    or any log value) within one unit in the last printed digit of a."""
    if NA in (a, b):
        return a == b
    try:
        r, n = to_float(a), to_float(b)
    except ValueError:
        return False
    if atol is not None and math.isfinite(r) and math.isfinite(n) and abs(n - r) <= atol:
        return True
    return close(r, n, rtol) or (last_digit_applies(a, log) and within_last_digit(a, b))


def list_pairs(rtoks, ntoks):
    """Element pairs of comma-separated list fields; None if the lengths differ."""
    pairs = []
    for a, b in zip(rtoks, ntoks):
        ra, nb = a.split(','), b.split(',')
        if len(ra) != len(nb):
            return None
        pairs.extend(zip(ra, nb))
    return pairs


def tokens_match(a, b, rtol=RTOL, log=False, atol=None):
    """Numeric tokens within tolerance, anything else (NA, integers, strings) exactly."""
    if is_number(a) and is_number(b) and not INT_RE.match(a):
        return num_tokens_match(a, b, rtol, log, atol)
    return a == b


def col_diff(rtoks, ntoks, rtol=RTOL, log=False, atol=None):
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
        if not num_tokens_match(a, b, rtol, log, atol):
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


def columns(path, ignore=(), dropped=None):
    """{name: list of tokens} for a table or log file, plus row count."""
    if LOG_RE.search(path):
        vals = read_log(path, ignore, dropped)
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


def rtol_for(name, rtol_rules=(), column=None):
    """Relative tolerance for `column` of output file `name`: the first matching rule.

    A rule is (pattern, rtol); pattern is a file glob, or "glob:col1,col2" to apply the
    rule to the named columns only (it never matches when `column` is None)."""
    for pattern, rtol in rtol_rules:
        glob, _, cols = pattern.partition(':')
        if not fnmatch.fnmatch(name, glob):
            continue
        if cols and column not in cols.split(','):
            continue
        return rtol
    return RTOL


def atol_for(name, atol_rules=(), column=None):
    """Absolute tolerance for `column` of output file `name` (first matching rule, same
    patterns as rtol_for), or None: a value also passes when |new - ref| <= atol."""
    for pattern, atol in atol_rules:
        glob, _, cols = pattern.partition(':')
        if not fnmatch.fnmatch(name, glob):
            continue
        if cols and column not in cols.split(','):
            continue
        return atol
    return None


def compare_files(ref, new, errors, diffs=None, label=None, ignore=(), rtol_rules=(),
                  dropped=None, atol_rules=()):
    """Compare NEW with REF; if REF is a matrix summary, NEW is the matrix itself.

    rtol_rules: [(glob, rtol)] matched against the output file name (first match wins);
    "glob:col1,col2" restricts a rule to those columns.
    atol_rules: [(glob, atol)], same patterns: values also pass when |new - ref| <= atol.
    dropped: a set that collects the log keys that were ignored."""
    label = label or os.path.basename(new)
    out_name = output_name(os.path.basename(new))
    log = bool(LOG_RE.search(ref))
    try:
        rcols, rrows = columns(ref, ignore, dropped)
        if strip_gz(ref).endswith(SUMMARY_SUFFIX) and not \
                strip_gz(new).endswith(SUMMARY_SUFFIX):
            ncols, nrows = summary_columns(matrix_summary(new))
        elif EIGENU_RE.search(strip_gz(ref)):
            # two raw eigenvector files: compare sign-fixed summaries, never raw columns
            rcols, rrows = summary_columns(matrix_summary(ref))
            ncols, nrows = summary_columns(matrix_summary(new))
        else:
            ncols, nrows = columns(new, ignore, dropped)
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
        rtol = rtol_for(out_name, rtol_rules, c)
        atol = atol_for(out_name, atol_rules, c)
        if len(ntoks) != len(rtoks):
            errors.append('%s: %s has %d values, expected %d' % (label, c, len(ntoks), len(rtoks)))
            continue
        kind = column_kind(rtoks)
        if diffs is not None and kind != 'str':
            diffs.append((label, c) + col_diff(rtoks, ntoks, rtol, log, atol))
        bad = []
        for i, (a, b) in enumerate(zip(rtoks, ntoks)):
            if kind == 'num':
                ok = num_tokens_match(a, b, rtol, log, atol)
            elif kind == 'list':
                ra, nb = a.split(','), b.split(',')
                ok = len(ra) == len(nb) and all(tokens_match(x, y, rtol, log, atol)
                                                for x, y in zip(ra, nb))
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


def compare_dirs(ref, new, errors, diffs=None, ignore=(), rtol_rules=(), dropped=None,
                 atol_rules=()):
    rfiles = {output_name(f): f for f in os.listdir(ref)}
    nfiles = {output_name(f): f for f in os.listdir(new)} if os.path.isdir(new) else {}
    for name in sorted(rfiles):
        if name not in nfiles:
            errors.append('%s: MISSING output file' % name)
            continue
        compare_files(os.path.join(ref, rfiles[name]), os.path.join(new, nfiles[name]),
                      errors, diffs, name, ignore, rtol_rules, dropped, atol_rules)
    for name in sorted(set(nfiles) - set(rfiles)):
        errors.append('%s: unexpected output file' % name)


# MCMC outputs off the reference toolchain (decision 16, 2026-12-20): BSLMM chains depend on
# floating-point results (OpenBLAS kernel, library versions) through the accept/reject step;
# run.py uses these checks for the cases of mcmc_rules.tsv unless GEMMA_GOLDEN_REFERENCE=1.
MCMC_MEAN_ATOL = 0.01     # |difference of posterior means| of hyp pve, pge (bslmm-linear)
MCMC_CORR_MIN = 0.995     # Pearson r of breeding values / predictions
MCMC_MEAN_COLS = ('pve', 'pge')
MCMC_UNIT_COLS = ('h', 'pve', 'rho', 'pge')
# log values that come from the chain itself (bslmm-structure: finite, ratio in [0, 1])
MCMC_LOG_CHAIN_KEYS = ('estimated mean', 'acceptance ratio')


def _column_values(path):
    """Tokens of a one-column file without header (bv.txt, prdt.txt)."""
    with open_text(path) as f:
        return [ln.split()[0] if ln.split() else '' for ln in f if ln.strip()]


def _pearson(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    sab = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    saa = sum((x - ma) ** 2 for x in a)
    sbb = sum((y - mb) ** 2 for y in b)
    return sab / math.sqrt(saa * sbb) if saa > 0 and sbb > 0 else float('nan')


def _check_vector(label, ref, new, errors, corr_min):
    """Same rows and NA rows, finite values, and (corr_min) Pearson r >= corr_min."""
    r, n = _column_values(ref), _column_values(new)
    if len(r) != len(n):
        errors.append('%s: %d rows, expected %d' % (label, len(n), len(r)))
        return
    na = [i + 1 for i, (a, b) in enumerate(zip(r, n)) if (a == NA) != (b == NA)]
    if na:
        errors.append('%s: NA rows differ (first at row %d)' % (label, na[0]))
        corr_min = None
    pairs = []
    for i, (a, b) in enumerate(zip(r, n)):
        if a == NA or b == NA:
            continue
        try:
            x, y = to_float(a), to_float(b)
        except ValueError:
            errors.append('%s: row %d: not a number: %s' % (label, i + 1, b))
            return
        if not math.isfinite(y):
            errors.append('%s: row %d: value not finite: %s' % (label, i + 1, b))
            return
        pairs.append((x, y))
    if corr_min is not None and pairs:
        c = _pearson([p[0] for p in pairs], [p[1] for p in pairs])
        if not c >= corr_min:
            errors.append('%s: correlation with the reference %.5f < %g'
                          % (label, c, corr_min))


def _check_hyp(label, ref, new, errors, kind):
    rcols, rrows = columns(ref)
    ncols, nrows = columns(new)
    if list(rcols) != list(ncols):
        errors.append('%s: columns %s, expected %s' % (label, ' '.join(ncols), ' '.join(rcols)))
        return
    if rrows != nrows:
        errors.append('%s: %d rows, expected %d' % (label, nrows, rrows))
        return
    for c, ntoks in ncols.items():
        try:
            vals = [to_float(t) for t in ntoks]
        except ValueError:
            errors.append('%s: column %s: not a number' % (label, c))
            continue
        if not all(math.isfinite(v) for v in vals):
            errors.append('%s: column %s: value not finite' % (label, c))
            continue
        if c in MCMC_UNIT_COLS and not all(0.0 <= v <= 1.0 for v in vals):
            errors.append('%s: column %s: value outside [0, 1]' % (label, c))
            continue
        if kind != 'bslmm-linear':
            continue
        rtoks = rcols[c]
        if c in MCMC_MEAN_COLS:
            mr = sum(to_float(t) for t in rtoks) / len(rtoks)
            mn = sum(vals) / len(vals)
            if abs(mn - mr) > MCMC_MEAN_ATOL:
                errors.append('%s: column %s: posterior mean %.6g, expected %.6g (|difference| '
                              '> %g)' % (label, c, mn, mr, MCMC_MEAN_ATOL))
        else:  # the hyperparameter chain itself: normal tolerance, row by row
            bad = [i for i, (a, b) in enumerate(zip(rtoks, ntoks)) if not tokens_match(a, b)]
            if bad:
                i = bad[0]
                errors.append('%s: column %s: %d value(s) differ; first at row %d: expected %s, '
                              'got %s' % (label, c, len(bad), i + 1, rtoks[i], ntoks[i]))


def _check_structure(label, ref, new, errors):
    """Same columns, rows and NA positions; every numeric value finite."""
    try:
        rcols, rrows = columns(ref)
        ncols, nrows = columns(new)
    except Mismatch as e:
        errors.append(str(e))
        return
    if list(rcols) != list(ncols):
        errors.append('%s: columns differ' % label)
        return
    if rrows != nrows:
        errors.append('%s: %d rows, expected %d' % (label, nrows, rrows))
        return
    for c in rcols:
        for i, (a, b) in enumerate(zip(rcols[c], ncols[c])):
            if (a == NA) != (b == NA):
                errors.append('%s: NA rows differ in column %s (row %d)' % (label, c, i + 1))
                break
            if b != NA and is_number(b) and not math.isfinite(to_float(b)):
                errors.append('%s: column %s row %d: value not finite' % (label, c, i + 1))
                break


def compare_mcmc(kind, ref, new, errors, ignore=(), dropped=None):
    """Summary checks of an MCMC case (kind from mcmc_rules.tsv) instead of exact values.

    bslmm-linear: log, param.txt, gamma.txt and hyp h/rho/pi/n_gamma at the normal
      tolerance; hyp pve/pge posterior means within MCMC_MEAN_ATOL; bv.txt same NA rows,
      finite, r >= MCMC_CORR_MIN.
    predict: log normal; prdt.txt same NA rows, finite, r >= MCMC_CORR_MIN.
    bslmm-structure: log normal except the chain values (MCMC_LOG_CHAIN_KEYS: finite,
      acceptance ratio in [0, 1]); every other file: same columns, rows and NA positions,
      finite values; hyp h/pve/rho/pge in [0, 1]; bv.txt same NA rows and finite (no
      correlation threshold).
    """
    if kind not in MCMC_KINDS:
        raise ValueError('unknown MCMC check %r' % kind)
    rfiles = {output_name(f): f for f in os.listdir(ref)}
    nfiles = {output_name(f): f for f in os.listdir(new)} if os.path.isdir(new) else {}
    for name in sorted(rfiles):
        if name not in nfiles:
            errors.append('%s: MISSING output file' % name)
            continue
        r, n = os.path.join(ref, rfiles[name]), os.path.join(new, nfiles[name])
        if LOG_RE.search(name) and kind == 'bslmm-structure':
            compare_files(r, n, errors, label=name,
                          ignore=tuple(ignore) + MCMC_LOG_CHAIN_KEYS)
            rv, nv = read_log(r, ignore), read_log(n, ignore)
            for key in MCMC_LOG_CHAIN_KEYS:
                if key not in rv:
                    continue
                vals = nv.get(key)
                if not vals:
                    errors.append('%s: MISSING log value %s' % (name, key))
                    continue
                v = to_float(vals[0])
                if not math.isfinite(v) or (key == 'acceptance ratio' and not 0 <= v <= 1):
                    errors.append('%s: log value %s = %s not finite or out of range'
                                  % (name, key, vals[0]))
        elif LOG_RE.search(name):
            compare_files(r, n, errors, label=name, ignore=ignore, dropped=dropped)
        elif name.endswith('.hyp.txt'):
            _check_hyp(name, r, n, errors, kind)
        elif name.endswith('.bv.txt') or name.endswith('.prdt.txt'):
            _check_vector(name, r, n, errors,
                          None if kind == 'bslmm-structure' else MCMC_CORR_MIN)
        elif kind == 'bslmm-structure':
            _check_structure(name, r, n, errors)
        else:
            compare_files(r, n, errors, label=name, ignore=ignore, dropped=dropped)
    for name in sorted(set(nfiles) - set(rfiles)):
        errors.append('%s: unexpected output file' % name)


MCMC_KINDS = ('bslmm-linear', 'predict', 'bslmm-structure')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--diff', action='store_true',
                    help='print max abs/rel difference per numeric column as CSV')
    ap.add_argument('--ignore-log-key', action='append', default=[], metavar='KEY',
                    help='drop this "## KEY = value" log line from both sides (repeatable)')
    ap.add_argument('--summary', action='store_true',
                    help='print the summary of matrix file REF and exit')
    ap.add_argument('--rtol', action='append', default=[], metavar='GLOB=RTOL',
                    help='relative tolerance for output files matching GLOB (repeatable)')
    ap.add_argument('--atol', action='append', default=[], metavar='GLOB=ATOL',
                    help='values in files matching GLOB also pass when |new - ref| <= ATOL '
                         '(repeatable)')
    ap.add_argument('ref')
    ap.add_argument('new', nargs='?')
    a = ap.parse_args()
    rtol_rules = []
    for r in a.rtol:
        pattern, _, val = r.rpartition('=')
        rtol_rules.append((pattern, float(val)))
    atol_rules = []
    for r in a.atol:
        pattern, _, val = r.rpartition('=')
        atol_rules.append((pattern, float(val)))
    if a.summary:
        for k, v in matrix_summary(a.ref):
            print('%s\t%s' % (k, v))
        return 0
    if a.new is None:
        ap.error('NEW is required')
    errors, diffs = [], ([] if a.diff else None)
    ignore = tuple(a.ignore_log_key)
    if os.path.isdir(a.ref):
        compare_dirs(a.ref, a.new, errors, diffs, ignore, rtol_rules, atol_rules=atol_rules)
    else:
        compare_files(a.ref, a.new, errors, diffs, ignore=ignore, rtol_rules=rtol_rules,
                      atol_rules=atol_rules)
    if a.diff:
        print('file,column,max_abs_diff,max_rel_diff,n_outside_tolerance')
        for f, c, mabs, mrel, nbad in diffs:
            print('%s,"%s",%.3e,%.3e,%d' % (f, c, mabs, mrel, nbad))
    for e in errors:
        print('FAIL ' + e, file=sys.stderr)
    return 1 if errors else 0


if __name__ == '__main__':
    sys.exit(main())
