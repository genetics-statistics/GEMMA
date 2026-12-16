#!/usr/bin/env python3
"""Run the golden-output command matrix (cases.tsv) and compare against expected/.

  run.py --gemma bin/gemma --out OUTDIR              run and compare with expected/
  run.py --gemma REF_BIN --out OUTDIR --update       (re)generate expected/ from REF_BIN
  run.py ... --threads 4                              OPENBLAS/OMP threads (default 1)
  run.py ... --only lmm1_mouse,kin_mouse_gk1          subset (dependencies are not added)

Each case runs as `gemma <args> -outdir OUTDIR/<id> -o <id>`; its stdout/stderr go to
OUTDIR/_logs/.  Results are written incrementally to OUTDIR/results.csv.
Case status: pass, FAIL (differs from reference), error (non-zero exit),
xfail (expected failure still fails), XPASS (expected failure now succeeds: promote it
to a real golden case), skipped (a case it depends on did not succeed).
Exit status is 0 only if every case is pass, xfail or XPASS (XPASS is fatal with
--strict-xfail; it is not by default because some expected failures depend on the GSL
version, see README).
Kinship and eigenvector matrices are stored in expected/ as summaries (compare.py).
"""
import argparse
import csv
import gzip
import os
import re
import shlex
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
sys.path.insert(0, HERE)
import compare  # noqa: E402

DEP_RE = re.compile(r'\{out\}/([A-Za-z0-9_]+)/')


def load_cases(path):
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    return [r for r in rows if r['id'] and not r['id'].startswith('#')]


def materialise_data(data_dir, out):
    """Copy test/golden/data into OUTDIR/_data, filling in {out} in list files."""
    dst = os.path.join(out, '_data')
    os.makedirs(dst, exist_ok=True)
    for name in os.listdir(data_dir):
        with open(os.path.join(data_dir, name)) as f:
            text = f.read()
        with open(os.path.join(dst, name), 'w') as f:
            f.write(text.replace('{out}', out))
    return dst


def run_case(gemma, args, case_out, log_prefix, env):
    os.makedirs(case_out, exist_ok=True)
    cmd = [gemma] + args
    t0 = time.time()
    with open(log_prefix + '.out', 'w') as fo, open(log_prefix + '.err', 'w') as fe:
        p = subprocess.Popen(cmd, stdout=fo, stderr=fe, env=env)
        _, status, ru = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
    return p.returncode, time.time() - t0, ru.ru_maxrss


def write_gz(path, data):
    """Deterministic gzip (no file name, mtime 0): regenerated references are byte-stable."""
    with open(path, 'wb') as raw, \
            gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as gz:
        gz.write(data)


def save_expected(case_out, exp_dir):
    if os.path.isdir(exp_dir):
        shutil.rmtree(exp_dir)
    os.makedirs(exp_dir)
    for name in sorted(os.listdir(case_out)):
        src = os.path.join(case_out, name)
        if compare.summarised(name):
            write_gz(os.path.join(exp_dir, name + compare.SUMMARY_SUFFIX + '.gz'),
                     compare.summary_text(src).encode())
        else:
            with open(src, 'rb') as f:
                write_gz(os.path.join(exp_dir, name + '.gz'), f.read())


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--gemma', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--cases', default=os.path.join(HERE, 'cases.tsv'))
    ap.add_argument('--expected', default=os.path.join(HERE, 'expected'))
    ap.add_argument('--example', default=os.path.join(HERE, '..', '..', 'example'))
    ap.add_argument('--threads', type=int, default=1)
    ap.add_argument('--only', default='')
    ap.add_argument('--strict-xfail', action='store_true',
                    help='treat XPASS as a failure')
    ap.add_argument('--update', action='store_true',
                    help='write outputs of passing cases to --expected instead of comparing')
    a = ap.parse_args()

    gemma = os.path.abspath(a.gemma)
    out = os.path.abspath(a.out)
    example = os.path.abspath(a.example)
    os.makedirs(os.path.join(out, '_logs'), exist_ok=True)
    data = materialise_data(os.path.join(HERE, 'data'), out)
    env = dict(os.environ, OPENBLAS_NUM_THREADS=str(a.threads),
               OMP_NUM_THREADS=str(a.threads))

    cases = load_cases(a.cases)
    if a.only:
        keep = set(a.only.split(','))
        cases = [c for c in cases if c['id'] in keep]

    ok_ids = set()
    counts = {}
    res_path = os.path.join(out, 'results.csv')
    with open(res_path, 'w', newline='') as rf:
        w = csv.writer(rf)
        w.writerow(['case_id', 'command', 'mode', 'input_format', 'runtime_s',
                    'peak_rss_kb', 'status', 'note'])
        for c in cases:
            cid = c['id']
            ignore = tuple(k.strip() for k in (c.get('ignore') or '').split(';') if k.strip())
            argstr = c['args'].replace('{ex}', example).replace('{data}', data) \
                              .replace('{out}', out)
            case_out = os.path.join(out, cid)
            args = shlex.split(argstr) + ['-outdir', case_out, '-o', cid]
            deps = [d for d in DEP_RE.findall(c['args']) if d != cid]
            missing = [d for d in deps if d not in ok_ids]
            cmdline = 'gemma ' + c['args']
            runtime = rss = ''
            note = ''
            if missing:
                status, note = 'skipped', 'needs ' + ','.join(missing)
            else:
                rc, runtime, rss = run_case(gemma, args, case_out,
                                            os.path.join(out, '_logs', cid), env)
                runtime = '%.2f' % runtime
                if c['expect'] == 'xfail':
                    status = 'XPASS' if rc == 0 else 'xfail'
                    note = 'exit %d' % rc
                elif rc != 0:
                    status, note = 'error', 'exit %d; see _logs/%s.err' % (rc, cid)
                else:
                    ok_ids.add(cid)
                    exp_dir = os.path.join(a.expected, cid)
                    if a.update:
                        save_expected(case_out, exp_dir)
                        status = 'pass'
                    elif not os.path.isdir(exp_dir):
                        status, note = 'FAIL', 'no reference in expected/'
                    else:
                        errors = []
                        compare.compare_dirs(exp_dir, case_out, errors, ignore=ignore)
                        status = 'FAIL' if errors else 'pass'
                        note = '; '.join(errors[:3])
                        if errors:
                            with open(os.path.join(out, '_logs', cid + '.compare'), 'w') as f:
                                f.write('\n'.join(errors) + '\n')
            counts[status] = counts.get(status, 0) + 1
            w.writerow([cid, cmdline, c['mode'], c['format'], runtime, rss, status, note])
            rf.flush()
            print('%-28s %-7s %6ss %s' % (cid, status, runtime, note), flush=True)

    print('summary: ' + ' '.join('%s=%d' % kv for kv in sorted(counts.items())))
    print('results: ' + res_path)
    ok = ('pass', 'xfail') if a.strict_xfail else ('pass', 'xfail', 'XPASS')
    if counts.get('XPASS'):
        print('note: XPASS cases succeed although they fail on v0.98.5 with the reference '
              'toolchain; see README')
    bad = sum(v for k, v in counts.items() if k not in ok)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
