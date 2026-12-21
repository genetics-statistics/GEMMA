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

Thread rules (thread_rules.tsv, by mode) apply when --threads >= min_threads:
  run-only     the case runs (crash check) but its outputs are not compared; a case that
               reads the outputs of a run-only case is run-only as well;
  rtol=X       files matching the glob use relative tolerance X instead of 1e-6;
               a glob written as "*.assoc.txt:l_mle,l_remle" limits the rule to those
               columns;
  atol=X       values in the matching files/columns also pass when |new - ref| <= X
               (in addition to every other rule; min_threads 1 = every thread count).
The rule applied to each case is written to results.csv (column `rule`), and the log keys
ignored for each case are printed and written to results.csv (column `ignored_log_keys`).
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


def load_thread_rules(path):
    """[{mode, min_threads, files, rule, reason}] from thread_rules.tsv."""
    with open(path) as f:
        rows = [r for r in csv.DictReader(f, delimiter='\t') if r['mode']]
    for r in rows:
        r['min_threads'] = int(r['min_threads'])
        if r['rule'] != 'run-only' and not r['rule'].startswith(('rtol=', 'atol=')):
            raise ValueError('%s: unknown rule %r' % (path, r['rule']))
    return rows


def is_reference_toolchain(env=None):
    """GEMMA_GOLDEN_REFERENCE=1: the reference toolchain (Bouchet envs/gemma-dev, decision
    16), where the MCMC cases are compared exactly."""
    env = os.environ if env is None else env
    return env.get('GEMMA_GOLDEN_REFERENCE') == '1'


def load_mcmc_rules(path):
    """{case id: check kind} from mcmc_rules.tsv (decision 16)."""
    if not os.path.exists(path):
        return {}
    with open(path) as f:
        rows = [r for r in csv.DictReader(f, delimiter='\t') if r['case']]
    for r in rows:
        if r['kind'] not in compare.MCMC_KINDS:
            raise ValueError('%s: unknown kind %r' % (path, r['kind']))
    return {r['case']: r['kind'] for r in rows}


def mcmc_kind(case_id, mcmc_rules, reference):
    """Summary-check kind for this case, or None (exact comparison)."""
    return None if reference else mcmc_rules.get(case_id)


def case_rules(case, threads, rules, run_only_ids):
    """Rules for one case at `threads` BLAS threads.

    Returns (label, run_only, rtol_rules, atol_rules); run_only_ids holds the cases already found to
    be run-only (their outputs are not checked, so neither are outputs derived from them).
    """
    labels, run_only, rtol_rules, atol_rules = [], False, [], []
    for r in rules:
        if r['mode'] != case['mode'] or threads < r['min_threads']:
            continue
        if r['rule'] == 'run-only':
            run_only = True
            labels.append('run-only')
        else:
            kind, val = r['rule'].split('=', 1)
            (rtol_rules if kind == 'rtol' else atol_rules).append((r['files'], float(val)))
            labels.append('%s %s' % (r['files'], r['rule']))
    deps = [d for d in DEP_RE.findall(case['args']) if d in run_only_ids]
    if deps and not run_only:
        run_only = True
        labels.append('run-only (reads %s)' % ','.join(sorted(set(deps))))
    return '; '.join(labels), run_only, rtol_rules, atol_rules


def materialise_data(data_dir, out):
    """Copy test/golden/data into OUTDIR/_data, filling in {out} in list files."""
    dst = os.path.join(out, '_data')
    os.makedirs(dst, exist_ok=True)
    for name in os.listdir(data_dir):
        if name.endswith('.bed'):  # binary PLINK genotypes (v07): copied unchanged
            shutil.copyfile(os.path.join(data_dir, name), os.path.join(dst, name))
            continue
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
    ap.add_argument('--thread-rules', default=os.path.join(HERE, 'thread_rules.tsv'))
    ap.add_argument('--mcmc-rules', default=os.path.join(HERE, 'mcmc_rules.tsv'))
    ap.add_argument('--only', default='')
    ap.add_argument('--strict-xfail', action='store_true',
                    help='treat XPASS as a failure')
    ap.add_argument('--update', action='store_true',
                    help='write outputs of passing cases to --expected instead of comparing')
    a = ap.parse_args()
    if a.update and a.threads != 1:
        ap.error('--update writes references, which come from 1-thread runs only')

    gemma = os.path.abspath(a.gemma)
    out = os.path.abspath(a.out)
    example = os.path.abspath(a.example)
    os.makedirs(os.path.join(out, '_logs'), exist_ok=True)
    data = materialise_data(os.path.join(HERE, 'data'), out)
    env = dict(os.environ, OPENBLAS_NUM_THREADS=str(a.threads),
               OMP_NUM_THREADS=str(a.threads))

    cases = load_cases(a.cases)
    rules = load_thread_rules(a.thread_rules)
    mcmc_rules = load_mcmc_rules(a.mcmc_rules)
    reference = is_reference_toolchain()
    print('MCMC cases (%s): %s' % (', '.join(sorted(mcmc_rules)) or 'none',
                                   'exact (GEMMA_GOLDEN_REFERENCE=1)' if reference else
                                   'summary checks (mcmc_rules.tsv; exact only with '
                                   'GEMMA_GOLDEN_REFERENCE=1)'), flush=True)
    run_only_ids = set()
    if a.only:
        keep = set(a.only.split(','))
        cases = [c for c in cases if c['id'] in keep]

    ok_ids = set()
    counts = {}
    res_path = os.path.join(out, 'results.csv')
    with open(res_path, 'w', newline='') as rf:
        w = csv.writer(rf)
        w.writerow(['case_id', 'command', 'mode', 'input_format', 'runtime_s',
                    'peak_rss_kb', 'status', 'rule', 'note', 'ignored_log_keys'])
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
            rule, run_only, rtol_rules, atol_rules = case_rules(c, a.threads, rules,
                                                                run_only_ids)
            if run_only:
                run_only_ids.add(cid)
            dropped = set()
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
                    elif run_only:
                        status, note = 'pass', 'ran; outputs not compared (%s)' % rule
                    elif not os.path.isdir(exp_dir):
                        status, note = 'FAIL', 'no reference in expected/'
                    else:
                        errors = []
                        kind = mcmc_kind(cid, mcmc_rules, reference)
                        if kind:
                            rule = '; '.join(x for x in (rule, 'mcmc summary: ' + kind) if x)
                            compare.compare_mcmc(kind, exp_dir, case_out, errors,
                                                 ignore=ignore, dropped=dropped)
                        else:
                            compare.compare_dirs(exp_dir, case_out, errors, ignore=ignore,
                                                 rtol_rules=rtol_rules, dropped=dropped,
                                                 atol_rules=atol_rules)
                        status = 'FAIL' if errors else 'pass'
                        note = '; '.join(errors[:3])
                        if errors:
                            with open(os.path.join(out, '_logs', cid + '.compare'), 'w') as f:
                                f.write('\n'.join(errors) + '\n')
            counts[status] = counts.get(status, 0) + 1
            build_keys = sorted(dropped & compare.LOG_IGNORE_KEYS)
            case_keys = sorted(dropped - compare.LOG_IGNORE_KEYS)
            keys = '; '.join(build_keys + case_keys)
            w.writerow([cid, cmdline, c['mode'], c['format'], runtime, rss, status, rule,
                        note, keys])
            rf.flush()
            print('%-28s %-7s %6ss %s%s' % (cid, status, runtime,
                                            '[%s] ' % rule if rule else '', note), flush=True)
            if dropped:
                print('    ignored log keys: build/timing: %s%s'
                      % (', '.join(build_keys) or '-',
                         '; case (cases.tsv): ' + ', '.join(case_keys) if case_keys else ''),
                      flush=True)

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
