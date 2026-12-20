#!/usr/bin/env python3
"""Run GEMMA benchmark cases on simulated data and record wall time and peak memory.

For each data size (n, p) and each mode, runs `--gemma` with `--threads` BLAS threads
(OPENBLAS_NUM_THREADS and OMP_NUM_THREADS, so GEMMA >= 1.0 also uses them for -threads)
and appends one row per run to <out>/bench.csv:

    mode,n,p,traits,binary,threads,wall_s,maxrss_mb,exit

Peak memory is the child's ru_maxrss from wait4(). Data are simulated with
simulate.py on first use (fixed seed) under --data. A failed run is recorded with its
exit code and its stderr kept; the remaining cases still run.

Modes (BIMBAM input):
  gk     -gk 1                       relatedness matrix
  lmm    -lmm 4 -n 1                 univariate LMM, all tests
  mvlmm  -lmm 1 -n 1 2               multivariate LMM, 2 traits
  bslmm  -bslmm 1 -w 500 -s 1000     BSLMM, short chain, fixed seed
  vc     -vc 1 -n 1                  variance components (HE regression) from the kinship

--compare REF_OUT: instead of running, compare one output file per mode of --out with
the same file under REF_OUT (golden tolerance, test/golden/compare.py), and print
`mode,n,p,threads,identical,detail` rows.

Usage:
  run_bench.py --gemma bin/gemma --data ../data/bench --out bench_out --threads 1 \
      --sizes 1000x10000,1000x100000
"""

import argparse
import csv
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'golden'))

MODES = ['gk', 'lmm', 'mvlmm', 'bslmm', 'vc']
TRAITS = {'gk': 1, 'lmm': 1, 'mvlmm': 2, 'bslmm': 1, 'vc': 1}
DEV_SIZES = '1000x10000,1000x100000'
FIELDS = ['mode', 'n', 'p', 'traits', 'binary', 'threads', 'wall_s', 'maxrss_mb', 'exit']


def prefix_for(data, n, p):
    return os.path.join(data, 'sim_n%d_p%d' % (n, p))


def ensure_data(data, n, p):
    pre = prefix_for(data, n, p)
    if not os.path.exists(pre + '.geno.txt.gz'):
        subprocess.check_call([sys.executable, '-B', os.path.join(HERE, 'simulate.py'),
                               '--n', str(n), '--p', str(p), '--traits', '2',
                               '--out', pre])
    return pre


def args_for(mode, pre, outdir, tag):
    g = ['-g', pre + '.geno.txt.gz', '-p', pre + '.pheno.txt', '-a', pre + '.anno.txt']
    kin = os.path.join(outdir, 'output', 'gk_%s.cXX.txt' % tag)
    o = ['-outdir', os.path.join(outdir, 'output'), '-o', '%s_%s' % (mode, tag)]
    if mode == 'gk':
        return g + ['-gk', '1'] + o
    if mode == 'lmm':
        return g + ['-n', '1', '-k', kin, '-lmm', '4'] + o
    if mode == 'mvlmm':
        return g + ['-n', '1', '2', '-k', kin, '-lmm', '1'] + o
    if mode == 'bslmm':
        return g + ['-n', '1', '-bslmm', '1', '-w', '500', '-s', '1000', '-seed', '1'] + o
    if mode == 'vc':
        return ['-p', pre + '.pheno.txt', '-n', '1', '-k', kin, '-vc', '1'] + o
    raise ValueError(mode)


def run(cmd, env, err_path):
    with open(err_path, 'w') as err, open(os.devnull, 'w') as out:
        t0 = time.time()
        proc = subprocess.Popen(cmd, stdout=out, stderr=err, env=env)
        _, status, ru = os.wait4(proc.pid, 0)
        wall = time.time() - t0
    code = os.waitstatus_to_exitcode(status)
    return wall, ru.ru_maxrss / 1024.0, code


def bench(a):
    env = dict(os.environ, OPENBLAS_NUM_THREADS=str(a.threads), OMP_NUM_THREADS=str(a.threads))
    os.makedirs(a.out, exist_ok=True)
    csv_path = os.path.join(a.out, 'bench.csv')
    new = not os.path.exists(csv_path)
    binary = a.label or os.path.basename(a.gemma)
    with open(csv_path, 'a', newline='') as f:
        w = csv.writer(f)
        if new:
            w.writerow(FIELDS)
        for size in a.sizes.split(','):
            n, p = (int(x) for x in size.split('x'))
            pre = ensure_data(a.data, n, p)
            tag = 'n%d_p%d_t%d' % (n, p, a.threads)
            for mode in a.modes.split(','):
                cmd = [a.gemma] + args_for(mode, pre, a.out, tag)
                err = os.path.join(a.out, '%s_%s.err' % (mode, tag))
                wall, rss, code = run(cmd, env, err)
                w.writerow([mode, n, p, TRAITS[mode], binary, a.threads,
                            '%.2f' % wall, '%.1f' % rss, code])
                f.flush()
                print('%s %s: %.1f s, %.0f MB, exit %d' % (mode, tag, wall, rss, code),
                      flush=True)
                if code == 0:
                    os.remove(err)


# one output file per mode for the spot check
SPOT = {'gk': '.cXX.txt', 'lmm': '.assoc.txt', 'mvlmm': '.assoc.txt',
        'bslmm': '.param.txt', 'vc': '.log.txt'}


def compare(a):
    import compare as gc
    w = csv.writer(sys.stdout)
    w.writerow(['mode', 'n', 'p', 'threads', 'identical', 'detail'])
    for size in a.sizes.split(','):
        n, p = (int(x) for x in size.split('x'))
        tag = 'n%d_p%d_t%d' % (n, p, a.threads)
        for mode in a.modes.split(','):
            name = '%s_%s%s' % (mode, tag, SPOT[mode])
            ref = os.path.join(a.compare, 'output', name)
            new = os.path.join(a.out, 'output', name)
            if not (os.path.exists(ref) and os.path.exists(new)):
                w.writerow([mode, n, p, a.threads, 'n', 'missing output'])
                continue
            if mode == 'bslmm' and a.threads > 1:
                # decision 9: BSLMM is compared at 1 BLAS thread only
                w.writerow([mode, n, p, a.threads, 'n/a', 'BSLMM compared at 1 thread only'])
                continue
            # thread rules of test/golden/thread_rules.tsv (decisions 10 and 13)
            rules = []
            if a.threads > 1 and mode == 'mvlmm':
                rules = [('*.assoc.txt', 1e-5)]
            elif a.threads > 1 and mode == 'lmm':
                rules = [('*.assoc.txt:l_mle,l_remle', 1e-3)]
            errors = []
            if mode == 'gk':
                with tempfile.NamedTemporaryFile('w', suffix='.cXX.txt.summary.tsv',
                                                 delete=False) as t:
                    t.write(gc.summary_text(ref))
                gc.compare_files(t.name, new, errors, label=name)
                os.remove(t.name)
            else:
                # v0.98.5 prints uninitialised SNP counts in -vc runs without genotypes
                ignore = (['number of analyzed SNPs/var', 'number of total SNPs/var']
                          if mode == 'vc' else ())
                gc.compare_files(ref, new, errors, label=name, rtol_rules=rules,
                                 ignore=ignore)
            w.writerow([mode, n, p, a.threads, 'n' if errors else 'y',
                        '; '.join(errors)[:300] or name])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--gemma')
    ap.add_argument('--label', help='binary name for bench.csv (default: file name)')
    ap.add_argument('--data', default=os.path.join(HERE, '..', '..', '..', 'data', 'bench'))
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=1)
    ap.add_argument('--sizes', default=DEV_SIZES, help='comma-separated NxP')
    ap.add_argument('--modes', default=','.join(MODES))
    ap.add_argument('--compare', metavar='REF_OUT')
    a = ap.parse_args(argv)
    if a.compare:
        compare(a)
    else:
        if not a.gemma:
            ap.error('--gemma is required')
        bench(a)


if __name__ == '__main__':
    main()
