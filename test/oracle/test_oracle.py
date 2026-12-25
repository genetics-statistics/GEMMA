"""GEMMA against the stored high-precision reference (v09 task 3; no mpmath needed).

For every case in test/oracle/cases with an expected file test/oracle/expected/CASE.tsv
(oracle.py's output, 25 digits), runs gemma -gk 1 (or uses the case's k.txt) and
-lmm 4 -checks, and classifies every value with compare.py: each must be accurate or
flagged by the output checks; a value that is inaccurate and not flagged fails the test.

  GEMMA=bin/gemma python3 -B -m unittest discover -s test/oracle -p 'test_oracle.py'
"""
import os
import shutil
import subprocess
import tempfile
import unittest

import compare

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
GEMMA = os.path.abspath(os.environ.get('GEMMA', os.path.join(ROOT, 'bin', 'gemma')))
CASES = sorted(c for c in os.listdir(os.path.join(HERE, 'cases'))
               if os.path.exists(os.path.join(HERE, 'expected', c + '.tsv')))


def run_case(case, out, flags=()):
    d = os.path.join(HERE, 'cases', case)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')

    def gemma(args, o):
        return subprocess.run([GEMMA] + args + ['-outdir', out, '-o', o], env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              universal_newlines=True)
    if os.path.exists(d + '/k.txt'):
        k = d + '/k.txt'
    else:
        p = gemma(['-g', d + '/kgeno.txt', '-p', d + '/pheno.txt', '-gk', '1'], 'k')
        if p.returncode:
            return p
        k = out + '/k.cXX.txt'
    extra = open(d + '/args.txt').read().split()
    if os.path.exists(d + '/widv.txt'):  # residual weights (v10a A5)
        extra += ['-widv', d + '/widv.txt']
    return gemma(['-g', d + '/geno.txt', '-p', d + '/pheno.txt', '-c', d + '/cov.txt',
                  '-a', d + '/anno.txt', '-k', k, '-lmm', '4', '-checks'] + extra +
                 list(flags), 'lmm')


class Oracle(unittest.TestCase):
    def test_cases(self):
        self.assertTrue(CASES, 'no expected files')
        for case in CASES:
            with self.subTest(case=case):
                out = tempfile.mkdtemp(prefix='gemma-oracle-')
                try:
                    p = run_case(case, out)
                    self.assertEqual(p.returncode, 0, p.stdout[-2000:])
                    rows = compare.compare(case, out, os.path.join(HERE, 'expected',
                                                                   case + '.tsv'))
                    bad = ['%s %s gemma=%s oracle=%s' % (r['rs'], r['quantity'], r['gemma'],
                                                         r['oracle'])
                           for r in rows if r['status'] == 'failed']
                    self.assertEqual(bad, [])
                finally:
                    shutil.rmtree(out)


if __name__ == '__main__':
    unittest.main()
