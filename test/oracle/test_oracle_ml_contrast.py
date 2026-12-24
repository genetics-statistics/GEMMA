"""GEMMA -ml-contrast against the stored high-precision reference (v10b B5.1).

The reference values of ML on contrasts are expected_ml_contrast/CASE.tsv (oracle.py
--ml-contrast). Every case is run with -lmm 4 -checks -ml-contrast. Required:
  - no value fails (inaccurate and not flagged by the output checks);
  - baseline: every value accurate (its default null ML fit is at l_max, unbounded);
  - pheno_shift and near_collinear_cov (which lose digits without -precise-cov and are
    flagged then): every value accurate with -ml-contrast -precise-cov.

  GEMMA=bin/gemma python3 -B -m unittest discover -s test/oracle -p 'test_oracle_ml_contrast.py'
"""
import os
import shutil
import tempfile
import unittest

import compare
from test_oracle import HERE, run_case

EXPECTED = os.path.join(HERE, 'expected_ml_contrast')
CASES = sorted(c for c in os.listdir(os.path.join(HERE, 'cases'))
               if os.path.exists(os.path.join(HERE, 'expected', c + '.tsv')))
ALL_ACCURATE = {'baseline': [], 'pheno_shift': ['-precise-cov'],
                'near_collinear_cov': ['-precise-cov']}


def rows(case, flags):
    out = tempfile.mkdtemp(prefix='gemma-oracle-mc-')
    try:
        p = run_case(case, out, flags)
        if p.returncode:
            raise AssertionError('%s %s: exit %d\n%s' % (case, flags, p.returncode,
                                                         p.stdout[-2000:]))
        return compare.compare(case, out, os.path.join(EXPECTED, case + '.tsv'))
    finally:
        shutil.rmtree(out)


class OracleMlContrast(unittest.TestCase):
    def test_cases(self):
        self.assertTrue(CASES, 'no expected files')
        for case in CASES:
            with self.subTest(case=case):
                self.assertTrue(os.path.exists(os.path.join(EXPECTED, case + '.tsv')),
                                'no ML-on-contrasts reference for ' + case)
                rr = rows(case, ['-ml-contrast'])
                failed = ['%s %s gemma=%s oracle=%s' % (r['rs'], r['quantity'], r['gemma'],
                                                        r['oracle'])
                          for r in rr if r['status'] == 'failed']
                self.assertEqual(failed, [])
                if case in ALL_ACCURATE:
                    rr = rows(case, ['-ml-contrast'] + ALL_ACCURATE[case])
                    bad = ['%s %s %s gemma=%s oracle=%s' % (r['rs'], r['quantity'],
                                                            r['status'], r['gemma'], r['oracle'])
                           for r in rr if r['status'] != 'accurate']
                    self.assertEqual(bad, [])


if __name__ == '__main__':
    unittest.main()
