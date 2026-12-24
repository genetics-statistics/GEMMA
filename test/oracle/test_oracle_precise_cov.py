"""GEMMA -precise-cov against the stored high-precision reference (v10b B5.2).

Every oracle case is run with -lmm 4 -checks -precise-cov. Required:
  - no value fails (inaccurate and not flagged), as without the flag;
  - pheno_shift and near_collinear_cov, which lose digits in the default run (v09: errors
    of order 1e-2, flagged by the conditioning check), are accurate in every value;
  - no value that is accurate without the flag becomes inaccurate with it.

  GEMMA=bin/gemma python3 -B -m unittest discover -s test/oracle -p 'test_oracle_precise_cov.py'
"""
import os
import shutil
import tempfile
import unittest

import compare
from test_oracle import CASES, HERE, run_case

FIXED_BY_FLAG = ('pheno_shift', 'near_collinear_cov')


def statuses(case, flags):
    out = tempfile.mkdtemp(prefix='gemma-oracle-pc-')
    try:
        p = run_case(case, out, flags)
        if p.returncode:
            raise AssertionError('%s %s: exit %d\n%s' % (case, flags, p.returncode,
                                                         p.stdout[-2000:]))
        rows = compare.compare(case, out, os.path.join(HERE, 'expected', case + '.tsv'))
        return {(r['rs'], r['quantity']): r for r in rows}
    finally:
        shutil.rmtree(out)


class OraclePreciseCov(unittest.TestCase):
    def test_cases(self):
        self.assertTrue(CASES, 'no expected files')
        for case in CASES:
            with self.subTest(case=case):
                new = statuses(case, ['-precise-cov'])
                failed = ['%s %s gemma=%s oracle=%s' % (k[0], k[1], r['gemma'], r['oracle'])
                          for k, r in new.items() if r['status'] == 'failed']
                self.assertEqual(failed, [])
                if case in FIXED_BY_FLAG:
                    bad = ['%s %s %s gemma=%s oracle=%s' % (k[0], k[1], r['status'], r['gemma'],
                                                            r['oracle'])
                           for k, r in new.items() if r['status'] != 'accurate']
                    self.assertEqual(bad, [])
                old = statuses(case, [])
                worse = ['%s %s: %s -> %s' % (k[0], k[1], r['status'], new[k]['status'])
                         for k, r in old.items()
                         if r['status'] == 'accurate' and k in new and
                         new[k]['status'] != 'accurate']
                self.assertEqual(worse, [])


if __name__ == '__main__':
    unittest.main()
