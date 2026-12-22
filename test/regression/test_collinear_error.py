"""Collinear covariates stop GEMMA with a clear ERROR (v08 decision 6, v09 task 1).

With exactly collinear covariates W'W is singular. GEMMA stopped with GSL's
"ERROR: invalid pointer" (src/lapack.cpp, LUDecomp) or "matrix is singular". It now stops
with an ERROR that says the covariates are collinear and names the redundant column(s)
found by the pre-flight check (test_preflight.py), exit status 1. Error path only: the
pre-flight warning and runs with full-rank covariates are unchanged.
"""
import random
import unittest

from regress import GemmaTest, bimbam_fixture
from test_preflight import make_fileset


class CollinearError(GemmaTest):
    def bimbam(self):
        geno, pheno, anno, _ = bimbam_fixture(n=30, m=24)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        r = random.Random(5)
        v = [round(r.gauss(0, 1), 4) for _ in range(30)]  # 2 * v is exact in %.4f
        self.write('c.txt', ''.join('1\t%.4f\t%.4f\t%.4f\n' % (x, r.gauss(0, 1), 2 * x)
                                    for x in v))
        return ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', 'c.txt']

    def assert_clear_error(self, p):
        self.assertEqual(p.returncode, 1, p.stdout[-3000:])
        self.assertNotIn('invalid pointer', p.stdout)
        self.assertNotIn('GSL ERROR', p.stdout)
        err = [ln for ln in p.stdout.splitlines() if ln.startswith('ERROR:')]
        self.assertTrue(err, p.stdout[-3000:])
        self.assertIn('collinear', err[0])
        # column 4 = 2 x column 2; pivoting decides which of the two is named first
        self.assertTrue('column 2 is a linear combination of column(s) 4' in err[0] or
                        'column 4 is a linear combination of column(s) 2' in err[0], err[0])

    def test_lm_bimbam(self):
        self.assert_clear_error(self.gemma(self.bimbam() + ['-lm', '1'], 'lm', check=False))

    def test_lmm_bimbam(self):
        a = self.bimbam()
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        p = self.gemma(a + ['-k', 'output/k.cXX.txt', '-lmm', '4'], 'lmm', check=False)
        self.assert_clear_error(p)

    def test_lmm_plink(self):
        make_fileset(self, 'd', n=30)
        r = random.Random(7)
        v = [round(r.gauss(0, 1), 4) for _ in range(30)]
        self.write('c.txt', ''.join('1\t%.4f\t%.4f\t%.4f\n' % (x, r.gauss(0, 1), 2 * x)
                                    for x in v))
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        p = self.gemma(['-bfile', 'd', '-c', 'c.txt', '-k', 'output/k.cXX.txt', '-lmm', '1'],
                       'lmm', check=False)
        self.assert_clear_error(p)

    def test_full_rank_unchanged(self):
        geno, pheno, anno, cvt = bimbam_fixture(n=30, m=24)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.write('c.txt', cvt)
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', 'c.txt', '-lm', '1'],
                       'ok')
        self.assertNotIn('collinear', p.stdout)


if __name__ == '__main__':
    unittest.main()
