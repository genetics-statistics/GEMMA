"""#308 and #275 failure paths, made deterministic again (v05).

Since #273's Brent fallback, the fixture SNP of test_308_failed_fit (rs1955) gets a REML
fit, so the nan path of #308 and the failed-SNP count of #275 were no longer exercised.
Builds with -DGEMMA_TESTING (make TESTING=1) read GEMMA_TEST_FAIL_SNPS / GEMMA_TEST_FAIL_FITS
and force the named SNPs' REML ('R') or ML ('L') fit to fail. These tests are skipped with
a release binary (the hook prints "**** TESTING:" only when it is compiled in).

Strict expectations for a forced failure:
- REML fit (-lmm 1/4): beta, se, l_remle, p_wald are nan (and logl_H1 with -lmm 1,
  where it is the REML log-likelihood); l_mle, p_lrt, p_score are unaffected; every other row is byte-identical to the run without the hook (nothing
  carried over, #308); BIMBAM and PLINK agree.
- ML fit (-lmm 2): l_mle, p_lrt and logl_H1 are nan, nothing else changes.
- The failed SNPs are counted once each in the run summary and the log (#275).
"""
import math
import unittest

from regress import GemmaTest
from test_308_failed_fit import make_fileset

FAIL = ['rs7', 'rs1201']
REML_COLS = ('beta', 'se', 'l_remle', 'p_wald')
ML_COLS = ('l_mle', 'p_lrt')


def table(text):
    lines = text.splitlines()
    head = lines[0].split('\t')
    return head, {ln.split('\t')[1]: ln for ln in lines[1:]}


class FailurePaths(GemmaTest):
    def setUp(self):
        super().setUp()
        self.geno, self.pheno = make_fileset(self, 'd')
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')

    def run_lmm(self, mode, out, fail=None, fits=None, bimbam=False):
        env = {}
        if fail:
            env['GEMMA_TEST_FAIL_SNPS'] = ','.join(fail)
        if fits:
            env['GEMMA_TEST_FAIL_FITS'] = fits
        if bimbam:
            args = ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt']
        else:
            args = ['-bfile', 'd']
        p = self.gemma(args + ['-k', 'output/k.cXX.txt', '-lmm', mode], out, env=env)
        if fail and '**** TESTING:' not in p.stdout:
            self.skipTest('binary built without -DGEMMA_TESTING (make TESTING=1)')
        return p

    def check(self, base, hooked, nan_cols):
        head, b = table(self.output(base, '.assoc.txt'))
        _, h = table(self.output(hooked, '.assoc.txt'))
        self.assertEqual(sorted(b), sorted(h))
        for rs in b:
            if rs not in FAIL:
                self.assertEqual(b[rs], h[rs], 'row %s changed' % rs)
                continue
            rb, rh = dict(zip(head, b[rs].split('\t'))), dict(zip(head, h[rs].split('\t')))
            for c in head:
                if c in nan_cols:
                    self.assertTrue(math.isnan(float(rh[c])), '%s %s = %s' % (rs, c, rh[c]))
                else:
                    self.assertEqual(rb[c], rh[c], '%s %s changed' % (rs, c))

    def counted(self, out, p, n):
        msg = '%d SNP(s) with a failed numerical fit' % n
        self.assertIn('## WARNING (1 time): ' + msg, self.output(out, '.log.txt'))
        self.assertIn(msg, p.stdout)

    def test_reml_failure_lmm4_plink(self):
        self.run_lmm('4', 'base')
        p = self.run_lmm('4', 'hook', FAIL)
        self.check('base', 'hook', REML_COLS)
        self.counted('hook', p, len(FAIL))

    def test_reml_failure_lmm1_plink(self):
        self.run_lmm('1', 'base')
        p = self.run_lmm('1', 'hook', FAIL)
        self.check('base', 'hook', REML_COLS + ('logl_H1',))
        self.counted('hook', p, len(FAIL))

    def test_ml_failure_lmm2_plink(self):
        self.run_lmm('2', 'base')
        p = self.run_lmm('2', 'hook', FAIL, fits='L')
        self.check('base', 'hook', ML_COLS + ('logl_H1',))
        self.counted('hook', p, len(FAIL))

    def test_reml_failure_bimbam_agrees_with_plink(self):
        geno = ['rs%d, A, G, %s' % (j + 1, ', '.join(str(x) for x in g))
                for j, g in enumerate(self.geno)]
        self.write('g.txt', '\n'.join(geno) + '\n')
        self.write('p.txt', '\n'.join(self.pheno) + '\n')
        self.write('a.txt', '\n'.join('rs%d, %d, 1' % (j + 1, 1000 * (j + 1))
                                      for j in range(len(self.geno))) + '\n')
        self.run_lmm('4', 'gbase', bimbam=True)
        p = self.run_lmm('4', 'ghook', FAIL, bimbam=True)
        self.check('gbase', 'ghook', REML_COLS)
        self.counted('ghook', p, len(FAIL))
        self.run_lmm('4', 'phook', FAIL)
        _, g = table(self.output('ghook', '.assoc.txt'))
        _, q = table(self.output('phook', '.assoc.txt'))
        for rs in FAIL:  # same nan columns in both formats
            self.assertEqual([t == 'nan' for t in g[rs].split('\t')],
                             [t == 'nan' for t in q[rs].split('\t')], rs)


if __name__ == '__main__':
    unittest.main()
