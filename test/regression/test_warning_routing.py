"""Phase 2 (v04): every warning goes through the end-of-run summary (PR feat/run-summary).

The warnings added by #275 (failed null fit not used by the test; SNPs with a failed
fit), #309 (square root of a negative value), the pre-flight checks and the mvLMM fit
checks are printed when they occur, repeated in the summary at the end of the run, and
written to the log once as "## WARNING (N time(s)): ...". The allele1 > 0.5 line is a
NOTE (its count is a log key) and is not a warning.
"""
import math
import os
import re
import unittest

from regress import GemmaTest, ROOT, bimbam_fixture
import test_309_safe_sqrt
import test_mvlmm_fit_checks
from test_effect_allele import make_fileset as allele_fileset

LOG_LINE = r'^## WARNING \(\d+ times?\): '


class Routing(GemmaTest):
    def summary(self, p):
        """The end-of-run summary printed after the run (stdout and stderr merged)."""
        i = p.stdout.find('warning(s) during this run')
        self.assertGreaterEqual(i, 0, p.stdout[-2000:])
        return p.stdout[i:]

    def log_warnings(self, out):
        return [ln for ln in self.output(out, '.log.txt').splitlines()
                if re.match(LOG_LINE, ln)]

    def test_309_negative_sqrt(self):
        test_309_safe_sqrt.make_fileset(self, 'd', 50, 400, 2)
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        p = self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '1'], 'a')
        self.assertIn('square root of a negative', self.summary(p))
        w = [ln for ln in self.log_warnings('a') if 'square root of a negative' in ln]
        self.assertEqual(len(w), 1, self.output('a', '.log.txt'))
        # the old separate log line is gone
        self.assertNotIn('## WARNING: square root', self.output('a', '.log.txt'))

    def test_mvlmm_degenerate_fit(self):
        t = test_mvlmm_fit_checks
        mouse = ['-g', os.path.join(t.EX, 'mouse_hs1940.geno.txt.gz'),
                 '-p', os.path.join(t.EX, 'mouse_hs1940.pheno.txt'),
                 '-a', os.path.join(t.EX, 'mouse_hs1940.anno.txt'), '-nind', '400']
        self.gemma(mouse + ['-gk', '1'], 'k')
        self.write('snps.txt', 'rs3683945\nrs3707673\nrs6269442\n')
        p = self.gemma(mouse + ['-snps', 'snps.txt', '-n', '1', '4', '6',
                                '-k', 'output/k.cXX.txt', '-lmm', '1'], 'mv')
        self.assertIn('MLE estimate of Ve in the mvLMM null model is nearly singular',
                      self.summary(p))
        self.assertTrue(any('nearly singular' in ln for ln in self.log_warnings('mv')))

    def test_mvlmm_too_few_individuals(self):
        geno, pheno, anno, _ = bimbam_fixture(n=14, m=12, seed=5, n_pheno=3)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-n', '1', '2', '3',
                        '-k', 'output/k.cXX.txt', '-lmm', '1'], 'mv', check=False)
        self.assertIn('too few individuals', self.summary(p))

    def test_preflight_rare_snps(self):
        geno, pheno, anno, _ = bimbam_fixture(n=200, m=30)
        lines = geno.splitlines()
        f = lines[5].split(', ')
        f[3:] = ['1'] + ['0'] * (len(f) - 4)
        lines[5] = ', '.join(f)
        self.write('g.txt', '\n'.join(lines) + '\n')
        self.write('p.txt', pheno)
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '2', '-maf', '0'], 'k2')
        self.assertIn('are included in the standardized relatedness matrix', self.summary(p))
        self.assertTrue(any('standardized relatedness matrix' in ln
                            for ln in self.log_warnings('k2')))

    def test_275_null_model_warning(self):
        # failed REML null fit with -lmm 2 (decision 3, v03); if the REML fit succeeds
        # (#273 fallback), there is nothing to report
        from test_275_gsl_errors import GslErrors
        from test_308_failed_fit import make_fileset
        make_fileset(self, 'd')
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        GslErrors.near_collinear_covariates(self)
        p = self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-c', 'c.txt', '-lmm', '2'],
                       'lrt', check=False)
        self.assertEqual(p.returncode, 0, p.stdout[-2000:])
        log = self.output('lrt', '.log.txt')
        if math.isnan(float(self.log_value('lrt', 'REMLE log-likelihood in the null model'))):
            self.assertIn('REML null model', self.summary(p))
            self.assertTrue(any('REML null model' in ln for ln in self.log_warnings('lrt')))
            self.assertNotIn('## WARNING: the REML', log)

    def test_allele1_note_is_not_a_warning(self):
        allele_fileset(self, 'd', [0.2] * 6 + [0.85] * 3)
        p = self.gemma(['-bfile', 'd', '-lm', '1'], 'a')
        self.assertIn('**** NOTE: 3 analyzed SNP(s)', p.stdout)
        self.assertNotIn('during this run', p.stdout)
        self.assertEqual(self.log_warnings('a'), [])


if __name__ == '__main__':
    unittest.main()
