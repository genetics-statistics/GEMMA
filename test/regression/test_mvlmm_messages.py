"""mvLMM messages (v11a review of #243 and #288; 1.0.1).

- The null-model warnings run right after the null fit, before the per-SNP tests. In
  1.0.0 they ran after the SNP loop: a run that stopped in the loop never showed them,
  and a long run showed them only at the end.
- One phenotype with almost no residual variance (Ve_tt / (Vg_tt + Ve_tt) < 1e-4, h2 at
  1) is named. #243's reporter data (test/data/issue243): REML Ve[2,2] = 0.0002 against
  Vg[2,2] = 23.8; 1.0.0's correlation-matrix test does not see it, and each SNP's EM runs
  to its iteration cap (0.5 s per SNP).
- A fatal error in the per-SNP tests (a GSL error, or a failed LU decomposition as in
  #288) names that stage and the likely cause, instead of "outside the per-SNP tests" or
  a bare "generic failure". Checked with the GEMMA_TESTING hook GEMMA_TEST_MVLMM_FAIL
  (skipped with a release binary).
"""
import os
import unittest

from regress import ROOT, GemmaTest, bimbam_fixture

D243 = os.path.join(ROOT, 'test', 'data', 'issue243', 'multivariate_2traits')
VE_MSG = 'phenotype 2 of -n has almost no residual variance'
STAGE = 'in the per-SNP tests of the multivariate LMM'


class MvlmmMessages(GemmaTest):
    def setUp(self):
        super().setUp()
        with open(D243 + '.bim') as f:
            self.write('snps2.txt', ''.join(next(f).split()[1] + '\n' for _ in range(2)))
        self.gemma(['-bfile', D243, '-gk', '1'], 'k')

    def run243(self, out, env=None, check=True):
        return self.gemma(['-bfile', D243, '-k', 'output/k.cXX.txt', '-snps', 'snps2.txt',
                           '-lmm', '4', '-n', '1', '2'], out, env=env, check=check)

    def test_near_zero_residual_variance_named(self):
        p = self.run243('ve')
        self.assertIn(VE_MSG, p.stdout)
        self.assertIn('#243', p.stdout)
        self.assertEqual(p.stdout.count(VE_MSG), 2)  # the warning and the end-of-run summary
        self.assertIn('Ve / (Vg + Ve)', self.output('ve', '.log.txt'))

    def test_ordinary_traits_quiet(self):
        geno, pheno, anno, _ = bimbam_fixture(n=80, m=6, seed=51, n_pheno=2)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'kq')
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-k', 'output/kq.cXX.txt',
                        '-lmm', '1', '-n', '1', '2'], 'q')
        self.assertNotIn('almost no residual variance', p.stdout)

    def forced(self, mode):
        p = self.run243('f_' + mode, env={'GEMMA_TEST_MVLMM_FAIL': mode}, check=False)
        if '**** TESTING:' not in p.stdout:
            self.skipTest('needs a GEMMA_TESTING build (make TESTING=1)')
        self.assertEqual(p.returncode, 1, p.stdout[-2000:])
        self.assertIn(STAGE, p.stdout)
        self.assertIn('null model is degenerate', p.stdout)
        # the null-model warning was printed although the run stopped in the SNP loop
        self.assertIn(VE_MSG, p.stdout)
        return p

    def test_gsl_error_in_snp_loop_named(self):
        p = self.forced('gsl')
        self.assertNotIn('outside the per-SNP tests', p.stdout)

    def test_enforce_failure_in_snp_loop_named(self):
        p = self.forced('enforce')
        self.assertIn('ERROR: forced failure', p.stdout)
        self.assertIn('The error occurred ' + STAGE, p.stdout)


if __name__ == '__main__':
    unittest.main()
