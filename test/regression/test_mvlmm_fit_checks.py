"""mvLMM pre-flight and fit checks (Phase 2; Xiang's decision 2, v04). Warnings only:
every run here succeeds on v0.98.5 and its result files do not change.

1. Degenerate null fit: the old golden case mvlmm1_mouse_3tr (mouse_hs1940, -nind 400,
   -n 1 4 6: 118 individuals, phenotype 4 is a 0/1 split of phenotype 1) has a nearly
   singular ML estimate of Ve (smallest eigenvalue of its correlation matrix -2e-6,
   se(Ve) 1e-13 to 1e-16, "MLE log-likelihood" +1.0e7 on Bouchet, -4.4e7 on Ubuntu).
   GEMMA warns when the smallest eigenvalue of the correlation matrix of the REML or ML
   estimate of Vg or Ve is below 1e-6. The new golden case (HLC traits 4 6 14, smallest
   eigenvalue 0.51) must not warn.
2. Too few individuals: the null model has d(d+1) variance parameters and d*c
   fixed effects (d traits, c covariates); GEMMA warns when the number of analysed
   individuals is not larger than that.
"""
import os
import unittest

from regress import GemmaTest, ROOT, bimbam_fixture

EX = os.path.join(ROOT, 'example')
SINGULAR = 'nearly singular'
FEW = 'too few individuals for'


class DegenerateFit(GemmaTest):
    def snps(self, ids):
        return self.write('snps.txt', '\n'.join(ids) + '\n')

    def test_old_3trait_case_warns(self):
        mouse = ['-g', os.path.join(EX, 'mouse_hs1940.geno.txt.gz'),
                 '-p', os.path.join(EX, 'mouse_hs1940.pheno.txt'),
                 '-a', os.path.join(EX, 'mouse_hs1940.anno.txt'), '-nind', '400']
        self.gemma(mouse + ['-gk', '1'], 'k')
        snps = self.snps(['rs3683945', 'rs3707673', 'rs6269442'])
        p = self.gemma(mouse + ['-snps', snps, '-n', '1', '4', '6',
                                '-k', 'output/k.cXX.txt', '-lmm', '1'], 'mv')
        self.assertIn(SINGULAR, p.stdout)
        self.assertIn('MLE estimate of Ve', p.stdout)
        self.assertNotIn(FEW, p.stdout)
        self.assertTrue(os.path.exists(self.path('output/mv.assoc.txt')))

    def test_new_golden_3trait_case_is_quiet(self):
        hlc = ['-bfile', os.path.join(EX, 'HLC')]
        self.gemma(hlc + ['-gk', '2'], 'k')
        snps = self.snps(['rs10838585', 'rs12023372', 'rs12408533'])
        p = self.gemma(hlc + ['-p', os.path.join(EX, 'HLC.simu.pheno.txt'), '-snps', snps,
                              '-n', '4', '6', '14', '-k', 'output/k.sXX.txt', '-lmm', '1'],
                       'mv')
        self.assertNotIn(SINGULAR, p.stdout)
        self.assertNotIn(FEW, p.stdout)


class TooFewIndividuals(GemmaTest):
    def run_mv(self, n, d):
        geno, pheno, anno, _ = bimbam_fixture(n=n, m=12, seed=5, n_pheno=d)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        return self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt',
                           '-n'] + [str(i + 1) for i in range(d)] +
                          ['-k', 'output/k.cXX.txt', '-lmm', '1'], 'mv', check=False)

    def test_warns_when_parameters_outnumber_individuals(self):
        # d = 3, c = 1: 3*4 + 3 = 15 null-model parameters, 14 individuals
        p = self.run_mv(14, 3)
        self.assertIn(FEW, p.stdout)
        self.assertIn('14 analysed individuals', p.stdout)

    def test_quiet_with_enough_individuals(self):
        p = self.run_mv(40, 2)
        self.assertNotIn(FEW, p.stdout)


if __name__ == '__main__':
    unittest.main()
