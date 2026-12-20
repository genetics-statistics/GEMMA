"""#255: -lmm 9 has no multivariate (mvLMM) version; with several phenotypes (-n 1 2)
v0.98.5 wrote an output file with only a header-like line and no tests.  Expected:
a clear error before any analysis, exit status 1; one phenotype still works.
"""
import os
import unittest

from regress import GemmaTest, bimbam_fixture


class Lmm9Mvlmm(GemmaTest):
    def setUp(self):
        super().setUp()
        geno, pheno, anno, _ = bimbam_fixture(n=30, m=12, seed=7, n_pheno=2)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')

    def test_rejected_with_two_phenotypes(self):
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-n', '1', '2', '-k', 'output/k.cXX.txt',
                        '-lmm', '9'], 'mv', check=False)
        self.assertEqual(p.returncode, 1, p.stdout[-1500:])
        self.assertIn('-lmm 9', p.stdout)
        self.assertFalse(os.path.exists(self.path('output/mv.assoc.txt')))

    def test_one_phenotype_still_works(self):
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-n', '1', '-k', 'output/k.cXX.txt',
                    '-lmm', '9'], 'uni')
        self.assertEqual(len(self.output('uni', '.assoc.txt').splitlines()), 13)


if __name__ == '__main__':
    unittest.main()
