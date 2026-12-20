"""#254: -predict predicts the individuals whose phenotype is NA in -p.  When every
individual has a phenotype there is nobody to predict; v0.98.5 then printed "snp ...
has missing genotype for all individuals and will be ignored" for every SNP, wrote NA
for everyone and exited 0.  Expected: a clear error; with NA phenotypes it still works.
"""
import unittest

from regress import GemmaTest, bimbam_fixture


class PredictNone(GemmaTest):
    def setUp(self):
        super().setUp()
        geno, pheno, anno, _ = bimbam_fixture(n=60, m=40, seed=9)
        self.write('g.txt', geno)
        self.write('a.txt', anno)
        self.write('p_full.txt', pheno)
        lines = pheno.splitlines()
        self.write('p_na.txt', '\n'.join(lines[:50] + ['NA'] * 10) + '\n')
        self.gemma(['-g', 'g.txt', '-p', 'p_na.txt', '-a', 'a.txt', '-bslmm', '1', '-w', '50',
                    '-s', '100', '-seed', '1'], 'tr')
        self.pred = ['-g', 'g.txt', '-a', 'a.txt', '-epm', 'output/tr.param.txt',
                     '-emu', 'output/tr.log.txt', '-predict', '1']

    def test_no_individual_to_predict(self):
        p = self.gemma(['-p', 'p_full.txt'] + self.pred, 'full', check=False)
        self.assertEqual(p.returncode, 1, p.stdout[-1500:])
        self.assertIn('no individuals to predict', p.stdout)
        self.assertNotIn('will be ignored', p.stdout)

    def test_na_individuals_are_predicted(self):
        self.gemma(['-p', 'p_na.txt'] + self.pred, 'na')
        vals = self.output('na', '.prdt.txt').split()
        self.assertEqual(len(vals), 60)
        self.assertEqual(sum(v != 'NA' for v in vals), 10)


if __name__ == '__main__':
    unittest.main()
