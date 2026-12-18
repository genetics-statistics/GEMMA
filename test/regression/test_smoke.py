"""Smoke test for the regression harness: -lm 1 on the synthetic BIMBAM fixture."""
import unittest

from regress import GemmaTest, bimbam_fixture


class Smoke(GemmaTest):
    def test_lm_runs(self):
        geno, pheno, anno, _ = bimbam_fixture()
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lm', '1'], 'lm')
        rows = self.output('lm', '.assoc.txt').splitlines()
        self.assertEqual(len(rows), 1 + 24)
        self.assertEqual(self.log_value('lm', 'number of total SNPs/var'), '24')


if __name__ == '__main__':
    unittest.main()
