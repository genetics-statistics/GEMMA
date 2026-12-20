"""Uninitialised values in the log (Xiang's decision 4, 2026-12-16; found by the golden
harness, v01).  v0.98.5 printed memory garbage for
  - "number of analyzed SNPs/var" and "number of total SNPs/var" in -vc runs without
    genotypes (ns_test, ns_total; ns_total found on Ubuntu CI, v04),
  - "number of total individuals in the reference" in -vc runs with summary statistics
    (-beta, -cor: ni_ref; found by the -ftrivial-auto-var-init=pattern build, v04), and
  - "vg/ve estimate in the null model" in BSLMM logs (vg_remle_null, ve_remle_null).
Expected: 0 and nan.
"""
import math
import unittest

from regress import GemmaTest, bimbam_fixture


class UninitLog(GemmaTest):
    def setUp(self):
        super().setUp()
        geno, pheno, anno, _ = bimbam_fixture(n=40, m=30, seed=11)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')

    def test_vc_without_genotypes(self):
        self.gemma(['-p', 'p.txt', '-k', 'output/k.cXX.txt', '-vc', '1'], 'vc')
        self.assertEqual(self.log_value('vc', 'number of analyzed SNPs/var'), '0')
        self.assertEqual(self.log_value('vc', 'number of total SNPs/var'), '0')

    def test_vc_summary_statistics_reference_count(self):
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lm', '1'], 'lm')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-calccor'], 'cor')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-beta',
                    'output/lm.assoc.txt', '-cor', 'output/cor.cor.txt', '-vc', '1'], 'mqs')
        self.assertEqual(self.log_value('mqs', 'number of total individuals in the reference'),
                         '0')

    def test_bslmm_null_model_lines(self):
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-bslmm', '1',
                    '-w', '20', '-s', '50', '-seed', '1'], 'b')
        for key in ('vg estimate in the null model', 've estimate in the null model'):
            v = self.log_value('b', key)
            self.assertTrue(math.isnan(float(v)), '%s = %s' % (key, v))


if __name__ == '__main__':
    unittest.main()
