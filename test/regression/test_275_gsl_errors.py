"""#275, #274 (and N1): numerical failures.

- A failure of the null model (no SNP) must stop GEMMA with a message that says what
  failed and what to check; v0.98.5 wrote rows of 0 / -nan with exit status 0
  (constant phenotype) or aborted in GSL during the SNP tests (near-constant phenotype).
- SNPs whose fit fails are written as nan (#308) and counted in an end-of-run warning
  (stderr and log).
"""
import unittest

from regress import GemmaTest
from test_308_failed_fit import make_fileset, BAD


class GslErrors(GemmaTest):
    def setUp(self):
        super().setUp()
        self.geno, self.pheno = make_fileset(self, 'd')
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')

    def fam(self, values):
        self.write('d.fam', ''.join('f%d i%d 0 0 1 %s\n' % (i + 1, i + 1, v)
                                    for i, v in enumerate(values)))

    def check_null_model_failure(self, out):
        p = self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4'], out, check=False)
        self.assertEqual(p.returncode, 1, p.stdout[-2000:])
        self.assertIn('null model', p.stdout)
        self.assertIn('phenotype', p.stdout)

    def test_constant_phenotype(self):
        self.fam(['1.5'] * 40)
        self.check_null_model_failure('const')

    def test_near_constant_phenotype(self):
        self.fam(['1.5' if i % 2 else '1.5000001' for i in range(40)])
        self.check_null_model_failure('nearconst')

    def test_failed_snps_are_counted(self):
        p = self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4'], 'a')
        log = self.output('a', '.log.txt')
        self.assertIn('## WARNING: 1 SNP(s) with a failed numerical fit', log)
        self.assertIn('1 SNP(s) with a failed numerical fit', p.stdout)
        rows = [ln.split('\t') for ln in self.output('a', '.assoc.txt').splitlines()]
        bad = [r[1] for r in rows[1:] if 'nan' in r]
        self.assertEqual(bad, [BAD])


if __name__ == '__main__':
    unittest.main()
