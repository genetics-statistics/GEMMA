"""#275, #274 (and N1): numerical failures.

- A failure of the null model (no SNP) must stop GEMMA with a message that says what
  failed and what to check; v0.98.5 wrote rows of 0 / -nan with exit status 0
  (constant phenotype) or aborted in GSL during the SNP tests (near-constant phenotype).
- SNPs whose fit fails are written as nan (#308) and counted in an end-of-run warning
  (stderr and log).
"""
import math
import random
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
        # a two-valued phenotype with a tiny scale is a valid LMM (scale invariant); its
        # null fit failed in v0.98.5 only because Newton cycled.  With the #273 Brent
        # fallback it is fitted; without it GEMMA must stop cleanly.  Never a signal.
        self.fam(['1.5' if i % 2 else '1.5000001' for i in range(40)])
        p = self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4'], 'nearconst',
                       check=False)
        self.assertIn(p.returncode, (0, 1), p.stdout[-2000:])
        if p.returncode == 1:
            self.assertIn('null model', p.stdout)

    def test_failed_snps_are_counted(self):
        # the count equals the number of rows with a nan test; rs1955 fails without the
        # #273 Brent fallback and is fitted with it, so both counts are accepted
        p = self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4'], 'a')
        log = self.output('a', '.log.txt')
        rows = [ln.split('\t') for ln in self.output('a', '.assoc.txt').splitlines()]
        bad = [r[1] for r in rows[1:] if 'nan' in r]
        self.assertIn(bad, ([BAD], []))
        if bad:
            # one log line, written by the end-of-run summary (v04)
            self.assertRegex(log, r'## WARNING \(1 time\): %d SNP\(s\) with a failed '
                             'numerical fit' % len(bad))
            self.assertIn('%d SNP(s) with a failed numerical fit' % len(bad), p.stdout)
        else:
            self.assertNotIn('failed numerical fit', log)

    def near_collinear_covariates(self):
        # two covariates equal up to 1e-9: the REML null fit fails in v0.98.5 (log det of
        # W'H^-1W) while the ML null fit succeeds
        r = random.Random(1)
        c = [r.gauss(0, 1) for _ in range(40)]
        self.write('c.txt', ''.join('1 %.4f %.17g\n' % (v, v + 1e-9 * r.gauss(0, 1))
                                    for v in c))

    def test_failed_reml_null_fit_does_not_stop_lrt(self):
        # decision 3 (v03): -lmm 2 uses only the ML null fit, so a failed REML null fit
        # gives a warning and nan for the REML-based log values; the run continues
        self.near_collinear_covariates()
        p = self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-c', 'c.txt', '-lmm', '2'],
                       'lrt', check=False)
        self.assertEqual(p.returncode, 0, p.stdout[-2000:])
        rows = [ln.split('\t') for ln in self.output('lrt', '.assoc.txt').splitlines()]
        i = rows[0].index('p_lrt')
        # the LRT is computed (single SNPs may still fail, #308)
        finite = [r for r in rows[1:] if not math.isnan(float(r[i]))]
        self.assertGreater(len(finite), (len(rows) - 1) // 2)
        if math.isnan(float(self.log_value('lrt', 'REMLE log-likelihood in the null model'))):
            for key in ('pve estimate in the null model', 'se(pve) in the null model'):
                self.assertTrue(math.isnan(float(self.log_value('lrt', key))), key)
            self.assertIn('## WARNING (1 time): the REML null model',
                          self.output('lrt', '.log.txt'))
            self.assertIn('REML null model', p.stdout)

    def test_failed_reml_null_fit_stops_wald(self):
        # -lmm 1 (Wald, REML) and -lmm 4 still stop when the REML null fit fails
        self.near_collinear_covariates()
        for mode in ('1', '4'):
            p = self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-c', 'c.txt', '-lmm',
                            mode], 'w' + mode, check=False)
            self.assertIn(p.returncode, (0, 1), p.stdout[-2000:])
            if p.returncode == 1:
                self.assertIn('null model', p.stdout)
            else:  # only if the REML null fit succeeded (e.g. with the #273 fallback)
                self.assertFalse(math.isnan(float(self.log_value(
                    'w' + mode, 'REMLE log-likelihood in the null model'))))


if __name__ == '__main__':
    unittest.main()
