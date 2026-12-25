"""Output checks (v09 task 2, needs-xiang for the design; src/checks.cpp).

Every SNP result is classified as ok, flagged or failed; the relatedness matrix, its
eigenvalues, the null-model lambda and (mvLMM) Vg/Ve are checked once per fit. The end of
the run prints "## checks: ..." lines on stderr and in the log. -checks also writes
prefix.checks.txt (chr, rs, ps, status, reasons), one row per *.assoc.txt row. The checks
only read results: *.assoc.txt is byte-identical with and without -checks.
"""
import re
import unittest

from regress import GemmaTest, bimbam_fixture


class OutputChecks(GemmaTest):
    def data(self, n=40, m=30, n_pheno=1, seed=1):
        geno, pheno, anno, cvt = bimbam_fixture(n=n, m=m, seed=seed, n_pheno=n_pheno)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.write('c.txt', cvt)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        return ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', 'c.txt',
                '-k', 'output/k.cXX.txt']

    def summary(self, text):
        m = re.search(r'^## checks: ([\d,]+) SNPs.*; ok ([\d,]+); flagged ([\d,]+).*; '
                      r'failed ([\d,]+)', text, re.M)
        self.assertIsNotNone(m, text[-3000:])
        return [int(x.replace(',', '')) for x in m.groups()]

    def test_lmm_summary_and_unchanged_assoc(self):
        base = self.data()
        p0 = self.gemma(base + ['-lmm', '4'], 'plain')
        p1 = self.gemma(base + ['-lmm', '4', '-checks'], 'chk')
        self.assertEqual(self.output('plain', '.assoc.txt'), self.output('chk', '.assoc.txt'))
        n, ok, fl, fa = self.summary(p0.stdout)
        self.assertEqual(n, 30)
        self.assertEqual(ok + fl + fa, n)
        self.assertEqual(self.summary(self.output('plain', '.log.txt')), [n, ok, fl, fa])
        self.assertRegex(p0.stdout, r'## checks: relatedness matrix: ok \(40 x 40\)')
        self.assertRegex(p0.stdout, r'## checks: eigenvalues of the relatedness matrix: ok')
        self.assertRegex(p0.stdout, r'## checks: null model lambda \(REML\): ')
        # -checks file: one row per assoc row, same SNPs, consistent with the summary
        rows = [ln.split('\t') for ln in self.output('chk', '.checks.txt').splitlines()]
        self.assertEqual(rows[0], ['chr', 'rs', 'ps', 'status', 'reasons'])
        assoc = [ln.split('\t') for ln in self.output('chk', '.assoc.txt').splitlines()[1:]]
        self.assertEqual([r[1] for r in rows[1:]], [a[1] for a in assoc])
        status = [r[3] for r in rows[1:]]
        self.assertEqual([status.count(s) for s in ('ok', 'flagged', 'failed')], [ok, fl, fa])
        # no -checks: no file
        with self.assertRaises(FileNotFoundError):
            self.output('plain', '.checks.txt')

    def test_lambda_at_bound_is_flagged(self):
        # a phenotype unrelated to the genotypes: the REML lambda of most SNPs is at l_min
        base = self.data(n=40, m=30, seed=4)
        self.write('p.txt', ''.join('%.4f\n' % ((i * 7919 % 101) / 50.0) for i in range(40)))
        self.gemma(base + ['-lmm', '1', '-checks'], 'b')
        assoc = [ln.split('\t') for ln in self.output('b', '.assoc.txt').splitlines()]
        h = assoc[0]
        at_bound = {a[1] for a in assoc[1:]
                    if abs(float(a[h.index('l_remle')]) - 1e-5) <= 1e-10 or
                    abs(float(a[h.index('l_remle')]) - 1e5) <= 1e-0}
        rows = [ln.split('\t') for ln in self.output('b', '.checks.txt').splitlines()[1:]]
        flagged = {r[1] for r in rows if 'lambda at l_min' in r[4] or 'lambda at l_max' in r[4]}
        self.assertEqual(flagged, at_bound)
        self.assertTrue(at_bound, 'fixture should put some lambdas at a bound')

    def test_conditioning_flags_every_result(self):
        # a phenotype mean of 1e6 (spread ~1) and a covariate that nearly repeats another:
        # GEMMA's double-precision projections lose about 12 of 16 digits, so every result
        # of the fit is flagged (the oracle cases pheno_shift and near_collinear_cov)
        base = self.data(n=40, m=30, seed=2)
        self.gemma(base + ['-lmm', '4', '-checks'], 'plain')
        rows = [ln.split('\t') for ln in self.output('plain', '.checks.txt').splitlines()[1:]]
        self.assertFalse([r for r in rows if 'residual' in r[4] or 'collinear' in r[4]])
        pheno = [float(v) for v in open(self.path('p.txt')).read().split()]
        self.write('p.txt', ''.join('%.6f\n' % (1e6 + v) for v in pheno))
        p = self.gemma(base + ['-lmm', '4', '-checks'], 'shift')
        rows = [ln.split('\t') for ln in self.output('shift', '.checks.txt').splitlines()[1:]]
        self.assertEqual(len(rows), 30)
        self.assertTrue(all(r[3] != 'ok' and 'phenotype residual tiny' in r[4] for r in rows))
        self.assertRegex(p.stdout, r'## checks: numerical conditioning: flagged \(.*phenotype')
        self.assertRegex(p.stdout, r'## checks: null model lambda \(REML\): flagged')
        self.write('p.txt', ''.join('%.6f\n' % v for v in pheno))
        cvt = [ln.split('\t') for ln in open(self.path('c.txt')).read().splitlines()]
        self.write('c.txt', ''.join('1\t%s\t%.12f\n' % (c[1], float(c[1]) + 1e-6 * (i % 3))
                                    for i, c in enumerate(cvt)))
        p = self.gemma(base + ['-lmm', '4', '-checks'], 'coll')
        rows = [ln.split('\t') for ln in self.output('coll', '.checks.txt').splitlines()[1:]]
        self.assertTrue(all(r[3] != 'ok' and 'covariates nearly collinear' in r[4]
                            for r in rows))

    def test_gk_and_eigen(self):
        base = self.data()
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k2')
        self.assertRegex(p.stdout, r'## checks: relatedness matrix: ok \(40 x 40\)')
        self.assertNotRegex(p.stdout, r'## checks: [\d,]+ SNPs')
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-k', 'output/k.cXX.txt', '-eigen'], 'e')
        self.assertRegex(p.stdout, r'## checks: eigenvalues of the relatedness matrix: ok '
                                   r'\(40 values')
        self.assertIsNotNone(base)

    def test_mvlmm(self):
        base = self.data(n_pheno=2)
        p = self.gemma(base + ['-n', '1', '2', '-lmm', '4', '-checks'], 'mv')
        n, ok, fl, fa = self.summary(p.stdout)
        self.assertEqual(n, 30)
        self.assertRegex(p.stdout, r'## checks: null model Vg \(REML\): ')
        self.assertRegex(p.stdout, r'## checks: null model Ve \(REML\): ')
        rows = self.output('mv', '.checks.txt').splitlines()
        self.assertEqual(len(rows), 31)

    def test_loco_all_and_n_each(self):
        base = self.data(n_pheno=3)
        g = ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', 'c.txt']
        p = self.gemma(g + ['-loco', 'all', '-lmm', '4'], 'loco')
        self.assertEqual(self.summary(p.stdout)[0], 30)
        self.assertRegex(p.stdout, r'## checks: relatedness matrix: 2 checked; ok 2')
        self.assertRegex(p.stdout, r'## checks: null model lambda \(REML\): 2 checked')
        p = self.gemma(base + ['-n-each', '1-3', '-lmm', '4', '-checks'], 'each')
        self.assertRegex(p.stdout, r'## checks: 90 SNPs in 3 result files; ok ')
        self.assertRegex(p.stdout, r'## checks: null model lambda \(REML\): 3 checked')
        for c in (1, 2, 3):
            self.assertEqual(len(self.output('each.p%d' % c, '.checks.txt').splitlines()), 31)


if __name__ == '__main__':
    unittest.main()
