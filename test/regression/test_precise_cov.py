"""-precise-cov (v10b B5.2, needs-xiang, opt-in): better-conditioned covariates for the
univariate LMM (-lmm 1/2/3/4/9, also with -n-each and -loco all).

With the flag, y and the covariates are centred when the covariates include an intercept,
and W is replaced by an orthonormal basis of its columns (Householder QR) before the
rotation. In exact arithmetic every result is unchanged; on well-conditioned data the
results agree with the default run to rounding, and a phenotype shifted by 1e6 gives the
unshifted results (the default run loses digits there: oracle case pheno_shift). The
null-model covariate effects in the log are mapped back to the original covariates.
Without the flag nothing changes (golden tests). Not available for multivariate runs.
"""
import math
import unittest

from regress import GemmaTest, bimbam_fixture

COLS = ('beta', 'se', 'logl_H1', 'l_remle', 'l_mle', 'p_wald', 'p_lrt', 'p_score')


def table(text):
    lines = text.strip('\n').split('\n')
    head = lines[0].split('\t')
    return [dict(zip(head, ln.split('\t'))) for ln in lines[1:]]


class PreciseCov(GemmaTest):
    def fixture(self, shift=0.0, n_pheno=2):
        geno, pheno, anno, cvt = bimbam_fixture(n=80, m=120, seed=31, n_pheno=n_pheno)
        if shift:
            pheno = '\n'.join('\t'.join('%.4f' % (float(v) + shift) for v in ln.split('\t'))
                              for ln in pheno.strip('\n').split('\n')) + '\n'
        self.write('g.txt', geno)
        self.write('p%g.txt' % shift, pheno)
        self.write('a.txt', anno)
        self.write('c.txt', cvt)
        if not hasattr(self, 'kin'):
            self.gemma(['-g', 'g.txt', '-p', 'p%g.txt' % shift, '-gk', '1'], 'k')
            self.kin = 'output/k.cXX.txt'
        return ['-g', 'g.txt', '-p', 'p%g.txt' % shift, '-a', 'a.txt', '-c', 'c.txt',
                '-k', self.kin]

    def assert_close(self, got, ref, rtol, what):
        a, b = table(got), table(ref)
        self.assertEqual([r['rs'] for r in a], [r['rs'] for r in b], what)
        for ra, rb in zip(a, b):
            for c in COLS:
                if c not in ra:
                    continue
                x, y = float(ra[c]), float(rb[c])
                if c in ('l_remle', 'l_mle'):  # flat likelihoods: decisions 13 and 15
                    ok = abs(x - y) <= 1e-6 or abs(x - y) <= 1e-3 * abs(y)
                else:
                    ok = abs(x - y) <= rtol * abs(y) + 1e-300
                self.assertTrue(ok, '%s: %s %s: %r vs %r' % (what, ra['rs'], c, x, y))

    def test_same_results_as_default(self):
        base = self.fixture()
        for mode in ('1', '2', '3', '4', '9'):
            self.gemma(base + ['-lmm', mode], 'd' + mode)
            p = self.gemma(base + ['-lmm', mode, '-precise-cov'], 'q' + mode)
            self.assert_close(self.output('q' + mode, '.assoc.txt'),
                              self.output('d' + mode, '.assoc.txt'), 1e-6, '-lmm ' + mode)
            log = self.output('q' + mode, '.log.txt')
            self.assertIn('## precise covariates (-precise-cov): y and covariates centred, '
                          'covariates replaced by an orthonormal basis (QR)', log)
            self.assertNotIn('precise covariates', self.output('d' + mode, '.log.txt'))

    def test_null_model_log_values(self):
        base = self.fixture()
        self.gemma(base + ['-lmm', '4'], 'd')
        self.gemma(base + ['-lmm', '4', '-precise-cov'], 'q')
        for key in ('REMLE log-likelihood in the null model', 'MLE log-likelihood in the null model',
                    'pve estimate in the null model', 'vg estimate in the null model',
                    've estimate in the null model'):
            x, y = float(self.log_value('q', key)), float(self.log_value('d', key))
            self.assertTrue(abs(x - y) <= 1e-6 * abs(y), '%s: %r vs %r' % (key, x, y))
        # covariate effects of the original covariates (intercept, covariate) and their se
        for key in ('beta estimate in the null model', 'se(beta)'):
            x = [float(v) for v in self.log_value('q', key).split()]
            y = [float(v) for v in self.log_value('d', key).split()]
            self.assertEqual(len(x), 2, key)
            for a, b in zip(x, y):
                self.assertTrue(abs(a - b) <= 1e-6 * abs(b) + 1e-12, '%s: %r vs %r' % (key, x, y))

    def test_shifted_phenotype(self):
        ref = self.fixture()
        self.gemma(ref + ['-lmm', '4'], 'unshifted')
        shifted = self.fixture(shift=1e6)
        self.gemma(shifted + ['-lmm', '4', '-precise-cov'], 'q')
        # printed values of a phenotype shifted by 1e6 keep 4 decimals: the data differ
        # from the unshifted ones only by the shift, so the fits must agree closely
        self.assert_close(self.output('q', '.assoc.txt'), self.output('unshifted', '.assoc.txt'),
                          1e-5, 'shift 1e6 with -precise-cov')
        b = float(self.log_value('q', 'beta estimate in the null model').split()[0])
        b0 = float(self.log_value('unshifted', 'beta estimate in the null model').split()[0])
        # the intercept carries the shift (the log prints 6 significant digits)
        self.assertAlmostEqual(b, b0 + 1e6, delta=1e6 * 1e-6)

    def test_n_each_same_as_separate_runs(self):
        base = self.fixture()
        self.gemma(base + ['-n-each', '1', '2', '-lmm', '4', '-precise-cov'], 'e')
        for c in (1, 2):
            self.gemma(base + ['-n', str(c), '-lmm', '4', '-precise-cov'], 's%d' % c)
            self.assertEqual(self.output('e.p%d' % c, '.assoc.txt'),
                             self.output('s%d' % c, '.assoc.txt'), 'phenotype %d' % c)

    def test_loco_all(self):
        base = [a for a in self.fixture() if a not in ('-k', self.kin)]
        self.gemma(base + ['-loco', 'all', '-lmm', '4'], 'd')
        self.gemma(base + ['-loco', 'all', '-lmm', '4', '-precise-cov'], 'q')
        self.assert_close(self.output('q', '.assoc.txt'), self.output('d', '.assoc.txt'),
                          1e-6, '-loco all')
        self.assertIn('precise covariates', self.output('q', '.log.txt'))

    def test_rejected_combinations(self):
        base = self.fixture()
        cases = [
            (base + ['-n', '1', '2', '-lmm', '1', '-precise-cov'], 'multivariate'),
            (['-g', 'g.txt', '-p', 'p0.txt', '-gk', '1', '-precise-cov'], '-lmm'),
            (base + ['-lm', '1', '-precise-cov'], '-lmm'),
        ]
        for i, (args, word) in enumerate(cases):
            p = self.gemma(args, 'bad%d' % i, check=False)
            self.assertNotEqual(p.returncode, 0, ' '.join(args))
            self.assertIn('-precise-cov', p.stdout)
            self.assertIn(word, p.stdout)


if __name__ == '__main__':
    unittest.main()
