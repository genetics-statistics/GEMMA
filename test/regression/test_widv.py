"""Residual weights (-widv; v10a A5).

Model (help text and manual): Var(y) = tau^-1 (lambda K + D), D = diag(w), a high weight =
a high residual variance. GEMMA whitens with D^-1/2 (K* = D^-1/2 K D^-1/2) and must rotate
the data with (D^-1/2 U)'; v0.98.5 multiplied the rows of U by sqrt(w_i) instead. The
values are tested against the high-precision oracle (test/oracle, cases weighted_*); this
file tests the modes: every mode either applies the weights or stops with an ERROR, never
ignores them silently.

Data: the oracle case weighted_baseline (n = 100, weights in [0.5, 3]).
"""
import os
import unittest

from regress import GemmaTest

CASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracle', 'cases',
                    'weighted_baseline')


def c(f):
    return os.path.join(CASE, f)


class Widv(GemmaTest):
    def kin(self):
        self.gemma(['-g', c('kgeno.txt'), '-p', c('pheno.txt'), '-gk', '1'], 'k')
        return 'output/k.cXX.txt'

    def lmm_args(self):
        return ['-g', c('geno.txt'), '-p', c('pheno.txt'), '-c', c('cov.txt'), '-a',
                c('anno.txt'), '-k', self.kin()]

    def assertStops(self, p, *words):
        self.assertNotEqual(p.returncode, 0, p.stdout[-2000:])
        self.assertIn('ERROR:', p.stdout)
        for w in words:
            self.assertIn(w, p.stdout)

    def test_lmm_applies_the_weights(self):
        base = self.lmm_args()
        self.gemma(base + ['-lmm', '4'], 'plain')
        self.gemma(base + ['-lmm', '4', '-widv', c('widv.txt')], 'w')
        self.assertNotEqual(self.output('plain', '.assoc.txt'), self.output('w', '.assoc.txt'))
        self.assertIn('-widv', self.output('w', '.log.txt'))

    def test_equal_weights_change_nothing_but_scale(self):
        # w = 2 for everyone: the same model with tau halved; p-values unchanged
        base = self.lmm_args()
        self.write('w2.txt', '\n'.join(['2'] * 100))
        self.gemma(base + ['-lmm', '4'], 'plain')
        self.gemma(base + ['-lmm', '4', '-widv', self.path('w2.txt')], 'w2')
        rows = lambda o: [ln.split('\t') for ln in self.output(o, '.assoc.txt').splitlines()]
        a, b = rows('plain'), rows('w2')
        h = a[0]
        for col in ('p_wald', 'p_lrt', 'p_score', 'beta'):
            j = h.index(col)
            for x, y in zip(a[1:], b[1:]):
                self.assertAlmostEqual(float(x[j]), float(y[j]), delta=1e-5 * abs(float(x[j])) + 1e-12)

    def two_phenotypes(self):
        # the case's phenotype and a shifted, noisy copy (keeps the NA rows)
        rows = []
        for i, v in enumerate(open(c('pheno.txt')).read().split()):
            rows.append('%s\t%s' % (v, v if v == 'NA' else '%.6f' % (float(v) * 0.7 + 0.01 * i)))
        self.write('p2.txt', '\n'.join(rows))
        return self.path('p2.txt')

    def test_n_each_matches_single_runs(self):
        # (-n-each with one column writes no .pN suffix, so use two columns)
        p2 = self.two_phenotypes()
        base = ['-g', c('geno.txt'), '-p', p2, '-c', c('cov.txt'), '-a', c('anno.txt'),
                '-k', self.kin(), '-lmm', '1', '-widv', c('widv.txt')]
        self.gemma(base + ['-n-each', '1', '2'], 'each')
        for n in ('1', '2'):
            self.gemma(base + ['-n', n], 'one' + n)
            self.assertEqual(self.output('one' + n, '.assoc.txt'),
                             self.output('each.p' + n, '.assoc.txt'), 'phenotype ' + n)

    def test_mvlmm_runs_with_weights(self):
        p2 = self.two_phenotypes()
        k = self.kin()
        p = self.gemma(['-g', c('geno.txt'), '-p', p2, '-a', c('anno.txt'),
                        '-k', k, '-n', '1', '2', '-lmm', '1', '-widv', c('widv.txt')], 'mv')
        self.assertEqual(p.returncode, 0)

    def test_kinship_stops(self):
        p = self.gemma(['-g', c('kgeno.txt'), '-p', c('pheno.txt'), '-gk', '1', '-widv',
                        c('widv.txt')], 'gk', check=False)
        self.assertStops(p, '-widv')

    def test_loco_all_stops(self):
        # -loco all computes its own matrices per chromosome; it does not apply weights
        p = self.gemma(['-g', c('geno.txt'), '-p', c('pheno.txt'), '-a', c('anno.txt'),
                        '-loco', 'all', '-lmm', '1', '-widv', c('widv.txt')], 'la',
                       check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn('-widv', p.stdout)

    def test_linear_model_stops(self):
        p = self.gemma(['-g', c('geno.txt'), '-p', c('pheno.txt'), '-a', c('anno.txt'),
                        '-lm', '1', '-widv', c('widv.txt')], 'lm', check=False)
        self.assertStops(p, '-widv')

    def test_bslmm_stops(self):
        p = self.gemma(['-g', c('geno.txt'), '-p', c('pheno.txt'), '-a', c('anno.txt'),
                        '-bslmm', '1', '-w', '10', '-s', '10', '-widv', c('widv.txt')], 'bs',
                       check=False)
        self.assertStops(p, '-widv')

    def test_eigen_and_precomputed_eigen_stop(self):
        k = self.kin()
        p = self.gemma(['-g', c('kgeno.txt'), '-p', c('pheno.txt'), '-k', k, '-eigen',
                        '-widv', c('widv.txt')], 'eig', check=False)
        self.assertStops(p, '-widv')
        self.gemma(['-g', c('kgeno.txt'), '-p', c('pheno.txt'), '-k', k, '-eigen'], 'e')
        p = self.gemma(['-g', c('geno.txt'), '-p', c('pheno.txt'), '-a', c('anno.txt'),
                        '-d', 'output/e.eigenD.txt', '-u', 'output/e.eigenU.txt', '-lmm', '1',
                        '-widv', c('widv.txt')], 'du', check=False)
        self.assertStops(p, '-widv', '-k')

    def test_nonpositive_weight_stops(self):
        with open(c('widv.txt')) as f:
            w = f.read().split()
        w[3] = '0'
        self.write('w0.txt', '\n'.join(w))
        p = self.gemma(self.lmm_args() + ['-lmm', '1', '-widv', self.path('w0.txt')], 'w0',
                       check=False)
        self.assertStops(p, '-widv', 'positive')


if __name__ == '__main__':
    unittest.main()
