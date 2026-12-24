"""Phenotypes on a tiny scale (v09 task 3, needs-xiang; found by the oracle case pheno_tiny).

The univariate LMM is scale invariant: multiplying y by c multiplies beta and se by c and
leaves lambda, the p-values and the log-likelihood differences unchanged. LogL_f and
LogRL_f clamped y'Py at P_YY_MIN = 1e-8 (absolute), so for y x 1e-8 (y'Py ~ 1e-14) the
likelihood was flat: lambda went to l_min and every test was wrong. The floor is now
min(1e-8, 1e-5 y'H^-1 y): unchanged (1e-8) unless y'H^-1 y < 1e-3, i.e. only where the
old clamp could fire on a phenotype of tiny scale.
"""
import unittest

from regress import GemmaTest, bimbam_fixture


class PyyClamp(GemmaTest):
    def rows(self, out):
        lines = [ln.split('\t') for ln in self.output(out, '.assoc.txt').splitlines()]
        return lines[0], lines[1:]

    def test_scale_invariance(self):
        geno, pheno, anno, cvt = bimbam_fixture(n=60, m=20, seed=7)
        self.write('g.txt', geno)
        self.write('a.txt', anno)
        self.write('c.txt', cvt)
        self.write('p1.txt', pheno)
        self.write('p2.txt', ''.join('%.10g\n' % (float(v) * 1e-8) for v in pheno.split()))
        self.gemma(['-g', 'g.txt', '-p', 'p1.txt', '-gk', '1'], 'k')
        k = ['-g', 'g.txt', '-a', 'a.txt', '-c', 'c.txt', '-k', 'output/k.cXX.txt', '-lmm', '4']
        self.gemma(k + ['-p', 'p1.txt'], 'one')
        self.gemma(k + ['-p', 'p2.txt'], 'tiny')
        h, a = self.rows('one')
        _, b = self.rows('tiny')
        for ra, rb in zip(a, b):
            for col, scale in (('l_remle', 1), ('l_mle', 1), ('p_wald', 1), ('p_lrt', 1),
                               ('p_score', 1), ('beta', 1e-8), ('se', 1e-8)):
                x, y = float(ra[h.index(col)]) * scale, float(rb[h.index(col)])
                self.assertLessEqual(abs(x - y), 1e-4 * abs(x), (ra[1], col, x, y))


if __name__ == '__main__':
    unittest.main()
