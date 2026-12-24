"""-ml-contrast (v10b B5.1, needs-xiang, opt-in): ML on contrasts for the univariate LMM
(-lmm 2/3/4/9, also with -n-each and -loco all).

With the flag the r directions of null(K) that the covariates span (r = 1 for an
intercept and the centred kinship of -gk) are removed before the ML fits: GEMMA's ML
log-likelihood with n - r instead of n (the same as ML of the explicit contrasts, unit
tests), which bounds it as lambda grows. Changed: l_mle, p_lrt, p_score, logl_H1 and the
null-model ML lines of the log. Unchanged: beta, se, l_remle, p_wald (REML). Without the
flag nothing changes (golden tests); with r = 0 (weighted data, -widv) the flag changes
nothing.
"""
import unittest

from regress import GemmaTest, bimbam_fixture


def table(text):
    lines = text.strip('\n').split('\n')
    head = lines[0].split('\t')
    return head, [dict(zip(head, ln.split('\t'))) for ln in lines[1:]]


class MlContrast(GemmaTest):
    def fixture(self):
        geno, pheno, anno, cvt = bimbam_fixture(n=80, m=120, seed=37, n_pheno=2)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.write('c.txt', cvt)
        if not hasattr(self, 'kin'):
            self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
            self.kin = 'output/k.cXX.txt'
        return ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', 'c.txt', '-k', self.kin]

    def test_reml_columns_unchanged(self):
        base = self.fixture()
        self.gemma(base + ['-lmm', '4'], 'd')
        p = self.gemma(base + ['-lmm', '4', '-ml-contrast'], 'm')
        self.assertIn('ML on contrasts', p.stdout)
        hd, d = table(self.output('d', '.assoc.txt'))
        hm, m = table(self.output('m', '.assoc.txt'))
        self.assertEqual(hd, hm)
        for c in ('rs', 'beta', 'se', 'l_remle', 'p_wald'):
            self.assertEqual([r[c] for r in d], [r[c] for r in m], c)
        # the ML columns are those of a different (bounded) likelihood
        self.assertNotEqual([r['logl_H1'] for r in d], [r['logl_H1'] for r in m])

    def test_log_line(self):
        base = self.fixture()
        self.gemma(base + ['-lmm', '2', '-ml-contrast'], 'm')
        log = self.output('m', '.log.txt')
        self.assertIn('## ML on contrasts (-ml-contrast): r = 1 direction(s) of null(K) '
                      'spanned by the covariates removed from the ML fits (null model)', log)

    def test_no_null_direction_identical(self):
        # GEMMA centres K, so without weights the intercept (always in W) is in null(K):
        # r = 1. With residual weights (-widv) the data are whitened by D^-1/2: null(K)
        # becomes D^1/2 1 and the intercept D^-1/2 1, so r = 0 and nothing changes.
        base = self.fixture()
        self.write('w.txt', '\n'.join('%g' % (1 + (i % 3)) for i in range(80)) + '\n')
        base += ['-widv', 'w.txt']
        for mode in ('2', '3', '4', '9'):
            self.gemma(base + ['-lmm', mode], 'd' + mode)
            self.gemma(base + ['-lmm', mode, '-ml-contrast'], 'm' + mode)
            self.assertEqual(self.output('d' + mode, '.assoc.txt'),
                             self.output('m' + mode, '.assoc.txt'), mode)
            self.assertIn('r = 0', self.output('m' + mode, '.log.txt'))

    def test_n_each_and_loco(self):
        base = self.fixture()
        self.gemma(base + ['-lmm', '2', '-n-each', '1', '2', '-ml-contrast'], 'ne')
        loco = [a for a in base if a not in ('-k', self.kin)]
        self.gemma(loco + ['-lmm', '2', '-loco', 'all', '-ml-contrast'], 'lo')

    def test_errors(self):
        base = self.fixture()
        for extra, word in ((['-lmm', '1'], '-lmm 2, 3, 4 or 9'),
                            (['-lmm', '2', '-n', '1', '2'], 'multivariate')):
            p = self.gemma(base + extra + ['-ml-contrast'], 'e', check=False)
            self.assertNotEqual(p.returncode, 0, extra)
            self.assertIn('-ml-contrast', p.stdout)
            self.assertIn(word, p.stdout)


if __name__ == '__main__':
    unittest.main()
