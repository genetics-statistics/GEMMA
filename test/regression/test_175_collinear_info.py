"""Near-collinear covariates: an informative line naming the columns (#175, 1.0.1).

#175: covariates with condition number of W'W about 5e7 were reported "ok" by the
numerical-conditioning check (flagged only above COND_MAX = 1e8). The v12a oracle study
(c3 = c2 + eps N(0,1), n = 100, 50-digit references) found every printed value of -lmm 4
accurate at that conditioning, with and without -precise-cov, so the status stays "ok"
and the results are unchanged. Above a condition number of 1e6 GEMMA now writes an
informative line (stderr and log) that names the most collinear covariate columns: the
columns with the largest weights in the eigenvector of the smallest eigenvalue of W'W
with unit-length columns.
"""
import random
import unittest

from regress import GemmaTest, bimbam_fixture

N = 60


class CollinearInfo(GemmaTest):
    def setUp(self):
        super().setUp()
        geno, pheno, anno, _ = bimbam_fixture(n=N, m=24, seed=175)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        r = random.Random(175)
        x = [r.gauss(0, 1) for _ in range(N)]
        z = [r.gauss(0, 1) for _ in range(N)]
        e = [r.gauss(0, 1) for _ in range(N)]
        # column 4 = column 2 + 3e-4 N(0, 1): condition number about 1e7 (ok, below 1e8)
        self.write('c_near.txt', ''.join('1\t%.10f\t%.10f\t%.10f\n' % (a, b, a + 3e-4 * c)
                                         for a, b, c in zip(x, z, e)))
        # column 4 = column 2 + 0.5 N(0, 1): well conditioned
        self.write('c_fine.txt', ''.join('1\t%.10f\t%.10f\t%.10f\n' % (a, b, a + 0.5 * c)
                                         for a, b, c in zip(x, z, e)))

    def run_lmm(self, c, out):
        return self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', c,
                           '-k', 'output/k.cXX.txt', '-lmm', '4'], out)

    def info_lines(self, text):
        return [ln for ln in text.splitlines() if 'most collinear' in ln]

    def test_near_collinear_named(self):
        p = self.run_lmm('c_near.txt', 'near')
        err = self.info_lines(p.stdout)
        self.assertEqual(len(err), 1, p.stdout[-3000:])
        self.assertIn('columns 2 and 4', err[0])
        log = self.info_lines(self.output('near', '.log.txt'))
        self.assertEqual(len(log), 1)
        self.assertIn('columns 2 and 4', log[0])
        self.assertTrue(log[0].startswith('## '), log[0])

    def test_status_stays_ok(self):
        self.run_lmm('c_near.txt', 'near')
        cond = [ln for ln in self.output('near', '.log.txt').splitlines()
                if 'numerical conditioning' in ln]
        self.assertEqual(len(cond), 1)
        self.assertIn('numerical conditioning: ok', cond[0])

    def test_well_conditioned_no_line(self):
        p = self.run_lmm('c_fine.txt', 'fine')
        self.assertEqual(self.info_lines(p.stdout), [])
        self.assertEqual(self.info_lines(self.output('fine', '.log.txt')), [])


if __name__ == '__main__':
    unittest.main()
