"""-check with an asymmetric relatedness matrix given with -k (v11a review, 1.0.1).

With -check GEMMA tests that K is symmetric (validate_K). In 1.0.0 the test ran after
CenterMatrix, which updates the upper triangle and copies it to the lower triangle, so the
tested matrix was always symmetric and an asymmetric file (e.g. K[i,j] and K[j,i] from
different computations, or rows and columns in different orders) was never reported: the
run used the row sums of the full matrix and the upper triangle of the rest, a matrix that
is neither the file's K nor its transpose. The test now runs on the matrix as read,
before centring, and the warning names the file, the largest difference and its
position. Results are unchanged, and runs without -check are unchanged.
"""
import unittest

from regress import GemmaTest, bimbam_fixture

N = 30


class KSymmetryCheck(GemmaTest):
    def setUp(self):
        super().setUp()
        geno, pheno, anno, _ = bimbam_fixture(n=N, m=40, seed=41)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        rows = [r.split('\t') for r in self.output('k', '.cXX.txt').rstrip('\n').split('\n')]
        self.assertEqual(len(rows), N)
        # lower-triangle entry (row 8, column 3) changed: the file is no longer symmetric
        rows[7][2] = '%.6g' % (float(rows[7][2]) + 0.25)
        self.write('k_asym.txt', '\n'.join('\t'.join(r) for r in rows) + '\n')

    def run_lmm(self, k, out, extra=()):
        return self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-k', k, '-lmm', '1']
                          + list(extra), out)

    def test_asymmetric_k_flagged_with_check(self):
        p = self.run_lmm('k_asym.txt', 'asym', ['-check'])
        self.assertIn('not symmetric', p.stdout)
        self.assertIn('k_asym.txt', p.stdout)
        self.assertIn('row 8, column 3', p.stdout)

    def test_results_unchanged_by_the_check(self):
        self.run_lmm('k_asym.txt', 'asym', ['-check'])
        self.run_lmm('k_asym.txt', 'asym_nc')
        self.assertEqual(self.output('asym', '.assoc.txt'),
                         self.output('asym_nc', '.assoc.txt'))

    def test_symmetric_k_not_flagged(self):
        p = self.run_lmm('output/k.cXX.txt', 'sym', ['-check'])
        self.assertNotIn('not symmetric', p.stdout)

    def test_no_check_no_message(self):
        p = self.run_lmm('k_asym.txt', 'asym_nc')
        self.assertNotIn('not symmetric', p.stdout)


if __name__ == '__main__':
    unittest.main()
