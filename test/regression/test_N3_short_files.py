"""N3 (v03, Xiang's decision): a covariate (-c), -gxe or weight (-widv) file with fewer
rows than the phenotype file.

- If every individual that is actually analysed has a row (e.g. the shorter file covers
  all -nind individuals), GEMMA proceeds unchanged: same results as with the full file.
  v0.98.5 read past the end of the shorter file (CheckCvt, CopyCvt, ...); with a full
  file -nind only hid this because the trimmed vector kept its old contents, with a
  really short file the run read garbage (and stopped in LUDecomp after the N2 guard).
- If any analysed individual has no row, GEMMA stops with an ERROR naming the file and
  both row counts.  Rows are never read past the end.
"""
import unittest

from regress import GemmaTest, bimbam_fixture

N = 40


class ShortFiles(GemmaTest):
    def setUp(self):
        super().setUp()
        geno, pheno, anno, cvt = bimbam_fixture(n=N, m=12, seed=21)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.cvt = cvt.splitlines()
        self.write('c_full.txt', cvt)
        self.write('c_short.txt', '\n'.join(self.cvt[:20]) + '\n')
        self.write('e_full.txt', '\n'.join(str(i % 2) for i in range(N)) + '\n')
        self.write('e_short.txt', '\n'.join(str(i % 2) for i in range(20)) + '\n')
        self.write('w_short.txt', '\n'.join('1' for i in range(20)) + '\n')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')

    def base(self):
        return ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt']

    def test_covariates_cover_nind_individuals(self):
        self.gemma(self.base() + ['-c', 'c_full.txt', '-nind', '20', '-lm', '1'], 'full')
        self.gemma(self.base() + ['-c', 'c_short.txt', '-nind', '20', '-lm', '1'], 'short')
        self.assertEqual(self.output('short', '.assoc.txt'), self.output('full', '.assoc.txt'))

    def test_gxe_covers_nind_individuals(self):
        # as in the golden case lmm1_mouse_gxe: the -gxe file has exactly -nind rows (a
        # longer -gxe file is rejected with -nind, as in v0.98.5)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-nind', '20', '-gk', '1'], 'k20')
        self.gemma(self.base() + ['-k', 'output/k20.cXX.txt', '-nind', '20', '-gxe',
                                  'e_short.txt', '-lmm', '1'], 'gshort')
        rows = self.output('gshort', '.assoc.txt').splitlines()
        self.assertEqual(len(rows), 1 + 12)
        self.assertEqual(self.log_value('gshort', 'number of analyzed individuals'), '20')

    def stops(self, extra, out, fname):
        p = self.gemma(self.base() + extra, out, check=False)
        self.assertEqual(p.returncode, 1, p.stdout[-1500:])
        self.assertIn('ERROR', p.stdout)
        self.assertIn(fname, p.stdout)
        self.assertIn('20 rows', p.stdout)
        self.assertIn(str(N), p.stdout)

    def test_covariates_missing_rows_stop(self):
        self.stops(['-c', 'c_short.txt', '-lm', '1'], 'cs', 'c_short.txt')

    def test_gxe_missing_rows_stop(self):
        self.stops(['-k', 'output/k.cXX.txt', '-gxe', 'e_short.txt', '-lmm', '1'], 'gs',
                   'e_short.txt')

    def test_weights_missing_rows_stop(self):
        self.stops(['-k', 'output/k.cXX.txt', '-widv', 'w_short.txt', '-lmm', '1'], 'ws',
                   'w_short.txt')


if __name__ == '__main__':
    unittest.main()
