"""-loco <chr> with PLINK input (decision 3 of 2026-12-20; v0.98.5 and master were wrong).

v0.98.5: `-bfile ... -gk 1 -loco c` computed the relatedness matrix over all SNPs, and
`-bfile ... -lmm N -loco c -k K` tested every SNP but wrote only chromosome c's rows,
paired with the first results. Now, for every chromosome c:
  * the PLINK relatedness matrix equals the BIMBAM one of the same genotypes
    (`-gk 1 -loco c`), i.e. it leaves chromosome c out;
  * the PLINK association rows equal the BIMBAM two-step rows and the rows of
    `-bfile ... -loco all` for chromosome c.
Chromosomes come from the .bim file (as for -loco all); -a is not needed with -bfile.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_loco_all as la  # noqa: E402

COLS = ['beta', 'se', 'logl_H1', 'l_remle', 'l_mle', 'p_wald', 'p_lrt', 'p_score']


def matrix(text):
    return [[float(v) for v in ln.split('\t') if v != ''] for ln in text.splitlines()]


class LocoPlink(la.LocoFixture):
    def setUp(self):
        super().setUp()
        self.write_plink('d')

    def assert_matrix_close(self, a, b):
        self.assertEqual(len(a), len(b))
        worst = max(abs(x - y) - 1e-6 * abs(y) for ra, rb in zip(a, b) for x, y in zip(ra, rb))
        self.assertLessEqual(worst, 1e-10)

    def test_kinship_leaves_chromosome_out(self):
        self.check_kinship([])

    def test_kinship_leaves_chromosome_out_with_anno(self):
        self.check_kinship(['-a', 'a.txt'])  # the v0.98.5 command line

    def check_kinship(self, extra):
        for c in la.CHRS:
            self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-gk', '1', '-loco',
                        str(c)], 'bk%d' % c)
            self.gemma(['-bfile', 'd', '-gk', '1', '-loco', str(c)] + extra, 'pk%d' % c)
            self.assert_matrix_close(matrix(self.output('pk%d' % c, '.cXX.txt')),
                                     matrix(self.output('bk%d' % c, '.cXX.txt')))
        # and it is not the all-SNP matrix
        self.gemma(['-bfile', 'd', '-gk', '1'], 'pall')
        self.assertNotEqual(self.output('pall', '.cXX.txt'), self.output('pk1', '.cXX.txt'))

    def test_association_rows(self):
        self.check_rows([])

    def test_association_rows_with_anno(self):
        self.check_rows(['-a', 'a.txt'])  # the v0.98.5 command line

    def check_rows(self, extra):
        header, ref = self.two_step('4')
        self.gemma(['-bfile', 'd', '-lmm', '4', '-loco', 'all'], 'all')
        all_header, all_rows = self.table('all')
        for c in la.CHRS:
            self.gemma(['-bfile', 'd', '-gk', '1', '-loco', str(c)] + extra, 'pk%d' % c)
            self.gemma(['-bfile', 'd', '-k', 'output/pk%d.cXX.txt' % c, '-lmm', '4',
                        '-loco', str(c)] + extra, 'pl%d' % c)
            h, rows = self.table('pl%d' % c)
            self.assertEqual(h, header)
            self.assertTrue(rows)
            self.assertEqual({r[0] for r in rows.values()}, {str(c)})  # only chromosome c
            ref_c = {rs: r for rs, r in ref.items() if r[0] == str(c)}
            all_c = {rs: r for rs, r in all_rows.items() if r[0] == str(c)}
            self.assert_rows_equal(header, ref_c, h, rows, COLS)
            self.assert_rows_equal(all_header, all_c, h, rows, COLS)

    def test_annotation_file_not_needed(self):
        self.gemma(['-bfile', 'd', '-gk', '1', '-loco', '2'], 'k2')
        p = self.gemma(['-bfile', 'd', '-k', 'output/k2.cXX.txt', '-lmm', '1', '-loco', '2'],
                       'l2', check=False)
        self.assertEqual(p.returncode, 0, p.stdout[-2000:])


if __name__ == '__main__':
    unittest.main()
