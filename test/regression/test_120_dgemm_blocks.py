"""#120: BLAS takes 32-bit int dimensions, so large products (e.g. 6000 individuals x
560K SNPs) overflowed or were refused (check_int_mult_overflow on M*K).  GEMMA now
splits every dgemm into blocks whose sides fit (default 46340, so even products of two
sides fit in an int).  The environment variable GEMMA_DGEMM_BLOCK forces a smaller
block, so the split path can be tested on small data: results must match the unsplit
run within the golden tolerance (summation over K blocks changes rounding only).
"""
import os
import sys
import unittest

from regress import GemmaTest, bimbam_fixture, ROOT

sys.path.insert(0, os.path.join(ROOT, 'test', 'golden'))
import compare  # noqa: E402


class DgemmBlocks(GemmaTest):
    def test_forced_small_blocks_match(self):
        geno, pheno, anno, cvt = bimbam_fixture(n=50, m=40, seed=12)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.write('c.txt', cvt)
        args = {'kin': ['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'],
                'lmm': ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', 'c.txt',
                        '-k', 'output/kin_ref.cXX.txt', '-lmm', '4']}
        self.gemma(args['kin'], 'kin_ref')
        self.gemma(args['lmm'], 'lmm_ref')
        p = self.gemma(args['kin'], 'kin_blk', env={'GEMMA_DGEMM_BLOCK': '7'})
        self.assertIn('GEMMA_DGEMM_BLOCK', p.stdout)
        self.gemma(args['lmm'], 'lmm_blk', env={'GEMMA_DGEMM_BLOCK': '7'})
        for ref, new in (('kin_ref.cXX.txt', 'kin_blk.cXX.txt'),
                         ('lmm_ref.assoc.txt', 'lmm_blk.assoc.txt')):
            errors = []
            compare.compare_files(self.path('output/' + ref), self.path('output/' + new), errors)
            self.assertEqual(errors, [], new)


if __name__ == '__main__':
    unittest.main()
