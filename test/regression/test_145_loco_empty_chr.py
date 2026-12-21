"""#145: -loco <chr> for a chromosome without tested SNPs stops with a clear ERROR
(decision 4 of 2026-12-20).

v0.98.5: the SNP set of chromosome <chr> is empty, which GEMMA reads as "no subset", so
the relatedness matrix and the association test silently use every SNP. Now both steps
(-gk and -lmm) stop with an ERROR naming the chromosome: one that is absent, and one whose
only SNP is filtered out (monomorphic). -loco all keeps skipping such chromosomes.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_loco_all as la  # noqa: E402


class LocoEmptyChr(la.LocoFixture):
    def assert_error(self, args, chrom):
        p = self.gemma(args, 'e', check=False)
        self.assertNotEqual(p.returncode, 0, p.stdout[-1500:])
        self.assertIn('ERROR', p.stdout)
        self.assertIn('-loco %s' % chrom, p.stdout)
        self.assertIn('no tested SNPs', p.stdout)

    def test_bimbam(self):
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        for chrom in ('4', '9'):  # 4: only a monomorphic SNP; 9: not in the annotation
            base = ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-loco', chrom]
            self.assert_error(base + ['-gk', '1'], chrom)
            self.assert_error(base + ['-k', 'output/k.cXX.txt', '-lmm', '4'], chrom)

    def test_plink(self):
        self.write_plink('d')
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        self.assert_error(['-bfile', 'd', '-loco', '9', '-gk', '1'], '9')
        self.assert_error(['-bfile', 'd', '-loco', '9', '-k', 'output/k.cXX.txt',
                           '-lmm', '4'], '9')

    def test_existing_chromosome_still_runs(self):
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-loco', '2', '-gk', '1'],
                   'k2')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-loco', '2', '-k',
                    'output/k2.cXX.txt', '-lmm', '4'], 'l2')


if __name__ == '__main__':
    unittest.main()
