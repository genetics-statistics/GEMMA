"""N2 (found by AddressSanitizer, v02): a -gxe (or -w) file with fewer rows than the
phenotype file was read past the end of its vector in PARAM::ProcessCvtPhen and
PARAM::CheckData (heap-buffer-overflow; undefined values decide which individuals are
analysed).  Expected: no out-of-range read; a short file is still rejected, exit 1 (v03: with the N3 error
naming the file and both row counts; v0.98.5: "number of rows in the gxe file do not
match").  The out-of-range read itself is
only visible to AddressSanitizer (job v02_sanitize2), so on v0.98.5 this test passes:
it locks the behaviour that the fix must keep.
"""
import unittest

from regress import GemmaTest, bimbam_fixture


class GxeLength(GemmaTest):
    def setUp(self):
        super().setUp()
        geno, pheno, anno, _ = bimbam_fixture(n=40, m=12, seed=21)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')

    def test_short_gxe_file(self):
        self.write('env.txt', '\n'.join(str(i % 2) for i in range(30)) + '\n')
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-k', 'output/k.cXX.txt',
                        '-gxe', 'env.txt', '-lmm', '1'], 'short', check=False)
        self.assertEqual(p.returncode, 1, p.stdout[-1500:])
        self.assertTrue('number of rows in the gxe file do not match' in p.stdout or
                        ('ERROR' in p.stdout and 'env.txt' in p.stdout), p.stdout[-1500:])

    def test_full_gxe_file(self):
        self.write('env.txt', '\n'.join(str(i % 2) for i in range(40)) + '\n')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-k', 'output/k.cXX.txt',
                    '-gxe', 'env.txt', '-lmm', '1'], 'full')


if __name__ == '__main__':
    unittest.main()
