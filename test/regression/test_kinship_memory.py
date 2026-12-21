"""Kinship memory and parsing (v05).

v0.98.5 copied every BIMBAM genotype token with strndup and never freed it
(tokenize_whitespace in BimbamKin), so -gk used about 30 bytes per genotype on top of
the n x n matrix and the 20,000-SNP block (3.3 GB for n = 1000, p = 100,000). Peak
memory must not grow with the number of SNPs once the block is full, and the relatedness
matrix must stay bit-identical (same parsing with strtod, same block order) for BIMBAM
and PLINK input.
"""
import os
import random
import resource
import subprocess
import unittest

from regress import GEMMA, GemmaTest

N = 200


def write_bimbam(test, name, m, seed):
    r = random.Random(seed)
    with open(test.path(name), 'w') as f:
        for j in range(m):
            p = r.uniform(0.1, 0.5)
            f.write('rs%d, A, G, %s\n' % (j + 1, ', '.join(
                str((r.random() < p) + (r.random() < p)) for _ in range(N))))


class KinshipMemory(GemmaTest):
    def peak_mb(self, args, out):
        """Peak RSS (MB) of one GEMMA run, from wait4()."""
        if 'ASAN_OPTIONS' in os.environ:  # the sanitizer gate sets it
            self.skipTest('peak RSS is not meaningful under AddressSanitizer')
        p = subprocess.Popen([GEMMA] + args + ['-outdir', self.path('output'), '-o', out],
                             cwd=self.dir, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                             env=dict(os.environ, OPENBLAS_NUM_THREADS='1'))
        _, status, ru = os.wait4(p.pid, 0)
        self.assertEqual(os.waitstatus_to_exitcode(status), 0, args)
        return ru.ru_maxrss / 1024.0

    def test_memory_does_not_grow_with_snps(self):
        self.write('p.txt', '\n'.join('%.3f' % random.Random(i).gauss(0, 1)
                                      for i in range(N)) + '\n')
        # 30,000 SNPs fill the 20,000-SNP block once; 60,000 SNPs only add data
        write_bimbam(self, 'g30.txt', 30000, 1)
        write_bimbam(self, 'g60.txt', 60000, 2)
        m30 = self.peak_mb(['-g', 'g30.txt', '-p', 'p.txt', '-gk', '1'], 'k30')
        m60 = self.peak_mb(['-g', 'g60.txt', '-p', 'p.txt', '-gk', '1'], 'k60')
        # the leak was ~30 bytes x 200 x 30,000 = 180 MB for the extra 30,000 SNPs
        self.assertLess(m60 - m30, 40, 'peak RSS %.0f MB vs %.0f MB' % (m60, m30))


if __name__ == '__main__':
    unittest.main()
