"""#309: safe_sqrt returned sqrt(|d|) for every negative d, so a negative variance
was printed as an ordinary standard error (se(pve) = 3.52934 for pve = 3.9e-06 in the
issue's example, where -1/LogRL_dev2 < 0 because lambda is at its lower bound).
Expected: nan, and a warning in the log.  Fixture: make_fileset.py d 50 400 2.
"""
import math
import random
import unittest

from regress import GemmaTest


def make_fileset(test, prefix, n, m, seed):
    r = random.Random(seed)
    test.write(prefix + '.fam', ''.join('f%d i%d 0 0 1 %.4f\n' % (i + 1, i + 1, r.gauss(0, 1))
                                        for i in range(n)))
    bed = bytearray([0x6C, 0x1B, 0x01])
    code = {0: 3, 1: 2, 2: 0}
    bim = []
    for j in range(m):
        bim.append('1\trs%d\t0\t%d\tA\tG\n' % (j + 1, 1000 * (j + 1)))
        p = r.uniform(0.1, 0.5)
        g = [(r.random() < p) + (r.random() < p) for _ in range(n)]
        for i in range(0, n, 4):
            b = 0
            for k, x in enumerate(g[i:i + 4]):
                b |= code[x] << (2 * k)
            bed.append(b)
    test.write(prefix + '.bim', ''.join(bim))
    with open(test.path(prefix + '.bed'), 'wb') as f:
        f.write(bytes(bed))


class SafeSqrt(GemmaTest):
    def test_negative_variance_gives_nan(self):
        make_fileset(self, 'd', 50, 400, 2)
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '1'], 'a')
        pve = float(self.log_value('a', 'pve estimate in the null model'))
        self.assertLess(pve, 1e-4)
        se = self.log_value('a', 'se(pve) in the null model')
        self.assertTrue(math.isnan(float(se)), 'se(pve) = %s' % se)
        self.assertIn('square root of a negative', self.output('a', '.log.txt'))


if __name__ == '__main__':
    unittest.main()
