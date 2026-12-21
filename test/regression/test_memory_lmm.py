"""LMM / mvLMM memory (v08 task 1); default outputs byte-identical.

1. The genotype blocks (X and UtX, n x block doubles each) are not larger than the number
   of tested SNPs: v0.98.5-v07 always allocated 20,000 columns.
2. BIMBAM text is read and converted in small sub-blocks into the same 20,000-SNP block,
   so peak memory does not depend on the length of the genotype tokens (v07 held the raw
   lines of a whole block; mvLMM two copies). Checked for LMM (mvLMM: same code shape,
   covered by the golden cases and the benchmark).
3. -mem-limit SIZE (bytes with suffix K/M/G, plain number = GB) sets the genotype block
   from a budget: block = floor((SIZE - 2 n^2 8) / (2 n 8)), at most 20,000 (n = analysed
   individuals; n^2 terms: K and U). The log records it (`genotype block`). Any block size
   gives byte-identical association output (the per-SNP tests and each column of UtX do
   not depend on the other columns of the block). Below the minimum: an error.
4. -kbin writes the relatedness matrix as a binary file (prefix.cXX.bin / .sXX.bin, exact
   doubles, lower triangle) instead of text; -k reads either format (detected from the
   file's first bytes). Text stays the default. Results with a binary K equal those with
   the text K within the text's 10 significant digits.
"""
import math
import os
import random
import struct
import subprocess
import unittest

from regress import GEMMA, GemmaTest, bimbam_fixture
from test_308_failed_fit import make_fileset


def write_bimbam(test, name, n, m, seed, fmt='%d'):
    r = random.Random(seed)
    with open(test.path(name), 'w') as f:
        for j in range(m):
            p = r.uniform(0.1, 0.5)
            f.write('rs%d, A, G, %s\n' % (j + 1, ', '.join(
                fmt % ((r.random() < p) + (r.random() < p)) for _ in range(n))))


def write_pheno(test, name, n, k=1, seed=7, geno=None):
    """k traits; with geno (a BIMBAM file of the test) each trait has a polygenic part
    from the first 500 SNPs (mvLMM fits on pure-noise traits, Vg ~ 0, are slow)."""
    r = random.Random(seed)
    g = [0.0] * n
    if geno:
        with open(test.path(geno)) as f:
            for j, ln in enumerate(f):
                if j == 500:
                    break
                b = r.gauss(0, 0.1)
                for i, v in enumerate(ln.split(',')[3:]):
                    g[i] += b * float(v)
    test.write(name, '\n'.join('\t'.join('%.4f' % (g[i] * (1 + 0.5 * t) + r.gauss(0, 1))
                                         for t in range(k)) for i in range(n)) + '\n')


class Memory(GemmaTest):
    def peak_mb(self, args, out):
        if 'ASAN_OPTIONS' in os.environ:  # the sanitizer gate sets it
            self.skipTest('peak RSS is not meaningful under AddressSanitizer')
        """Peak RSS (MB) of one GEMMA run, from wait4()."""
        p = subprocess.Popen([GEMMA] + args + ['-outdir', self.path('output'), '-o', out],
                             cwd=self.dir, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                             env=dict(os.environ, OPENBLAS_NUM_THREADS='1',
                                      OMP_NUM_THREADS='1'))
        _, status, ru = os.wait4(p.pid, 0)
        self.assertEqual(os.waitstatus_to_exitcode(status), 0, args)
        return ru.ru_maxrss / 1024.0

    def test_block_not_larger_than_tested_snps(self):
        n, m = 1500, 200
        write_bimbam(self, 'g.txt', n, m, 1)
        write_pheno(self, 'p.txt', n)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        mb = self.peak_mb(['-g', 'g.txt', '-p', 'p.txt', '-k', 'output/k.cXX.txt',
                           '-lmm', '4'], 'l')
        # K, U: 2 x 18 MB; 20,000-column X and UtX blocks would add 2 x 240 MB
        self.assertLess(mb, 3 * n * n * 8 / 2 ** 20 + 120, 'peak RSS %.0f MB' % mb)

    def test_text_not_buffered_per_block(self):
        n, m = 200, 20000
        long_fmt = '%d.0000000000000000000000'  # same values, 25 characters per token
        write_bimbam(self, 'short.txt', n, m, 2)
        write_bimbam(self, 'long.txt', n, m, 2, long_fmt)
        write_pheno(self, 'p.txt', n)
        self.gemma(['-g', 'short.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        # LMM only: mvLMM per-SNP fits on synthetic traits take up to 80 ms per SNP at
        # n = 200 (20,000 SNPs: minutes). mvLMM's sub-blocks are covered by the golden
        # cases (byte-identical) and its memory by the v08 benchmark (memory_v08.csv).
        for name, extra in (('lmm', ['-lmm', '4']),):
            res = {}
            for g in ('short', 'long'):
                res[g] = self.peak_mb(['-g', g + '.txt', '-p', 'p.txt', '-k',
                                       'output/k.cXX.txt'] + extra, name + g)
            self.assertEqual(self.output(name + 'short', '.assoc.txt'),
                             self.output(name + 'long', '.assoc.txt'))
            # the raw lines of a 20,000-SNP block are 100 MB longer for the long tokens
            self.assertLess(res['long'] - res['short'], 25,
                            '%s: peak RSS %.0f MB (long tokens) vs %.0f MB' %
                            (name, res['long'], res['short']))

    def expected_block(self, n, limit_bytes):
        return min(20000, (limit_bytes - 2 * n * n * 8) // (2 * n * 8))

    def test_mem_limit_block_identity_bimbam(self):
        n, m = 40, 300
        # seed 9: the 2-trait mvLMM fit works on this n = 40 fixture in release and in the
        # -Og sanitizer build (most seeds stop in LUDecomp in the -Og build, v07 too)
        geno, pheno, anno, cvt = bimbam_fixture(n=n, m=m, seed=9, n_pheno=2)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.write('c.txt', cvt)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        g = ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', 'c.txt']
        limit = 2 * n * n * 8 + 7 * 2 * n * 8 + 100  # a block of 7 SNPs
        self.assertEqual(self.expected_block(n, limit), 7)
        runs = [('l%s' % mode, ['-k', 'output/k.cXX.txt', '-lmm', mode]) for mode in '1234']
        runs += [('mv', ['-k', 'output/k.cXX.txt', '-n', '1', '2', '-lmm', '4']),
                 ('loco', ['-loco', 'all', '-lmm', '4'])]
        for name, args in runs:
            self.gemma(g + args, name + '_def')
            self.gemma(g + args + ['-mem-limit', '%d' % limit + 'B'], name + '_m7')
            self.assertEqual(self.output(name + '_def', '.assoc.txt'),
                             self.output(name + '_m7', '.assoc.txt'), name)
            self.assertEqual(self.log_value(name + '_m7', 'genotype block'), '7', name)
            self.assertEqual(self.log_value(name + '_def', 'genotype block'), '20000', name)

    def test_mem_limit_block_identity_plink(self):
        make_fileset(self, 'd')
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        n = int(self.log_value('k', 'number of analyzed individuals'))
        limit = 2 * n * n * 8 + 3 * 2 * n * 8
        for mode in '14':
            a = ['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', mode]
            self.gemma(a, 'p%s_def' % mode)
            self.gemma(a + ['-mem-limit', '%dB' % limit], 'p%s_m3' % mode)
            self.assertEqual(self.output('p%s_def' % mode, '.assoc.txt'),
                             self.output('p%s_m3' % mode, '.assoc.txt'))
            self.assertEqual(self.log_value('p%s_m3' % mode, 'genotype block'), '3')

    def test_mem_limit_units_and_errors(self):
        make_fileset(self, 'd')
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        a = ['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4']
        for v in ('2G', '2g', '2048M', '2'):
            self.gemma(a + ['-mem-limit', v], 'u')
            self.assertEqual(self.log_value('u', 'genotype block'), '20000', v)
        for v in ('0', 'x', '-1', '1Q', '10B'):
            p = self.gemma(a + ['-mem-limit', v], 'bad', check=False)
            self.assertEqual(p.returncode, 1, (v, p.stdout[-800:]))
            self.assertIn('-mem-limit', p.stdout, v)

    def read_text_matrix(self, name):
        with open(self.path('output/' + name)) as f:
            return [[float(x) for x in ln.split()] for ln in f]

    def read_bin_matrix(self, name):
        with open(self.path('output/' + name), 'rb') as f:
            data = f.read()
        self.assertEqual(data[:8], b'GEMMAKIN')
        version, flags, n = struct.unpack('<IIQ', data[8:24])
        self.assertEqual((version, flags), (1, 1))
        vals = struct.unpack('<%dd' % (n * (n + 1) // 2), data[24:])
        self.assertEqual(len(data), 24 + 8 * n * (n + 1) // 2)
        K = [[0.0] * n for _ in range(n)]
        k = 0
        for i in range(n):
            for j in range(i + 1):
                K[i][j] = K[j][i] = vals[k]
                k += 1
        return K

    def test_binary_kinship(self):
        geno, pheno, anno, cvt = bimbam_fixture(n=50, m=120, seed=9)
        self.write('g.txt', geno)
        # one individual without a phenotype: -k selects the analysed rows of K
        self.write('p.txt', pheno.replace(pheno.splitlines()[3] + '\n', 'NA\n', 1))
        g = ['-g', 'g.txt', '-p', 'p.txt']
        for gk, suf in (('1', 'cXX'), ('2', 'sXX')):
            self.gemma(g + ['-gk', gk], 'kt' + gk)
            self.gemma(g + ['-gk', gk, '-kbin'], 'kb' + gk)
            self.assertFalse(os.path.exists(self.path('output/kb%s.%s.txt' % (gk, suf))))
            T = self.read_text_matrix('kt%s.%s.txt' % (gk, suf))
            B = self.read_bin_matrix('kb%s.%s.bin' % (gk, suf))
            self.assertEqual(len(T), len(B))
            for i in range(len(T)):
                for j in range(len(T)):
                    self.assertLess(abs(T[i][j] - B[i][j]), 1e-9 * max(1.0, abs(B[i][j])))
        self.gemma(g + ['-k', 'output/kt1.cXX.txt', '-lmm', '4'], 'at')
        self.gemma(g + ['-k', 'output/kb1.cXX.bin', '-lmm', '4'], 'ab')
        ta, tb = self.output('at', '.assoc.txt'), self.output('ab', '.assoc.txt')
        ra, rb = ta.splitlines(), tb.splitlines()
        self.assertEqual(len(ra), len(rb))
        h = ra[0].split('\t')
        for la, lb in zip(ra[1:], rb[1:]):
            for c, x, y in zip(h, la.split('\t'), lb.split('\t')):
                if c in ('chr', 'rs', 'ps', 'n_miss', 'allele1', 'allele0', 'af'):
                    self.assertEqual(x, y)
                else:
                    self.assertTrue(math.isclose(float(x), float(y), rel_tol=1e-5,
                                                 abs_tol=1e-8), (c, x, y))

    def test_binary_kinship_wrong_size(self):
        geno, pheno, _, _ = bimbam_fixture(n=50, m=60, seed=3)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1', '-kbin'], 'kb')
        with open(self.path('output/kb.cXX.bin'), 'rb') as f:
            data = f.read()
        with open(self.path('short.bin'), 'wb') as f:
            f.write(data[:-8])
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-k', 'short.bin', '-lmm', '4'], 's',
                       check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn('short.bin', p.stdout)
        # 49 analysed individuals' phenotypes but a 50 x 50 matrix is fine; a 50 x 50
        # matrix with 51 individuals is not
        self.write('p51.txt', pheno + '0.5\n')
        self.write('g51.txt', '\n'.join(l + ', 1' for l in geno.splitlines()) + '\n')
        p = self.gemma(['-g', 'g51.txt', '-p', 'p51.txt', '-k', 'output/kb.cXX.bin', '-lmm',
                        '4'], 's51', check=False)
        self.assertNotEqual(p.returncode, 0)


if __name__ == '__main__':
    unittest.main()
