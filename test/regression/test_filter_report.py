"""#278, #266, #234, #267: report how many SNPs each filter removed, per chromosome,
on screen and in the log.  v0.98.5 only printed the total and the analysed count, so a
whole chromosome could disappear (#267) without saying why.

Fixture: a PLINK fileset, 40 individuals, SNPs on chromosomes 1, lg02 and X:
  chr 1:    8 ordinary SNPs, 2 with half the genotypes missing   (-miss)
  chr lg02: 3 ordinary SNPs, 2 with two copies of the minor allele (-maf 0.05)
  chr X:    2 ordinary SNPs, 1 monomorphic SNP (MAF 0, so -maf removes it first unless
            -maf 0) and 1 SNP with every individual heterozygous (one genotype class)
"""
import random
import unittest

from regress import GemmaTest

N = 40


def make_fileset(test, prefix):
    r = random.Random(7)
    snps = []  # (chr, kind)
    snps += [('1', 'ok')] * 8 + [('1', 'miss')] * 2
    snps += [('lg02', 'ok')] * 3 + [('lg02', 'rare')] * 2
    snps += [('X', 'ok')] * 2 + [('X', 'mono'), ('X', 'het')]
    bed = bytearray([0x6C, 0x1B, 0x01])
    code = {0: 3, 1: 2, 2: 0, None: 1}
    bim = []
    for j, (chrom, kind) in enumerate(snps):
        bim.append('%s\trs%d\t0\t%d\tA\tG\n' % (chrom, j + 1, 1000 * (j + 1)))
        if kind == 'ok':
            g = [(r.random() < 0.3) + (r.random() < 0.3) for _ in range(N)]
            g[0], g[1] = 0, 2                       # never monomorphic
        elif kind == 'miss':
            g = [None if i % 2 else (r.random() < 0.3) + (r.random() < 0.3) for i in range(N)]
            g[0], g[2] = 0, 2
        elif kind == 'rare':
            g = [0] * N
            g[3], g[4] = 1, 1                       # MAF = 2 / 80 = 0.025
        elif kind == 'het':
            g = [1] * N
        else:
            g = [0] * N
        for i in range(0, N, 4):
            b = 0
            for k, x in enumerate(g[i:i + 4]):
                b |= code[x] << (2 * k)
            bed.append(b)
    test.write(prefix + '.bim', ''.join(bim))
    with open(test.path(prefix + '.bed'), 'wb') as f:
        f.write(bytes(bed))
    test.write(prefix + '.fam', ''.join('f%d i%d 0 0 1 %.4f\n' % (i + 1, i + 1, r.gauss(0, 1))
                                        for i in range(N)))


class FilterReport(GemmaTest):
    def setUp(self):
        super().setUp()
        make_fileset(self, 'd')

    def test_counts_per_filter_and_chromosome(self):
        p = self.gemma(['-bfile', 'd', '-lm', '1', '-maf', '0.05'], 'a')
        self.assertIn('## SNPs removed by each filter', p.stdout)
        expect = {
            'not in the -snps list': '0',
            'missingness above -miss 0.05': '2',
            'minor allele frequency below -maf 0.05': '3',
            'monomorphic': '1',
            'analyzed after filtering': '13',
            # total, -snps, -miss, -maf, monomorphic, -hwe, -r2, analyzed
            'chr 1': '10 0 2 0 0 0 0 8',
            'chr lg02': '5 0 0 2 0 0 0 3',
            'chr X': '4 0 0 1 1 0 0 2',
        }
        for key, value in expect.items():
            self.assertEqual(self.log_value('a', key), value, key)
            self.assertIn('%s = %s' % (key, value), p.stdout)
        # the analysed count agrees with the existing log line
        self.assertEqual(self.log_value('a', 'number of analyzed SNPs/var'), '13')

    def test_filters_switched_off(self):
        # -miss 1 and -maf 0 keep the missing and rare SNPs; monomorphic SNPs still go
        self.gemma(['-bfile', 'd', '-lm', '1', '-miss', '1', '-maf', '0'], 'b')
        self.assertEqual(self.log_value('b', 'missingness above -miss 1'), '0')
        self.assertEqual(self.log_value('b', 'minor allele frequency below -maf 0'), '0')
        self.assertEqual(self.log_value('b', 'monomorphic'), '2')
        self.assertEqual(self.log_value('b', 'analyzed after filtering'), '17')

    def test_snps_list(self):
        self.write('keep.txt', 'rs1\nrs2\nrs11\n')
        self.gemma(['-bfile', 'd', '-lm', '1', '-snps', 'keep.txt'], 'c')
        self.assertEqual(self.log_value('c', 'not in the -snps list'), '16')
        self.assertEqual(self.log_value('c', 'analyzed after filtering'), '3')
        self.assertEqual(self.log_value('c', 'chr X'), '4 4 0 0 0 0 0 0')


if __name__ == '__main__':
    unittest.main()
