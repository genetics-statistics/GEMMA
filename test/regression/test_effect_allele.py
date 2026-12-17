"""#240, #235, #248: beta is the effect per copy of allele1 (BIMBAM column 2, PLINK .bim
column 5), whatever its frequency.  GEMMA does not recode alleles, so a SNP whose
allele1 is the major allele gets the opposite sign from one coded the other way round.
GEMMA now counts these SNPs (log line) and warns when there are any.  The coding and
every result stay as they were.
"""
import random
import unittest

from regress import GemmaTest

N = 40


def make_fileset(test, prefix, freqs):
    """PLINK fileset; SNP j has allele1 (A) frequency freqs[j]."""
    r = random.Random(11)
    bed = bytearray([0x6C, 0x1B, 0x01])
    code = {0: 3, 1: 2, 2: 0}      # genotype = copies of allele1 (bim column 5)
    bim = []
    for j, p in enumerate(freqs):
        bim.append('1\trs%d\t0\t%d\tA\tG\n' % (j + 1, 1000 * (j + 1)))
        g = [(r.random() < p) + (r.random() < p) for _ in range(N)]
        g[0], g[1] = 0, 2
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


class EffectAllele(GemmaTest):
    KEY = 'analyzed SNPs with allele1 frequency above 0.5'

    def test_major_allele1_is_counted_with_a_note(self):
        # v04: a one-line NOTE with the count instead of a per-run WARNING
        make_fileset(self, 'd', [0.2] * 6 + [0.85] * 3)
        p = self.gemma(['-bfile', 'd', '-lm', '1'], 'a')
        self.assertEqual(self.log_value('a', self.KEY), '3')
        notes = [ln for ln in p.stdout.splitlines() if ln.startswith('**** NOTE:')]
        self.assertEqual(len(notes), 1, p.stdout)
        self.assertIn('3 analyzed SNP(s)', notes[0])
        self.assertIn('allele1', notes[0])
        self.assertNotIn('WARNING', p.stdout)
        # the af column is the allele1 frequency, unchanged
        rows = [ln.split('\t') for ln in self.output('a', '.assoc.txt').splitlines()]
        i = rows[0].index('af')
        self.assertEqual(sum(float(r[i]) > 0.5 for r in rows[1:]), 3)

    def test_no_warning_when_allele1_is_minor(self):
        make_fileset(self, 'd', [0.2] * 6)
        p = self.gemma(['-bfile', 'd', '-lm', '1'], 'b')
        self.assertEqual(self.log_value('b', self.KEY), '0')
        self.assertNotIn('WARNING', p.stdout)
        self.assertNotIn('NOTE', p.stdout)


if __name__ == '__main__':
    unittest.main()
