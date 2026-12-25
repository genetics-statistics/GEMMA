"""A PLINK .bed file whose size does not match its .bim and .fam (v11, found while checking
#266 against 1.0.0).

A .bed in SNP-major mode is 3 magic bytes (0x6c 0x1b 0x01) followed by one row of
ceil(n_individuals / 4) bytes per SNP of the .bim. 1.0.0 (and 0.98.5) read the rows without
checking: a truncated file (an interrupted copy or conversion) gave silent wrong results
with exit status 0. SNPs past the end of the file were counted as "minor allele frequency
below -maf", or, beyond the first 20,000-SNP block, were analysed with the genotypes left
over from the previous block. Now GEMMA stops with an ERROR that names the file and both
sizes, before any analysis. A file in the old individual-major mode (third byte 0) or
without the magic bytes is rejected too.
"""
import os
import shutil
import unittest

from regress import ROOT, GemmaTest

EX = os.path.join(ROOT, 'example', 'mouse_hs1940')


class BedSize(GemmaTest):
    def setUp(self):
        super().setUp()
        for ext in ('.bim', '.fam'):
            shutil.copy(EX + ext, self.path('t' + ext))
        with open(EX + '.bed', 'rb') as f:
            self.bed = f.read()
        with open(EX + '.bim') as f:
            self.n_snp = sum(1 for _ in f)
        with open(EX + '.fam') as f:
            n_ind = sum(1 for _ in f)
        self.row = (n_ind + 3) // 4
        self.assertEqual(len(self.bed), 3 + self.n_snp * self.row)  # the fixture is consistent

    def run_bed(self, data, args, out):
        with open(self.path('t.bed'), 'wb') as f:
            f.write(data)
        return self.gemma(['-bfile', 't'] + args, out, check=False)

    def stops(self, p, *words):
        self.assertEqual(p.returncode, 1, p.stdout[-1500:])
        self.assertIn('ERROR', p.stdout)
        self.assertIn('t.bed', p.stdout)
        for w in words:
            self.assertIn(w, p.stdout)
        self.assertFalse(os.path.exists(self.path('output/x.assoc.txt')))

    def test_truncated_stops(self):
        cut = self.bed[:3 + 10000 * self.row]
        for args in (['-lm', '1'], ['-gk', '1']):
            p = self.run_bed(cut, args, 'x')
            self.stops(p, '{:,}'.format(len(cut)), '{:,}'.format(len(self.bed)),
                       '{:,}'.format(self.n_snp))

    def test_longer_file_stops(self):
        p = self.run_bed(self.bed + b'\x00' * self.row, ['-lm', '1'], 'x')
        self.stops(p, '{:,}'.format(len(self.bed) + self.row), '{:,}'.format(len(self.bed)))

    def test_individual_major_stops(self):
        p = self.run_bed(self.bed[:2] + b'\x00' + self.bed[3:], ['-lm', '1'], 'x')
        self.stops(p, 'SNP-major')

    def test_no_magic_stops(self):
        p = self.run_bed(b'\x00\x00\x00' + self.bed[3:], ['-lm', '1'], 'x')
        self.stops(p, 'magic')

    def test_consistent_file_runs(self):
        p = self.run_bed(self.bed, ['-lm', '1'], 'ok')
        self.assertEqual(p.returncode, 0, p.stdout[-1500:])
        self.assertEqual(len(self.output('ok', '.assoc.txt').splitlines()) - 1,
                         int(self.log_value('ok', 'number of analyzed SNPs/var')))


if __name__ == '__main__':
    unittest.main()
