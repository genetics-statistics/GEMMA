"""#141: genotype files with empty or NaN columns.

v0.98.5 read a "NaN" genotype as a number: -gk wrote a kinship matrix full of nan and
-lmm finished with status 0, -lm aborted in GSL.  A line with too few genotypes
stopped with "To many individuals/strains/genometypes in pheno file".  Expected: a
clear error naming the SNP, the individual and the token, for every mode.
"""
import unittest

from regress import GemmaTest, bimbam_fixture

MODES = [['-gk', '1'], ['-lm', '1'], ['-k', 'k.txt', '-lmm', '4']]


class GenotypeTokens(GemmaTest):
    def setUp(self):
        super().setUp()
        geno, pheno, anno, _ = bimbam_fixture(n=20, m=10, seed=2)
        self.lines = geno.splitlines()
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        with open(self.path('output/k.cXX.txt')) as f:
            self.write('k.txt', f.read())

    def check(self, lines, expect):
        self.write('bad.txt', '\n'.join(lines) + '\n')
        for mode in MODES:
            p = self.gemma(['-g', 'bad.txt', '-p', 'p.txt', '-a', 'a.txt'] + mode, 'bad',
                           check=False)
            self.assertNotEqual(p.returncode, 0, '%s: exit 0\n%s' % (mode, p.stdout[-800:]))
            self.assertGreater(p.returncode, 0, '%s: killed by signal %d' % (mode, -p.returncode))
            self.assertIn(expect, p.stdout, '%s:\n%s' % (mode, p.stdout[-800:]))
            # Phase 2 error style: one "ERROR:" line, no "**** FAILED:" (v04)
            self.assertIn('ERROR: ', p.stdout, '%s:\n%s' % (mode, p.stdout[-800:]))
            self.assertNotIn('**** FAILED', p.stdout, '%s:\n%s' % (mode, p.stdout[-800:]))

    def test_nan_token(self):
        lines = list(self.lines)
        toks = lines[3].split(', ')
        toks[-2] = 'NaN'                      # rs4, individual 19
        lines[3] = ', '.join(toks)
        self.check(lines, "invalid genotype 'NaN' for SNP rs4, individual 19")

    def test_empty_columns(self):
        lines = [', '.join(ln.split(', ')[:-2] + ['', '']) for ln in self.lines]
        self.check(lines, 'too few genotypes for SNP rs1')


if __name__ == '__main__':
    unittest.main()
