"""Phase 2 error messages (#262, #279, #282 and parser errors).

Every input error stops GEMMA with exit status 1 (v0.98.5: SIGINT, i.e. 130 / -2 from a
shell or subprocess) and one consistent "ERROR:" prefix; parser errors name the file,
the line and the field, say what was expected and how to fix it.
"""
import random
import unittest

from regress import GemmaTest, bimbam_fixture


def make_fileset(test, prefix, n=20, m=10):
    """Minimal PLINK fileset (one phenotype column in the .fam)."""
    r = random.Random(3)
    bed = bytearray([0x6C, 0x1B, 0x01])
    code = {0: 3, 1: 2, 2: 0}
    bim = []
    for j in range(m):
        bim.append('1\trs%d\t0\t%d\tA\tG\n' % (j + 1, 1000 * (j + 1)))
        g = [(r.random() < 0.3) + (r.random() < 0.3) for _ in range(n)]
        for i in range(0, n, 4):
            b = 0
            for k, x in enumerate(g[i:i + 4]):
                b |= code[x] << (2 * k)
            bed.append(b)
    test.write(prefix + '.bim', ''.join(bim))
    with open(test.path(prefix + '.bed'), 'wb') as f:
        f.write(bytes(bed))
    test.write(prefix + '.fam', ''.join('f%d i%d 0 0 1 %.4f\n' % (i + 1, i + 1, r.gauss(0, 1))
                                        for i in range(n)))


class ErrorMessages(GemmaTest):
    def fixture(self):
        geno, pheno, anno, cvt = bimbam_fixture(n=30, m=24)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.write('c.txt', cvt)
        return geno, pheno

    def fails(self, args, out, *expected):
        p = self.gemma(args, out, check=False)
        self.assertEqual(p.returncode, 1, p.stdout[-2000:])
        self.assertIn('ERROR: ', p.stdout)
        self.assertNotIn('Enforce failed', p.stdout)
        for e in expected:
            self.assertIn(e, p.stdout)
        return p

    def test_geno_line_too_short_282(self):
        geno, _ = self.fixture()
        lines = geno.splitlines()
        lines[2] = lines[2].rsplit(',', 1)[0]          # line 3: one genotype missing
        self.write('g.txt', '\n'.join(lines) + '\n')
        self.fails(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lm', '1'], 'a',
                   'g.txt', 'line 3', '29 genotype', '30 individuals')

    def test_geno_line_without_alleles(self):
        geno, _ = self.fixture()
        lines = geno.splitlines()
        lines[1] = 'rs2'
        self.write('g.txt', '\n'.join(lines) + '\n')
        self.fails(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lm', '1'], 'b',
                   'g.txt', 'line 2', 'allele')

    def test_fam_phenotype_column_279(self):
        # #279: a loop over -n 1..24 with -bfile; the .fam has one phenotype column
        make_fileset(self, 'd')
        self.fails(['-bfile', 'd', '-n', '2', '-lm', '1'], 'c',
                   'd.fam', 'line 1', '-n 2', 'column 6')

    def test_pheno_column(self):
        self.fixture()
        self.fails(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-n', '2', '-lm', '1'], 'f',
                   'p.txt', 'line 1', '-n 2', 'column')

    def test_no_analysable_individuals_262(self):
        self.fixture()
        self.write('p.txt', 'NA\n' * 30)
        self.fails(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lm', '1'], 'd',
                   'no individual', 'phenotype')

    def test_missing_kinship_file(self):
        self.fixture()
        self.fails(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-k', 'nope.txt',
                    '-lmm', '1'], 'e', "cannot open file 'nope.txt'", 'No such file')


if __name__ == '__main__':
    unittest.main()
