"""#308 (and #280): when the REML fit of a SNP fails (log-likelihood nan), its row
must not carry values over from the SNP before it.  PLINK input (-bfile) wrote the
previous SNP's p_wald (-lmm 4) or beta/se (-lmm 1); BIMBAM input computed a Wald test
at lambda = nan, and GSL >= 2.8 aborts on the resulting nan F statistic (N1).
Expected: beta, se, l_remle and p_wald are nan; the other tests are unaffected; the
same SNP analysed alone gives the same row; BIMBAM and PLINK agree.
Since #273 (Brent fallback when the Newton refinement cycles) rs1955 gets a REML fit;
the tests accept either outcome but never values of the SNP before it.

Fixture: the fileset of the issue (make_fileset.py d 40 3000 10); rs1955 is the SNP
whose REML fit fails.
"""
import math
import random
import unittest

from regress import GemmaTest

N, M, SEED, BAD, PREV = 40, 3000, 10, 'rs1955', 'rs1954'


def make_fileset(test, prefix):
    """Writes PREFIX.bed/.bim/.fam as in #308; returns (genotypes per SNP, phenotypes)."""
    r = random.Random(SEED)
    pheno = ['%.4f' % r.gauss(0, 1) for _ in range(N)]
    test.write(prefix + '.fam', ''.join('f%d i%d 0 0 1 %s\n' % (i + 1, i + 1, pheno[i])
                                        for i in range(N)))
    bed = bytearray([0x6C, 0x1B, 0x01])
    code = {0: 3, 1: 2, 2: 0}
    bim, geno = [], []
    for j in range(M):
        bim.append('1\trs%d\t0\t%d\tA\tG\n' % (j + 1, 1000 * (j + 1)))
        p = r.uniform(0.1, 0.5)
        g = [(r.random() < p) + (r.random() < p) for _ in range(N)]
        geno.append(g)
        for i in range(0, N, 4):
            b = 0
            for k, x in enumerate(g[i:i + 4]):
                b |= code[x] << (2 * k)
            bed.append(b)
    test.write(prefix + '.bim', ''.join(bim))
    with open(test.path(prefix + '.bed'), 'wb') as f:
        f.write(bytes(bed))
    return geno, pheno


def rows(text):
    lines = [ln.split('\t') for ln in text.splitlines()]
    return {r[1]: dict(zip(lines[0], r)) for r in lines[1:]}


def isnan(tok):
    return math.isnan(float(tok))


class FailedFit(GemmaTest):
    def setUp(self):
        super().setUp()
        self.geno, self.pheno = make_fileset(self, 'd')
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')

    def check_failed_or_own(self, bad, prev, cols):
        """Either the REML fit failed (all of cols nan) or it is the SNP's own fit:
        never a mixture, never the previous SNP's values."""
        nan = [isnan(bad[c]) for c in cols]
        self.assertTrue(all(nan) or not any(nan), '%s: %s' % (BAD, {c: bad[c] for c in cols}))
        for c in ('beta', 'se', 'p_wald'):
            self.assertNotEqual(bad[c], prev[c], '%s %s carried over from %s' % (BAD, c, PREV))

    def test_plink_lmm4(self):
        self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4'], 'a')
        r = rows(self.output('a', '.assoc.txt'))
        bad, prev = r[BAD], r[PREV]
        self.check_failed_or_own(bad, prev, ('beta', 'se', 'l_remle', 'p_wald'))
        for c in ('l_mle', 'p_lrt', 'p_score'):
            self.assertFalse(isnan(bad[c]), '%s %s = %s' % (BAD, c, bad[c]))
        self.assertFalse(isnan(prev['p_wald']))

    def test_plink_lmm1(self):
        self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '1'], 'b')
        r = rows(self.output('b', '.assoc.txt'))
        self.check_failed_or_own(r[BAD], r[PREV], ('beta', 'se', 'l_remle', 'p_wald'))

    def test_alone_equals_in_run(self):
        self.write('one.txt', BAD + '\n')
        self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4'], 'a')
        self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4',
                    '-snps', 'one.txt'], 'c')
        self.assertEqual(rows(self.output('a', '.assoc.txt'))[BAD],
                         rows(self.output('c', '.assoc.txt'))[BAD])

    def test_bimbam_agrees_with_plink(self):
        # BIMBAM genotypes count the first allele, as GEMMA does for .bed (A1 = A)
        self.write('g.txt', ''.join('rs%d, A, G, %s\n' % (j + 1, ', '.join(str(2 - x) for x in g))
                                    for j, g in enumerate(self.geno)))
        self.write('p.txt', '\n'.join(self.pheno) + '\n')
        self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4'], 'a')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-k', 'output/k.cXX.txt', '-lmm', '4'], 'g')
        rp, rg = rows(self.output('a', '.assoc.txt')), rows(self.output('g', '.assoc.txt'))
        for rs in (PREV, BAD, 'rs1956'):
            # lambda itself is not compared: near l_max the likelihood is flat in lambda,
            # so tiny input differences move its root (p-values agree)
            for c in ('beta', 'se', 'p_wald', 'p_lrt', 'p_score'):
                a, b = float(rp[rs][c]), float(rg[rs][c])
                if math.isnan(a) or math.isnan(b):
                    self.assertTrue(math.isnan(a) and math.isnan(b), '%s %s: %s vs %s' % (rs, c, a, b))
                else:
                    self.assertAlmostEqual(abs(a), abs(b), delta=1e-5 * abs(a) + 1e-12,
                                           msg='%s %s' % (rs, c))


if __name__ == '__main__':
    unittest.main()
