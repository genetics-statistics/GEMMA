"""#241, #261: -gxe with BIMBAM genotypes read the (empty) gene-expression file name
instead of the genotype file, so the run printed "error reading genotype file" and
wrote no results.  The same data in PLINK format must give the same p-values (they do
not depend on which allele is counted: the environment main effect is in the model).
"""
import unittest

from regress import GemmaTest, bimbam_fixture


def write_plink(test, geno_text, pheno_text, prefix):
    code = {'0': 0b11, '1': 0b10, '2': 0b00, 'NA': 0b01}
    bim, bed = [], bytearray(b'\x6c\x1b\x01')
    for j, ln in enumerate(geno_text.splitlines()):
        toks = [x.strip() for x in ln.split(',')]
        bim.append('1\t%s\t0\t%d\t%s\t%s' % (toks[0], 1000 * (j + 1), toks[1], toks[2]))
        g = toks[3:]
        for k in range(0, len(g), 4):
            byte = 0
            for i, v in enumerate(g[k:k + 4]):
                byte |= code[v] << (2 * i)
            bed.append(byte)
    with open(test.path(prefix + '.bed'), 'wb') as f:
        f.write(bytes(bed))
    test.write(prefix + '.bim', '\n'.join(bim) + '\n')
    test.write(prefix + '.fam', '\n'.join('f%d\ti%d\t0\t0\t0\t%s' % (i, i, v) for i, v in
                                          enumerate(pheno_text.splitlines())) + '\n')


def column(text, name):
    rows = [ln.split('\t') for ln in text.splitlines()]
    i = rows[0].index(name)
    return [r[1] for r in rows[1:]], [float(r[i]) for r in rows[1:]]


class GxeBimbam(GemmaTest):
    def test_bimbam_gxe_matches_plink(self):
        geno, pheno, anno, _ = bimbam_fixture(n=40, m=20, seed=5)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.write('env.txt', '\n'.join(str(i % 2) for i in range(40)) + '\n')
        write_plink(self, geno, pheno, 'pl')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'kin')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-k', 'output/kin.cXX.txt',
                    '-gxe', 'env.txt', '-lmm', '1'], 'bimbam')
        self.gemma(['-bfile', 'pl', '-k', 'output/kin.cXX.txt', '-gxe', 'env.txt',
                    '-lmm', '1'], 'plink')
        rs_b, p_b = column(self.output('bimbam', '.assoc.txt'), 'p_wald')
        rs_p, p_p = column(self.output('plink', '.assoc.txt'), 'p_wald')
        self.assertEqual(rs_b, rs_p)
        self.assertEqual(len(rs_b), 20)
        for rs, a, b in zip(rs_b, p_b, p_p):
            self.assertAlmostEqual(a, b, delta=1e-6 * abs(b) + 1e-12, msg=rs)


if __name__ == '__main__':
    unittest.main()
