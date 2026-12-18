"""Parallel genotype parsing (v06): with -threads N the genotype lines (BIMBAM) or rows
(PLINK .bed) of a block are read serially and converted to numbers in parallel.

The converted genotypes, and so every output, must be exactly those of the serial
reader: the same tokenising (spaces, tabs, commas and runs of them), "NA" and
individuals without a phenotype, the same mean imputation, and the same error message
for a malformed line at any thread count. PLINK and BIMBAM copies of the same
genotypes give the same statistics.
"""
import random
import unittest

from regress import GemmaTest

N, M = 60, 150


def genotypes(seed=7, missing=0.03):
    """M SNPs x N individuals: 0/1/2, or None (missing)."""
    r = random.Random(seed)
    G = []
    for _ in range(M):
        p = r.uniform(0.1, 0.5)
        G.append([None if r.random() < missing else (r.random() < p) + (r.random() < p)
                  for _ in range(N)])
    return G


def phenotypes(G, n_pheno=1, seed=8, n_na=4):
    """Phenotypes depending on SNP 1; the first n_na individuals have NA (excluded)."""
    r = random.Random(seed)
    rows = []
    for i in range(N):
        if i < n_na:
            rows.append('\t'.join(['NA'] * n_pheno))
        else:
            g = G[0][i] if G[0][i] is not None else 1
            rows.append('\t'.join('%.4f' % (0.7 * g + r.gauss(0, 1)) for _ in range(n_pheno)))
    return '\n'.join(rows) + '\n'


def tok(g):
    return 'NA' if g is None else str(g)


def bimbam(G, messy=False, seed=9):
    """BIMBAM text; messy=True mixes separators (', ', '\\t', '  ', ',', ' ,\\t')."""
    r = random.Random(seed)
    seps = [', ', '\t', '  ', ',', ' ,\t', ' ']
    lines = []
    for j, g in enumerate(G):
        fields = ['rs%d' % (j + 1), 'A', 'G'] + [tok(x) for x in g]
        if messy:
            line = fields[0]
            for f in fields[1:]:
                line += r.choice(seps) + f
            lines.append(line + r.choice(['', ' ', '\t']))
        else:
            lines.append(', '.join(fields))
    return '\n'.join(lines) + '\n'


def anno():
    return ''.join('rs%d, %d, %d\n' % (j + 1, 1000 * (j + 1), 1 + (j >= M // 2))
                   for j in range(M))


class ParallelRead(GemmaTest):
    def setUp(self):
        super().setUp()
        self.G = genotypes()
        self.write('g.txt', bimbam(self.G))
        self.write('m.txt', bimbam(self.G, messy=True))
        self.write('a.txt', anno())

    def kinship(self, pheno):
        self.gemma(['-g', 'g.txt', '-p', pheno, '-gk', '1'], 'k')
        return 'output/k.cXX.txt'

    def test_bimbam_lmm_separators_missing(self):
        self.write('p.txt', phenotypes(self.G))
        k = self.kinship('p.txt')
        base = ['-p', 'p.txt', '-a', 'a.txt', '-k', k, '-lmm', '4']
        self.gemma(['-g', 'g.txt'] + base + ['-threads', '1'], 'ref')
        for t in ('1', '4'):
            self.gemma(['-g', 'm.txt'] + base + ['-threads', t], 'm' + t)
            self.assertEqual(self.output('ref', '.assoc.txt'),
                             self.output('m' + t, '.assoc.txt'), 'threads ' + t)

    def test_bimbam_mvlmm_separators_missing(self):
        self.write('p.txt', phenotypes(self.G, n_pheno=2))
        k = self.kinship('p.txt')
        base = ['-p', 'p.txt', '-a', 'a.txt', '-k', k, '-n', '1', '2', '-lmm', '1']
        self.gemma(['-g', 'g.txt'] + base + ['-threads', '1'], 'ref')
        for t in ('1', '4'):
            self.gemma(['-g', 'm.txt'] + base + ['-threads', t], 'm' + t)
            self.assertEqual(self.output('ref', '.assoc.txt'),
                             self.output('m' + t, '.assoc.txt'), 'threads ' + t)

    def write_plink(self, prefix, pheno_text):
        code = {0: 3, 1: 2, 2: 0, None: 1}  # 2-bit PLINK codes (low bits first)
        pheno = [ln.split('\t') for ln in pheno_text.split('\n')]
        self.write(prefix + '.fam', ''.join(
            'f%d i%d 0 0 1 %s\n' % (i + 1, i + 1,
                                    ' '.join('-9' if v == 'NA' else v for v in pheno[i]))
            for i in range(N)))
        self.write(prefix + '.bim', ''.join('%d\trs%d\t0\t%d\tA\tG\n'
                                            % (1 + (j >= M // 2), j + 1, 1000 * (j + 1))
                                            for j in range(M)))
        bed = bytearray([0x6C, 0x1B, 0x01])
        for g in self.G:
            for i in range(0, N, 4):
                b = 0
                for k, x in enumerate(g[i:i + 4]):
                    b |= code[x] << (2 * k)
                bed.append(b)
        with open(self.path(prefix + '.bed'), 'wb') as f:
            f.write(bytes(bed))

    @staticmethod
    def stats(text, cols):
        lines = [ln.split('\t') for ln in text.splitlines()]
        idx = [lines[0].index(c) for c in cols]
        return [[r[1]] + [r[i] for i in idx] for r in lines[1:]]

    def test_plink_lmm_matches_bimbam(self):
        p = phenotypes(self.G)
        self.write('p.txt', p)
        self.write_plink('d', p)
        k = self.kinship('p.txt')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-k', k, '-lmm', '4'], 'b')
        cols = ['n_miss', 'af', 'beta', 'se', 'logl_H1', 'l_remle', 'l_mle', 'p_wald',
                'p_lrt', 'p_score']
        for t in ('1', '4'):
            self.gemma(['-bfile', 'd', '-k', k, '-lmm', '4', '-threads', t], 'p' + t)
        self.assertEqual(self.output('p1', '.assoc.txt'), self.output('p4', '.assoc.txt'))
        self.assertEqual(self.stats(self.output('b', '.assoc.txt'), cols),
                         self.stats(self.output('p4', '.assoc.txt'), cols))

    def test_plink_mvlmm_threads(self):
        p = phenotypes(self.G, n_pheno=2)
        self.write('p.txt', p)
        self.write_plink('d', p)  # two phenotype columns in the .fam file
        k = self.kinship('p.txt')
        base = ['-bfile', 'd', '-k', k, '-n', '1', '2', '-lmm', '1']
        for t in ('1', '4'):
            self.gemma(base + ['-threads', t], 'p' + t)
        self.assertEqual(self.output('p1', '.assoc.txt'), self.output('p4', '.assoc.txt'))

    def errors(self, p):
        return [ln for ln in p.stdout.splitlines() if 'ERROR' in ln]

    def test_short_line_same_error(self):
        self.write('p.txt', phenotypes(self.G))
        k = self.kinship('p.txt')
        lines = bimbam(self.G, messy=True).splitlines()
        lines[100] = ', '.join(lines[100].replace('\t', ' ').split()[:20])  # truncated
        self.write('s.txt', '\n'.join(lines) + '\n')
        out = {}
        for t in ('1', '4'):
            p = self.gemma(['-g', 's.txt', '-p', 'p.txt', '-k', k, '-lmm', '1',
                            '-threads', t], 's' + t, check=False)
            self.assertNotEqual(p.returncode, 0, p.stdout[-1500:])
            out[t] = self.errors(p)
            self.assertTrue(out[t], p.stdout[-1500:])
        self.assertEqual(out['1'], out['4'])

    def test_strict_bad_number_same_error(self):
        self.write('p.txt', phenotypes(self.G))
        k = self.kinship('p.txt')
        lines = bimbam(self.G).splitlines()
        f = lines[60].split(', ')
        f[10] = 'x1'
        lines[60] = ', '.join(f)
        self.write('x.txt', '\n'.join(lines) + '\n')
        out = {}
        for t in ('1', '4'):
            p = self.gemma(['-g', 'x.txt', '-p', 'p.txt', '-k', k, '-lmm', '1', '-strict',
                            '-threads', t], 'x' + t, check=False)
            self.assertNotEqual(p.returncode, 0, p.stdout[-1500:])
            out[t] = self.errors(p)
            self.assertTrue(out[t], p.stdout[-1500:])
        self.assertEqual(out['1'], out['4'])


if __name__ == '__main__':
    unittest.main()
