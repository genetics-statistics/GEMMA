"""Built-in LOCO (-loco all, v06): every chromosome in one run.

For every chromosome c the rows of the single .assoc.txt equal (golden tolerance) those
of the two-step workflow: `-gk 1 -loco c` for the relatedness matrix without c, then
`-lmm N -loco c -k <that matrix>`. Also: PLINK input (chromosomes from the .bim file),
a genotype file not sorted by chromosome, a chromosome of the annotation without tested
SNPs (#145: reported and skipped), identical output at -threads 1 and 4, and errors for
unsupported combinations.
"""
import os
import random
import sys
import unittest

from regress import GemmaTest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'golden'))
import compare  # noqa: E402

N, M, CHRS = 80, 120, (1, 2, 3)
LAMBDA = ('l_remle', 'l_mle')


def data(seed=11):
    """Genotypes (M x N, 0/1/2 or None), chromosome per SNP, phenotype text."""
    r = random.Random(seed)
    G, chrom = [], []
    for j in range(M):
        p = r.uniform(0.1, 0.5)
        G.append([None if r.random() < 0.02 else (r.random() < p) + (r.random() < p)
                  for _ in range(N)])
        chrom.append(CHRS[j * len(CHRS) // M])
    pheno = []
    for i in range(N):
        if i < 3:
            pheno.append('NA')
        else:
            g = G[5][i] if G[5][i] is not None else 1
            pheno.append('%.4f' % (0.6 * g + 0.5 * r.gauss(0, 1) + 0.3 * (i % 7)))
    return G, chrom, '\n'.join(pheno) + '\n'


def tok(g):
    return 'NA' if g is None else str(g)


class LocoFixture(GemmaTest):
    """Fixture and helpers shared with test_loco_plink.py (no tests here)."""

    def setUp(self):
        super().setUp()
        self.G, self.chrom, pheno = data()
        self.write('p.txt', pheno)
        self.write_bimbam('g.txt', range(M))
        # chromosome 4 has one SNP only, monomorphic: no tested SNP (#145)
        anno = ['rs%d, %d, %d' % (j + 1, 1000 * (j + 1), self.chrom[j]) for j in range(M)]
        anno.append('rs_mono, 999999, 4')
        self.write('a.txt', '\n'.join(anno) + '\n')

    def write_bimbam(self, name, order, mono=True):
        lines = [', '.join(['rs%d' % (j + 1), 'A', 'G'] + [tok(x) for x in self.G[j]])
                 for j in order]
        if mono:
            lines.append(', '.join(['rs_mono', 'A', 'G'] + ['0'] * N))
        self.write(name, '\n'.join(lines) + '\n')

    def write_plink(self, prefix):
        code = {0: 3, 1: 2, 2: 0, None: 1}
        with open(self.path('p.txt')) as f:
            pheno = f.read().split('\n')
        self.write(prefix + '.fam', ''.join(
            'f%d i%d 0 0 1 %s\n' % (i + 1, i + 1, '-9' if pheno[i] == 'NA' else pheno[i])
            for i in range(N)))
        self.write(prefix + '.bim', ''.join('%d\trs%d\t0\t%d\tA\tG\n'
                                            % (self.chrom[j], j + 1, 1000 * (j + 1))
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

    def table(self, out):
        lines = [ln.split('\t') for ln in self.output(out, '.assoc.txt').splitlines()]
        return lines[0], {r[1]: r for r in lines[1:]}

    def two_step(self, mode, geno='g.txt'):
        """rs -> row of the separate -loco <chr> runs (BIMBAM)."""
        rows = {}
        for c in CHRS:
            self.gemma(['-g', geno, '-p', 'p.txt', '-a', 'a.txt', '-gk', '1', '-loco',
                        str(c)], 'k%d' % c)
            self.gemma(['-g', geno, '-p', 'p.txt', '-a', 'a.txt', '-k',
                        'output/k%d.cXX.txt' % c, '-lmm', mode, '-loco', str(c)],
                       'l%d' % c)
            header, t = self.table('l%d' % c)
            rows.update(t)
        return header, rows

    def assert_rows_equal(self, header, ref, new_header, new, cols=None):
        cols = cols or [h for h in header if h not in ('chr', 'rs', 'ps')]
        self.assertEqual(sorted(ref), sorted(new))
        bad = []
        for rs in ref:
            for c in cols:
                a, b = ref[rs][header.index(c)], new[rs][new_header.index(c)]
                if a == b:
                    continue
                ok = compare.num_tokens_match(a, b, atol=1e-6 if c in LAMBDA else None) \
                    if compare.is_number(a) and compare.is_number(b) else False
                if not ok:
                    bad.append((rs, c, a, b))
        self.assertEqual(bad, [], bad[:10])


class LocoAll(LocoFixture):
    def test_bimbam_equals_two_step(self):
        for mode in ('1', '4'):
            header, ref = self.two_step(mode)
            p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lmm', mode,
                            '-loco', 'all'], 'all' + mode)
            self.assertIn('chromosome 4 has no tested SNPs', p.stdout)
            new_header, new = self.table('all' + mode)
            self.assertEqual(new_header, header)
            self.assert_rows_equal(header, ref, new_header, new)
            # rows in genotype-file order (SNPs that pass the filters)
            order = [ln.split('\t')[1] for ln in
                     self.output('all' + mode, '.assoc.txt').splitlines()[1:]]
            self.assertEqual(order, [rs for rs in ['rs%d' % (j + 1) for j in range(M)]
                                     if rs in ref])
            loco = self.output('all' + mode, '.loco.txt').splitlines()
            self.assertEqual([ln.split('\t')[0] for ln in loco[1:]], ['1', '2', '3'])
            self.assertTrue(all(ln.split('\t')[3] == 'ok' for ln in loco[1:]), loco)

    def test_unsorted_file(self):
        order = list(range(0, M, 2)) + list(range(1, M, 2))  # chromosomes interleaved
        self.write_bimbam('u.txt', order)
        header, ref = self.two_step('4')
        p = self.gemma(['-g', 'u.txt', '-p', 'p.txt', '-a', 'a.txt', '-lmm', '4',
                        '-loco', 'all'], 'u')
        self.assertIn('not sorted by chromosome', p.stdout)
        new_header, new = self.table('u')
        self.assert_rows_equal(header, ref, new_header, new)

    def test_plink_equals_two_step(self):
        self.write_plink('d')
        header, ref = self.two_step('4')
        self.gemma(['-bfile', 'd', '-lmm', '4', '-loco', 'all'], 'pl')
        new_header, new = self.table('pl')
        self.assertEqual(new_header, header)
        cols = ['beta', 'se', 'logl_H1', 'l_remle', 'l_mle', 'p_wald', 'p_lrt', 'p_score']
        self.assert_rows_equal(header, ref, new_header, new, cols)

    def test_threads(self):
        for t in ('1', '4'):
            self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lmm', '4', '-loco',
                        'all', '-threads', t], 't' + t)
        self.assertEqual(self.output('t1', '.assoc.txt'), self.output('t4', '.assoc.txt'))
        self.assertEqual(self.output('t1', '.loco.txt'), self.output('t4', '.loco.txt'))

    def test_errors(self):
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        for args in (['-a', 'a.txt', '-k', 'output/k.cXX.txt', '-lmm', '1'],  # -k given
                     ['-lmm', '1'],                                          # no -a
                     ['-a', 'a.txt', '-n', '1', '1', '-lmm', '1']):          # mvLMM
            p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-loco', 'all'] + args, 'e',
                           check=False)
            self.assertNotEqual(p.returncode, 0, p.stdout[-1000:])


if __name__ == '__main__':
    unittest.main()
