"""Parallel first genotype pass (v07, decision 7 of 2026-12-20).

The first pass over the genotypes (PARAM::ReadFiles -> ReadFile_geno for BIMBAM,
ReadFile_bed for PLINK) applies the SNP filters (-snps, -miss, -maf, monomorphic, -hwe,
-r2 with covariates) and fills the SNP table. With -threads N its lines/rows are read
serially in blocks and the per-SNP statistics are computed in parallel. Gate: the same SNP
and individual sets, the same counts in the filter report (log), and identical outputs
for -threads 1 and 4; the same ERROR (with the line number) for a malformed line at any
thread count. Data span several blocks.
"""
import random
import unittest

from regress import GemmaTest

N, M = 40, 2600


def data(seed=21):
    """Genotypes (M x N; 0/1/2, a few dosages, None = missing) with SNPs that each filter
    removes, a covariate equal to SNP 3 (removed by -r2), phenotypes, annotation."""
    r = random.Random(seed)
    cov = [r.choice([0, 1, 2]) for _ in range(N)]
    G = []
    for j in range(M):
        kind = j % 50
        if kind == 3:
            g = list(cov)                                     # r2 = 1 with the covariate
        elif kind == 7:
            g = [1] * N                                       # monomorphic
        elif kind == 11:
            g = [None if r.random() < 0.3 else 1 + (r.random() < 0.5) for _ in range(N)]  # -miss
        elif kind == 13:
            g = [0] * (N - 1) + [1]                           # -maf
        elif kind == 17:
            g = [round(r.uniform(0, 2), 3) for _ in range(N)]  # dosages
        else:
            p = r.uniform(0.05, 0.5)
            g = [None if r.random() < 0.01 else (r.random() < p) + (r.random() < p)
                 for _ in range(N)]
        G.append(g)
    pheno = ['NA' if i < 3 else '%.4f' % (0.5 * (G[0][i] or 0) + r.gauss(0, 1))
             for i in range(N)]
    return G, cov, pheno


def tok(g):
    return 'NA' if g is None else str(g)


class FirstPass(GemmaTest):
    def setUp(self):
        super().setUp()
        self.G, cov, pheno = data()
        r = random.Random(5)
        seps = [', ', '\t', '  ', ',', ' ,\t']
        lines = []
        for j, g in enumerate(self.G):
            fields = ['rs%d' % (j + 1), 'A', 'G'] + [tok(x) for x in g]
            line = fields[0]
            for f in fields[1:]:
                line += r.choice(seps) + f
            lines.append(line)
        self.lines = lines
        self.write('g.txt', '\n'.join(lines) + '\n')
        self.write('p.txt', '\n'.join(pheno) + '\n')
        self.write('c.txt', ''.join('1 %d\n' % c for c in cov))
        self.write('a.txt', ''.join('rs%d, %d, %d\n' % (j + 1, j + 1, 1 + j * 3 // M)
                                    for j in range(M)))
        self.write('snps.txt', ''.join('rs%d\n' % (j + 1) for j in range(M) if j % 9 != 4))
        self.write('k.txt', '\n'.join('\t'.join('1' if i == k else '0' for k in range(N))
                                      for i in range(N)) + '\n')
        self.write_plink()

    def write_plink(self):
        code = {0: 3, 1: 2, 2: 0, None: 1}
        with open(self.path('p.txt')) as f:
            pheno = f.read().split('\n')
        self.write('d.fam', ''.join('f%d i%d 0 0 1 %s\n' % (i + 1, i + 1,
                                                            '-9' if pheno[i] == 'NA' else pheno[i])
                                    for i in range(N)))
        self.write('d.bim', ''.join('%d\trs%d\t0\t%d\tA\tG\n' % (1 + j * 3 // M, j + 1, j + 1)
                                    for j in range(M)))
        bed = bytearray([0x6C, 0x1B, 0x01])
        for g in self.G:
            g = [x if x in (None, 0, 1, 2) else round(x) for x in g]
            for i in range(0, N, 4):
                b = 0
                for k, x in enumerate(g[i:i + 4]):
                    b |= code[x] << (2 * k)
                bed.append(b)
        with open(self.path('d.bed'), 'wb') as f:
            f.write(bytes(bed))

    def filter_report(self, out):
        return [ln for ln in self.output(out, '.log.txt').splitlines()
                if ln.startswith('##') and ('SNPs' in ln or 'analyzed' in ln or 'chr ' in ln
                                            or 'individuals' in ln or 'removed' in ln
                                            or 'above' in ln or 'below' in ln
                                            or 'monomorphic' in ln or 'list' in ln)]

    def same_at_threads(self, args, suffixes):
        for t in ('1', '4'):
            self.gemma(args + ['-threads', t], 't' + t)
        rep = self.filter_report('t1')
        self.assertTrue(any('analyzed after filtering' in ln for ln in rep), rep)
        self.assertEqual(rep, self.filter_report('t4'))
        for s in suffixes:
            self.assertEqual(self.output('t1', s), self.output('t4', s), s)
        return rep

    def test_bimbam_filters(self):
        for extra in ([], ['-c', 'c.txt', '-hwe', '0.001'], ['-snps', 'snps.txt', '-maf', '0.05']):
            rep = self.same_at_threads(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-k',
                                        'k.txt', '-lmm', '4'] + extra, ['.assoc.txt'])
            if '-c' in extra:  # the covariate copy is removed by -r2
                self.assertTrue(any(ln.startswith('##   r2') and not ln.endswith('= 0')
                                    for ln in rep), rep)

    def test_bimbam_kinship_and_mvlmm(self):
        self.same_at_threads(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], ['.cXX.txt'])
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'kk')
        r = random.Random(3)
        with open(self.path('p.txt')) as f:
            ph = f.read().split()
        self.write('p2.txt', ''.join('%s\t%s\n' % (x, 'NA' if x == 'NA' else
                                                    '%.4f' % (0.5 * float(x) + r.gauss(0, 1)))
                                     for x in ph))
        self.same_at_threads(['-g', 'g.txt', '-p', 'p2.txt', '-n', '1', '2', '-k',
                              'output/kk.cXX.txt', '-lmm', '1'], ['.assoc.txt'])

    def test_plink_filters(self):
        for extra in ([], ['-c', 'c.txt', '-hwe', '0.001'], ['-snps', 'snps.txt']):
            self.same_at_threads(['-bfile', 'd', '-k', 'k.txt', '-lmm', '4'] + extra,
                                 ['.assoc.txt'])

    def assert_same_error(self, lines, contains):
        self.write('bad.txt', '\n'.join(lines) + '\n')
        outs = []
        for t in ('1', '4'):
            p = self.gemma(['-g', 'bad.txt', '-p', 'p.txt', '-k', 'k.txt', '-lmm', '4',
                            '-threads', t], 'e', check=False)
            self.assertNotEqual(p.returncode, 0)
            outs.append([ln for ln in p.stdout.splitlines() if 'ERROR' in ln])
        self.assertEqual(outs[0], outs[1])
        self.assertTrue(outs[0] and contains in outs[0][0], outs)

    def test_errors_same_at_any_thread_count(self):
        bad = list(self.lines)
        bad[1500] = bad[1500].rsplit(',', 3)[0]           # too few genotypes
        self.assert_same_error(bad, 'line 1501')
        bad = list(self.lines)
        bad[1700] = bad[1700].replace('rs1701', 'rs1701 A G x', 1)  # non-number
        bad[2000] = bad[2000].rsplit(',', 3)[0]
        self.assert_same_error(bad, 'line 1701')
        bad = list(self.lines)
        bad[1200] = 'rs1201'                                # no alleles
        self.assert_same_error(bad, 'rs1201')


if __name__ == '__main__':
    unittest.main()
