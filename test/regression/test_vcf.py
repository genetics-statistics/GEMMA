"""VCF/BCF input (v09 task 4, needs-xiang: new input format; src/vcf.cpp).

-vcf FILE with -ids FILE|vcf; values from FORMAT/DS if defined, else GT (-vcf-field forces
one); allele1 = ALT; multi-allelic, symbolic and monomorphic records skipped and counted;
haploid calls 0/1 (-vcf-haploid 2: 0/2); all FILTER values used unless -vcf-pass; CHROM
and POS from the records (-a is an error). GT and integer DS give byte-identical output
to the same genotypes in a BIMBAM file; DS is float32 in htslib.

Tests that need htslib are skipped for a build without it; that build must stop with the
documented error. BCF and indexed files are made with bcftools/bgzip/tabix when they are
on the PATH (else those tests are skipped).
"""
import gzip
import os
import random
import re
import shutil
import subprocess
import unittest

from regress import GEMMA, GemmaTest

VERSION = subprocess.run([GEMMA, '--version'], stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, universal_newlines=True).stdout
HTSLIB = re.search(r'^htslib \d', VERSION, re.M) is not None
need_htslib = unittest.skipUnless(HTSLIB, 'GEMMA built without htslib')
need_bcftools = unittest.skipUnless(shutil.which('bcftools') and shutil.which('tabix'),
                                    'bcftools/tabix not available')

N, M = 40, 30


def simulate(seed=1, n=N, m=M):
    """Genotypes (ALT counts, None = missing), phenotypes (2 columns), sample IDs."""
    r = random.Random(seed)
    G = []
    for j in range(m):
        p = r.uniform(0.15, 0.5)
        G.append([(r.random() < p) + (r.random() < p) for _ in range(n)])
    ids = ['S%03d' % (i + 1) for i in range(n)]
    y = [['%.4f' % (0.7 * G[0][i] + r.gauss(0, 1)), '%.4f' % (0.5 * G[1][i] + r.gauss(0, 1))]
         for i in range(n)]
    return G, y, ids


def gt_text(g, haploid=False):
    if g is None:
        return '.' if haploid else './.'
    if haploid:
        return str(g)
    return {0: '0/0', 1: '0/1', 2: '1/1'}[g]


class VcfTest(GemmaTest):
    def write_vcf(self, name, G, ids, fields='GT', ds=None, chrom=None, extra=(),
                  filters=None, haploid_rows=(), order=None):
        """VCF text; samples in `order` (indices into ids; default all in order)."""
        order = list(range(len(ids))) if order is None else order
        hdr = ['##fileformat=VCFv4.2',
               '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
               '##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">',
               '##FILTER=<ID=LowQual,Description="low quality">']
        for c in sorted({(chrom or {}).get(j, '1' if j < len(G) // 2 else '2')
                         for j in range(len(G))} | {'1', '2', 'X'}):
            hdr.append('##contig=<ID=%s>' % c)
        hdr.append('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO',
                              'FORMAT'] + [ids[i] for i in order]))
        lines = []
        for j, g in enumerate(G):
            c = (chrom or {}).get(j, '1' if j < len(G) // 2 else '2')
            hap = j in haploid_rows
            vals = []
            for i in order:
                parts = []
                if 'GT' in fields:
                    parts.append(gt_text(g[i], hap))
                if 'DS' in fields:
                    d = ds[j][i] if ds is not None else g[i]
                    parts.append('.' if d is None else str(d))
                vals.append(':'.join(parts))
            flt = (filters or {}).get(j, 'PASS')
            lines.append('\t'.join([c, str(1000 * (j + 1)), 'rs%d' % (j + 1), 'G', 'A', '.',
                                    flt, '.', fields] + vals))
        lines.extend(extra)
        self.write(name, '\n'.join(hdr + lines))
        return self.path(name)

    def write_bimbam(self, G, scale=None):
        rows = []
        for j, g in enumerate(G):
            vals = ['NA' if v is None else (str(v) if scale is None else str(scale[j][i]))
                    for i, v in enumerate(g)]
            rows.append('rs%d, A, G, %s' % (j + 1, ', '.join(vals)))
        self.write('g.txt', '\n'.join(rows))
        self.write('a.txt', '\n'.join('rs%d, %d, %s' % (j + 1, 1000 * (j + 1),
                                                         '1' if j < len(G) // 2 else '2')
                                      for j in range(len(G))))

    def setup_data(self, seed=1):
        G, y, ids = simulate(seed)
        self.write('p.txt', '\n'.join('\t'.join(r) for r in y))
        self.write('ids.txt', '\n'.join(ids))
        self.write_bimbam(G)
        return G, y, ids

    def same(self, a, b, suffix='.assoc.txt'):
        self.assertEqual(self.output(a, suffix), self.output(b, suffix))


@need_htslib
class VcfInput(VcfTest):
    def test_gt_identical_to_bimbam_all_modes(self):
        G, y, ids = self.setup_data()
        self.write_vcf('g.vcf', G, ids)
        b = ['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt']
        v = ['-vcf', 'g.vcf', '-ids', 'ids.txt', '-p', 'p.txt']
        self.gemma(b + ['-gk', '1'], 'bk')
        p = self.gemma(v + ['-gk', '1'], 'vk')
        self.same('bk', 'vk', '.cXX.txt')
        self.assertIn('## VCF records = 30 read, 30 used', p.stdout)
        k = ['-k', 'output/bk.cXX.txt']
        for mode, extra in (('lmm', ['-lmm', '4']), ('mv', ['-n', '1', '2', '-lmm', '4']),
                            ('each', ['-n-each', '1-2', '-lmm', '4'])):
            self.gemma(b + k + extra, 'b' + mode)
            self.gemma(v + k + extra, 'v' + mode)
            if mode == 'each':
                for c in (1, 2):
                    self.same('beach.p%d' % c, 'veach.p%d' % c)
            else:
                self.same('b' + mode, 'v' + mode)
        self.gemma(b + ['-loco', 'all', '-lmm', '4'], 'bloco')
        self.gemma(v + ['-loco', 'all', '-lmm', '4'], 'vloco')
        self.same('bloco', 'vloco')
        self.same('bloco', 'vloco', '.loco.txt')
        # the temporary BIMBAM files are removed
        self.assertFalse([f for f in os.listdir(self.path('output')) if '.tmp.' in f])

    def test_integer_ds_identical_and_float_ds_close(self):
        G, y, ids = self.setup_data()
        self.write_vcf('ds.vcf', G, ids, fields='GT:DS')
        self.gemma(['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        k = ['-k', 'output/k.cXX.txt', '-lmm', '4']
        self.gemma(['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt'] + k, 'b')
        p = self.gemma(['-vcf', 'ds.vcf', '-ids', 'ids.txt', '-p', 'p.txt'] + k, 'v')
        self.assertIn('VCF value = FORMAT/DS', p.stdout)
        self.same('b', 'v')
        # long-digit dosages: float32 in htslib, so close to the BIMBAM results, not equal
        r = random.Random(3)
        D = [[None if v is None else round(min(2.0, max(0.0, v + r.uniform(-0.3, 0.3))), 9)
              for v in g] for g in G]
        self.write_vcf('ds2.vcf', G, ids, fields='DS', ds=D)
        self.write_bimbam(G, scale=D)
        self.gemma(['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt'] + k, 'b2')
        self.gemma(['-vcf', 'ds2.vcf', '-ids', 'ids.txt', '-p', 'p.txt'] + k, 'v2')
        a = [ln.split('\t') for ln in self.output('b2', '.assoc.txt').splitlines()[1:]]
        c = [ln.split('\t') for ln in self.output('v2', '.assoc.txt').splitlines()[1:]]
        self.assertEqual(len(a), len(c))
        for ra, rc in zip(a, c):
            for x, z in zip(ra[7:], rc[7:]):
                x, z = float(x), float(z)
                self.assertLessEqual(abs(x - z), 1e-10 + 1e-5 * abs(x), (ra[1], x, z))
        # -vcf-field GT on the DS file: the GT values
        self.gemma(['-vcf', 'ds.vcf', '-ids', 'ids.txt', '-p', 'p.txt', '-vcf-field', 'GT']
                   + k, 'vgt')
        self.same('b', 'vgt')

    def test_ids_shuffled_extra_and_absent(self):
        G, y, ids = self.setup_data()
        self.gemma(['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        k = ['-k', 'output/k.cXX.txt', '-lmm', '4']
        self.gemma(['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt'] + k, 'b')
        order = list(range(N))
        random.Random(9).shuffle(order)
        extra_ids = ids + ['X1', 'X2']
        G2 = [g + [0, 2] for g in G]
        self.write_vcf('s.vcf', G2, extra_ids, order=order + [N, N + 1])
        p = self.gemma(['-vcf', 's.vcf', '-ids', 'ids.txt', '-p', 'p.txt'] + k, 'v')
        self.same('b', 'v')
        self.assertIn('## VCF samples = 42 in the file, 40 matched to phenotype rows, 2 not '
                      'used', p.stdout)
        # a sample absent from the VCF: allowed if its phenotypes are missing
        yy = [r[:] for r in y]
        yy[5] = ['NA', 'NA']
        self.write('p2.txt', '\n'.join('\t'.join(r) for r in yy))
        self.write_vcf('a.vcf', G, ids, order=[i for i in range(N) if i != 5])
        p = self.gemma(['-vcf', 'a.vcf', '-ids', 'ids.txt', '-p', 'p2.txt', '-gk', '1'], 'ak',
                       check=False)
        self.assertEqual(p.returncode, 0, p.stdout[-2000:])
        self.assertIn('1 -ids rows with missing phenotypes not in the VCF', p.stdout)
        # ... and an error if its phenotype is present
        p = self.gemma(['-vcf', 'a.vcf', '-ids', 'ids.txt', '-p', 'p.txt', '-gk', '1'], 'e1',
                       check=False)
        self.assertEqual(p.returncode, 1)
        self.assertIn('sample ID S006 (line 6, phenotype not missing) is not in', p.stdout)

    def test_ids_errors(self):
        G, y, ids = self.setup_data()
        self.write_vcf('g.vcf', G, ids)
        base = ['-vcf', 'g.vcf', '-p', 'p.txt', '-gk', '1']
        cases = [
            ([], 'needs -ids'),
            (['-ids', 'short.txt'], 'has 39 IDs but the phenotype file'),
            (['-ids', 'dup.txt'], 'sample ID S001 occurs twice (line 2)'),
            (['-ids', 'ids.txt', '-a', 'a.txt'], '-a cannot be combined with -vcf'),
            (['-ids', 'ids.txt', '-g', 'g.txt'], '-vcf cannot be combined with -g'),
        ]
        self.write('short.txt', '\n'.join(ids[:-1]))
        self.write('dup.txt', '\n'.join([ids[0]] + ids[:-1]))
        for k, (extra, msg) in enumerate(cases):
            p = self.gemma(base + extra, 'e%d' % k, check=False)
            self.assertEqual(p.returncode, 1, extra)
            self.assertIn(msg, p.stdout)
        # -ids vcf: positional; the numbers must agree
        p = self.gemma(base + ['-ids', 'vcf'], 'pos')
        self.assertIn('row 1 -> S001', self.output('pos', '.log.txt'))
        self.write_vcf('g2.vcf', [g[:-1] for g in G], ids[:-1])
        p = self.gemma(['-vcf', 'g2.vcf', '-p', 'p.txt', '-gk', '1', '-ids', 'vcf'], 'pos2',
                       check=False)
        self.assertEqual(p.returncode, 1)
        self.assertIn('the VCF has 39 samples but the phenotype file has 40 rows', p.stdout)
        # duplicate sample in the VCF header (htslib refuses it, or GEMMA does)
        self.write_vcf('d.vcf', G, ids[:-1] + [ids[0]])
        p = self.gemma(['-vcf', 'd.vcf', '-ids', 'vcf', '-p', 'p.txt', '-gk', '1'], 'dup',
                       check=False)
        self.assertNotEqual(p.returncode, 0)

    def test_skipped_records_missing_calls_filter(self):
        G, y, ids = self.setup_data()
        n = len(ids)
        extra = [
            '\t'.join(['2', '90001', 'multi', 'G', 'A,T', '.', 'PASS', '.', 'GT'] + ['0/1'] * n),
            '\t'.join(['2', '90002', 'sym', 'G', '<DEL>', '.', 'PASS', '.', 'GT'] + ['0/1'] * n),
            '\t'.join(['2', '90003', 'mono', 'G', '.', '.', 'PASS', '.', 'GT'] + ['0/0'] * n),
        ]
        Gm = [g[:] for g in G]
        Gm[3][0] = None  # ./.
        self.write_vcf('m.vcf', Gm, ids, extra=extra, filters={4: 'LowQual'})
        # half-missing call 0/. in row 5 (rs6), sample 2
        txt = open(self.path('m.vcf')).read().splitlines()
        for i, ln in enumerate(txt):
            if ln.startswith('1\t6000\t'):
                f = ln.split('\t')
                f[10] = '0/.'
                txt[i] = '\t'.join(f)
        self.write('m.vcf', '\n'.join(txt))
        Gb = [g[:] for g in Gm]
        Gb[5][1] = None
        self.write_bimbam(Gb)
        self.gemma(['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        k = ['-k', 'output/k.cXX.txt', '-lmm', '4', '-miss', '1']
        self.gemma(['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt'] + k, 'b')
        p = self.gemma(['-vcf', 'm.vcf', '-ids', 'ids.txt', '-p', 'p.txt'] + k, 'v')
        self.same('b', 'v')
        self.assertIn('## VCF records = 33 read, 30 used; skipped: multi-allelic 1, symbolic '
                      'ALT 1, monomorphic (ALT .) 1, FILTER not PASS 1 (used; -vcf-pass '
                      'skips them)', p.stdout)
        self.assertIn('multi-allelic VCF records skipped', p.stdout)
        p = self.gemma(['-vcf', 'm.vcf', '-ids', 'ids.txt', '-p', 'p.txt', '-vcf-pass'] + k,
                       'vp')
        self.assertIn('29 used', p.stdout)
        rs = [ln.split('\t')[1] for ln in self.output('vp', '.assoc.txt').splitlines()[1:]]
        self.assertNotIn('rs5', rs)

    def test_haploid_both_codings(self):
        G, y, ids = self.setup_data()
        hap = {j for j in range(20, 30)}
        Gh = [[min(v, 1) for v in g] if j in hap else g for j, g in enumerate(G)]
        chrom = {j: 'X' for j in hap}
        self.write_vcf('h.vcf', Gh, ids, chrom=chrom, haploid_rows=hap)
        self.gemma(['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        k = ['-k', 'output/k.cXX.txt', '-lmm', '4']
        for mult in (1, 2):
            Gb = [[v * mult for v in g] if j in hap else g for j, g in enumerate(Gh)]
            self.write_bimbam(Gb)
            self.write('a.txt', '\n'.join('rs%d, %d, %s' % (j + 1, 1000 * (j + 1),
                                                             chrom.get(j, '1' if j < 15 else '2'))
                                          for j in range(M)))
            self.gemma(['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt'] + k, 'b%d' % mult)
            p = self.gemma(['-vcf', 'h.vcf', '-ids', 'ids.txt', '-p', 'p.txt',
                            '-vcf-haploid', str(mult)] + k, 'v%d' % mult)
            self.same('b%d' % mult, 'v%d' % mult)
            self.assertIn('VCF haploid calls = 400 on chromosome(s) X (coded 0/%d)' % mult,
                          p.stdout)

    def test_pos_zero_is_unknown_position(self):
        # POS 0: unknown position, ps -9 as for NA in a BIMBAM annotation (-9 in a .bim)
        G, y, ids = self.setup_data()
        self.write_vcf('g.vcf', G, ids)
        txt = open(self.path('g.vcf')).read().replace('\t3000\trs3\t', '\t0\trs3\t')
        self.write('g.vcf', txt)
        a = open(self.path('a.txt')).read().replace('rs3, 3000,', 'rs3, NA,')
        self.write('a.txt', a)
        self.gemma(['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        k = ['-k', 'output/k.cXX.txt', '-lmm', '1']
        self.gemma(['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt'] + k, 'b')
        self.gemma(['-vcf', 'g.vcf', '-ids', 'ids.txt', '-p', 'p.txt'] + k, 'v')
        self.same('b', 'v')
        self.assertIn('\trs3\t-9\t', self.output('v', '.assoc.txt'))

    def test_gzip_vcf(self):
        G, y, ids = self.setup_data()
        self.write_vcf('g.vcf', G, ids)
        with open(self.path('g.vcf'), 'rb') as f, gzip.open(self.path('g.vcf.gz'), 'wb') as z:
            z.write(f.read())
        self.gemma(['-vcf', 'g.vcf', '-ids', 'ids.txt', '-p', 'p.txt', '-gk', '1'], 'a')
        self.gemma(['-vcf', 'g.vcf.gz', '-ids', 'ids.txt', '-p', 'p.txt', '-gk', '1'], 'b')
        self.same('a', 'b', '.cXX.txt')

    @need_bcftools
    def test_bcf_and_indexed_loco(self):
        G, y, ids = self.setup_data()
        self.write_vcf('g.vcf', G, ids)
        subprocess.run(['bcftools', 'view', '-Ob', '-o', self.path('g.bcf'), self.path('g.vcf')],
                       check=True)
        subprocess.run(['bcftools', 'view', '-Oz', '-o', self.path('g.vcf.gz'),
                        self.path('g.vcf')], check=True)
        v = ['-ids', 'ids.txt', '-p', 'p.txt', '-loco', 'all', '-lmm', '4']
        self.gemma(['-vcf', 'g.vcf'] + v, 'plain')
        self.gemma(['-vcf', 'g.bcf'] + v, 'bcf')
        self.gemma(['-vcf', 'g.vcf.gz'] + v, 'gz')
        subprocess.run(['tabix', '-p', 'vcf', self.path('g.vcf.gz')], check=True)
        self.gemma(['-vcf', 'g.vcf.gz'] + v, 'gzi')
        for o in ('bcf', 'gz', 'gzi'):
            self.same('plain', o)


@unittest.skipIf(HTSLIB, 'GEMMA built with htslib')
class VcfWithoutHtslib(VcfTest):
    def test_documented_error(self):
        G, y, ids = self.setup_data()
        self.write_vcf('g.vcf', G, ids)
        p = self.gemma(['-vcf', 'g.vcf', '-ids', 'ids.txt', '-p', 'p.txt', '-gk', '1'], 'e',
                       check=False)
        self.assertEqual(p.returncode, 1)
        self.assertIn('this GEMMA was built without htslib, so -vcf is not available; '
                      'rebuild with make WITH_HTSLIB=1', p.stdout)
        self.assertIn('htslib not built in', VERSION)


if __name__ == '__main__':
    unittest.main()
