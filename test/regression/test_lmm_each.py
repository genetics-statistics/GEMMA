"""-n-each COLS (v08 task 2, needs-xiang): univariate LMM for many phenotypes in one run.

The genotypes are read, the relatedness matrix eigen-decomposed and UtX computed once;
each phenotype gets its own null model and per-SNP tests. Every phenotype's
<prefix>.p<col>.assoc.txt must be byte-identical to a separate run with -n <col>, for
-lmm 1/2/3/4, BIMBAM and PLINK, covariates, any -threads. COLS is a list and/or ranges
(1-4). All listed phenotypes must have the same missing individuals (the analysed set,
and so the SNP filters, are then those of each separate run); otherwise an error names
the first mismatch. <prefix>.pheno_null.txt has the null model of each phenotype.
Not combined with -n, -gxe, -loco all or -lmm 5 (errors).
"""
import os
import subprocess
import unittest

from regress import GEMMA, ROOT, GemmaTest, bimbam_fixture

HUMAN = os.path.join(ROOT, 'test', 'golden', 'data', 'human1000')


class LmmEach(GemmaTest):
    def bimbam(self, n_pheno=4):
        geno, pheno, anno, cvt = bimbam_fixture(n=80, m=250, seed=12, n_pheno=n_pheno)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.write('c.txt', cvt)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        return ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', 'c.txt',
                '-k', 'output/k.cXX.txt']

    def same_as_separate(self, base, cols, mode, threads='1', tag='e'):
        self.gemma(base + ['-n-each'] + [str(c) for c in cols] + ['-lmm', mode,
                                                                  '-threads', threads], tag)
        for c in cols:
            self.gemma(base + ['-n', str(c), '-lmm', mode], '%s_s%d' % (tag, c))
            self.assertEqual(self.output('%s.p%d' % (tag, c), '.assoc.txt'),
                             self.output('%s_s%d' % (tag, c), '.assoc.txt'),
                             'phenotype %d, -lmm %s, -threads %s' % (c, mode, threads))

    def test_bimbam_all_modes(self):
        base = self.bimbam()
        for mode in '1234':
            self.same_as_separate(base, [1, 2, 3, 4], mode, tag='m' + mode)

    def test_threads_and_range(self):
        base = self.bimbam()
        self.gemma(base + ['-n-each', '2-4', '-lmm', '4', '-threads', '4'], 'r')
        for c in (2, 3, 4):
            self.gemma(base + ['-n', str(c), '-lmm', '4'], 's%d' % c)
            self.assertEqual(self.output('r.p%d' % c, '.assoc.txt'),
                             self.output('s%d' % c, '.assoc.txt'))
        self.assertFalse(os.path.exists(self.path('output/r.p1.assoc.txt')))

    def test_plink_human(self):
        if not os.path.exists(HUMAN + '.bed'):
            self.skipTest('golden human1000 data not present')
        self.gemma(['-bfile', HUMAN, '-gk', '1'], 'hk')
        base = ['-bfile', HUMAN, '-c', HUMAN + '.cov.txt', '-k', 'output/hk.cXX.txt']
        self.same_as_separate(base, [1, 2, 3], '4', tag='h')

    def test_null_model_table(self):
        base = self.bimbam()
        self.gemma(base + ['-n-each', '1', '3', '-lmm', '1'], 'nt')
        self.gemma(base + ['-n', '3', '-lmm', '1'], 's3')
        with open(self.path('output/nt.pheno_null.txt')) as f:
            rows = [ln.rstrip('\n').split('\t') for ln in f]
        h = rows[0]
        self.assertEqual(h[:2], ['pheno', 'status'])
        self.assertEqual([r[0] for r in rows[1:]], ['1', '3'])
        r3 = dict(zip(h, rows[2]))
        self.assertEqual(r3['status'], 'ok')
        self.assertAlmostEqual(float(r3['pve']), float(self.pve('s3')), 5)

    def pve(self, out):
        for ln in self.output(out, '.log.txt').splitlines():
            if ln.startswith('## pve estimate in the null model'):
                return ln.split('=')[1].strip()
        self.fail('no pve line')

    def test_different_missingness_is_an_error(self):
        geno, pheno, anno, cvt = bimbam_fixture(n=80, m=50, seed=12, n_pheno=3)
        rows = pheno.splitlines()
        f = rows[5].split('\t')
        f[1] = 'NA'
        rows[5] = '\t'.join(f)
        self.write('g.txt', geno)
        self.write('p.txt', '\n'.join(rows) + '\n')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1', '-n', '1'], 'k')
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-k', 'output/k.cXX.txt',
                        '-n-each', '1-3', '-lmm', '4'], 'x', check=False)
        self.assertEqual(p.returncode, 1, p.stdout[-1500:])
        self.assertIn('-n-each', p.stdout)
        self.assertIn('row 6', p.stdout)

    def test_unsupported_combinations(self):
        base = self.bimbam(n_pheno=2)
        self.write('e.txt', '\n'.join('1' for _ in range(80)) + '\n')
        for extra in (['-n', '1'], ['-gxe', 'e.txt'], ['-loco', 'all'], ['-lmm', '5']):
            args = base + ['-n-each', '1', '2'] + (['-lmm', '4'] if extra[0] != '-lmm' else [])
            p = self.gemma(args + extra, 'u', check=False)
            self.assertEqual(p.returncode, 1, (extra, p.stdout[-800:]))
            self.assertIn('-n-each', p.stdout, extra)

    def files(self, out):
        return sorted(f for f in os.listdir(self.path('output'))
                      if f.startswith(out + '.') and not f.endswith('.stdout'))

    def test_one_column_names(self):
        """v10c: -n-each with ONE column writes what the multi-column case writes
        (prefix.p<col>.assoc.txt, .p<col>.checks.txt, prefix.pheno_null.txt, one log),
        with the assoc.txt byte-identical to a separate -n <col> run."""
        base = self.bimbam()
        for mode in '14':
            t = 'one' + mode
            self.gemma(base + ['-n-each', '3', '-lmm', mode, '-checks'], t)
            self.assertEqual(self.files(t), [t + '.log.txt', t + '.p3.assoc.txt',
                                             t + '.p3.checks.txt', t + '.pheno_null.txt'])
            self.gemma(base + ['-n', '3', '-lmm', mode], 's' + t)
            self.assertEqual(self.output(t + '.p3', '.assoc.txt'),
                             self.output('s' + t, '.assoc.txt'), '-lmm ' + mode)
            with open(self.path('output/%s.pheno_null.txt' % t)) as f:
                rows = [ln.rstrip('\n').split('\t') for ln in f]
            self.assertEqual([r[:2] for r in rows[1:]], [['3', 'ok']])
            self.assertIn('## -n-each: null models per phenotype in %s.pheno_null.txt' % t,
                          self.output(t, '.log.txt'))

    def test_two_columns_and_plain_names(self):
        """Two columns and runs without -n-each keep their names."""
        base = self.bimbam()
        self.gemma(base + ['-n-each', '1', '3', '-lmm', '4', '-checks'], 'two')
        self.assertEqual(self.files('two'), ['two.log.txt', 'two.p1.assoc.txt',
                                             'two.p1.checks.txt', 'two.p3.assoc.txt',
                                             'two.p3.checks.txt', 'two.pheno_null.txt'])
        self.gemma(base + ['-n', '3', '-lmm', '4', '-checks'], 'plain')
        self.assertEqual(self.files('plain'), ['plain.assoc.txt', 'plain.checks.txt',
                                               'plain.log.txt'])

    def test_help(self):
        h = subprocess.run([GEMMA, '-h', '8'], stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True)
        self.assertIn('-n-each', h.stdout)


if __name__ == '__main__':
    unittest.main()
