"""PLINK 2 input (-pfile PREFIX, v10b B4; optional: make WITH_PGEN=1, vendored pgenlib).

Design: pgen_bgen_design_v10b.md. PREFIX.pgen + PREFIX.pvar (or .bim) + PREFIX.psam (or
.fam) are converted once to a temporary BIMBAM genotype/annotation file in the output
directory (as -vcf), then GEMMA runs as with -g/-a. Values: dosage of ALT when stored, else
the hard call (ALT count); missing -> NA; allele1 = ALT, allele0 = REF. Rows of -p are the
.psam samples in file order. Multi-allelic records are skipped and counted; ID '.' becomes
CHROM:POS:REF:ALT. Results are byte-identical to the same values given as BIMBAM.

Fixtures: test/data/pgen (README.md). Tests that need pgen support are skipped when the
binary was built without it; the error test runs only then.
"""
import os
import shutil
import subprocess
import unittest

from regress import GEMMA, ROOT, GemmaTest

DATA = os.path.join(ROOT, 'test', 'data', 'pgen')


def has_pgen():
    out = subprocess.run([GEMMA, '--version'], stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, universal_newlines=True).stdout
    return 'pgenlib' in out and 'not built in' not in out.split('pgenlib', 1)[1].split('\n')[0]


PGEN = has_pgen()


class PgenNotBuilt(GemmaTest):
    @unittest.skipIf(PGEN, 'this GEMMA has pgen support')
    def test_error_with_rebuild_hint(self):
        p = self.gemma(['-pfile', os.path.join(DATA, 'hc'), '-p', os.path.join(DATA, 'pheno.txt'),
                        '-gk', '1'], 'x', check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn('make WITH_PGEN=1', p.stdout)
        self.assertIn('plink2 --pfile', p.stdout)

    def test_version_line(self):
        out = subprocess.run([GEMMA, '--version'], stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, universal_newlines=True).stdout
        self.assertIn('pgenlib', out)


@unittest.skipUnless(PGEN, 'GEMMA built without pgen support (make WITH_PGEN=1)')
class Pgen(GemmaTest):
    def d(self, name):
        return os.path.join(DATA, name)

    def same(self, a, b, suffix, what):
        self.assertEqual(self.output(a, suffix), self.output(b, suffix), what)

    def kin(self, tag):
        self.gemma(['-g', self.d(tag + '_geno.txt'), '-a', self.d(tag + '_anno.txt'),
                    '-p', self.d('pheno.txt'), '-gk', '1'], tag + '_k')
        return self.path('output/%s_k.cXX.txt' % tag)

    def test_kinship_identical(self):
        for tag in ('hc', 'ds'):
            self.gemma(['-g', self.d(tag + '_geno.txt'), '-a', self.d(tag + '_anno.txt'),
                        '-p', self.d('pheno.txt'), '-gk', '1'], tag + '_b')
            self.gemma(['-pfile', self.d(tag), '-p', self.d('pheno.txt'), '-gk', '1'], tag + '_p')
            self.same(tag + '_p', tag + '_b', '.cXX.txt', tag)

    def test_lmm_identical(self):
        for tag in ('hc', 'ds'):
            k = self.kin(tag)
            common = ['-p', self.d('pheno.txt'), '-c', self.d('cov.txt'), '-k', k, '-lmm', '4']
            self.gemma(['-g', self.d(tag + '_geno.txt'), '-a', self.d(tag + '_anno.txt')] + common,
                       tag + '_b')
            self.gemma(['-pfile', self.d(tag)] + common, tag + '_p')
            self.same(tag + '_p', tag + '_b', '.assoc.txt', tag)

    def test_mvlmm_and_n_each(self):
        k = self.kin('hc')
        for extra, out, suffix in ((['-n', '1', '2', '-lmm', '1'], 'mv', '.assoc.txt'),
                                   (['-n-each', '1', '2', '-lmm', '1'], 'ne', '.p2.assoc.txt')):
            common = ['-p', self.d('pheno.txt'), '-k', k] + extra
            self.gemma(['-g', self.d('hc_geno.txt'), '-a', self.d('hc_anno.txt')] + common, out + '_b')
            self.gemma(['-pfile', self.d('hc')] + common, out + '_p')
            self.assertEqual(self.output(out + '_p', suffix), self.output(out + '_b', suffix), out)

    def test_loco_all(self):
        common = ['-p', self.d('pheno.txt'), '-lmm', '1', '-loco', 'all']
        self.gemma(['-g', self.d('hc_geno.txt'), '-a', self.d('hc_anno.txt')] + common, 'l_b')
        self.gemma(['-pfile', self.d('hc')] + common, 'l_p')
        self.same('l_p', 'l_b', '.assoc.txt', '-loco all')

    def test_multiallelic_skipped_and_dot_id(self):
        k = self.kin('hc')
        p = self.gemma(['-pfile', self.d('hc'), '-p', self.d('pheno.txt'), '-k', k, '-lmm', '1'], 'm')
        assoc = self.output('m', '.assoc.txt')
        self.assertNotIn('rs10', assoc)
        self.assertIn('1:6000:A:G', assoc)
        log = self.output('m', '.log.txt')
        self.assertIn('## pgen records = 26 in the file, 25 converted, 1 multi-allelic skipped', log)
        self.assertIn('max-alleles 2', p.stdout)
        self.assertIn('## pgen samples: row 1 = S1, row 2 = S2, row 3 = S3', log)
        self.assertIn('## pgenlib = ', log)
        # the temporary files are removed at exit
        left = [f for f in os.listdir(self.path('output')) if 'tmp' in f]
        self.assertEqual(left, [])

    def test_monomorphic_alt_dot(self):
        # mono.pvar: rsM (1:6500) has ALT '.', as plink2 writes for a monomorphic site (and
        # for a .bim row with A1 == A2 once A1 is written as 0, test/golden/pgen_golden.py).
        # It is skipped; -gk, -lmm 4 and -loco all match -bfile mono_b, where rsM (A1 == A2,
        # every sample homozygous) is dropped as monomorphic.
        b, p = ['-bfile', self.d('mono_b')], ['-pfile', self.d('mono'), '-p', self.d('pheno.txt')]
        self.gemma(b + ['-gk', '1'], 'mk_b')
        r = self.gemma(p + ['-gk', '1'], 'mk_p')
        self.same('mk_p', 'mk_b', '.cXX.txt', '-gk')
        self.assertIn('## pgen records = 26 in the file, 25 converted, 0 multi-allelic skipped, '
                      '1 with ALT . skipped', self.output('mk_p', '.log.txt'))
        self.assertNotIn('rror', r.stdout)
        k = self.path('output/mk_b.cXX.txt')
        common = ['-c', self.d('cov.txt'), '-k', k, '-lmm', '4']
        self.gemma(b + common, 'm4_b')
        self.gemma(p + common, 'm4_p')
        self.same('m4_p', 'm4_b', '.assoc.txt', '-lmm 4')
        self.assertNotIn('rsM', self.output('m4_p', '.assoc.txt'))
        self.gemma(b + ['-lmm', '1', '-loco', 'all'], 'ml_b')
        self.gemma(p + ['-lmm', '1', '-loco', 'all'], 'ml_p')
        self.same('ml_p', 'ml_b', '.assoc.txt', '-loco all')

    def test_bim_fam_fallback(self):
        # .bim/.fam next to the .pgen instead of .pvar/.psam
        pre = self.path('alt')
        shutil.copy(self.d('hc.pgen'), pre + '.pgen')
        with open(self.d('hc.pvar')) as f, open(pre + '.bim', 'w') as o:
            for ln in f:
                if ln.startswith('#'):
                    continue
                c, pos, rid, ref, alt = ln.split()[:5]
                o.write('%s\t%s\t0\t%s\t%s\t%s\n' % (c, rid, pos, alt, ref))
        with open(self.d('hc.psam')) as f, open(pre + '.fam', 'w') as o:
            for ln in f:
                if not ln.startswith('#'):
                    iid = ln.split()[0]
                    o.write('%s %s 0 0 0 -9\n' % (iid, iid))
        k = self.kin('hc')
        common = ['-p', self.d('pheno.txt'), '-k', k, '-lmm', '4']
        self.gemma(['-pfile', self.d('hc')] + common, 'pv')
        self.gemma(['-pfile', pre] + common, 'bf')
        self.same('bf', 'pv', '.assoc.txt', '.bim/.fam')

    def test_errors(self):
        k = self.kin('hc')
        short = self.write('short.txt', '\n'.join(['0.1'] * 39))
        cases = [
            (['-pfile', self.d('hc'), '-a', self.d('hc_anno.txt'), '-p', self.d('pheno.txt'),
              '-k', k, '-lmm', '1'], '-a'),
            (['-pfile', self.d('hc'), '-p', short, '-k', k, '-lmm', '1'], '40'),
            (['-pfile', self.d('hc'), '-k', k, '-lmm', '1'], '-p'),
            (['-pfile', self.path('missing'), '-p', self.d('pheno.txt'), '-gk', '1'], 'missing'),
            (['-pfile', self.d('hc'), '-g', self.d('hc_geno.txt'), '-p', self.d('pheno.txt'),
              '-gk', '1'], '-g'),
        ]
        for i, (args, word) in enumerate(cases):
            p = self.gemma(args, 'e%d' % i, check=False)
            self.assertNotEqual(p.returncode, 0, ' '.join(args))
            self.assertIn('-pfile', p.stdout, ' '.join(args))
            self.assertIn(word, p.stdout, ' '.join(args))
        # compressed .pvar is not read (phase 1)
        pre = self.path('zst')
        shutil.copy(self.d('hc.pgen'), pre + '.pgen')
        shutil.copy(self.d('hc.psam'), pre + '.psam')
        open(pre + '.pvar.zst', 'wb').write(b'\x28\xb5\x2f\xfd')
        p = self.gemma(['-pfile', pre, '-p', self.d('pheno.txt'), '-gk', '1'], 'z', check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn('.pvar.zst', p.stdout)


if __name__ == '__main__':
    unittest.main()
