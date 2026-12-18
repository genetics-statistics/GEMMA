"""#311 (CRLF line endings) and #310 (no newline after the last line).

Every text input is rewritten with Windows line endings, or without the final newline,
one file at a time; GEMMA must give exactly the same results and counts as with the
Unix file.  The genotype file has a missing genotype (NA) in the last column (#311: it
was read as 0 with CRLF); the phenotype of the first individual is missing, and a
separate test has the missing phenotype on the last line.
"""
import os
import struct
import unittest

from regress import GemmaTest, bimbam_fixture

VARIANTS = {'crlf': dict(newline='\r\n'), 'noeol': dict(final_newline=False),
            'crlf_noeol': dict(newline='\r\n', final_newline=False)}
COUNTS = ['number of total individuals', 'number of analyzed individuals',
          'number of total SNPs/var', 'number of analyzed SNPs/var']


def bimbam_texts(pheno_na_row=0):
    geno, pheno, anno, cvt = bimbam_fixture(n=30, m=24, seed=3)
    g = geno.splitlines()
    g[6] = g[6].rsplit(',', 1)[0] + ', NA'          # rs7: last individual missing
    p = pheno.splitlines()
    p[pheno_na_row] = 'NA'
    snps = '\n'.join('rs%d' % j for j in range(1, 25) if j != 5) + '\n'
    env = '\n'.join(str((i * 7) % 3 % 2) for i in range(30)) + '\n'
    return {'geno': '\n'.join(g) + '\n', 'pheno': '\n'.join(p) + '\n', 'anno': anno,
            'cvt': cvt, 'snps': snps, 'env': env}


class LineEndings(GemmaTest):
    def files(self, texts, variant=None, which=None):
        """Write all inputs as Unix text, except `which`, written as `variant`."""
        for key, text in texts.items():
            kw = VARIANTS[variant] if key == which else {}
            self.write(key + '.txt', text, **kw)

    def check_same(self, texts, keys, args, label, extra_files=()):
        """Run `args` with Unix inputs, then with each file in `keys` as each variant."""
        self.files(texts)
        self.gemma(args, 'unix')
        ref = self.output('unix', '.assoc.txt')
        ref_counts = [self.log_value('unix', k) for k in COUNTS]
        problems = []
        for which in keys:
            for variant in VARIANTS:
                self.files(texts, variant, which)
                out = '%s_%s' % (which, variant)
                p = self.gemma(args, out, check=False)
                if p.returncode != 0:
                    problems.append('%s %s: exit %d' % (which, variant, p.returncode))
                    continue
                counts = [self.log_value(out, k) for k in COUNTS]
                if counts != ref_counts:
                    problems.append('%s %s: counts %s, Unix file %s'
                                    % (which, variant, counts, ref_counts))
                if self.output(out, '.assoc.txt') != ref:
                    problems.append('%s %s: results differ from the Unix file' % (which, variant))
        self.assertEqual(problems, [], '%s:\n  ' % label + '\n  '.join(problems))

    def test_bimbam_lm(self):
        t = bimbam_texts()
        self.check_same(t, ['geno', 'pheno', 'anno', 'cvt', 'snps'],
                        ['-g', 'geno.txt', '-p', 'pheno.txt', '-a', 'anno.txt',
                         '-c', 'cvt.txt', '-snps', 'snps.txt', '-lm', '1', '-miss', '0.1'],
                        '-lm 1')

    def test_bimbam_missing_genotype_filter(self):
        # -miss 0.02: rs7 (1 of 29 missing) must be filtered out with any line end
        t = bimbam_texts()
        self.check_same(t, ['geno'], ['-g', 'geno.txt', '-p', 'pheno.txt', '-lm', '1',
                                      '-miss', '0.02'], '-lm 1 -miss 0.02')

    def test_missing_phenotype_on_last_line(self):
        t = bimbam_texts(pheno_na_row=-1)
        self.check_same(t, ['pheno'], ['-g', 'geno.txt', '-p', 'pheno.txt', '-lm', '1'],
                        '-lm 1, NA phenotype on the last line')

    def kinship(self, texts):
        self.files(texts)
        self.gemma(['-g', 'geno.txt', '-p', 'pheno.txt', '-gk', '1'], 'kin')
        with open(self.path('output/kin.cXX.txt')) as f:
            return f.read()

    def test_bimbam_lmm_kinship(self):
        t = bimbam_texts()
        t['kin'] = self.kinship(t)
        self.check_same(t, ['geno', 'pheno', 'anno', 'cvt', 'kin'],
                        ['-g', 'geno.txt', '-p', 'pheno.txt', '-a', 'anno.txt',
                         '-c', 'cvt.txt', '-k', 'kin.txt', '-lmm', '1'], '-lmm 1')

    def write_bed(self, geno_text, prefix):
        """PLINK .bed/.bim from the BIMBAM genotype text (NA -> missing)."""
        code = {'0': 0b11, '1': 0b10, '2': 0b00, 'NA': 0b01}
        bim, bed = [], bytearray(b'\x6c\x1b\x01')
        for j, ln in enumerate(geno_text.splitlines()):
            toks = [x.strip() for x in ln.split(',')]
            bim.append('%d\t%s\t0\t%d\t%s\t%s' % (1 + (j >= 12), toks[0], 1000 * (j + 1),
                                                 toks[1], toks[2]))
            g = toks[3:]
            for k in range(0, len(g), 4):
                byte = 0
                for i, v in enumerate(g[k:k + 4]):
                    byte |= code[v] << (2 * i)
                bed.append(byte)
        with open(self.path(prefix + '.bed'), 'wb') as f:
            f.write(bytes(bed))
        return '\n'.join(bim) + '\n'

    def test_plink_lmm_gxe(self):
        t = bimbam_texts()
        t['kin'] = self.kinship(t)
        bim = self.write_bed(t['geno'], 'pl')
        fam = '\n'.join('f%d\ti%d\t0\t0\t0\t%s' % (i, i, v if v != 'NA' else '-9')
                        for i, v in enumerate(t['pheno'].splitlines())) + '\n'
        # .bim/.fam are named pl.bim/pl.fam: write them through the same mechanism
        t2 = dict(t)
        t2['pl.bim'] = bim
        t2['pl.fam'] = fam

        def files(texts, variant=None, which=None):
            for key, text in texts.items():
                kw = VARIANTS[variant] if key == which else {}
                name = key if key.startswith('pl.') else key + '.txt'
                self.write(name, text, **kw)
        self.files = files
        self.check_same(t2, ['pl.bim', 'pl.fam', 'kin', 'env', 'cvt'],
                        ['-bfile', 'pl', '-k', 'kin.txt', '-c', 'cvt.txt',
                         '-gxe', 'env.txt', '-lmm', '1'], 'PLINK -gxe -lmm 1')


if __name__ == '__main__':
    unittest.main()
