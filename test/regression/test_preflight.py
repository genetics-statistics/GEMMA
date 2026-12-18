"""Phase 2 pre-flight checks (#306, #276, #175, #270, #298, #252, #249, #72, N2).

#72 (v04): rare SNPs in the standardized relatedness matrix (-gk 2) are reported.

Each check warns, naming what is wrong and how to fix it.  None of them stops a run:
runs that fail today still fail (at the same place, now after the warning), runs that
succeed today still succeed with the same results.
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


class Preflight(GemmaTest):
    def fixture(self, n=30, m=24, n_pheno=1):
        geno, pheno, anno, cvt = bimbam_fixture(n=n, m=m, n_pheno=n_pheno)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        return geno, pheno, cvt

    def run_gemma(self, args, out):
        return self.gemma(args, out, check=False)

    def test_collinear_covariates(self):
        self.fixture()
        r = random.Random(5)
        v = [round(r.gauss(0, 1), 4) for _ in range(30)]  # 2 * v is exact in %.4f
        self.write('c.txt', ''.join('1\t%.4f\t%.4f\t%.4f\n' % (x, r.gauss(0, 1), 2 * x)
                                    for x in v))
        p = self.run_gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', 'c.txt',
                            '-lm', '1'], 'cvt')
        self.assertIn('WARNING', p.stdout)
        self.assertIn('collinear', p.stdout)
        # column 4 = 2 x column 2; pivoting decides which of the two is named first
        self.assertTrue('column 2 is a linear combination of column(s) 4' in p.stdout or
                        'column 4 is a linear combination of column(s) 2' in p.stdout,
                        p.stdout)

    def test_full_rank_covariates_no_warning(self):
        _, _, cvt = self.fixture()
        self.write('c.txt', cvt)
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', 'c.txt',
                        '-lm', '1'], 'ok')
        self.assertNotIn('collinear', p.stdout)

    def test_constant_phenotype(self):
        self.fixture()
        self.write('p.txt', '1.5\n' * 30)
        p = self.run_gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lm', '1'], 'const')
        self.assertIn('constant', p.stdout)

    def test_tiny_phenotype_variance(self):
        # #309 / decision 2: safe_sqrt treats only -1e-12 <= d < 0 as round-off, which is
        # large relative to the variances of a phenotype on a tiny scale
        _, pheno, _ = self.fixture()
        self.write('p.txt', ''.join('%.6g\n' % (float(v) * 1e-4) for v in pheno.split()))
        p = self.run_gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lm', '1'], 'tiny')
        self.assertIn('variance', p.stdout)
        self.assertIn('rescal', p.stdout)

    def test_ordinary_phenotype_no_variance_warning(self):
        self.fixture()
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lm', '1'], 'ord')
        self.assertNotIn('rescal', p.stdout)

    def test_fam_case_control_hint(self):
        # #298: PLINK wrote the 0 controls as -9, the remaining cases are all 1
        make_fileset(self, 'd', n=20)
        fam = open(self.path('d.fam')).read().splitlines()
        fam = [' '.join(l.split()[:5] + ['-9' if i % 2 else '1']) for i, l in enumerate(fam)]
        self.write('d.fam', '\n'.join(fam) + '\n')
        p = self.run_gemma(['-bfile', 'd', '-lm', '1'], 'fam')
        self.assertIn('constant', p.stdout)
        self.assertIn('-9', p.stdout)
        self.assertIn('PLINK', p.stdout)

    def test_short_covariate_file(self):
        # N2: with -nind a covariate file may be shorter than the phenotype file
        _, _, cvt = self.fixture()
        self.write('c.txt', '\n'.join(cvt.splitlines()[:20]) + '\n')
        p = self.run_gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-c', 'c.txt',
                            '-nind', '20', '-lm', '1'], 'short')
        self.assertIn('20 rows', p.stdout)
        self.assertIn('30', p.stdout)

    def test_correlated_phenotypes_mvlmm(self):
        _, pheno, _ = self.fixture(n_pheno=1)
        self.write('p2.txt', ''.join('%s\t%s\n' % (v, v) for v in pheno.split()))
        self.gemma(['-g', 'g.txt', '-p', 'p2.txt', '-gk', '1'], 'k')
        p = self.run_gemma(['-g', 'g.txt', '-p', 'p2.txt', '-a', 'a.txt', '-k',
                            'output/k.cXX.txt', '-n', '1', '2', '-lmm', '1'], 'mv')
        self.assertIn('phenotypes 1 and 2', p.stdout)
        self.assertIn('correlation', p.stdout)

    def test_duplicate_individuals_in_K(self):
        geno, _, _ = self.fixture()
        # individual 2 is a copy of individual 1
        lines = []
        for ln in geno.splitlines():
            f = ln.split(', ')
            f[4] = f[3]
            lines.append(', '.join(f))
        self.write('g.txt', '\n'.join(lines) + '\n')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        p = self.run_gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-k',
                            'output/k.cXX.txt', '-lmm', '1'], 'dup')
        self.assertIn('near-identical', p.stdout)
        self.assertIn('1 pair', p.stdout)

    def rare_snp_fixture(self):
        geno, _, _ = self.fixture(n=200, m=30)
        lines = geno.splitlines()
        f = lines[5].split(', ')
        f[3:] = ['1'] + ['0'] * (len(f) - 4)   # rs6: one copy in 200 individuals
        lines[5] = ', '.join(f)
        self.write('g.txt', '\n'.join(lines) + '\n')

    def test_rare_snps_in_standardized_K(self):
        # #72 "MAF problems": -gk 2 weights each SNP by 1 / (2p(1-p)); with -maf 0 a
        # SNP with MAF 0.0025 gets about 100 times the weight of a common SNP
        self.rare_snp_fixture()
        p = self.run_gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '2', '-maf', '0'], 'k2')
        self.assertIn('are included in the standardized relatedness matrix', p.stdout)
        self.assertIn('1 SNP', p.stdout)

    def test_rare_snps_quiet_for_centred_K_and_default_maf(self):
        self.rare_snp_fixture()
        p = self.run_gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1', '-maf', '0'], 'k1')
        self.assertNotIn('standardized relatedness matrix (-gk 2)', p.stdout)
        p = self.run_gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '2'], 'k2')
        self.assertNotIn('standardized relatedness matrix (-gk 2)', p.stdout)


if __name__ == '__main__':
    unittest.main()
