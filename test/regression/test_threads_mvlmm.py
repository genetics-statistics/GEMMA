"""-threads N for the multivariate LMM (v05): -lmm 1/2/3/4 with two phenotypes gives
byte-identical association output for -threads 1 and -threads 4 (BIMBAM and PLINK).
TESTING=1 builds also check the number of threads the per-SNP tests used."""
import random
import unittest

from regress import GemmaTest, bimbam_fixture
from test_threads import check_threads_used
import test_309_safe_sqrt


class ThreadsMvlmm(GemmaTest):
    def same(self, args, name):
        for t in ('1', '4'):
            p = self.gemma(args + ['-threads', t], '%s_t%s' % (name, t),
                           env={'GEMMA_TEST_REPORT_THREADS': '1'})
            check_threads_used(self, p, t)
        self.assertEqual(self.output(name + '_t1', '.assoc.txt'),
                         self.output(name + '_t4', '.assoc.txt'), name)

    def test_bimbam_modes(self):
        geno, pheno, anno, _ = bimbam_fixture(n=80, m=200, seed=6, n_pheno=2)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        for mode in ('1', '2', '3', '4'):
            self.same(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-n', '1', '2',
                       '-k', 'output/k.cXX.txt', '-lmm', mode], 'm' + mode)

    def test_plink(self):
        test_309_safe_sqrt.make_fileset(self, 'd', 100, 300, 3)
        r = random.Random(9)  # an independent second phenotype
        fam = open(self.path('d.fam')).read().splitlines()
        self.write('d.fam', '\n'.join('%s %.4f' % (ln, r.gauss(0, 1)) for ln in fam) + '\n')
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        self.same(['-bfile', 'd', '-n', '1', '2', '-k', 'output/k.cXX.txt', '-lmm', '4'], 'p4')


if __name__ == '__main__':
    unittest.main()
