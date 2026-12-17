"""-threads N (v05): per-SNP tests in parallel; results must not depend on N.

The association output of -lmm 1/2/3/4 (BIMBAM and PLINK), -loco and -gxe is
byte-identical for -threads 1 and -threads 4 (1 BLAS thread). The log records the
number (`SNP threads`), -h 8 documents the option, and -threads 0 is an error.
Builds without OpenMP run in one thread and warn; the outputs are then trivially equal.
TESTING=1 builds also report the number of threads the per-SNP tests actually used
(GEMMA_TEST_REPORT_THREADS), which must be the -threads value: in v05 the LMM's copy of
it was left uninitialised and the outputs were "identical" because both runs used one
thread (or failed on garbage counts).
"""
import subprocess
import unittest

from regress import GEMMA, GemmaTest, bimbam_fixture
from test_308_failed_fit import make_fileset


def check_threads_used(test, p, t):
    """TESTING=1 builds print the number of threads of the per-SNP tests; check it."""
    if '**** TESTING:' not in p.stdout or 'built without OpenMP' in p.stdout:
        return
    test.assertIn('per-SNP tests in %s thread(s)' % t, p.stdout, p.stdout[-1500:])


class Threads(GemmaTest):
    def same(self, args, name):
        for t in ('1', '4'):
            p = self.gemma(args + ['-threads', t], '%s_t%s' % (name, t),
                           env={'GEMMA_TEST_REPORT_THREADS': '1'})
            check_threads_used(self, p, t)
        self.assertEqual(self.output(name + '_t1', '.assoc.txt'),
                         self.output(name + '_t4', '.assoc.txt'), name)
        # builds without OpenMP warn and run in one thread
        expect = '1' if 'built without OpenMP' in p.stdout else '4'
        self.assertEqual(self.log_value(name + '_t4', 'SNP threads'), expect)

    def test_plink_lmm_modes(self):
        make_fileset(self, 'd')
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        for mode in ('1', '2', '3', '4'):
            self.same(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', mode], 'p' + mode)

    def test_bimbam_lmm_gxe_loco(self):
        geno, pheno, anno, cvt = bimbam_fixture(n=60, m=300, seed=4)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.write('e.txt', '\n'.join(c.split('\t')[1] for c in cvt.splitlines()) + '\n')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        g = ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt']
        self.same(g + ['-k', 'output/k.cXX.txt', '-lmm', '4'], 'b4')
        self.same(g + ['-k', 'output/k.cXX.txt', '-gxe', 'e.txt', '-lmm', '4'], 'gxe')
        self.same(g + ['-loco', '1', '-k', 'output/k.cXX.txt', '-lmm', '1'], 'loco')

    def test_option(self):
        h = subprocess.run([GEMMA, '-h', '8'], stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True)
        self.assertIn('-threads', h.stdout)
        geno, pheno, anno, _ = bimbam_fixture()
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1', '-threads', '0'], 'z',
                       check=False)
        self.assertEqual(p.returncode, 1, p.stdout[-1000:])
        self.assertIn('ERROR', p.stdout)


if __name__ == '__main__':
    unittest.main()
