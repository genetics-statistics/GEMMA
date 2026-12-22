"""-blas-threads N (v08, Xiang's decision 8): OpenBLAS threads outside the per-SNP regions.

-threads (per-SNP tests) and the BLAS thread count stay separate. -blas-threads N sets the
number of OpenBLAS threads for the BLAS/LAPACK work outside the per-SNP loops (kinship,
eigendecomposition, UtX, BSLMM); without it GEMMA keeps the environment's
(OPENBLAS_NUM_THREADS, else OpenBLAS's own default). Inside the per-SNP regions BLAS runs in
one thread whenever -threads > 1, and the count is restored afterwards. GEMMA prints both
counts at the start of a run, and the log records both (`threads` in the OpenBLAS section,
`SNP threads`). Results with the same BLAS thread count do not depend on -threads.
Builds without OpenBLAS accept the option, warn and ignore it.
"""
import os
import re
import subprocess
import unittest

from regress import GEMMA, GemmaTest
from test_308_failed_fit import make_fileset


class BlasThreads(GemmaTest):
    def openblas(self, out):
        return 'parallel type' in self.output(out, '.log.txt')

    def thread_line(self, p):
        m = re.search(r'^## threads: .*$', p.stdout, re.M)
        self.assertIsNotNone(m, p.stdout[-2000:])
        return m.group(0)

    def test_help(self):
        h = subprocess.run([GEMMA, '-h', '8'], stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True)
        self.assertIn('-blas-threads', h.stdout)
        self.assertIn('OPENBLAS_NUM_THREADS', h.stdout)

    def test_option_sets_blas_threads(self):
        make_fileset(self, 'd')
        p = self.gemma(['-bfile', 'd', '-gk', '1', '-blas-threads', '3'], 'k3')
        if not self.openblas('k3'):
            self.assertIn('-blas-threads', p.stdout)  # warned: ignored without OpenBLAS
            return
        self.assertEqual(self.log_value('k3', 'threads'), '3')
        self.assertIn('BLAS 3 (-blas-threads)', self.thread_line(p))
        self.assertIn('per-SNP tests 1 (-threads)', self.thread_line(p))

    def test_environment_default_kept(self):
        make_fileset(self, 'd')
        p = self.gemma(['-bfile', 'd', '-gk', '1'], 'k2', env={'OPENBLAS_NUM_THREADS': '2'})
        if not self.openblas('k2'):
            return
        # OpenBLAS caps the environment's count at the CPUs available to the process
        want = str(min(2, len(os.sched_getaffinity(0))))
        self.assertEqual(self.log_value('k2', 'threads'), want)
        self.assertIn('BLAS %s (OPENBLAS_NUM_THREADS)' % want, self.thread_line(p))

    def test_both_counts_logged_and_results_identical(self):
        make_fileset(self, 'd')
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        a = ['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4', '-blas-threads', '2']
        p1 = self.gemma(a + ['-threads', '1'], 't1')
        p4 = self.gemma(a + ['-threads', '4'], 't4')
        self.assertEqual(self.output('t1', '.assoc.txt'), self.output('t4', '.assoc.txt'))
        if 'built without OpenMP' not in p4.stdout:
            self.assertEqual(self.log_value('t4', 'SNP threads'), '4')
            self.assertIn('per-SNP tests 4 (-threads)', self.thread_line(p4))
        if self.openblas('t4'):
            # restored after the per-SNP region (BLAS runs in 1 thread inside it)
            self.assertEqual(self.log_value('t4', 'threads'), '2')
            self.assertIn('BLAS 2 (-blas-threads)', self.thread_line(p1))
        # -blas-threads 1 gives the same output as OPENBLAS_NUM_THREADS=1 without the option
        self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4', '-blas-threads', '1'],
                   'b1', env={'OPENBLAS_NUM_THREADS': '4'})
        self.gemma(['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4'], 'e1')
        self.assertEqual(self.output('b1', '.assoc.txt'), self.output('e1', '.assoc.txt'))

    def test_bad_values(self):
        make_fileset(self, 'd')
        for v in ('0', '-2', 'x'):
            p = self.gemma(['-bfile', 'd', '-gk', '1', '-blas-threads', v], 'z', check=False)
            self.assertEqual(p.returncode, 1, (v, p.stdout[-1000:]))
            self.assertIn('-blas-threads', p.stdout)


if __name__ == '__main__':
    unittest.main()
