"""Wall-clock lines in the log (v10a A2, v09 decision 9).

GEMMA's "time on ..." lines are processor time (clock(), summed over all threads), as in
0.98.5; they stay unchanged because log parsers read them. Each one is followed by the
elapsed (wall-clock) time of the same step, and the total by the total elapsed time:

  ## total computation time = 0.0213 min
  ## total wall-clock time = 0.00412 min
  ##      time on optimization = 0.0185 min
  ##      wall-clock time, optimization = 0.00301 min
"""
import math
import re
import time
import unittest

from regress import GemmaTest, bimbam_fixture

CPU_RE = re.compile(r'^##      time on (.+) = (\S+) min $')
WALL_RE = re.compile(r'^##      wall-clock time, (.+) = (\S+) min$')


class WallClockLog(GemmaTest):
    def data(self, n=60, m=40):
        geno, pheno, anno, cvt = bimbam_fixture(n=n, m=m, seed=3)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.write('c.txt', cvt)
        return ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt']

    def run_and_check(self, args, out, threads=1):
        t0 = time.time()
        self.gemma(args + ['-threads', str(threads)], out,
                   env={'OPENBLAS_NUM_THREADS': str(threads), 'OMP_NUM_THREADS': str(threads)})
        elapsed_min = (time.time() - t0) / 60.0
        lines = self.output(out, '.log.txt').splitlines()
        i = [k for k, ln in enumerate(lines) if ln.startswith('## total computation time = ')]
        self.assertEqual(len(i), 1, 'total computation time line')
        i = i[0]
        self.assertRegex(lines[i], r'^## total computation time = \S+ min $')
        m = re.match(r'^## total wall-clock time = (\S+) min$', lines[i + 1])
        self.assertIsNotNone(m, 'total wall-clock line after the CPU total: ' + lines[i + 1])
        total = float(m.group(1))
        self.assertTrue(math.isfinite(total) and total >= 0.0, total)
        self.assertLessEqual(total, elapsed_min + 1e-3)
        steps = []
        for k, ln in enumerate(lines):
            c = CPU_RE.match(ln)
            if not c:
                continue
            w = WALL_RE.match(lines[k + 1]) if k + 1 < len(lines) else None
            self.assertIsNotNone(w, 'no wall-clock line after: ' + ln)
            self.assertEqual(w.group(1), c.group(1))
            v = float(w.group(2))
            self.assertTrue(math.isfinite(v) and v >= 0.0, ln)
            self.assertLessEqual(v, total + 1e-3, ln)
            steps.append(c.group(1))
        n_wall = sum(1 for ln in lines if WALL_RE.match(ln))
        self.assertEqual(n_wall, len(steps), 'every wall-clock line follows a CPU line')
        return steps

    def test_kinship(self):
        steps = self.run_and_check(self.data() + ['-gk', '1'], 'k')
        self.assertEqual(steps, ['calculating relatedness matrix'])

    def test_lmm_one_and_eight_threads(self):
        base = self.data()
        self.gemma(base + ['-gk', '1'], 'k')
        for t in (1, 8):
            steps = self.run_and_check(base + ['-c', 'c.txt', '-k', 'output/k.cXX.txt',
                                               '-lmm', '4'], 'lmm%d' % t, threads=t)
            self.assertEqual(steps, ['eigen-decomposition', 'calculating UtX', 'optimization'])
        # results do not depend on the new lines
        self.assertEqual(self.output('lmm1', '.assoc.txt'), self.output('lmm8', '.assoc.txt'))

    def test_eigen(self):
        base = self.data()
        self.gemma(base + ['-gk', '1'], 'k')
        steps = self.run_and_check(base + ['-k', 'output/k.cXX.txt', '-eigen'], 'eig')
        self.assertEqual(steps, ['eigen-decomposition'])

    def test_bslmm(self):
        steps = self.run_and_check(self.data() + ['-bslmm', '1', '-w', '20', '-s', '50',
                                                  '-seed', '1'], 'bs')
        self.assertEqual(steps, ['calculating relatedness matrix', 'eigen-decomposition',
                                 'calculating UtX', 'proposal', 'mcmc', 'Omega'])


if __name__ == '__main__':
    unittest.main()
