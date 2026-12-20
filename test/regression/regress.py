"""Helpers for GEMMA regression tests (one test module per issue or group of issues).

Tests run the binary given by the environment variable GEMMA (default: bin/gemma) on
small synthetic fixtures written into a temporary directory, so no data is committed.
"""
import os
import random
import shutil
import subprocess
import tempfile
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
GEMMA = os.path.abspath(os.environ.get('GEMMA', os.path.join(ROOT, 'bin', 'gemma')))


class GemmaTest(unittest.TestCase):
    """Base class: a fresh temporary directory per test and a gemma() runner."""

    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix='gemma-regress-')

    def tearDown(self):
        if os.environ.get('KEEP_REGRESS_OUTPUT'):
            print('kept', self.dir)
        else:
            shutil.rmtree(self.dir)

    def path(self, name):
        return os.path.join(self.dir, name)

    def write(self, name, text, newline='\n', final_newline=True):
        """Write lines of `text` (given with \\n) using `newline`; optionally drop the
        newline after the last line."""
        lines = text.rstrip('\n').split('\n')
        data = newline.join(lines) + (newline if final_newline else '')
        with open(self.path(name), 'w', newline='') as f:
            f.write(data)
        return self.path(name)

    def gemma(self, args, out, check=True, env=None):
        """Run gemma with `args` (list) writing to <dir>/output/<out>.*; returns the
        CompletedProcess. Fails the test on a non-zero exit when check is true."""
        e = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
        e.update(env or {})
        p = subprocess.run([GEMMA] + list(args) + ['-outdir', self.path('output'), '-o', out],
                           cwd=self.dir, env=e, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True, timeout=300)
        if check and p.returncode != 0:
            self.fail('gemma %s exited %d:\n%s' % (' '.join(args), p.returncode, p.stdout[-3000:]))
        return p

    def output(self, out, suffix):
        with open(self.path(os.path.join('output', out + suffix))) as f:
            return f.read()

    def log_value(self, out, key):
        """Value of '## key = value' in <out>.log.txt (first match), as a string."""
        for ln in self.output(out, '.log.txt').splitlines():
            body = ln.lstrip('#').strip()
            if '=' in body and body.partition('=')[0].strip() == key:
                return body.partition('=')[2].strip()
        self.fail('%s: no log key %r' % (out, key))


def bimbam_fixture(n=30, m=24, seed=1, n_pheno=1):
    """Synthetic BIMBAM data as text: (geno, pheno, anno, cvt).

    Genotypes 0/1/2 with allele frequencies in [0.15, 0.5]; SNPs on chromosomes 1 and 2;
    a phenotype that depends on the first SNP; an intercept + one random covariate.
    """
    r = random.Random(seed)
    geno, anno, X = [], [], []
    for j in range(m):
        p = r.uniform(0.15, 0.5)
        x = [(r.random() < p) + (r.random() < p) for _ in range(n)]
        X.append(x)
        geno.append('rs%d, A, G, %s' % (j + 1, ', '.join(str(v) for v in x)))
        anno.append('rs%d, %d, %d' % (j + 1, 1000 * (j + 1), 1 + (j >= m // 2)))
    pheno = []
    for i in range(n):
        pheno.append('\t'.join('%.4f' % (0.8 * X[0][i] + r.gauss(0, 1)) for _ in range(n_pheno)))
    cvt = ['1\t%.4f' % r.gauss(0, 1) for _ in range(n)]
    return ('\n'.join(geno) + '\n', '\n'.join(pheno) + '\n', '\n'.join(anno) + '\n',
            '\n'.join(cvt) + '\n')
