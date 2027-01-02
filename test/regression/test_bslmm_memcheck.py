"""BSLMM reads memory before it is set (found by the v14b valgrind gate; present in v0.98.5).

1. MatrixCalcLR (the per-SNP LRTs that rank SNPs for BSLMM's proposals) allocated its Uab
   workspace without zeroing it. CalcUab for the null model leaves the genotype columns
   unset, and CalcPab reads them (lmm.cpp, CalcPab), so every linear or probit BSLMM run
   reads uninitialised memory in the proposal set-up.
2. BSLMM::SetXgamma (add/swap step) tests mapRank2in_remove.count(rank_old[i_old]) (and
   j_old) after all old SNPs are consumed, one element past the end of rank_old. BVSR
   (-rmin 1 -rmax 1) reaches it on this fixture.

The test runs GEMMA under Valgrind memcheck and fails on any "uninitialised value" error
with a frame in one of GEMMA's own source files (frames in BLAS, GSL or libc alone do not
count). Memcheck is slow and not everywhere, so the module only runs when GEMMA_MEMCHECK
is set: GEMMA_MEMCHECK=1 uses `valgrind` from PATH, any other value is the path of the
valgrind binary. Build GEMMA with -g so frames carry file names. OPENBLAS_CORETYPE
defaults to Haswell here, because memcheck cannot run OpenBLAS's AVX-512 kernels.
"""
import glob
import os
import re
import shutil
import subprocess
import unittest

from regress import GEMMA, ROOT, GemmaTest, bimbam_fixture

_MC = os.environ.get('GEMMA_MEMCHECK', '')
VALGRIND = (shutil.which('valgrind') if _MC == '1' else _MC) if _MC else None
SOURCES = {os.path.basename(f) for f in glob.glob(os.path.join(ROOT, 'src', '*.[ch]*'))}
FRAME = re.compile(r'\(([A-Za-z0-9_]+\.(?:cpp|h)):(\d+)\)')


@unittest.skipUnless(VALGRIND and os.path.exists(VALGRIND),
                     'set GEMMA_MEMCHECK=1 (or the valgrind path) to run memcheck tests')
class BslmmMemcheck(GemmaTest):
    def setUp(self):
        super().setUp()
        geno, pheno, anno, _ = bimbam_fixture(n=60, m=40, seed=7)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        self.base = ['-g', 'g.txt', '-a', 'a.txt', '-p', 'p.txt',
                     '-w', '50', '-s', '200', '-seed', '3']

    def memcheck(self, args, out):
        """Run gemma under memcheck; return the uninitialised-value errors that have a
        frame in GEMMA's sources, as a list of (first such frame, error text)."""
        log = self.path(out + '.vg.log')
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
        env.setdefault('OPENBLAS_CORETYPE', 'Haswell')
        p = subprocess.run([VALGRIND, '--tool=memcheck', '--track-origins=yes',
                            '--num-callers=30', '--log-file=' + log, GEMMA] + args +
                           ['-outdir', self.path('output'), '-o', out],
                           cwd=self.dir, env=env, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True, timeout=3600)
        self.assertEqual(p.returncode, 0, p.stdout[-3000:])
        with open(log, errors='replace') as f:
            text = f.read()
        found = []
        for blk in re.split(r'\n==\d+== \n', text):
            if 'uninitialised' not in blk:
                continue
            ours = [m.group(0) for m in FRAME.finditer(blk) if m.group(1) in SOURCES]
            if ours:
                found.append((ours[0], blk[:1500]))
        return found

    def check(self, args, out):
        found = self.memcheck(args, out)
        self.assertEqual(found, [], '%d uninitialised reads in GEMMA code, first at %s:\n%s'
                         % (len(found), found[0][0], found[0][1]) if found else '')

    def test_bslmm_proposal_lrt(self):
        self.check(self.base + ['-bslmm', '1'], 'b1')

    def test_bvsr_set_xgamma(self):
        self.check(self.base + ['-bslmm', '1', '-rmin', '1', '-rmax', '1'], 'bvsr')


if __name__ == '__main__':
    unittest.main()
