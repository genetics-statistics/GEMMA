"""#273 and N1: when the Newton refinement of a lambda root does not converge (it cycles
next to l_min = 1e-5), v0.98.5 discarded the whole fit (lambda, log-likelihood nan),
although Brent had bracketed the root.  Expected: the root is refined by Brent to the
same tolerance and used.  Data: the BXD example (rs50259190 and rs33872015 with
covariates, REML; the same happens for the MLE fit of SNP 1_5861128 in #273's data).
"""
import math
import os
import unittest

from regress import GemmaTest, ROOT

EX = os.path.join(ROOT, 'example')
SNPS = ['rs50259190', 'rs33872015']


def rows(text):
    lines = [ln.split('\t') for ln in text.splitlines()]
    return {r[1]: dict(zip(lines[0], r)) for r in lines[1:]}


class NewtonFallback(GemmaTest):
    def test_bxd_snps_have_a_remle_fit(self):
        base = ['-g', os.path.join(EX, 'BXD_geno.txt.gz'), '-p', os.path.join(EX, 'BXD_pheno.txt'),
                '-a', os.path.join(EX, 'BXD_snps.txt'), '-c', os.path.join(EX, 'BXD_covariates2.txt')]
        self.gemma(base + ['-gk', '1'], 'k')
        self.write('snps.txt', '\n'.join(SNPS) + '\n')
        for mode in ('1', '4'):
            self.gemma(base + ['-k', 'output/k.cXX.txt', '-snps', 'snps.txt', '-maf', '0.1',
                               '-lmm', mode], 'm' + mode)
            r = rows(self.output('m' + mode, '.assoc.txt'))
            for rs in SNPS:
                lam = float(r[rs]['l_remle'])
                self.assertTrue(1e-5 <= lam <= 1e-4, '-lmm %s %s l_remle = %s' % (mode, rs, lam))
                for c in ('beta', 'se', 'p_wald'):
                    self.assertTrue(math.isfinite(float(r[rs][c])), '-lmm %s %s %s = %s'
                                    % (mode, rs, c, r[rs][c]))
                self.assertTrue(0 < float(r[rs]['p_wald']) <= 1)


if __name__ == '__main__':
    unittest.main()
