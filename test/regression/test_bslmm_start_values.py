"""BSLMM, BVSR and probit start values and log values read before they are set (1.1).

BVSR (`-bslmm 1 -rmin 1 -rmax 1`, and probit `-bslmm 3 -rmin 1 -rmax 1`) skips the null
linear mixed model, so PARAM::pve_null, pve_se_null, trace_G and the null-model
log-likelihoods were never set (PARAM did not initialise them either). BSLMM::MCMC then
started from h = pve_null (memory garbage, e.g. 6.95e-310) and computed
rho = PVE / h, which gave `-nan` for the rho column of the .hyp.txt file on some builds;
the log printed garbage for the null-model lines. Present in v0.98.5, 1.0.0 and 1.0.1.

Expected (Xiang, REPLY_gemma_v14_1 decision 6): BVSR starts from h = 0.1 and rho = 1
(the fallbacks InitialMCMC already has for pve_null = 0 and trace_G = 0), rho is 1 in
every draw, and the null-model log lines print nan (as decision 12 of 2026-12-16).

The second class runs the other option combinations (linear/probit BSLMM, BVSR, rho
fixed at 0 or 0.5, fixed h and pi, small -smax, -k, -bslmm 2, prediction)
and checks that start values and outputs are finite and inside their bounds. The
pattern-init and valgrind gates run these tests, so every combination is also checked
for reads of uninitialised memory.
"""
import math
import unittest

from regress import GemmaTest, bimbam_fixture

NULL_KEYS = ('REMLE log-likelihood in the null model',
             'MLE log-likelihood in the null model',
             'pve estimate in the null model', 'se(pve) in the null model')


def table(text):
    rows = [ln.split('\t') for ln in text.strip('\n').split('\n')]
    head = [h.strip() for h in rows[0] if h.strip()]
    return head, [[v.strip() for v in r[:len(head)]] for r in rows[1:]]


class Fixture(GemmaTest):
    def setUp(self):
        super().setUp()
        geno, pheno, anno, _ = bimbam_fixture(n=60, m=40, seed=7)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        y = [float(v) for v in pheno.split()]
        med = sorted(y)[len(y) // 2]
        self.write('b.txt', '\n'.join('1' if v > med else '0' for v in y) + '\n')
        self.base = ['-g', 'g.txt', '-a', 'a.txt', '-w', '50', '-s', '200', '-seed', '3']

    def start(self, out):
        return {k: float(self.log_value(out, 'initial value of ' + k))
                for k in ('h', 'rho', 'pi')}

    def hyp(self, out):
        head, rows = table(self.output(out, '.hyp.txt'))
        return {h: [float(r[i]) for r in rows] for i, h in enumerate(head)}


class BvsrStartValues(Fixture):
    def check_bvsr(self, out):
        s = self.start(out)
        self.assertEqual(s['h'], 0.1, 'initial h')
        self.assertEqual(s['rho'], 1.0, 'initial rho')
        rho = self.hyp(out)['rho']
        self.assertTrue(all(v == 1.0 for v in rho), 'rho column: %s' % rho[:5])
        for key in NULL_KEYS:
            v = self.log_value(out, key)
            self.assertTrue(math.isnan(float(v)), '%s = %s' % (key, v))

    def test_bvsr(self):
        self.gemma(self.base + ['-p', 'p.txt', '-bslmm', '1', '-rmin', '1', '-rmax', '1'],
                   'bvsr')
        self.check_bvsr('bvsr')

    def test_probit_bvsr(self):
        self.gemma(self.base + ['-p', 'b.txt', '-bslmm', '3', '-rmin', '1', '-rmax', '1'],
                   'pbvsr')
        self.check_bvsr('pbvsr')

    def test_bvsr_reproducible(self):
        a = ['-p', 'p.txt', '-bslmm', '1', '-rmin', '1', '-rmax', '1']
        self.gemma(self.base + a, 'r1')
        self.gemma(self.base + a, 'r2')
        self.assertEqual(self.output('r1', '.hyp.txt'), self.output('r2', '.hyp.txt'))


class BslmmOptionSweep(Fixture):
    """Finite start values and outputs inside their bounds for each combination."""

    def run_case(self, out, args, rho=(0.0, 1.0), h=(0.0, 1.0)):
        self.gemma(self.base + args, out)
        s = self.start(out)
        for k, v in s.items():
            self.assertTrue(math.isfinite(v), '%s: initial %s = %s' % (out, k, v))
        self.assertTrue(h[0] <= s['h'] <= h[1], '%s: initial h %s' % (out, s['h']))
        self.assertTrue(rho[0] <= s['rho'] <= rho[1], '%s: initial rho %s' % (out, s['rho']))
        self.assertTrue(0 < s['pi'] <= 1, '%s: initial pi %s' % (out, s['pi']))
        hy = self.hyp(out)
        for col, vals in hy.items():
            if col in ('pve', 'pge') and '-bslmm' in args and args[args.index('-bslmm') + 1] == '3':
                continue  # probit: pve/pge may be nan on tiny data
            for v in vals:
                self.assertTrue(math.isfinite(v), '%s: %s = %s' % (out, col, v))
        self.assertTrue(all(rho[0] <= v <= rho[1] for v in hy['rho']), out)
        self.assertTrue(all(h[0] <= v <= h[1] for v in hy['h']), out)
        head, rows = table(self.output(out, '.param.txt'))
        for name in ('alpha', 'beta', 'gamma'):
            i = head.index(name)
            self.assertTrue(all(math.isfinite(float(r[i])) for r in rows), out + ' ' + name)

    def test_linear_bslmm(self):
        self.run_case('b1', ['-p', 'p.txt', '-bslmm', '1'])

    def test_rho_fixed_0(self):
        self.run_case('r0', ['-p', 'p.txt', '-bslmm', '1', '-rmin', '0', '-rmax', '0'],
                      rho=(0.0, 0.0))

    def test_rho_fixed_half(self):
        self.run_case('r5', ['-p', 'p.txt', '-bslmm', '1', '-rmin', '0.5', '-rmax', '0.5'],
                      rho=(0.5, 0.5))

    def test_h_fixed(self):
        self.run_case('h3', ['-p', 'p.txt', '-bslmm', '1', '-hmin', '0.3', '-hmax', '0.3'],
                      h=(0.3, 0.3))

    def test_pi_fixed_small_smax(self):
        self.run_case('pi', ['-p', 'p.txt', '-bslmm', '1', '-pmin', '-1', '-pmax', '-1',
                             '-smin', '1', '-smax', '5'])

    def test_with_kinship(self):
        # (BSLMM does not take covariates: -bslmm with -c is an error)
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        self.run_case('kk', ['-p', 'p.txt', '-bslmm', '1', '-k', 'output/k.cXX.txt'])

    def test_bvsr_fixed_h(self):
        self.run_case('bh', ['-p', 'p.txt', '-bslmm', '1', '-rmin', '1', '-rmax', '1',
                             '-hmin', '0.4', '-hmax', '0.4'], rho=(1.0, 1.0), h=(0.4, 0.4))

    def test_probit(self):
        self.run_case('p3', ['-p', 'b.txt', '-bslmm', '3'])

    def test_ridge_and_prediction(self):
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-bslmm', '2'], 'b2')
        head, rows = table(self.output('b2', '.param.txt'))
        i = head.index('alpha')
        self.assertTrue(all(math.isfinite(float(r[i])) for r in rows))
        for key in ('pve estimate in the null model', 'se(pve) in the null model'):
            self.assertTrue(math.isfinite(float(self.log_value('b2', key))), key)
        # prediction from a linear BSLMM fit with every 7th phenotype masked
        with open(self.path('p.txt')) as f:
            ph = f.read().split()
        self.write('pm.txt', '\n'.join('NA' if i % 7 == 0 else v
                                       for i, v in enumerate(ph)) + '\n')
        self.gemma(self.base + ['-p', 'pm.txt', '-bslmm', '1'], 'bm')
        self.gemma(['-g', 'g.txt', '-p', 'pm.txt', '-a', 'a.txt', '-gk', '1'], 'km')
        self.gemma(['-g', 'g.txt', '-p', 'pm.txt', '-a', 'a.txt', '-predict', '1',
                    '-epm', 'output/bm.param.txt', '-emu', 'output/bm.log.txt',
                    '-ebv', 'output/bm.bv.txt', '-k', 'output/km.cXX.txt'], 'pr')
        pr = [v for v in self.output('pr', '.prdt.txt').split() if v != 'NA']
        self.assertTrue(pr and all(math.isfinite(float(v)) for v in pr))


if __name__ == '__main__':
    unittest.main()
