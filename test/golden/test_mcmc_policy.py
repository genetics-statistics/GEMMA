#!/usr/bin/env python3
"""Unit tests for the MCMC comparison policy (decision 16, 2026-12-20).

BSLMM chains depend on floating-point results (OpenBLAS kernel, library versions) through
the accept/reject step, so bslmm1_mouse, bslmm1_mouse_k, bslmm3_mouse and predict1_mouse are
compared exactly only with GEMMA_GOLDEN_REFERENCE=1 (Bouchet envs/gemma-dev, 1 BLAS thread).
Elsewhere (CI, other machines) mcmc_rules.tsv gives summary checks:
  bslmm-linear     param.txt, gamma.txt, log and hyp h/rho/pi/n_gamma at the normal
                   tolerance; hyp pve/pge posterior means within 0.01; bv.txt same NA rows,
                   finite, Pearson r >= 0.995
  predict          prdt.txt same NA rows, finite, r >= 0.995; log normal
  bslmm-structure  same files, columns, rows and NA positions, finite values, hyp
                   h/pve/rho/pge in [0, 1]; log normal (no correlation threshold)
bslmm2_mouse (deterministic) stays exact everywhere.

    python3 -B -m unittest discover -s test/golden -p 'test_*.py'
"""
import os
import random
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
sys.path.insert(0, HERE)
import compare as C  # noqa: E402
import run as R  # noqa: E402

HYP = ['h', 'pve', 'rho', 'pge', 'pi', 'n_gamma']


def hyp_rows(seed=1, n=20):
    r = random.Random(seed)
    return [[0.85 + 0.01 * r.random(), 0.90 + 0.01 * r.random(), 0.2 + 0.1 * r.random(),
             0.5 + 0.05 * r.random(), 0.013, 10 + r.randrange(3)] for _ in range(n)]


def bv(seed=2, n=40, na=(0, 5, 9)):
    r = random.Random(seed)
    return [None if i in na else r.gauss(0, 0.3) for i in range(n)]


class Dirs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix='mcmc-policy-')
        self.ref = os.path.join(self.tmp, 'ref')
        self.new = os.path.join(self.tmp, 'new')
        os.makedirs(self.ref)
        os.makedirs(self.new)

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def write(self, side, name, text):
        with open(os.path.join(self.ref if side == 'ref' else self.new, name), 'w') as f:
            f.write(text)

    def both(self, name, text):
        self.write('ref', name, text)
        self.write('new', name, text)

    @staticmethod
    def hyp_text(rows):
        out = '\t'.join(['h  ', 'pve', 'rho', 'pge', 'pi ', 'n_gamma']) + '\n'
        for r in rows:
            out += '\t'.join(['%.6e' % v for v in r[:5]] + ['%d' % r[5]]) + '\n'
        return out

    @staticmethod
    def col_text(vals):
        return ''.join('NA\n' if v is None else '%.6e\n' % v for v in vals)

    def linear_case(self, name='b'):
        """A bslmm-linear reference; returns (hyp rows, bv values)."""
        h, b = hyp_rows(), bv()
        self.write('ref', name + '.hyp.txt', self.hyp_text(h))
        self.write('ref', name + '.bv.txt', self.col_text(b))
        self.both(name + '.param.txt', 'chr\trs\tps\tn_miss\talpha\tbeta\tgamma\n'
                                       '1\trs1\t100\t0\t1.000000e-02\t0.0e+00\t0.0e+00\n')
        self.both(name + '.gamma.txt', 's0\ts1\n383\t547\n12\t7\n')
        self.both(name + '.log.txt', '## pve estimate in the null model = 0.988781\n')
        return h, b

    def check(self, kind):
        errors = []
        C.compare_mcmc(kind, self.ref, self.new, errors)
        return errors


class LinearBslmm(Dirs):
    def test_identical_passes(self):
        h, b = self.linear_case()
        self.write('new', 'b.hyp.txt', self.hyp_text(h))
        self.write('new', 'b.bv.txt', self.col_text(b))
        self.assertEqual(self.check('bslmm-linear'), [])

    def test_pve_pge_means_within_001_pass_row_values_may_differ(self):
        h, b = self.linear_case()
        r = random.Random(9)
        h2 = [row[:1] + [row[1] + r.uniform(-0.02, 0.02) + 0.004] + row[2:3]
              + [row[3] - 0.008] + row[4:] for row in h]
        self.write('new', 'b.hyp.txt', self.hyp_text(h2))
        self.write('new', 'b.bv.txt', self.col_text([None if v is None else v * 1.01 + 0.001
                                                    for v in b]))
        self.assertEqual(self.check('bslmm-linear'), [])

    def test_pve_mean_shift_above_001_fails(self):
        h, b = self.linear_case()
        self.write('new', 'b.hyp.txt', self.hyp_text([row[:1] + [row[1] + 0.012] + row[2:]
                                                      for row in h]))
        self.write('new', 'b.bv.txt', self.col_text(b))
        errors = self.check('bslmm-linear')
        self.assertTrue(any('pve' in e and 'mean' in e for e in errors), errors)

    def test_chain_columns_are_exact(self):
        h, b = self.linear_case()
        h2 = [list(row) for row in h]
        h2[3][2] += 0.001  # rho of one sample
        self.write('new', 'b.hyp.txt', self.hyp_text(h2))
        self.write('new', 'b.bv.txt', self.col_text(b))
        errors = self.check('bslmm-linear')
        self.assertTrue(any('rho' in e for e in errors), errors)

    def test_bv_correlation_below_0995_fails(self):
        h, b = self.linear_case()
        r = random.Random(4)
        self.write('new', 'b.hyp.txt', self.hyp_text(h))
        self.write('new', 'b.bv.txt', self.col_text([None if v is None else v + r.gauss(0, 0.1)
                                                    for v in b]))
        errors = self.check('bslmm-linear')
        self.assertTrue(any('correlation' in e for e in errors), errors)

    def test_bv_na_rows_must_match(self):
        h, b = self.linear_case()
        b2 = list(b)
        b2[1] = None
        self.write('new', 'b.hyp.txt', self.hyp_text(h))
        self.write('new', 'b.bv.txt', self.col_text(b2))
        errors = self.check('bslmm-linear')
        self.assertTrue(any('NA' in e for e in errors), errors)

    def test_param_txt_is_exact(self):
        h, b = self.linear_case()
        self.write('new', 'b.hyp.txt', self.hyp_text(h))
        self.write('new', 'b.bv.txt', self.col_text(b))
        self.write('new', 'b.param.txt', 'chr\trs\tps\tn_miss\talpha\tbeta\tgamma\n'
                                         '1\trs1\t100\t0\t1.100000e-02\t0.0e+00\t0.0e+00\n')
        self.assertTrue(any('alpha' in e for e in self.check('bslmm-linear')))

    def test_nan_in_bv_fails(self):
        h, b = self.linear_case()
        b2 = list(b)
        b2[2] = float('nan')
        self.write('new', 'b.hyp.txt', self.hyp_text(h))
        self.write('new', 'b.bv.txt', self.col_text(b2))
        self.assertTrue(self.check('bslmm-linear'))

    def test_missing_and_unexpected_files(self):
        h, b = self.linear_case()
        self.write('new', 'b.hyp.txt', self.hyp_text(h))
        self.write('new', 'b.extra.txt', '1\n')
        errors = self.check('bslmm-linear')
        self.assertTrue(any('b.bv.txt' in e and 'MISSING' in e for e in errors), errors)
        self.assertTrue(any('unexpected' in e for e in errors), errors)


class Predict(Dirs):
    def test_correlation(self):
        p = bv(seed=5)
        self.write('ref', 'p.prdt.txt', self.col_text(p))
        self.both('p.log.txt', '## number of analyzed individuals = 400\n')
        self.write('new', 'p.prdt.txt', self.col_text([None if v is None else v * 0.98 + 0.002
                                                      for v in p]))
        self.assertEqual(self.check('predict'), [])
        r = random.Random(3)
        self.write('new', 'p.prdt.txt', self.col_text([None if v is None else r.gauss(0, 1)
                                                      for v in p]))
        self.assertTrue(any('correlation' in e for e in self.check('predict')))


class StructureOnly(Dirs):
    def setUp(self):
        super().setUp()
        self.h, self.b = hyp_rows(seed=7), bv(seed=8)
        self.write('ref', 'p3.hyp.txt', self.hyp_text(self.h))
        self.write('ref', 'p3.bv.txt', self.col_text(self.b))
        self.write('ref', 'p3.gamma.txt', 's0\ts1\n383\t547\n12\t7\n')
        self.both('p3.log.txt', '## pve estimate in the null model = 0.512345\n')

    def test_different_chain_passes(self):
        r = random.Random(11)
        self.write('new', 'p3.hyp.txt', self.hyp_text(
            [[r.random() for _ in range(5)] + [r.randrange(50)] for _ in self.h]))
        # uncorrelated breeding values pass: no correlation threshold for bslmm3
        self.write('new', 'p3.bv.txt', self.col_text([None if v is None else r.gauss(0, 1)
                                                     for v in self.b]))
        self.write('new', 'p3.gamma.txt', 's0\ts1\n790\t74\n3\t9\n')
        self.assertEqual(self.check('bslmm-structure'), [])

    def test_out_of_range_fails(self):
        h = [list(row) for row in self.h]
        h[4][1] = 1.2  # pve
        self.write('new', 'p3.hyp.txt', self.hyp_text(h))
        self.write('new', 'p3.bv.txt', self.col_text(self.b))
        self.write('new', 'p3.gamma.txt', 's0\ts1\n383\t547\n12\t7\n')
        self.assertTrue(any('[0, 1]' in e for e in self.check('bslmm-structure')))

    def test_rows_na_and_finite(self):
        self.write('new', 'p3.hyp.txt', self.hyp_text(self.h[:-1]))
        b = list(self.b)
        b[1] = None
        b[3] = float('inf')
        self.write('new', 'p3.bv.txt', self.col_text(b))
        self.write('new', 'p3.gamma.txt', 's0\ts1\n383\t547\n')
        errors = self.check('bslmm-structure')
        self.assertTrue(any('hyp' in e and 'rows' in e for e in errors), errors)
        self.assertTrue(any('NA' in e for e in errors), errors)
        self.assertTrue(any('finite' in e for e in errors), errors)
        self.assertTrue(any('gamma' in e and 'rows' in e for e in errors), errors)

    def test_chain_log_values_only_finite_and_in_range(self):
        # probit: "estimated mean" and "acceptance ratio" come from the chain
        self.both('p3.hyp.txt', self.hyp_text(self.h))
        self.both('p3.bv.txt', self.col_text(self.b))
        self.both('p3.gamma.txt', 's0\ts1\n383\t547\n12\t7\n')
        self.write('ref', 'p3.log.txt', '## pve estimate in the null model = 0.512345\n'
                   '## estimated mean = 0.200765\n## acceptance ratio = 0.158857\n')
        self.write('new', 'p3.log.txt', '## pve estimate in the null model = 0.512345\n'
                   '## estimated mean = 0.243454\n## acceptance ratio = 0.128714\n')
        self.assertEqual(self.check('bslmm-structure'), [])
        self.write('new', 'p3.log.txt', '## pve estimate in the null model = 0.512345\n'
                   '## estimated mean = nan\n## acceptance ratio = 1.3\n')
        errors = self.check('bslmm-structure')
        self.assertTrue(any('estimated mean' in e for e in errors), errors)
        self.assertTrue(any('acceptance ratio' in e for e in errors), errors)
        # the linear chain is identical across toolchains: its log stays exact
        self.write('ref', 'b.log.txt', '## acceptance ratio = 0.158857\n')
        self.write('new', 'b.log.txt', '## acceptance ratio = 0.128714\n')
        errors = []
        C.compare_files(os.path.join(self.ref, 'b.log.txt'), os.path.join(self.new, 'b.log.txt'),
                        errors)
        self.assertTrue(errors)

    def test_log_is_compared_normally(self):
        self.write('new', 'p3.hyp.txt', self.hyp_text(self.h))
        self.write('new', 'p3.bv.txt', self.col_text(self.b))
        self.write('new', 'p3.gamma.txt', 's0\ts1\n383\t547\n12\t7\n')
        self.write('new', 'p3.log.txt', '## pve estimate in the null model = 0.612345\n')
        self.assertTrue(any('log' in e for e in self.check('bslmm-structure')))


class Rules(unittest.TestCase):
    def setUp(self):
        self.rules = R.load_mcmc_rules(os.path.join(HERE, 'mcmc_rules.tsv'))

    def test_cases_and_kinds(self):
        self.assertEqual(self.rules, {'bslmm1_mouse': 'bslmm-linear',
                                      'bslmm1_mouse_k': 'bslmm-linear',
                                      'bslmm3_mouse': 'bslmm-structure',
                                      'predict1_mouse': 'predict',
                                      # v08 (decision 4): -s 5000; bv r 0.9977-0.9979 on
                                      # the CI kernels (0.990 with -s 1000)
                                      'bslmm1_human': 'bslmm-linear'})
        self.assertNotIn('bslmm2_mouse', self.rules)  # deterministic: exact everywhere

    def test_bslmm1_human_chain_length(self):
        # decision 4 (Xiang, 2026-12-21): the longer chain makes bv.txt pass r >= 0.995
        cases = {c['id']: c for c in R.load_cases(os.path.join(HERE, 'cases.tsv'))}
        self.assertIn('-s 5000', cases['bslmm1_human']['args'])

    def test_reference_toolchain_is_exact(self):
        self.assertIsNone(R.mcmc_kind('bslmm1_mouse', self.rules, reference=True))
        self.assertEqual(R.mcmc_kind('bslmm1_mouse', self.rules, reference=False),
                         'bslmm-linear')
        self.assertIsNone(R.mcmc_kind('lmm1_mouse', self.rules, reference=False))

    def test_reference_flag_from_environment(self):
        self.assertTrue(R.is_reference_toolchain({'GEMMA_GOLDEN_REFERENCE': '1'}))
        for env in ({}, {'GEMMA_GOLDEN_REFERENCE': '0'}, {'GEMMA_GOLDEN_REFERENCE': 'yes'}):
            self.assertFalse(R.is_reference_toolchain(env))

    def test_unknown_kind_is_rejected(self):
        tmp = tempfile.mkdtemp()
        try:
            p = os.path.join(tmp, 'r.tsv')
            with open(p, 'w') as f:
                f.write('case\tkind\treason\nx\tfuzzy\tno\n')
            with self.assertRaises(ValueError):
                R.load_mcmc_rules(p)
        finally:
            shutil.rmtree(tmp)


if __name__ == '__main__':
    unittest.main()
