#!/usr/bin/env python3
"""Tolerances of the high-precision comparison (v10a): se and the three p-values within
2e-5 relative, beta within 1e-4, log-likelihoods within 1e-6 (each plus one unit in GEMMA's
last printed digit). Pure Python (part of make oracle-check)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare  # noqa: E402


def row(value):
    return {'value': repr(value), 'flat_lo': '', 'flat_hi': ''}


def tok(x):
    """GEMMA-like token with many digits, so that one unit in the last digit is negligible."""
    return '%.12e' % x


class Tolerances(unittest.TestCase):
    def check(self, q, rel, expected):
        o = 0.0123456789
        self.assertIs(compare.accurate(q, tok(o * (1 + rel)), row(o)), expected,
                      '%s at relative error %g' % (q, rel))

    def test_se_and_p_values_within_2e_5(self):
        for q in ('se', 'p_wald', 'p_lrt', 'p_score'):
            self.check(q, 1.5e-5, True)
            self.check(q, -1.5e-5, True)
            self.check(q, 3e-5, False)
            self.check(q, -3e-5, False)

    def test_beta_within_1e_4(self):
        self.check('beta', 5e-5, True)
        self.check('beta', 2e-4, False)

    def test_log_likelihoods_within_1e_6(self):
        for q in ('logl_H1', 'logl_remle', 'logl_mle'):
            self.check(q, 5e-7, True)
            self.check(q, 3e-6, False)

    def test_one_unit_in_the_last_printed_digit(self):
        # GEMMA prints 7 significant digits: 1.234568e-02 vs 0.01234567 differs by 8e-7
        # relative, which is within one unit (1e-8 absolute) of the printed token
        self.assertTrue(compare.accurate('p_wald', '1.234568e-02', row(0.012345671)))

    def test_relative_error_column(self):
        r = compare.status_row('c', 'rs1', 'se', '1.0001', {'value': '1.0'}, True, False)
        self.assertAlmostEqual(float(r['rel_err']), 1e-4, places=9)
        r = compare.status_row('c', 'rs1', 'se', 'nan', {'value': 'nan'}, True, False)
        self.assertEqual(r['rel_err'], '')


if __name__ == '__main__':
    unittest.main()
