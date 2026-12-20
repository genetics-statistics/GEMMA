#!/usr/bin/env python3
"""Unit tests for the golden-test comparator (compare.py) and thread rules (run.py).

    python3 -B -m unittest discover -s test/golden -p 'test_*.py'
"""
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
sys.path.insert(0, HERE)
import compare as C  # noqa: E402
import run as R  # noqa: E402


class LastDigit(unittest.TestCase):
    def test_unit_at_several_exponents(self):
        for tok, unit in [('6.345426e-01', '1e-7'), ('6.345426e+05', '0.1'),
                          ('1.234567e-300', '1e-306'), ('-2.5e3', '100'),
                          ('0.342', '0.001'), ('-89.0594', '0.0001'), ('12.', '1'),
                          ('0.000', '0.001')]:
            self.assertEqual(C.last_digit_unit(tok), C.decimal.Decimal(unit), tok)

    def test_no_unit(self):
        for tok in ['400', '-3', '0', '0.000000e+00', '-0.0e-5', 'nan', 'inf', 'NA', 'abc']:
            self.assertIsNone(C.last_digit_unit(tok), tok)

    def test_one_unit_passes_two_fail(self):
        # differences far above 1e-6 relative, so only the last-digit rule can pass them
        self.assertTrue(C.num_tokens_match('1.5e-03', '1.6e-03'))
        self.assertFalse(C.num_tokens_match('1.5e-03', '1.7e-03'))
        self.assertTrue(C.num_tokens_match('7.1e+05', '7.2e+05'))
        self.assertFalse(C.num_tokens_match('7.1e+05', '7.3e+05'))
        # fixed-point tokens: only in log values (%g), decision 4 (v03)
        self.assertTrue(C.num_tokens_match('0.342', '0.343', log=True))
        self.assertTrue(C.num_tokens_match('0.342', '0.341', log=True))
        self.assertFalse(C.num_tokens_match('0.342', '0.344', log=True))
        self.assertTrue(C.num_tokens_match('-89.0594', '-89.0595', log=True))
        self.assertFalse(C.num_tokens_match('-89.0594', '-89.0596', log=True))

    def test_fixed_point_table_tokens_use_plain_tolerance(self):
        # decision 4 (v03): fixed-point columns (e.g. af, 3 decimals) get no last-digit unit
        self.assertFalse(C.num_tokens_match('0.342', '0.343'))
        self.assertFalse(C.num_tokens_match('-89.0594', '-89.0595'))
        self.assertTrue(C.num_tokens_match('0.342', '0.3420003'))  # 1e-6 relative

    def test_exact_decimal_boundary(self):
        # 0.342 -> 0.343 is exactly one unit; binary floating point would say 1.0000000000000009e-3
        self.assertTrue(C.within_last_digit('0.342', '0.343'))
        self.assertTrue(C.within_last_digit('6.345426e-01', '6.345427e-01'))
        self.assertFalse(C.within_last_digit('6.345426e-01', '6.3454271e-01'))

    def test_new_token_format_does_not_matter(self):
        # the reference token decides: scientific reference, fixed-point new token
        self.assertTrue(C.num_tokens_match('3.42e-01', '0.343'))
        self.assertTrue(C.num_tokens_match('0.342', '3.43e-01', log=True))
        self.assertFalse(C.num_tokens_match('0.342', '3.43e-01'))

    def test_integer_and_zero_tokens_keep_plain_tolerance(self):
        self.assertFalse(C.num_tokens_match('400', '401'))
        self.assertFalse(C.num_tokens_match('0.000000e+00', '1e-7'))
        self.assertTrue(C.num_tokens_match('0.000000e+00', '1e-11'))  # ATOL


class SpecialValues(unittest.TestCase):
    def test_nan(self):
        self.assertTrue(C.num_tokens_match('nan', 'nan'))
        self.assertTrue(C.num_tokens_match('nan', '-nan'))
        self.assertFalse(C.num_tokens_match('nan', '0.5'))
        self.assertFalse(C.num_tokens_match('0.5', 'nan'))

    def test_inf(self):
        self.assertTrue(C.num_tokens_match('inf', 'inf'))
        self.assertFalse(C.num_tokens_match('inf', '-inf'))
        self.assertFalse(C.num_tokens_match('inf', '1e308'))
        self.assertFalse(C.num_tokens_match('1.0e+308', 'inf'))

    def test_na(self):
        self.assertTrue(C.num_tokens_match('NA', 'NA'))
        self.assertFalse(C.num_tokens_match('NA', '0.5'))

    def test_rtol(self):
        self.assertFalse(C.num_tokens_match('0.6345426', '0.6345436'))
        self.assertTrue(C.num_tokens_match('0.6345426', '0.6345436', rtol=1e-5))

    def test_atol(self):
        # Xiang, v06: lambda also passes when |new - ref| <= 1e-6 (l_min / 10)
        self.assertFalse(C.num_tokens_match('1.477904e-05', '1.470935e-05'))
        self.assertTrue(C.num_tokens_match('1.477904e-05', '1.470935e-05', atol=1e-6))
        self.assertTrue(C.num_tokens_match('8.329690e-05', '8.342464e-05', atol=1e-6))
        self.assertTrue(C.num_tokens_match('1.000000e-05', '1.000000e-06', atol=1e-5))
        self.assertFalse(C.num_tokens_match('1.000000e-05', '1.200000e-05', atol=1e-6))
        self.assertFalse(C.num_tokens_match('2.000000e+01', '2.000005e+01', atol=1e-6))
        self.assertFalse(C.num_tokens_match('nan', '1.000000e-05', atol=1e-6))
        self.assertFalse(C.num_tokens_match('1.000000e-05', 'nan', atol=1e-6))
        self.assertFalse(C.num_tokens_match('inf', '1.000000e-05', atol=1e-6))
        self.assertTrue(C.num_tokens_match('nan', 'nan', atol=1e-6))
        self.assertFalse(C.num_tokens_match('NA', '0', atol=1e-6))


class Files(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d)

    def write(self, name, text):
        p = os.path.join(self.d, name)
        with open(p, 'w') as f:
            f.write(text)
        return p

    def compare(self, ref, new, **kw):
        errors = []
        C.compare_files(self.write('ref.assoc.txt', ref), self.write('new.assoc.txt', new),
                        errors, **kw)
        return errors

    def test_identical(self):
        t = 'chr\trs\tp_wald\n1\trs1\t6.345426e-01\n'
        self.assertEqual(self.compare(t, t), [])

    def test_missing_column_is_hard_failure(self):
        errors = self.compare('rs\tbeta\tp_wald\nrs1\t0.1\t0.5\n', 'rs\tbeta\nrs1\t0.1\n')
        self.assertTrue(any('MISSING column(s) p_wald' in e for e in errors), errors)

    def test_renamed_column_is_hard_failure(self):
        errors = self.compare('rs\tp_wald\nrs1\t0.5\n', 'rs\tp_lrt\nrs1\t0.5\n')
        self.assertTrue(any('MISSING' in e for e in errors), errors)

    def test_row_count(self):
        errors = self.compare('rs\tp\nrs1\t0.5\nrs2\t0.5\n', 'rs\tp\nrs1\t0.5\n')
        self.assertTrue(any('rows' in e for e in errors), errors)

    def test_rtol_rule_by_file_glob(self):
        ref = 'rs\tp_wald\nrs1\t6.345426e-01\n'
        new = 'rs\tp_wald\nrs1\t6.345436e-01\n'
        self.assertTrue(self.compare(ref, new))
        self.assertEqual(self.compare(ref, new, rtol_rules=[('*.assoc.txt', 1e-5)]), [])
        self.assertTrue(self.compare(ref, new, rtol_rules=[('*.log.txt', 1e-5)]))

    def test_rtol_rule_by_column(self):
        # "glob:col1,col2" applies only to the named columns (decision 1, v04)
        ref = 'rs\tl_mle\tp_lrt\nrs1\t2.700000e-04\t5.000000e-01\n'
        lam = 'rs\tl_mle\tp_lrt\nrs1\t2.701000e-04\t5.000000e-01\n'
        pval = 'rs\tl_mle\tp_lrt\nrs1\t2.700000e-04\t5.001000e-01\n'
        rules = [('*.assoc.txt:l_mle,l_remle', 1e-3)]
        self.assertTrue(self.compare(ref, lam))
        self.assertEqual(self.compare(ref, lam, rtol_rules=rules), [])
        errors = self.compare(ref, pval, rtol_rules=rules)
        self.assertTrue(any('column p_lrt' in e for e in errors), errors)
        self.assertTrue(self.compare(ref, lam, rtol_rules=[('*.log.txt:l_mle', 1e-3)]))
        # a relative difference above 1e-3 still fails
        big = 'rs\tl_mle\tp_lrt\nrs1\t2.710000e-04\t5.000000e-01\n'
        self.assertTrue(self.compare(ref, big, rtol_rules=rules))

    def test_atol_rule_by_column(self):
        # the v06 CI failures: l_remle at the lower bound l_min = 1e-5 (lmm1/4_bxd_cov)
        rules = [('*.assoc.txt:l_mle,l_remle', 1e-6)]
        ref = 'rs\tl_remle\tp_wald\nrs1\t1.477904e-05\t5.000000e-01\n'
        mac = 'rs\tl_remle\tp_wald\nrs1\t1.470935e-05\t5.000000e-01\n'
        self.assertTrue(self.compare(ref, mac))
        self.assertEqual(self.compare(ref, mac, atol_rules=rules), [])
        # other columns keep the normal tolerance
        pval = 'rs\tl_remle\tp_wald\nrs1\t1.477904e-05\t5.000010e-01\n'
        errors = self.compare(ref, pval, atol_rules=rules)
        self.assertTrue(any('column p_wald' in e for e in errors), errors)
        # more than 1e-6 apart still fails
        far = 'rs\tl_remle\tp_wald\nrs1\t1.600000e-05\t5.000000e-01\n'
        self.assertTrue(self.compare(ref, far, atol_rules=rules))
        # glob on another file type does not apply
        self.assertTrue(self.compare(ref, mac, atol_rules=[('*.log.txt:l_remle', 1e-6)]))
        # an atol rule and an rtol rule on the same column: either one passes
        both = 'rs\tl_remle\tp_wald\nrs1\t2.000000e+00\t5.000000e-01\n'
        ref2 = 'rs\tl_remle\tp_wald\nrs1\t2.001000e+00\t5.000000e-01\n'
        self.assertTrue(self.compare(ref2, both, atol_rules=rules))
        self.assertEqual(self.compare(ref2, both, atol_rules=rules,
                                      rtol_rules=[('*.assoc.txt:l_remle', 1e-3)]), [])

    def test_atol_for_column(self):
        rules = [('*.assoc.txt:l_mle,l_remle', 1e-6)]
        self.assertEqual(C.atol_for('a.assoc.txt', rules, 'l_mle'), 1e-6)
        self.assertEqual(C.atol_for('a.assoc.txt', rules, 'l_remle'), 1e-6)
        self.assertIsNone(C.atol_for('a.assoc.txt', rules, 'beta'))
        self.assertIsNone(C.atol_for('a.log.txt', rules, 'l_mle'))
        self.assertIsNone(C.atol_for('a.assoc.txt', rules))
        self.assertIsNone(C.atol_for('a.assoc.txt', (), 'l_mle'))

    def test_rtol_for_column(self):
        rules = [('*.assoc.txt:l_mle,l_remle', 1e-3), ('*.assoc.txt', 1e-5)]
        self.assertEqual(C.rtol_for('a.assoc.txt', rules, 'l_remle'), 1e-3)
        self.assertEqual(C.rtol_for('a.assoc.txt', rules, 'beta'), 1e-5)
        self.assertEqual(C.rtol_for('a.assoc.txt', rules[:1], 'beta'), C.RTOL)
        self.assertEqual(C.rtol_for('a.assoc.txt', rules[:1]), C.RTOL)

    def test_fixed_point_column_vs_log_value(self):
        # decision 4 (v03): one unit in the last digit passes a %g log value, not af
        errors = self.compare('rs\taf\nrs1\t0.342\n', 'rs\taf\nrs1\t0.343\n')
        self.assertTrue(any('column af' in e for e in errors), errors)
        log = '##\n## pve estimate in the null model = %s\n'
        errors = []
        C.compare_files(self.write('a.log.txt', log % '0.342'),
                        self.write('b.log.txt', log % '0.343'), errors)
        self.assertEqual(errors, [])

    def test_log_ignored_keys_are_exact(self):
        log = ('##\n## GEMMA Version    = 0.98.5 (2021-08-25)\n## GSL Version      = %s\n'
               '##   threads        = %s\n## random seed = 100\n'
               '## pve estimate in the null model = 0.5\n'
               '## total computation time = 0.1 min \n')
        ref = self.write('a.log.txt', log % ('2.9', '1'))
        new = self.write('b.log.txt', log % ('2.7', '4'))
        errors, dropped = [], set()
        C.compare_files(ref, new, errors, dropped=dropped)
        self.assertEqual(errors, [])
        self.assertEqual(dropped, {'GEMMA Version', 'GSL Version', 'threads',
                                   'total computation time'})
        # keys that merely contain an ignored word are compared
        seed = self.write('c.log.txt', (log % ('2.9', '1')).replace('= 100', '= 101'))
        errors = []
        C.compare_files(ref, seed, errors)
        self.assertTrue(any('random seed' in e for e in errors), errors)


class ThreadRules(unittest.TestCase):
    rules = R.load_thread_rules(os.path.join(HERE, 'thread_rules.tsv'))

    def case(self, cid, mode, args='-g x'):
        return {'id': cid, 'mode': mode, 'args': args}

    LAMBDA = '*.assoc.txt:l_mle,l_remle'

    def test_one_thread_has_no_rules(self):
        for mode in ('bslmm', 'mvlmm'):
            self.assertEqual(R.case_rules(self.case('x', mode), 1, self.rules, set()),
                             ('', False, [], []))

    def test_lambda_atol_at_every_thread_count(self):
        # Xiang, v06: l_mle/l_remle also pass when |difference| <= 1e-6, at every thread
        # count and platform; the rtol 1e-3 rule above 1 thread stays
        for mode in ('lmm', 'gxe'):
            for t in (1, 2, 4, 32):
                label, run_only, rtol, atol = R.case_rules(self.case('l', mode), t,
                                                           self.rules, set())
                self.assertFalse(run_only)
                self.assertEqual(atol, [(self.LAMBDA, 1e-6)])
                self.assertEqual(rtol, [] if t == 1 else [(self.LAMBDA, 1e-3)])
                self.assertIn('atol=1e-6', label)
                for col in ('l_mle', 'l_remle'):
                    self.assertEqual(C.atol_for('l.assoc.txt', atol, col), 1e-6)
                for col in ('beta', 'se', 'p_wald', 'p_lrt', 'p_score', 'logl_H1'):
                    self.assertIsNone(C.atol_for('l.assoc.txt', atol, col))
                self.assertIsNone(C.atol_for('l.log.txt', atol, 'l_mle'))

    def test_unknown_rule_is_rejected(self):
        d = tempfile.mkdtemp()
        try:
            p = os.path.join(d, 'r.tsv')
            with open(p, 'w') as f:
                f.write('mode\tmin_threads\tfiles\trule\treason\nlmm\t1\t*\tabs=1\tx\n')
            self.assertRaises(ValueError, R.load_thread_rules, p)
        finally:
            shutil.rmtree(d)

    def test_bslmm_run_only(self):
        label, run_only, rtol, atol = R.case_rules(self.case('b', 'bslmm'), 4, self.rules,
                                                   set())
        self.assertTrue(run_only)
        self.assertEqual(rtol, [])
        self.assertEqual(atol, [])

    def test_mvlmm_assoc_rtol(self):
        label, run_only, rtol, atol = R.case_rules(self.case('m', 'mvlmm'), 4, self.rules,
                                                   set())
        self.assertFalse(run_only)
        self.assertEqual(rtol, [('*.assoc.txt', 1e-5)])
        self.assertEqual(atol, [])
        self.assertEqual(C.rtol_for('m.assoc.txt', rtol), 1e-5)
        self.assertEqual(C.rtol_for('m.log.txt', rtol), C.RTOL)

    def test_lmm_lambda_rtol(self):
        # decision 1 (v04): at more than 1 thread only l_mle and l_remle use rtol 1e-3
        for mode in ('lmm', 'gxe'):
            label, run_only, rtol, atol = R.case_rules(self.case('l', mode), 4, self.rules,
                                                       set())
            self.assertFalse(run_only)
            self.assertEqual(rtol, [('*.assoc.txt:l_mle,l_remle', 1e-3)])
            self.assertEqual(C.rtol_for('l.assoc.txt', rtol, 'l_mle'), 1e-3)
            self.assertEqual(C.rtol_for('l.assoc.txt', rtol, 'l_remle'), 1e-3)
            for col in ('beta', 'se', 'p_wald', 'p_lrt', 'p_score', 'logl_H1'):
                self.assertEqual(C.rtol_for('l.assoc.txt', rtol, col), C.RTOL)
            self.assertEqual(C.rtol_for('l.log.txt', rtol, 'l_mle'), C.RTOL)

    def test_other_modes_unchanged(self):
        for mode in ('lm', 'kinship', 'eigen', 'vc', 'predict', 'filter'):
            for t in (1, 4):
                self.assertEqual(R.case_rules(self.case('x', mode), t, self.rules, set()),
                                 ('', False, [], []))

    def test_run_only_is_inherited_by_dependants(self):
        c = self.case('p', 'predict', '-epm {out}/b/b.param.txt -k {out}/k/k.cXX.txt')
        label, run_only, _, _ = R.case_rules(c, 4, self.rules, {'b'})
        self.assertTrue(run_only)
        self.assertIn('reads b', label)
        self.assertFalse(R.case_rules(c, 1, self.rules, set())[1])


if __name__ == '__main__':
    unittest.main()


class MaterialiseData(unittest.TestCase):
    """run.materialise_data: text files get {out} filled in, binary files (.bed) are copied
    unchanged (v07: the human-like PLINK data set)."""

    def test_text_and_binary(self):
        tmp = tempfile.mkdtemp()
        try:
            src, out = os.path.join(tmp, 'data'), os.path.join(tmp, 'out')
            os.makedirs(src)
            with open(os.path.join(src, 'list.txt'), 'w') as f:
                f.write('{out}/a\n')
            blob = bytes([0x6C, 0x1B, 0x01, 0xFF, 0x00, 0x80, 0xFE])
            with open(os.path.join(src, 'x.bed'), 'wb') as f:
                f.write(blob)
            dst = R.materialise_data(src, out)
            with open(os.path.join(dst, 'list.txt')) as f:
                self.assertEqual(f.read(), out + '/a\n')
            with open(os.path.join(dst, 'x.bed'), 'rb') as f:
                self.assertEqual(f.read(), blob)
        finally:
            shutil.rmtree(tmp)
