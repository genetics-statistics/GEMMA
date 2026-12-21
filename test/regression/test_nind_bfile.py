"""-nind with PLINK input (-bfile) is ignored, with a warning (decision 5 of 2026-12-20).

v0.98.5 applies the testing option -nind only to BIMBAM input; with -bfile it was
silently ignored. It stays ignored everywhere (no result changes), now with a warning,
and -loco all ignores it as well.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_loco_all as la  # noqa: E402

MSG = '-nind is ignored with PLINK input'


class NindBfile(la.LocoFixture):
    def setUp(self):
        super().setUp()
        self.write_plink('d')

    def test_warning_and_same_output(self):
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        runs = {'lmm': ['-bfile', 'd', '-k', 'output/k.cXX.txt', '-lmm', '4'],
                'gk': ['-bfile', 'd', '-gk', '1'],
                'all': ['-bfile', 'd', '-lmm', '4', '-loco', 'all']}
        suffix = {'lmm': '.assoc.txt', 'gk': '.cXX.txt', 'all': '.assoc.txt'}
        for name, args in runs.items():
            p0 = self.gemma(args, name + '0')
            p1 = self.gemma(args + ['-nind', '40'], name + '1')
            self.assertNotIn(MSG, p0.stdout)
            self.assertIn(MSG, p1.stdout)
            self.assertIn(MSG, self.output(name + '1', '.log.txt'))
            self.assertEqual(self.output(name + '0', suffix[name]),
                             self.output(name + '1', suffix[name]), name)

    def test_bimbam_no_warning(self):
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1', '-nind', '40'], 'b')
        self.assertNotIn(MSG, p.stdout)


if __name__ == '__main__':
    unittest.main()
