"""-loco all with the standardised relatedness matrix: -loco-gk 2 (decision 6 of 2026-12-20).

For every chromosome c the rows of `-loco all -loco-gk 2` equal (golden tolerance) those of
the two-step workflow with the standardised matrix: `-gk 2 -loco c` (writes .sXX.txt),
then `-lmm N -loco c -k <that matrix>`; BIMBAM and PLINK. `-loco-gk 1` is the default
(centred, as -gk 1); other values, or -loco-gk without -loco all, are errors.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_loco_all as la  # noqa: E402

COLS = ['beta', 'se', 'logl_H1', 'l_remle', 'l_mle', 'p_wald', 'p_lrt', 'p_score']


class LocoAllGk2(la.LocoFixture):
    def two_step_gk2(self, inputs, mode):
        rows = {}
        for c in la.CHRS:
            self.gemma(inputs + ['-gk', '2', '-loco', str(c)], 's%d' % c)
            self.gemma(inputs + ['-k', 'output/s%d.sXX.txt' % c, '-lmm', mode, '-loco',
                                 str(c)], 'sl%d' % c)
            header, t = self.table('sl%d' % c)
            rows.update(t)
        return header, rows

    def test_bimbam(self):
        inputs = ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt']
        header, ref = self.two_step_gk2(inputs, '4')
        self.gemma(inputs + ['-lmm', '4', '-loco', 'all', '-loco-gk', '2'], 'all2')
        h, new = self.table('all2')
        self.assertEqual(h, header)
        self.assert_rows_equal(header, ref, h, new)
        # and it differs from the centred default
        self.gemma(inputs + ['-lmm', '4', '-loco', 'all'], 'all1')
        self.assertNotEqual(self.output('all1', '.assoc.txt'), self.output('all2', '.assoc.txt'))

    def test_plink(self):
        self.write_plink('d')
        header, ref = self.two_step_gk2(['-bfile', 'd'], '1')
        self.gemma(['-bfile', 'd', '-lmm', '1', '-loco', 'all', '-loco-gk', '2'], 'p2')
        h, new = self.table('p2')
        self.assert_rows_equal(header, ref, h, new, [c for c in COLS if c in header])

    def test_default_is_centred(self):
        inputs = ['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lmm', '4', '-loco', 'all']
        self.gemma(inputs, 'd0')
        self.gemma(inputs + ['-loco-gk', '1'], 'd1')
        self.assertEqual(self.output('d0', '.assoc.txt'), self.output('d1', '.assoc.txt'))

    def test_errors(self):
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')
        for args in (['-lmm', '4', '-loco', 'all', '-loco-gk', '3'],
                     ['-lmm', '4', '-loco', '1', '-k', 'output/k.cXX.txt', '-loco-gk', '2'],
                     ['-lmm', '4', '-k', 'output/k.cXX.txt', '-loco-gk', '2']):
            p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt'] + args, 'e',
                           check=False)
            self.assertNotEqual(p.returncode, 0, p.stdout[-1000:])
            self.assertIn('-loco-gk', p.stdout)


if __name__ == '__main__':
    unittest.main()
