"""ML lambda at -lmax in small samples (v10a A1): checks reasons and end-of-run note.

With a centred relatedness matrix (K 1 = 0) and an intercept, the ML log-likelihood grows
like 1/2 log(lambda) for large lambda, so in small samples its maximum over [l_min, l_max]
is often l_max. The output checks name the bound ("lambda at l_min" / "lambda at l_max",
was "lambda at bound") and, when the null-model or a per-SNP ML lambda is at l_max, print
one note at the end of the run (stderr and log) that points to -lmm 1. Results unchanged.

Data: the oracle case `baseline` (n = 100, h2 = 0.5): the null ML lambda and 19 of 20
per-SNP ML lambdas are at l_max = 1e5; REML lambdas are 4.4-8.0.
"""
import os
import re
import unittest

from regress import GemmaTest

CASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracle', 'cases',
                    'baseline')
NOTE_RE = re.compile(r'^## checks: note: ML lambda at l_max .*$', re.M)


class MlBoundNote(GemmaTest):
    def base(self):
        c = lambda f: os.path.join(CASE, f)
        self.gemma(['-g', c('kgeno.txt'), '-p', c('pheno.txt'), '-gk', '1'], 'k')
        return ['-g', c('geno.txt'), '-p', c('pheno.txt'), '-c', c('cov.txt'), '-a',
                c('anno.txt'), '-k', 'output/k.cXX.txt']

    def test_note_and_reasons_for_ml_modes(self):
        base = self.base()
        for mode in ('2', '4', '9'):
            p = self.gemma(base + ['-lmm', mode, '-checks'], 'm' + mode)
            log = self.output('m' + mode, '.log.txt')
            for text in (p.stdout, log):
                notes = NOTE_RE.findall(text)
                self.assertEqual(len(notes), 1, text[-3000:])
                self.assertIn('null model', notes[0])
                self.assertRegex(notes[0], r'1\d of 20 SNPs')
                self.assertIn('-lmm 1', notes[0])
                self.assertNotIn('=', notes[0])
            self.assertRegex(p.stdout, r'## checks: null model lambda \(ML\): flagged '
                                       r'\(100000, lambda at l_max\)')
            rows = [ln.split('\t') for ln in self.output('m' + mode, '.checks.txt').splitlines()]
            self.assertTrue(any('lambda at l_max' in r[4] for r in rows[1:]))
            self.assertFalse(any('lambda at bound' in r[4] for r in rows[1:]))

    def test_no_note_for_lmm1(self):
        p = self.gemma(self.base() + ['-lmm', '1', '-checks'], 'm1')
        self.assertIsNone(NOTE_RE.search(p.stdout))
        self.assertIsNone(NOTE_RE.search(self.output('m1', '.log.txt')))

    def test_results_unchanged_by_the_checks(self):
        base = self.base()
        self.gemma(base + ['-lmm', '4'], 'plain')
        self.gemma(base + ['-lmm', '4', '-checks'], 'chk')
        self.assertEqual(self.output('plain', '.assoc.txt'), self.output('chk', '.assoc.txt'))


if __name__ == '__main__':
    unittest.main()
