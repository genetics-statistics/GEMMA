"""Non-numeric values in the phenotype, covariate, -gxe, -widv, .fam and annotation files
(v11a review, 1.0.1).

1.0.0 (and 0.98.5) converted these tokens with atof/atol, which return 0 for a token that
is not a number and the leading number for a token such as "1.5x". A covariate written as
"male", a phenotype "case", a position "12kb" or a decimal written with a stray character
was therefore analysed as 0 (or a truncated value) with exit status 0. Now GEMMA stops
with an ERROR naming the file, the line, the column and the token. NA stays the missing
value, and every token that is a finite number in strtod syntax (1, +1, 1.0, 1e0, -9) is
read exactly as before, so results are unchanged for valid files. nan and inf, which
atof accepted and which made every result nan, stop as well.
"""
import os
import shutil
import unittest

from regress import ROOT, GemmaTest, bimbam_fixture

N = 40
EX = os.path.join(ROOT, 'example', 'mouse_hs1940')


def replace_token(text, line, col, tok, sep=None):
    """Replace the token at 1-based (line, col) of whitespace/comma separated text."""
    lines = text.rstrip('\n').split('\n')
    s = sep or ('\t' if '\t' in lines[line - 1] else ', ')
    parts = [t for t in lines[line - 1].replace(',', ' ').split()]
    parts[col - 1] = tok
    lines[line - 1] = s.join(parts)
    return '\n'.join(lines) + '\n'


class NonNumericTokens(GemmaTest):
    def setUp(self):
        super().setUp()
        self.geno, self.pheno, self.anno, self.cvt = bimbam_fixture(n=N, m=12, seed=31)
        self.write('g.txt', self.geno)
        self.write('p.txt', self.pheno)
        self.write('a.txt', self.anno)
        self.write('c.txt', self.cvt)
        self.write('e.txt', '\n'.join(str(i % 2) for i in range(N)) + '\n')
        self.write('w.txt', '\n'.join('1.5' if i % 3 else '1' for i in range(N)) + '\n')
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-gk', '1'], 'k')

    def base(self, pheno='p.txt', anno='a.txt'):
        return ['-g', 'g.txt', '-p', pheno, '-a', anno]

    def stops(self, args, out, fname, line, col, tok):
        p = self.gemma(args, out, check=False)
        self.assertEqual(p.returncode, 1, p.stdout[-1500:])
        self.assertIn('ERROR', p.stdout)
        self.assertIn(fname, p.stdout)
        self.assertIn('line %d' % line, p.stdout)
        self.assertIn('column %d' % col, p.stdout)
        self.assertIn("'%s'" % tok, p.stdout)
        self.assertIn('not a number', p.stdout)
        self.assertFalse(os.path.exists(self.path('output/%s.assoc.txt' % out)))

    # covariates (-c)
    def test_covariate_word_stops(self):
        self.write('c_bad.txt', replace_token(self.cvt, 5, 2, 'male'))
        self.stops(self.base() + ['-c', 'c_bad.txt', '-lm', '1'], 'cw', 'c_bad.txt', 5, 2,
                   'male')

    def test_covariate_trailing_garbage_stops(self):
        self.write('c_bad.txt', replace_token(self.cvt, 7, 2, '0.5x'))
        self.stops(self.base() + ['-k', 'output/k.cXX.txt', '-c', 'c_bad.txt', '-lmm', '1'],
                   'ct', 'c_bad.txt', 7, 2, '0.5x')

    def test_covariate_na_is_missing(self):
        self.write('c_na.txt', replace_token(self.cvt, 3, 2, 'NA'))
        self.gemma(self.base() + ['-c', 'c_na.txt', '-lm', '1'], 'cna')
        self.assertEqual(self.log_value('cna', 'number of analyzed individuals'), str(N - 1))

    def test_numeric_spellings_unchanged(self):
        # the intercept column written as 1, +1, 1.0, 1e0 and 10e-1: same results as "1"
        spell = ['1', '+1', '1.0', '1e0', '10e-1']
        rows = self.cvt.rstrip('\n').split('\n')
        alt = '\n'.join(spell[i % 5] + r[r.index('\t'):] for i, r in enumerate(rows)) + '\n'
        self.write('c_alt.txt', alt)
        self.gemma(self.base() + ['-c', 'c.txt', '-lm', '1'], 'c1')
        self.gemma(self.base() + ['-c', 'c_alt.txt', '-lm', '1'], 'c2')
        self.assertEqual(self.output('c1', '.assoc.txt'), self.output('c2', '.assoc.txt'))

    def test_covariate_nan_stops(self):
        self.write('c_bad.txt', replace_token(self.cvt, 4, 2, 'nan'))
        self.stops(self.base() + ['-c', 'c_bad.txt', '-lm', '1'], 'cn', 'c_bad.txt', 4, 2,
                   'nan')

    # phenotypes (-p, and .fam column 6)
    def test_phenotype_word_stops(self):
        self.write('p_bad.txt', replace_token(self.pheno, 9, 1, 'case'))
        self.stops(self.base(pheno='p_bad.txt') + ['-lm', '1'], 'pw', 'p_bad.txt', 9, 1,
                   'case')

    def test_phenotype_unselected_column_not_parsed(self):
        # only the column chosen with -n is converted; text elsewhere is not an error
        two = '\n'.join('%s\tid%d' % (v, i) for i, v in
                        enumerate(self.pheno.rstrip('\n').split('\n'))) + '\n'
        self.write('p_two.txt', two)
        self.gemma(self.base(pheno='p_two.txt') + ['-n', '1', '-lm', '1'], 'pn')
        self.gemma(self.base() + ['-lm', '1'], 'p1')
        self.assertEqual(self.output('pn', '.assoc.txt'), self.output('p1', '.assoc.txt'))

    def test_fam_phenotype_word_stops(self):
        for ext in ('.bed', '.bim'):
            shutil.copy(EX + ext, self.path('t' + ext))
        with open(EX + '.fam') as f:
            fam = f.read().rstrip('\n').split('\n')
        parts = fam[11].split()
        parts[5] = 'case'
        fam[11] = ' '.join(parts)
        self.write('t.fam', '\n'.join(fam) + '\n')
        self.stops(['-bfile', 't', '-lm', '1'], 'fw', 't.fam', 12, 6, 'case')

    # -gxe and -widv (one column each)
    def test_gxe_word_stops(self):
        e = ['%d' % (i % 2) for i in range(N)]
        e[3] = 'smoker'
        self.write('e_bad.txt', '\n'.join(e) + '\n')
        self.stops(self.base() + ['-k', 'output/k.cXX.txt', '-gxe', 'e_bad.txt', '-lmm', '1'],
                   'gw', 'e_bad.txt', 4, 1, 'smoker')

    def test_widv_garbage_stops(self):
        w = ['1' for _ in range(N)]
        w[10] = '2.5kg'
        self.write('w_bad.txt', '\n'.join(w) + '\n')
        self.stops(self.base() + ['-k', 'output/k.cXX.txt', '-widv', 'w_bad.txt', '-lmm', '1'],
                   'ww', 'w_bad.txt', 11, 1, '2.5kg')

    # annotation (-a): position (column 2) and cM (column 4)
    def test_annotation_position_garbage_stops(self):
        self.write('a_bad.txt', replace_token(self.anno, 6, 2, '6000kb'))
        self.stops(self.base(anno='a_bad.txt') + ['-lm', '1'], 'aw', 'a_bad.txt', 6, 2,
                   '6000kb')

    def test_annotation_cm_word_stops(self):
        rows = self.anno.rstrip('\n').split('\n')
        rows = [r + ', %d' % (i + 1) for i, r in enumerate(rows)]
        rows[2] = rows[2].rsplit(',', 1)[0] + ', unknown'
        self.write('a_bad.txt', '\n'.join(rows) + '\n')
        self.stops(self.base(anno='a_bad.txt') + ['-lm', '1'], 'am', 'a_bad.txt', 3, 4,
                   'unknown')

    def test_annotation_integral_decimal_position_unchanged(self):
        # "6000.0" was read as 6000 by atol and still is
        self.write('a_dec.txt', replace_token(self.anno, 6, 2, '6000.0'))
        self.gemma(self.base(anno='a_dec.txt') + ['-lm', '1'], 'ad')
        self.gemma(self.base() + ['-lm', '1'], 'a1')
        self.assertEqual(self.output('ad', '.assoc.txt'), self.output('a1', '.assoc.txt'))


if __name__ == '__main__':
    unittest.main()
