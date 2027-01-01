"""Library layer (1.1, A1): errors are raised as gemma::Error and caught in main().

The command-line behaviour must not change: the same text on stderr, the same stdout
before the error and the same exit status. These tests pin the exact output of five
error paths (captured separately from stdout) as they were before the change:

- an enforce failure with its source position (missing -k file);
- a parser error, at 1 and 4 threads (the parallel first pass);
- a row-count error in param.cpp (short covariate file);
- -predict with nobody to predict (#254);
- a null model that cannot be fitted (#275).

Only the source line number in "(GEMMA source <file> line <n>, ...)", the first
stdout line (version and date) and the source position that debug builds append to
warnings are normalised.
"""
import os
import re
import subprocess
import unittest

from regress import GEMMA, GemmaTest, bimbam_fixture
from test_308_failed_fit import make_fileset

HEADER = re.compile(r'^GEMMA \S+ \(\d{4}-\d\d-\d\d\) by .*$', re.M)
SOURCE_LINE = re.compile(r'(\(GEMMA source \S+ line )\d+')
# debug builds (no NDEBUG, e.g. the sanitizer builds) add the source position to warnings
WARNING_POSITION = re.compile(r' in \S+ at line \d+ in \w+$', re.M)


def normalise(text):
    text = WARNING_POSITION.sub('', text)
    return SOURCE_LINE.sub(r'\g<1>N', HEADER.sub('GEMMA <version>', text))


class ErrorExit(GemmaTest):
    def setUp(self):
        super().setUp()
        geno, pheno, anno, cvt = bimbam_fixture(n=30, m=24)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        lines = geno.splitlines()
        lines[2] = lines[2].rsplit(',', 1)[0]  # SNP 3: one genotype missing
        self.write('gbad.txt', '\n'.join(lines) + '\n')
        self.write('cshort.txt', '\n'.join(cvt.splitlines()[:20]) + '\n')

    def run_split(self, args, threads=1):
        """(exit status, stdout, stderr), captured separately."""
        e = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
        p = subprocess.run([GEMMA] + args + ['-threads', str(threads), '-outdir',
                                             self.path('output'), '-o', 'x'],
                           cwd=self.dir, env=e, stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE, universal_newlines=True, timeout=300)
        return p.returncode, normalise(p.stdout), normalise(p.stderr)

    def test_enforce_failure_with_source_position(self):
        rc, out, err = self.run_split(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt',
                                       '-lmm', '1', '-k', 'k.txt'])
        self.assertEqual(rc, 1)
        self.assertEqual(out, 'GEMMA <version>\n')
        self.assertEqual(err, "ERROR: cannot open file 'k.txt' (file_kin): No such file "
                         "or directory\n       (GEMMA source src/param.cpp line N, "
                         "CheckParam)\n")

    def test_parser_error_1_and_4_threads(self):
        for t in (1, 4):
            rc, out, err = self.run_split(['-g', 'gbad.txt', '-p', 'p.txt', '-a', 'a.txt',
                                           '-lm', '1'], threads=t)
            self.assertEqual(rc, 1, t)
            self.assertEqual(out, 'GEMMA <version>\n## threads: per-SNP tests %d '
                             '(-threads), BLAS 1 (OPENBLAS_NUM_THREADS)\nReading Files '
                             '... \n' % t)
            self.assertEqual(err, 'ERROR: gbad.txt, line 3: too few genotypes for SNP rs3: '
                             '29 genotype value(s), but 30 individuals in the phenotype '
                             'file. Each line needs one genotype per individual, in the '
                             'order of the phenotype file (#282).\n')

    def test_row_count_error(self):
        rc, out, err = self.run_split(['-g', 'g.txt', '-p', 'p.txt', '-c', 'cshort.txt',
                                       '-a', 'a.txt', '-lm', '1'])
        self.assertEqual(rc, 1)
        self.assertEqual(out, 'GEMMA <version>\n## threads: per-SNP tests 1 (-threads), '
                         'BLAS 1 (OPENBLAS_NUM_THREADS)\nReading Files ... \n')
        self.assertEqual(err, '**** WARNING: the covariate file (-c cshort.txt) has 20 rows, '
                         'the phenotype file 30: each row is matched to the individual on '
                         'the same row, and individuals after row 20 have no value\n'
                         "ERROR: the covariate file (-c) 'cshort.txt' has 20 rows, but the "
                         'phenotype file has 30 rows and individual 21 (row 21) is '
                         'analysed. Rows are matched to individuals by position: give one '
                         'row per individual of the phenotype file (NA for missing).\n')

    def test_predict_nobody(self):
        self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-bslmm', '1', '-w', '20',
                    '-s', '40', '-seed', '1'], 'tr')
        rc, out, err = self.run_split(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt',
                                       '-epm', 'output/tr.param.txt', '-emu',
                                       'output/tr.log.txt', '-predict', '1'])
        self.assertEqual(rc, 1)
        self.assertTrue(out.endswith('Reading Files ... \n## number of total individuals '
                                     '= 30\n## number of analyzed individuals = 30\n## '
                                     'number of covariates = 1\n## number of phenotypes '
                                     '= 1\n'), out[-500:])
        self.assertTrue(err.endswith(
            '**** FAILED: -predict found no individuals to predict. It predicts the '
            'phenotypes of the individuals whose value is NA in the phenotype file (-p), '
            'and every one of the 30 individuals has a value.\n'), err[-800:])
        self.assertNotIn('ERROR', err)

    def test_null_model_failure(self):
        make_fileset(self, 'd')
        self.gemma(['-bfile', 'd', '-gk', '1'], 'k')
        with open(self.path('d.fam')) as f:
            fam = [ln.split() for ln in f]
        self.write('d.fam', ''.join(' '.join(r[:5] + ['1.5']) + '\n' for r in fam))
        rc, out, err = self.run_split(['-bfile', 'd', '-k', 'output/k.cXX.txt',
                                       '-lmm', '4'])
        self.assertEqual(rc, 1)
        self.assertTrue(out.endswith('Start Eigen-Decomposition...\n'), out[-500:])
        self.assertRegex(err, r'^\*\*\*\* NOTE: 131 analyzed SNP\(s\) have allele1 '
                         r'frequency above 0\.5; beta is the effect per copy of allele1 '
                         r'\(BIMBAM column 2, PLINK \.bim column 5\), not of the minor '
                         r'allele \(#240, #248\)\.\n\*\*\*\* WARNING: phenotype 1 is '
                         r'constant \(1\.5\) in all analysed individuals, so no '
                         r'association can be tested\n'
                         r'\*\*\*\* FAILED: the null model \(without SNPs\) could not '
                         r'be fitted: REML log-likelihood \S+ \(lambda \S+\), MLE '
                         r'log-likelihood \S+ \(lambda \S+\)\. Every SNP test depends on '
                         r'it, so GEMMA stops\.\n     The phenotype has 40 analysed '
                         r'individuals and variance \S+\. Check that the phenotype varies, '
                         r'that the covariates are not collinear and do not explain it '
                         r'completely, and that the relatedness matrix matches the '
                         r'individuals \(#275\)\.\n$')


if __name__ == '__main__':
    unittest.main()
