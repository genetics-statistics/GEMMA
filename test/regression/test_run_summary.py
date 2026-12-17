"""Run summary and command-line aliases (ROADMAP Phase 2, usability).

- --help and --version work like -h and print the version (v0.98.5 rejected them);
- warnings issued during a run are repeated, with how often each occurred, in an
  end-of-run summary on screen and in the log.
"""
import os
import subprocess
import unittest

from regress import GemmaTest, GEMMA, bimbam_fixture


def run(args):
    return subprocess.run([GEMMA] + args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          universal_newlines=True, timeout=60)


class Aliases(unittest.TestCase):
    def test_help(self):
        for flag in (['--help'], ['-h']):
            p = run(flag)
            self.assertEqual(p.returncode, 0, flag)
            self.assertIn('for detailed help', p.stdout, flag)
        p = run(['--help', '3'])
        self.assertEqual(p.returncode, 0)
        self.assertIn('SNP QC OPTIONS', p.stdout)

    def test_version(self):
        for flag in ('--version', '-version'):
            p = run([flag])
            self.assertEqual(p.returncode, 0, flag)
            first = p.stdout.splitlines()[0]
            self.assertTrue(first.startswith('GEMMA '), first)
            self.assertIn('GSL', p.stdout)


class WarningSummary(GemmaTest):
    def test_repeated_at_the_end(self):
        geno, pheno, anno, _ = bimbam_fixture()
        # dosages 0/1 only: "The maximum genotype value is not 2.0" (gemma_io.cpp)
        geno = geno.replace(', 2', ', 1')
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lm', '1'], 'lm')
        tail = p.stdout[p.stdout.index('INFO: Done'):] if 'INFO: Done' in p.stdout else p.stdout
        self.assertIn('warning(s) during this run', tail)
        self.assertIn('maximum genotype value is not 2.0', tail)
        log = self.output('lm', '.log.txt')
        self.assertIn('## WARNING (1 time): The maximum genotype value is not 2.0', log)

    def test_no_summary_without_warnings(self):
        geno, pheno, anno, _ = bimbam_fixture()
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        self.write('a.txt', anno)
        p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', 'a.txt', '-lm', '1'], 'lm')
        self.assertNotIn('during this run', p.stdout)
        self.assertNotIn('## WARNING', self.output('lm', '.log.txt'))


if __name__ == '__main__':
    unittest.main()
