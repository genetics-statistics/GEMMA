"""make check fails when a ruby dev test fails (v08 decision 5, v09 task 1).

The ruby integration tests used to be piped into tee, so `make check` (and CI) passed even
when they failed. The ruby step is now the target ruby-check, called by fast-check/check;
RUBY replaces the interpreter, so `false` and `true` stand in for a failing and a passing
test run. Skipped when make is not available.
"""
import os
import shutil
import subprocess
import unittest

from regress import ROOT


@unittest.skipIf(shutil.which('make') is None, 'make not available')
class MakeCheck(unittest.TestCase):
    def ruby_check(self, ruby):
        return subprocess.run(['make', '-s', '-C', ROOT, 'ruby-check', 'RUBY=' + ruby],
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              universal_newlines=True)

    def test_failing_ruby_tests_fail_the_target(self):
        p = self.ruby_check('false')
        self.assertNotEqual(p.returncode, 0, p.stdout)

    def test_passing_ruby_tests_pass_the_target(self):
        p = self.ruby_check('true')
        self.assertEqual(p.returncode, 0, p.stdout)

    def test_check_runs_ruby_check(self):
        p = subprocess.run(['make', '-n', '-C', ROOT, 'fast-check', 'RUBY=echo_ruby'],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           universal_newlines=True)
        self.assertIn('echo_ruby -Eutf-8', p.stdout)


if __name__ == '__main__':
    unittest.main()
