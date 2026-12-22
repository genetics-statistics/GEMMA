"""Help text agrees with the code (v09 task 1).

-threads: the help states exactly when results agree (v08 decision 3): any two runs with
-threads above 1 give the same output, and every -threads setting does with one BLAS
thread; -threads 1 uses the BLAS threads inside the per-SNP tests, as 0.98.5 does.
"""
import re
import subprocess
import unittest

from regress import GEMMA


def help_topic(topic):
    p = subprocess.run([GEMMA, '-h', str(topic)], stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, universal_newlines=True)
    return p.stdout


def entry(text, option):
    """The help entry of one option: its line and the continuation lines below it."""
    m = re.search(r'^ %s\b.*\n(?:^ {20,}\S.*\n)*' % re.escape(option), text, re.M)
    return re.sub(r'\s+', ' ', m.group(0)) if m else ''


class HelpText(unittest.TestCase):
    def test_threads_states_when_results_agree(self):
        e = entry(help_topic(8), '-threads')
        self.assertTrue(e, 'no -threads entry in gemma -h 8')
        self.assertNotIn('results do not depend on it', e)
        self.assertIn('one BLAS thread', e)
        self.assertIn('-threads 1', e)


if __name__ == '__main__':
    unittest.main()
