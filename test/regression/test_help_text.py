"""Help text agrees with the code (v09 task 1).

-threads: the help states exactly when results agree (v08 decision 3): any two runs with
-threads above 1 give the same output, and every -threads setting does with one BLAS
thread; -threads 1 uses the BLAS threads inside the per-SNP tests, as 0.98.5 does.

Every option in the help (gemma -h 1 ... 14) is parsed (v08 decision 7): -ksnps and -ldr
were listed but not parsed ("unrecognized option") and are no longer listed. Options that
main() handles before the parser (-license, --help, -h) are exempt. The -en defaults in
the help are the code's (param.cpp: 2 5 6 7, or 2 0 6 7 with -ebv).
"""
import os
import re
import subprocess
import unittest

from regress import GEMMA, ROOT

HANDLED_IN_MAIN = {'-license', '--help', '-h', '--version', '-version'}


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

    def test_every_help_option_is_parsed(self):
        with open(os.path.join(ROOT, 'src', 'gemma.cpp')) as f:
            parsed = set(re.findall(r'strcmp\(argv\[i\],\s*"(-[^"]+)"\)\s*==\s*0', f.read()))
        listed = set()
        for t in range(1, 15):
            listed |= set(re.findall(r'^ +(-{1,2}[a-zA-Z][\w-]*)', help_topic(t), re.M))
        self.assertEqual(sorted(listed - parsed - HANDLED_IN_MAIN), [])

    def test_en_defaults_match_the_code(self):
        h = re.sub(r'\s+', ' ', help_topic(2))
        self.assertIn('2 5 6 7 if -ebv is not specified; 2 0 6 7 if -ebv is specified', h)


if __name__ == '__main__':
    unittest.main()
