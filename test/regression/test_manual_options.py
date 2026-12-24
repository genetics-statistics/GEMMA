"""The options in `gemma -h 1` ... `-h 14` and in the manual's Options section
(doc/manual.tex, \\section{Options}) are the same set (v09 task 6)."""
import os
import re
import subprocess
import unittest

from regress import GEMMA, ROOT

MANUAL = os.path.join(ROOT, 'doc', 'manual.tex')


@unittest.skipUnless(os.path.exists(MANUAL), 'doc/manual.tex not found')
class ManualOptions(unittest.TestCase):
    def test_help_and_manual_agree(self):
        tex = open(MANUAL).read()
        tex = tex[tex.index('\\section{Options}'):]
        manual = set(re.findall(r'\\textcolor\{red\}\{\s*(-{1,2}[a-zA-Z][\w-]*)', tex))
        listed = set()
        for t in range(1, 15):
            out = subprocess.run([GEMMA, '-h', str(t)], stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, universal_newlines=True).stdout
            listed |= set(re.findall(r'^ +(-{1,2}[a-zA-Z][\w-]*)', out, re.M))
        self.assertEqual(sorted(listed - manual), [], 'in gemma -h, not in the manual')
        self.assertEqual(sorted(manual - listed), [], 'in the manual, not in gemma -h')


if __name__ == '__main__':
    unittest.main()
