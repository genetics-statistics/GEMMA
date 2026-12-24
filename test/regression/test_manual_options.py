"""The options in `gemma -h 1` ... `-h 14` and in the manual's Options chapter
(doc/manual/11-options.qmd, the Quarto manual; v10b: was doc/manual.tex) are the same set
(v09 task 6). In the chapter every option is a list item that starts with the option in
red: `- [-bfile \\[prefix\\]]{style="color: red"} ...`."""
import os
import re
import subprocess
import unittest

from regress import GEMMA, ROOT

MANUAL = os.path.join(ROOT, 'doc', 'manual', '11-options.qmd')


@unittest.skipUnless(os.path.exists(MANUAL), 'doc/manual/11-options.qmd not found')
class ManualOptions(unittest.TestCase):
    def test_help_and_manual_agree(self):
        qmd = open(MANUAL).read()
        self.assertTrue(qmd.startswith('# Options'), MANUAL)
        manual = set(re.findall(r'^- \[(-{1,2}[a-zA-Z][\w-]*)(?:\\.|[^\]\\])*\]'
                                r'\{style="color:\s+red"\}', qmd, re.M))
        listed = set()
        for t in range(1, 15):
            out = subprocess.run([GEMMA, '-h', str(t)], stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, universal_newlines=True).stdout
            listed |= set(re.findall(r'^ +(-{1,2}[a-zA-Z][\w-]*)', out, re.M))
        self.assertEqual(sorted(listed - manual), [], 'in gemma -h, not in the manual')
        self.assertEqual(sorted(manual - listed), [], 'in the manual, not in gemma -h')


if __name__ == '__main__':
    unittest.main()
