"""v10c: every repository path the manual and the docs/ site name exists in the tree
(doc/dev/check_doc_paths.py). The 1.0 manual once pointed to a study table that was only
in a return archive; this keeps such references from coming back."""
import os
import subprocess
import sys
import unittest

from regress import ROOT


class DocPaths(unittest.TestCase):
    def test_paths_exist(self):
        p = subprocess.run([sys.executable, '-B', os.path.join(ROOT, 'doc', 'dev', 'check_doc_paths.py'),
                            ROOT], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           universal_newlines=True)
        self.assertEqual(p.returncode, 0, p.stdout)
        self.assertIn(' 0 missing', p.stdout)


if __name__ == '__main__':
    unittest.main()
