"""#190: "Enforce failed for  Bad RS format ... in ReadFile_anno" with an annotation
file that contains a blank (or whitespace-only) line, e.g. a trailing empty line; and
a gzipped -a file failed with binary garbage in the message.  Expected: blank lines
are skipped and gzipped annotation files are read; results equal the clean file.
"""
import gzip
import unittest

from regress import GemmaTest, bimbam_fixture


class AnnoBlankGz(GemmaTest):
    def test_variants_match_clean_file(self):
        geno, pheno, anno, _ = bimbam_fixture(n=40, m=20, seed=13)
        self.write('g.txt', geno)
        self.write('p.txt', pheno)
        lines = anno.splitlines()
        variants = {
            'clean': anno,
            'trailing_blank': anno + '\n',
            'middle_blank': '\n'.join(lines[:5] + [''] + lines[5:]) + '\n',
            'spaces_line': anno + '   \n',
        }
        for name, text in variants.items():
            with open(self.path(name + '.txt'), 'w') as f:   # raw: keep blank lines
                f.write(text)
        with gzip.open(self.path('gz.txt.gz'), 'wt') as f:
            f.write(anno)
        names = list(variants) + ['gz']
        out = {}
        for name in names:
            fn = 'gz.txt.gz' if name == 'gz' else name + '.txt'
            p = self.gemma(['-g', 'g.txt', '-p', 'p.txt', '-a', fn, '-lm', '1'], name, check=False)
            self.assertEqual(p.returncode, 0, '%s: %s' % (name, p.stdout[-600:]))
            out[name] = self.output(name, '.assoc.txt')
        for name in names[1:]:
            self.assertEqual(out[name], out['clean'], name)


if __name__ == '__main__':
    unittest.main()
