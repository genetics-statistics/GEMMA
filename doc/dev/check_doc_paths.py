#!/usr/bin/env python3
"""Every repository path the user documentation names must exist in the tree.

Checked text: doc/manual.tex, doc/manual-1.0/*.tex (without LaTeX comments), the Quarto
sources doc/manual/*.qmd and docs/*.md (without HTML comments), whichever exist.
A token counts as a repository path when it is
  * a GitHub link into this repository, .../genetics-statistics/GEMMA/(blob|tree)/<branch>/<path>
    (<path> is checked);
  * a relative path whose first component is a top-level entry of the repository (doc/,
    test/, src/, example/, .github/, ...) or, for the manual's own \\input files, of doc/
    (examples/, manual-1.0/);
  * a bare file name with a source/table extension (.py .sh .R .csv .tsv .yml .yaml .cff),
    which must exist somewhere in the tree.
Names of files GEMMA or the user writes (output/..., prefix.*, *.assoc.txt, VCF/BCF files
made by the examples) are not repository paths and are not checked.

usage: check_doc_paths.py [REPO_ROOT]   (exit 1 and a list of missing paths on failure)
"""
import os
import re
import sys

ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else
                       os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
GITHUB = re.compile(r'github\.com/genetics-statistics/GEMMA/(?:blob|tree)/[^/\s]+/([^\s)}>\]"\'`]+)')
TOKEN = re.compile(r'[A-Za-z0-9_.\\/-]+')
BARE_EXT = re.compile(r'\.(py|sh|R|csv|tsv|yml|yaml|cff)$')
SKIP_DIRS = {'.git', 'output', 'bin'}
# Pages site paths built by .github/workflows/manual.yml (the rendered Quarto manual),
# linked from docs/*.md; they are not in the tree.
GENERATED = {'manual/GEMMA-manual.pdf'}


def doc_files():
    # LaTeX manual (release/1.0.0) or Quarto sources (doc/manual/*.qmd); whichever exist
    fs = [p for p in (os.path.join('doc', 'manual.tex'),) if os.path.exists(os.path.join(ROOT, p))]
    for d, ext in (('doc/manual-1.0', '.tex'), ('doc/manual', '.qmd'), ('docs', '.md')):
        if os.path.isdir(os.path.join(ROOT, d)):
            fs += sorted(os.path.join(d, f) for f in os.listdir(os.path.join(ROOT, d)) if f.endswith(ext))
    return fs


def tree_basenames():
    names = set()
    for d, dirs, files in os.walk(ROOT):
        dirs[:] = [x for x in dirs if x not in SKIP_DIRS]
        names.update(files)
    return names


def text_lines(path):
    tex = path.endswith('.tex')
    for i, ln in enumerate(open(os.path.join(ROOT, path), encoding='utf-8'), 1):
        if tex:
            ln = re.sub(r'(?<!\\)%.*', '', ln)      # LaTeX comment
        else:
            ln = re.sub(r'<!--.*?-->', '', ln)       # HTML comment (Markdown, Quarto)
        yield i, ln


def exists(p):
    p = p.rstrip('/')
    # \input{manual-1.0/guide} names doc/manual-1.0/guide.tex
    return any(os.path.exists(os.path.join(ROOT, base, p + ext))
               for base in ('', 'doc', 'doc/manual') for ext in ('', '.tex', '.qmd'))


def main():
    top = set(os.listdir(ROOT)) | set(os.listdir(os.path.join(ROOT, 'doc')))
    top -= SKIP_DIRS
    names = tree_basenames()
    missing, checked = [], 0
    for f in doc_files():
        for i, ln in text_lines(f):
            for m in GITHUB.finditer(ln):
                p = m.group(1).replace('\\_', '_').rstrip('.,;:')
                checked += 1
                if not exists(p):
                    missing.append('%s:%d: %s (GitHub link)' % (f, i, p))
            ln = GITHUB.sub(' ', ln)
            ln = re.sub(r'https?://\S+', ' ', ln)
            for m in TOKEN.finditer(ln):
                t = m.group(0).replace('\\_', '_').rstrip('.\\')
                if t.startswith('/') or not t:
                    continue
                first = t.split('/')[0]
                if '/' in t and first in top:
                    checked += 1
                    if not exists(t) and t not in GENERATED:
                        missing.append('%s:%d: %s' % (f, i, t))
                elif '/' not in t and BARE_EXT.search(t) and not t.startswith('prefix'):
                    checked += 1
                    if t not in names:
                        missing.append('%s:%d: %s (file name)' % (f, i, t))
    for m in missing:
        print('missing: ' + m)
    print('check_doc_paths: %d path references, %d missing' % (checked, len(missing)))
    return 1 if missing else 0


if __name__ == '__main__':
    sys.exit(main())
