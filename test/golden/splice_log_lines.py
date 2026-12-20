#!/usr/bin/env python3
"""Add new (additive) log lines to golden log references without touching any other line.

Used for the SNP filter report and allele1 lines (Phase 2): references stay the
v0.98.5 values, only the new lines are inserted.  Rerun it after rebasing onto a branch
that adds or regenerates log references.

For every reference log expected/<case>/<name>.log.txt.gz with an output
<outdir>/<case>/<name>.log.txt, take the block of lines that follows ANCHOR in the
output and matches one of PREFIXES, and insert it after ANCHOR in the reference.
Lines of the block already in the reference (from an earlier splice) must appear
unchanged in the new block; only lines missing from the reference are added.  ANCHOR
must occur once in each file.  Writes gzip with mtime 0.  usage: test/golden/splice_log_lines.py test/golden/expected <run.py --out dir>
"""
import gzip, os, sys

ANCHOR = '## number of analyzed SNPs/var = '
PREFIXES = ('## SNPs removed by each filter', '##   not in the -snps list',
            '##   missingness above', '##   minor allele frequency below',
            '##   monomorphic', '##   HWE p-value below', '##   r2 with the covariates',
            '##   analyzed after filtering', '## analyzed SNPs with allele1',
            '## SNPs per chromosome', '##   chr ')

exp, out = sys.argv[1], sys.argv[2]
n_files = 0
for case in sorted(os.listdir(exp)):
    for f in sorted(os.listdir(os.path.join(exp, case))):
        if not f.endswith('.log.txt.gz'):
            continue
        new_path = os.path.join(out, case, f[:-3])
        if not os.path.exists(new_path):
            continue
        ref_path = os.path.join(exp, case, f)
        ref = gzip.open(ref_path, 'rt').read().split('\n')
        new = open(new_path).read().split('\n')
        ia = [i for i, l in enumerate(new) if l.startswith(ANCHOR)]
        ra = [i for i, l in enumerate(ref) if l.startswith(ANCHOR)]
        if not ia and not ra:
            continue
        assert len(ia) == 1 and len(ra) == 1, (ref_path, ia, ra)
        block = []
        for l in new[ia[0] + 1:]:
            if not l.startswith(PREFIXES):
                break
            block.append(l)
        old = []
        for l in ref[ra[0] + 1:]:
            if not l.startswith(PREFIXES):
                break
            old.append(l)
        assert all(l in block for l in old), (ref_path, set(old) - set(block))
        assert not any(l.startswith(PREFIXES) for l in ref[ra[0] + 1 + len(old):]), ref_path
        if len(block) == len(old):
            continue
        ref = ref[:ra[0] + 1] + block + ref[ra[0] + 1 + len(old):]
        with open(ref_path, 'wb') as fh:
            with gzip.GzipFile(filename='', mode='wb', fileobj=fh, mtime=0) as g:
                g.write('\n'.join(ref).encode())
        n_files += 1
        print('%s: +%d lines' % (os.path.join(case, f), len(block) - len(old)))
print('files changed:', n_files)
