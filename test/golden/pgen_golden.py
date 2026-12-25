#!/usr/bin/env python3
"""Golden PLINK 2 cases (v10b B4; needs a GEMMA built with pgenlib, make WITH_PGEN=1, and
plink2 on the PATH to write the .pgen files).

  pgen_golden.py --gemma bin/gemma --out OUTDIR [--threads 1] [--plink2 plink2]

The PLINK golden cases below are run again with the same genotypes as a PLINK 2 fileset
(-pfile) written by plink2 --bfile ... --make-pgen (hard calls; plink2's own record
encoding), and each output is compared with that case's 0.98.5 reference in expected/ by
compare.py, with the case's own tolerance rules. PLINK A1 (.bim column 5) is ALT in
plink2, so allele1 and the genotype counts are those of the .bed file. SNPs without a
position (-9 in .bim; 1,926 in the mouse data), which plink2 would drop, are written
with position 0 first; GEMMA reads POS 0 as an unknown position (ps -9). Sample order =
.fam order = phenotype row order; the phenotypes come from the .fam as in the -bfile
case. -nind is dropped, as -bfile ignores it. Dosage input is covered exactly by
test/regression/test_pgen.py (pgen stores dosages in units of 1/16384, so the BIMBAM
golden dosages cannot be stored unchanged). Exit status 1 if any case fails, 2 if plink2
is not found.
"""
import argparse
import os
import shlex
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import compare  # noqa: E402
import run  # noqa: E402

# (case id, source fileset)
CASES = [
    ('kin_mouse_plink_gk1', 'mouse'),
    ('lmm4_mouse_plink', 'mouse'),
    ('mvlmm1_mouse_plink_2tr', 'mouse'),
    ('lmm1_mouse_plink_gxe', 'mouse'),
    ('lmm1_mouse_plink_loco_all', 'mouse'),
    ('kin_human_gk1', 'human'),
    ('lmm4_human', 'human'),
    ('lmm4_human_loco_all', 'human'),
]


def bed_to_pgen(plink2, prefix, out_prefix, out_pheno):
    """plink2 --make-pgen from a copy of PREFIX.bed/.fam and a .bim with bp -9 -> 0 and,
    where A1 == A2, A1 -> a different nucleotide."""
    tmp = out_prefix + '_bed'
    shutil.copy(prefix + '.bed', tmp + '.bed')
    shutil.copy(prefix + '.fam', tmp + '.fam')
    with open(prefix + '.bim') as f, open(tmp + '.bim', 'w') as o:
        for ln in f:
            t = ln.split()
            if int(t[3]) < 0:
                t[3] = '0'
            # example/mouse_hs1940.bim has 1,230 rows with A1 == A2 (e.g. rs13475699 G G),
            # all monomorphic (every called sample homozygous A2). plink2 builds such as
            # Ubuntu 24.04's refuse them ("nonmissing ALT allele code that's identical to
            # the REF allele code"), so A1 is written as another nucleotide (A, or C when
            # A2 is A). No sample carries it, so the record stays bi-allelic and
            # monomorphic: -pfile converts it and GEMMA drops it at -maf as with -bfile,
            # and the outputs, log SNP counts included, are unchanged. (A1 = 0 would give
            # ALT '.', which -pfile skips before counting: the log counts would differ.)
            if t[4] == t[5] and t[4] != '0':
                t[4] = 'C' if t[5] == 'A' else 'A'
            o.write('\t'.join(t) + '\n')
    with open(prefix + '.fam') as f, open(out_pheno, 'w') as o:
        for ln in f:
            r = ln.split()
            o.write('\t'.join('NA' if v in ('-9', 'NA') else v for v in r[5:]) + '\n')
    subprocess.run([plink2, '--bfile', tmp, '--make-pgen', '--out', out_prefix],
                   check=True, stdout=subprocess.DEVNULL)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--gemma', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=1)
    ap.add_argument('--plink2', default='plink2')
    a = ap.parse_args()
    plink2 = shutil.which(a.plink2)
    if not plink2:
        print('plink2 not found (--plink2): cannot write the .pgen files')
        return 2
    gemma, out = os.path.abspath(a.gemma), os.path.abspath(a.out)
    ex, data = os.path.join(ROOT, 'example'), os.path.join(HERE, 'data')
    pdir = os.path.join(out, '_pgen')
    os.makedirs(pdir, exist_ok=True)
    bed_to_pgen(plink2, os.path.join(ex, 'mouse_hs1940'), pdir + '/mouse', pdir + '/mouse_p.txt')
    bed_to_pgen(plink2, os.path.join(data, 'human1000'), pdir + '/human', pdir + '/human_p.txt')
    cases = {c['id']: c for c in run.load_cases(os.path.join(HERE, 'cases.tsv'))}
    rules = run.load_thread_rules(os.path.join(HERE, 'thread_rules.tsv'))
    env = dict(os.environ, OPENBLAS_NUM_THREADS=str(a.threads), OMP_NUM_THREADS=str(a.threads))
    vout = os.path.join(out, 'pgen')
    n_fail = 0
    for cid, base in CASES:
        c = cases[cid]
        args = c['args'].replace('{ex}', ex).replace('{data}', data).replace('{out}', vout)
        t = shlex.split(args)
        i = t.index('-bfile')
        t[i:i + 2] = ['-pfile', '%s/%s' % (pdir, base)]
        if '-nind' in t:  # -bfile ignores -nind (the references use every row)
            i = t.index('-nind')
            del t[i:i + 2]
        if '-p' not in t:
            t += ['-p', '%s/%s_p.txt' % (pdir, base)]
        case_out = os.path.join(vout, cid)
        os.makedirs(case_out, exist_ok=True)
        p = subprocess.run([gemma] + t + ['-outdir', case_out, '-o', cid], env=env,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           universal_newlines=True)
        errors = []
        if p.returncode != 0:
            errors.append('exit %d: %s' % (p.returncode, p.stdout[-500:]))
        else:
            _, _, rtol_rules, atol_rules = run.case_rules(c, a.threads, rules, set())
            ignore = tuple(k.strip() for k in (c.get('ignore') or '').split(';') if k.strip())
            compare.compare_dirs(os.path.join(HERE, 'expected', cid), case_out, errors,
                                 ignore=ignore, rtol_rules=rtol_rules, atol_rules=atol_rules)
        n_fail += bool(errors)
        print('%-6s %-28s %s %s' % ('pgen', cid, 'FAIL' if errors else 'pass',
                                    '; '.join(errors[:2])), flush=True)
    print('pgen golden: %d failed' % n_fail)
    return 1 if n_fail else 0


if __name__ == '__main__':
    sys.exit(main())
