#!/usr/bin/env python3
"""Golden VCF cases (v09 task 4; needs a GEMMA built with htslib, make WITH_HTSLIB=1).

  vcf_golden.py --gemma bin/gemma --out OUTDIR [--threads 1]

The PLINK golden cases below are run again with the same genotypes as VCF (GT), bgzipped
VCF and BCF (BCF only when bcftools is on the PATH), and the BIMBAM cases with a DS-only
VCF; each output is compared with that case's 0.98.5 reference in expected/ by
compare.py, with the case's own tolerance rules. The VCF files are written here (pure
Python): PLINK A1 (.bim column 5) is ALT, so allele1 and the genotype counts are those of
the .bed file; BIMBAM allele1 is ALT and the mean genotypes are DS (float32 in htslib, so
these cases agree within the golden tolerance, not byte for byte). Sample order =
phenotype row order (-ids vcf). -nind is dropped from the PLINK cases, as -bfile ignores
it; for the DS cases the kinship summary values also pass within 1e-8 absolute (the
float32 dosages move the sum of the centred matrix, about 0, by a few 1e-9). SNPs without a position (-9 in .bim, NA in the BIMBAM
annotation; 1,926 in the mouse data) are written with POS 0, which GEMMA reads as an
unknown position (ps -9). Exit status 1 if any case fails.
"""
import argparse
import gzip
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

# (case id, VCF source)
CASES = [
    ('kin_mouse_plink_gk1', 'mouse_bed'),
    ('lmm4_mouse_plink', 'mouse_bed'),
    ('mvlmm1_mouse_plink_2tr', 'mouse_bed'),
    ('lmm1_mouse_plink_gxe', 'mouse_bed'),
    ('lmm1_mouse_plink_loco_all', 'mouse_bed'),
    ('kin_human_gk1', 'human_bed'),
    ('lmm4_human', 'human_bed'),
    ('lmm4_human_loco_all', 'human_bed'),
    ('kin_mouse_gk1', 'mouse_ds'),
    ('lmm4_mouse', 'mouse_ds'),
]

HEADER = ['##fileformat=VCFv4.2',
          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
          '##FORMAT=<ID=DS,Number=A,Type=Float,Description="ALT dosage">']


def bed_to_vcf(prefix, out_vcf, out_pheno):
    fam = [ln.split() for ln in open(prefix + '.fam')]
    bim = [ln.split() for ln in open(prefix + '.bim')]
    n = len(fam)
    with open(out_pheno, 'w') as f:
        for r in fam:
            f.write('\t'.join('NA' if v in ('-9', 'NA') else v for v in r[5:]) + '\n')
    per = (n + 3) // 4
    code = {0: '1/1', 1: './.', 2: '0/1', 3: '0/0'}  # .bed 2-bit codes; ALT = A1
    chroms = []
    for r in bim:
        if r[0] not in chroms:
            chroms.append(r[0])
    with open(prefix + '.bed', 'rb') as bf, open(out_vcf, 'w') as out:
        assert bf.read(3) == b'\x6c\x1b\x01'
        out.write('\n'.join(HEADER + ['##contig=<ID=%s>' % c for c in chroms]) + '\n')
        out.write('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO',
                             'FORMAT'] + [r[1] for r in fam]) + '\n')
        for r in bim:
            row = bf.read(per)
            gts = [code[(row[i // 4] >> (2 * (i % 4))) & 3] for i in range(n)]
            pos = r[3] if int(r[3]) >= 0 else '0'  # unknown position (-9): POS 0
            out.write('\t'.join([r[0], pos, r[1], r[5], r[4], '.', 'PASS', '.', 'GT'] + gts)
                      + '\n')


def bimbam_to_vcf(geno_gz, anno, pheno, out_vcf):
    pos = {}
    chroms = []
    for ln in open(anno):
        t = ln.replace(',', ' ').split()
        pos[t[0]] = (t[2], t[1])
        if t[2] not in chroms:
            chroms.append(t[2])
    n = sum(1 for _ in open(pheno))
    with gzip.open(geno_gz, 'rt') as g, open(out_vcf, 'w') as out:
        out.write('\n'.join(HEADER + ['##contig=<ID=%s>' % c for c in chroms]) + '\n')
        out.write('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO',
                             'FORMAT'] + ['I%d' % (i + 1) for i in range(n)]) + '\n')
        for ln in g:
            t = [x.strip() for x in ln.split(',')]
            rs, a1, a0, vals = t[0], t[1], t[2], t[3:]
            c, p = pos[rs]
            p = p if p not in ('NA', '-9') else '0'  # unknown position: POS 0
            out.write('\t'.join([c, p, rs, a0, a1, '.', 'PASS', '.', 'DS'] +
                                ['.' if v == 'NA' else v for v in vals]) + '\n')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--gemma', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=1)
    a = ap.parse_args()
    gemma, out = os.path.abspath(a.gemma), os.path.abspath(a.out)
    ex, data = os.path.join(ROOT, 'example'), os.path.join(HERE, 'data')
    vdir = os.path.join(out, '_vcf')
    os.makedirs(vdir, exist_ok=True)
    src = {}
    bed_to_vcf(os.path.join(ex, 'mouse_hs1940'), vdir + '/mouse.vcf', vdir + '/mouse_p.txt')
    bed_to_vcf(os.path.join(data, 'human1000'), vdir + '/human.vcf', vdir + '/human_p.txt')
    bimbam_to_vcf(ex + '/mouse_hs1940.geno.txt.gz', ex + '/mouse_hs1940.anno.txt',
                  ex + '/mouse_hs1940.pheno.txt', vdir + '/mouse_ds.vcf')
    variants = {'vcf': '.vcf', 'vcfgz': '.vcf.gz'}
    for b in ('mouse', 'human', 'mouse_ds'):
        with open(vdir + '/%s.vcf' % b, 'rb') as f, gzip.open(vdir + '/%s.vcf.gz' % b, 'wb') as z:
            shutil.copyfileobj(f, z)
    if shutil.which('bcftools'):
        variants['bcf'] = '.bcf'
        for b in ('mouse', 'human', 'mouse_ds'):
            subprocess.run(['bcftools', 'view', '-Ob', '-o', '%s/%s.bcf' % (vdir, b),
                            '%s/%s.vcf' % (vdir, b)], check=True)
    else:
        print('bcftools not found: BCF variant skipped', flush=True)
    cases = {c['id']: c for c in run.load_cases(os.path.join(HERE, 'cases.tsv'))}
    rules = run.load_thread_rules(os.path.join(HERE, 'thread_rules.tsv'))
    env = dict(os.environ, OPENBLAS_NUM_THREADS=str(a.threads), OMP_NUM_THREADS=str(a.threads))
    n_fail = 0
    for var, ext in variants.items():
        vout = os.path.join(out, var)
        for cid, source in CASES:
            c = cases[cid]
            args = c['args'].replace('{ex}', ex).replace('{data}', data).replace('{out}', vout)
            base = {'mouse_bed': 'mouse', 'human_bed': 'human', 'mouse_ds': 'mouse_ds'}[source]
            vcf = '%s/%s%s' % (vdir, base, ext)
            t = shlex.split(args)
            if source.endswith('_bed'):
                i = t.index('-bfile')
                t[i:i + 2] = ['-vcf', vcf, '-ids', 'vcf']
                if '-nind' in t:  # -bfile ignores -nind (the references use every row)
                    i = t.index('-nind')
                    del t[i:i + 2]
                if '-p' not in t:
                    t += ['-p', '%s/%s_p.txt' % (vdir, base)]
            else:
                i = t.index('-g')
                t[i:i + 2] = ['-vcf', vcf, '-ids', 'vcf']
                i = t.index('-a')
                del t[i:i + 2]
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
                if source.endswith('_ds'):
                    # DS is float32: the kinship summary's sum (about 0 for a centred
                    # matrix: -5e-10 in the reference) changes by a few 1e-9
                    atol_rules = list(atol_rules) + [('*.cXX.txt:value', 1e-8)]
                ignore = tuple(k.strip() for k in (c.get('ignore') or '').split(';')
                               if k.strip())
                compare.compare_dirs(os.path.join(HERE, 'expected', cid), case_out, errors,
                                     ignore=ignore, rtol_rules=rtol_rules,
                                     atol_rules=atol_rules)
            n_fail += bool(errors)
            print('%-6s %-28s %s %s' % (var, cid, 'FAIL' if errors else 'pass',
                                        '; '.join(errors[:2])), flush=True)
    print('VCF golden: %d failed' % n_fail)
    return 1 if n_fail else 0


if __name__ == '__main__':
    sys.exit(main())
