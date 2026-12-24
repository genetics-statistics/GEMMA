#!/usr/bin/env python3
"""A small VCF of GEMMA's mouse example for the manual's VCF example (v09).

  python3 make_example_vcf.py mouse_hs1940 mouse_hs1940.vcf.gz mouse_hs1940.ids.txt

Writes the genotypes of the PLINK fileset PREFIX.bed/.bim/.fam as a gzipped VCF (GT;
ALT = PLINK A1, .bim column 5, so allele1 in GEMMA's output is the same as with -bfile)
and the sample IDs (.fam column 2) one per line, in .fam order, for -ids. SNPs without a
position (-9 in the .bim; 1,926 in the mouse data) get POS 0, which GEMMA reads as an
unknown position (ps -9, as with -bfile).
Pure Python.
"""
import gzip
import sys

prefix, out_vcf, out_ids = sys.argv[1:4]
fam = [ln.split() for ln in open(prefix + '.fam')]
bim = [ln.split() for ln in open(prefix + '.bim')]
n = len(fam)
with open(out_ids, 'w') as f:
    f.write(''.join(r[1] + '\n' for r in fam))
code = {0: '1/1', 1: './.', 2: '0/1', 3: '0/0'}  # .bed 2-bit codes, ALT = A1
per = (n + 3) // 4
chroms = list(dict.fromkeys(r[0] for r in bim))
with open(prefix + '.bed', 'rb') as bf, gzip.open(out_vcf, 'wt') as out:
    assert bf.read(3) == b'\x6c\x1b\x01'
    out.write('##fileformat=VCFv4.2\n')
    out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    out.write(''.join('##contig=<ID=%s>\n' % c for c in chroms))
    out.write('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO',
                         'FORMAT'] + [r[1] for r in fam]) + '\n')
    for r in bim:
        row = bf.read(per)
        gt = [code[(row[i // 4] >> (2 * (i % 4))) & 3] for i in range(n)]
        pos = r[3] if int(r[3]) >= 0 else '0'  # unknown position (-9): POS 0
        out.write('\t'.join([r[0], pos, r[1], r[5], r[4], '.', 'PASS', '.', 'GT'] + gt)
                  + '\n')
