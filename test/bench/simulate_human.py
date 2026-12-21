#!/usr/bin/env python3
"""Human-like simulated data for GEMMA tests and benchmarks (v07).

Unrelated individuals and independent SNPs: genotypes ~ Binomial(2, maf_j) with
maf_j ~ Uniform(0.01, 0.5), about 1% of the genotypes missing (at random). SNPs are spread
over 10 chromosomes of equal size (for -loco). Two covariates: a standard normal one and
a 0/1 one (sex-like); the covariate file also has the intercept column.

Phenotypes (one column each, in this order):
  1. null:      0.3 * c1 + 0.2 * c2 + e, e ~ N(0, 1)  (no SNP effects)
  2. trait:     h2 = 0.3 = 0.25 polygenic (every SNP, standardised genotypes, effects
                N(0, 1)) + 0.05 from 10 causal SNPs (equal variance shares), plus the same
                covariate effects as the null trait
  3. trait2:    a second trait with h2 = 0.3 whose genetic value has correlation 0.5 with
                trait 1's and whose residual has correlation 0.3 with trait 1's (mvLMM)
Genetic values use the genotypes with missing values set to the SNP mean.

Writes, for n individuals and p SNPs (seed fixed; numpy's legacy RandomState, so the
stream does not depend on the numpy version):
  <prefix>.bed/.bim/.fam   PLINK (allele 1 = A, the counted allele; .fam has the 3 traits)
  <prefix>.geno.txt.gz     BIMBAM mean genotypes (NA for missing), <prefix>.anno.txt
  <prefix>.pheno.txt       the 3 traits (tab-separated)
  <prefix>.cov.txt         intercept, c1, c2
  <prefix>.causal.txt      the 10 causal SNPs and their effects (trait 1)

The genotypes are generated and written by chunks of 10,000 SNPs, so memory grows with n
only (v08; the output is byte-identical to the v07 version, which held the n x p matrix).

Usage: simulate_human.py --n 1000 --p 5000 --out PREFIX [--seed 20261220] [--no-bimbam]
Never overwrites existing files.
"""

import argparse
import gzip
import os
import sys

import numpy as np

N_CHR = 10
N_CAUSAL = 10


def pack_bed(g, miss):
    """PLINK .bed bytes (SNP-major) of an n x m chunk: g in {0, 1, 2}, miss a mask."""
    n, m = g.shape
    # 00 = two copies of allele 1 (.bim column 5), 01 = missing, 10 = one copy, 11 = none
    code = np.array([0b11, 0b10, 0b00], dtype=np.uint8)[g]
    code[miss] = 0b01
    pad = (-n) % 4
    if pad:
        code = np.concatenate([code, np.zeros((pad, m), dtype=np.uint8)], axis=0)
    c = code.T.reshape(m, -1, 4)
    packed = (c[:, :, 0] | (c[:, :, 1] << 2) | (c[:, :, 2] << 4) | (c[:, :, 3] << 6)).astype(np.uint8)
    return packed.tobytes()


def read_bed_columns(path, n, cols):
    """Genotypes and missingness of the given SNPs, decoded from a .bed file."""
    per = (n + 3) // 4
    g = np.empty((n, len(cols)), dtype=np.int8)
    miss = np.empty((n, len(cols)), dtype=bool)
    decode = np.array([2, -1, 1, 0], dtype=np.int8)  # 00, 01 (missing), 10, 11
    with open(path, "rb") as f:
        for k, j in enumerate(cols):
            f.seek(3 + int(j) * per)
            b = np.frombuffer(f.read(per), dtype=np.uint8)
            code = np.stack([(b >> s) & 3 for s in (0, 2, 4, 6)], axis=1).reshape(-1)[:n]
            miss[:, k] = code == 0b01
            g[:, k] = np.where(miss[:, k], 0, decode[code])
    return g, miss


def write_bimbam_lines(f, g, miss, first):
    for j in range(g.shape[1]):
        col = g[:, j].astype(str).astype(object)
        col[miss[:, j]] = "NA"
        f.write("rs%d, A, G, %s\n" % (first + j + 1, ", ".join(col)))


def simulate(n, p, seed, prefix, bimbam=True, chunk=10000):
    """Draws the data and writes the genotype files chunk by chunk (memory ~ n x chunk).

    The random stream is consumed in the same order as by the v07 version, which held
    the whole n x p matrix, so the files are byte-identical to its output.
    """
    rs = np.random.RandomState(seed)
    maf = rs.uniform(0.01, 0.5, size=p)
    c1 = rs.normal(size=n)
    c2 = (rs.uniform(size=n) < 0.5).astype(float)
    poly = np.zeros(n)
    poly2 = np.zeros(n)
    geno = gzip.open(prefix + ".geno.txt.gz", "wt", compresslevel=6) if bimbam else None
    with open(prefix + ".bed", "wb") as bed:
        bed.write(bytes([0x6C, 0x1B, 0x01]))
        for s in range(0, p, chunk):
            m = min(chunk, p - s)
            g = rs.binomial(2, maf[s:s + m], size=(n, m)).astype(np.int8)
            miss = rs.uniform(size=(n, m)) < 0.01
            bed.write(pack_bed(g, miss))
            if geno is not None:
                write_bimbam_lines(geno, g, miss, s)
            x = g.astype(float)
            cnt = np.maximum((~miss).sum(axis=0), 1)
            mean = np.where(miss, 0, x).sum(axis=0) / cnt
            x = np.where(miss, mean, x)
            sd = x.std(axis=0)
            sd[sd == 0] = 1.0
            z = (x - mean) / sd
            b1 = rs.normal(size=m)
            b2 = 0.5 * b1 + np.sqrt(1 - 0.25) * rs.normal(size=m)  # corr 0.5
            poly += z @ b1
            poly2 += z @ b2
    if geno is not None:
        geno.close()
    causal = np.sort(rs.choice(p, size=N_CAUSAL, replace=False))
    gc, mcaus = read_bed_columns(prefix + ".bed", n, causal)
    xc = gc.astype(float)
    mc = np.where(mcaus, 0, xc).sum(axis=0) / np.maximum((~mcaus).sum(axis=0), 1)
    xc = np.where(mcaus, mc, xc)
    zc = (xc - xc.mean(axis=0)) / np.where(xc.std(axis=0) > 0, xc.std(axis=0), 1.0)
    bc = rs.choice([-1.0, 1.0], size=N_CAUSAL)
    big = zc @ bc

    def scaled(v, var):
        v = v - v.mean()
        return v / v.std() * np.sqrt(var)

    cov_eff = 0.3 * c1 + 0.2 * c2
    e = rs.normal(size=(n, 2))
    e1 = e[:, 0]
    e2 = 0.3 * e[:, 0] + np.sqrt(1 - 0.09) * e[:, 1]  # residual corr 0.3
    y0 = cov_eff + rs.normal(size=n)
    y1 = cov_eff + scaled(poly, 0.25) + scaled(big, 0.05) + scaled(e1, 0.7)
    y2 = cov_eff + scaled(poly2, 0.30) + scaled(e2, 0.7)
    Y = np.column_stack([y0, y1, y2])
    return Y, np.column_stack([np.ones(n), c1, c2]), causal, bc


def chromosomes(p):
    per = -(-p // N_CHR)
    chrom = np.arange(p) // per + 1
    pos = (np.arange(p) % per + 1) * 1000
    return chrom, pos


def write_bim_fam(prefix, Y, chrom, pos):
    with open(prefix + ".bim", "w") as f:
        for j in range(len(chrom)):
            f.write("%d\trs%d\t0\t%d\tA\tG\n" % (chrom[j], j + 1, pos[j]))
    with open(prefix + ".fam", "w") as f:
        for i in range(Y.shape[0]):
            f.write("id%d id%d 0 0 0 %s\n" % (i + 1, i + 1, " ".join("%.6f" % v for v in Y[i])))


def write_anno(prefix, chrom, pos):
    with open(prefix + ".anno.txt", "w") as f:
        for j in range(len(chrom)):
            f.write("rs%d, %d, %d\n" % (j + 1, pos[j], chrom[j]))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--p", type=int, required=True)
    ap.add_argument("--seed", type=int, default=20261220)
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--no-bimbam", action="store_true", help="PLINK files only")
    a = ap.parse_args(argv)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    for ext in (".bed", ".geno.txt.gz", ".pheno.txt", ".cov.txt"):
        if os.path.exists(a.out + ext):
            sys.exit("%s%s exists; not overwriting" % (a.out, ext))
    Y, C, causal, bc = simulate(a.n, a.p, a.seed, a.out, bimbam=not a.no_bimbam)
    chrom, pos = chromosomes(a.p)
    write_bim_fam(a.out, Y, chrom, pos)
    if not a.no_bimbam:
        write_anno(a.out, chrom, pos)
    np.savetxt(a.out + ".pheno.txt", Y, fmt="%.6f", delimiter="\t")
    np.savetxt(a.out + ".cov.txt", C, fmt="%.6f", delimiter="\t")
    with open(a.out + ".causal.txt", "w") as f:
        f.write("rs\tchr\tps\tsign\n")
        for j, b in zip(causal, bc):
            f.write("rs%d\t%d\t%d\t%+d\n" % (j + 1, chrom[j], pos[j], int(b)))
    print("wrote %s: n=%d p=%d seed=%d (traits: null, h2=0.3, correlated h2=0.3)"
          % (a.out, a.n, a.p, a.seed))


if __name__ == "__main__":
    main()
