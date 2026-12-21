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


def simulate(n, p, seed, chunk=10000):
    rs = np.random.RandomState(seed)
    maf = rs.uniform(0.01, 0.5, size=p)
    c1 = rs.normal(size=n)
    c2 = (rs.uniform(size=n) < 0.5).astype(float)
    G = np.empty((n, p), dtype=np.int8)
    missing = np.empty((n, p), dtype=bool)
    poly = np.zeros(n)
    poly2 = np.zeros(n)
    for s in range(0, p, chunk):
        m = min(chunk, p - s)
        g = rs.binomial(2, maf[s:s + m], size=(n, m)).astype(np.int8)
        miss = rs.uniform(size=(n, m)) < 0.01
        G[:, s:s + m] = g
        missing[:, s:s + m] = miss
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
    causal = np.sort(rs.choice(p, size=N_CAUSAL, replace=False))
    xc = G[:, causal].astype(float)
    mc = np.where(missing[:, causal], 0, xc).sum(axis=0) / np.maximum(
        (~missing[:, causal]).sum(axis=0), 1)
    xc = np.where(missing[:, causal], mc, xc)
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
    return G, missing, Y, np.column_stack([np.ones(n), c1, c2]), causal, bc


def chromosomes(p):
    per = -(-p // N_CHR)
    chrom = np.arange(p) // per + 1
    pos = (np.arange(p) % per + 1) * 1000
    return chrom, pos


def write_plink(prefix, G, missing, Y, chrom, pos):
    n, p = G.shape
    # 00 = two copies of allele 1 (.bim column 5), 01 = missing, 10 = one copy, 11 = none
    code = np.array([0b11, 0b10, 0b00], dtype=np.uint8)[G]
    code[missing] = 0b01
    pad = (-n) % 4
    if pad:
        code = np.concatenate([code, np.zeros((pad, p), dtype=np.uint8)], axis=0)
    c = code.T.reshape(p, -1, 4)
    packed = (c[:, :, 0] | (c[:, :, 1] << 2) | (c[:, :, 2] << 4) | (c[:, :, 3] << 6)).astype(np.uint8)
    with open(prefix + ".bed", "wb") as f:
        f.write(bytes([0x6C, 0x1B, 0x01]))
        f.write(packed.tobytes())
    with open(prefix + ".bim", "w") as f:
        for j in range(p):
            f.write("%d\trs%d\t0\t%d\tA\tG\n" % (chrom[j], j + 1, pos[j]))
    with open(prefix + ".fam", "w") as f:
        for i in range(n):
            f.write("id%d id%d 0 0 0 %s\n" % (i + 1, i + 1, " ".join("%.6f" % v for v in Y[i])))


def write_bimbam(prefix, G, missing, chrom, pos):
    n, p = G.shape
    with gzip.open(prefix + ".geno.txt.gz", "wt", compresslevel=6) as f:
        for j in range(p):
            col = G[:, j].astype(str).astype(object)
            col[missing[:, j]] = "NA"
            f.write("rs%d, A, G, %s\n" % (j + 1, ", ".join(col)))
    with open(prefix + ".anno.txt", "w") as f:
        for j in range(p):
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
    G, missing, Y, C, causal, bc = simulate(a.n, a.p, a.seed)
    chrom, pos = chromosomes(a.p)
    write_plink(a.out, G, missing, Y, chrom, pos)
    if not a.no_bimbam:
        write_bimbam(a.out, G, missing, chrom, pos)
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
