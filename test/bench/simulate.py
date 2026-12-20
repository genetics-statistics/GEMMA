#!/usr/bin/env python3
"""Simulate genotypes and phenotypes for GEMMA benchmarks (test/bench/README.md).

Writes, for n individuals and p SNPs, with a fixed seed:

  <prefix>.geno.txt.gz   BIMBAM mean genotypes (dosage of allele 1, the minor allele)
  <prefix>.anno.txt      BIMBAM SNP annotation (rs, position, chromosome)
  <prefix>.pheno.txt     BIMBAM phenotypes, one column per trait
  <prefix>.bed/.bim/.fam PLINK binary files with the same genotypes and phenotypes

Genotypes come from a Balding-Nichols model with K subpopulations, so the relatedness
matrix has structure; SNPs sit on 10 chromosomes of equal length. Phenotypes are
polygenic: q causal SNPs with effects drawn for all traits with genetic correlation
rho_g, heritability h2 per trait, and residuals with correlation rho_e. 2% of the
genotypes are missing in the PLINK files and set to the SNP mean in BIMBAM files.

Usage: simulate.py --n 1000 --p 10000 --traits 2 --out data/bench/sim_n1000_p10000
"""

import argparse
import gzip
import os
import sys

import numpy as np


def simulate(n, p, traits, seed, k=5, fst=0.05, q=100, h2=0.5, rho_g=0.5, rho_e=0.2,
             miss=0.02, chunk=5000):
    rng = np.random.default_rng(seed)
    pop = rng.integers(0, k, size=n)
    snps = []        # (maf-sorted allele frequencies are not needed; keep generation order)
    geno_chunks = []
    for start in range(0, p, chunk):
        m = min(chunk, p - start)
        anc = rng.uniform(0.05, 0.5, size=m)
        a = anc * (1 - fst) / fst
        b = (1 - anc) * (1 - fst) / fst
        freq = rng.beta(a[None, :], b[None, :], size=(k, m))       # k x m
        g = rng.binomial(2, freq[pop, :]).astype(np.int8)          # n x m
        geno_chunks.append(g)
    G = np.concatenate(geno_chunks, axis=1)                        # n x p, int8
    # make allele 1 the minor allele in the sample
    flip = G.sum(axis=0) > n
    G[:, flip] = 2 - G[:, flip]
    missing = rng.random(size=G.shape) < miss

    causal = rng.choice(p, size=min(q, p), replace=False)
    cg = np.full((traits, traits), rho_g) + np.eye(traits) * (1 - rho_g)
    ce = np.full((traits, traits), rho_e) + np.eye(traits) * (1 - rho_e)
    beta = rng.multivariate_normal(np.zeros(traits), cg, size=len(causal))
    X = G[:, causal].astype(float)
    X = (X - X.mean(axis=0)) / np.maximum(X.std(axis=0), 1e-8)
    gv = X @ beta
    gv = (gv - gv.mean(axis=0)) / gv.std(axis=0) * np.sqrt(h2)
    ev = rng.multivariate_normal(np.zeros(traits), ce, size=n) * np.sqrt(1 - h2)
    Y = gv + ev
    return G, missing, Y


def write_bimbam(prefix, G, missing, Y, chroms):
    n, p = G.shape
    means = np.where(missing, 0, G).sum(axis=0) / np.maximum((~missing).sum(axis=0), 1)
    with gzip.open(prefix + ".geno.txt.gz", "wt", compresslevel=6) as f:
        for j in range(p):
            col = G[:, j].astype(str).astype(object)
            col[missing[:, j]] = "%.4f" % means[j]
            f.write("rs%d, A, T, %s\n" % (j + 1, ", ".join(col)))
    with open(prefix + ".anno.txt", "w") as f:
        for j in range(p):
            f.write("rs%d, %d, %d\n" % (j + 1, chroms[1][j], chroms[0][j]))
    np.savetxt(prefix + ".pheno.txt", Y, fmt="%.6f", delimiter="\t")


def write_plink(prefix, G, missing, Y, chroms):
    n, p = G.shape
    # .bed: SNP-major; per individual 2 bits, low bits first.
    # 00 = homozygous allele 1 (bim column 5), 01 = missing, 10 = het, 11 = hom allele 2.
    code = np.array([0b11, 0b10, 0b00], dtype=np.uint8)[G]          # dosage of allele 1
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
            f.write("%d\trs%d\t0\t%d\tA\tT\n" % (chroms[0][j], j + 1, chroms[1][j]))
    with open(prefix + ".fam", "w") as f:
        for i in range(n):
            f.write("id%d id%d 0 0 0 %s\n" % (i + 1, i + 1, " ".join("%.6f" % v for v in Y[i])))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--p", type=int, required=True)
    ap.add_argument("--traits", type=int, default=2)
    ap.add_argument("--seed", type=int, default=20261217)
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args(argv)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    for ext in (".geno.txt.gz", ".bed"):
        if os.path.exists(a.out + ext):
            sys.exit("%s%s exists; not overwriting" % (a.out, ext))
    G, missing, Y = simulate(a.n, a.p, a.traits, a.seed)
    per = -(-a.p // 10)
    chroms = (np.arange(a.p) // per + 1, (np.arange(a.p) % per + 1) * 1000)
    write_bimbam(a.out, G, missing, Y, chroms)
    write_plink(a.out, G, missing, Y, chroms)
    print("wrote %s.{geno.txt.gz,anno.txt,pheno.txt,bed,bim,fam}: n=%d p=%d traits=%d seed=%d"
          % (a.out, a.n, a.p, a.traits, a.seed))


if __name__ == "__main__":
    main()
