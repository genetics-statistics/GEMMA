#!/usr/bin/env python3
"""Tests for simulate_human.py (v08): output bytes fixed, memory bounded by a SNP chunk.

The expected hashes are those of the v07 simulator (whole n x p matrix in memory); the
n = 1000, p = 5000 files are also the golden data test/golden/data/human1000.*. Gzipped
BIMBAM files are compared after decompression (the gzip header holds a time stamp).

Run: python3 test/bench/test_simulate_human.py
"""

import gzip
import hashlib
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = os.path.join(HERE, "simulate_human.py")
GOLDEN = os.path.join(HERE, "..", "golden", "data")

EXPECTED = {
    # n = 1000, p = 5000 (one chunk)
    (1000, 5000, False): {
        "anno.txt": "c9b4b83d02e823d220aadd036e840a3e77fe377e26757637bd6649058302ab31",
        "bed": "09dae2d3adc87936fc0438f39efd794861aaec7eeb95dd724e5e3f4400cc0da1",
        "bim": "2a28212ebd2e136f2a6440f9d8a5556be2cbaa559c09ed899e254cfbdbcc4ef1",
        "causal.txt": "24b11380ea6e4c560164b4095669aa31370c5fc2d51b3dd07cedaac01b9b164e",
        "cov.txt": "1b17d31df351b22200f16dd63bb004a27614f2cc70288666f082e02f1a065cea",
        "fam": "9811f3f6223943942d43e6967466d8993f3209394f6a4fe3bfe65d5a6e670bdc",
        "geno.txt.gz": "dcb5bc2fd267ddf64a71b5697598d5f5cae94038ca45d69d8f29bd69a4869ac2",
        "pheno.txt": "05a5f54801cd5e3b32ded3df190e579bf0791f92d7a6c79e46645a3b13cc865e",
    },
    # three chunks, the last one partial; n not a multiple of 4 (.bed padding)
    (37, 23001, False): {
        "anno.txt": "d74afef22b6f6b97f6b655a72fd98cdb11a904c618303761b5e225d6ef074164",
        "bed": "3f693e159ee468c79bf0c713cb2aca1eaf35663b81cb2d33e5ad6da484bc334d",
        "bim": "474d984eaccfa5501dc2ed389081a0428993183091a942796c8b6afb75ec5cad",
        "causal.txt": "f09f30544596f38bf729dcff29a9d5b168e26070fd8de1021c5cb1e96fd36d94",
        "cov.txt": "11f61405e2c4625ebbd3da34fc93b9abf03a50d48d2638dd8c959d024841290e",
        "fam": "de1be84e74d76319598733d08fc8f8b3fbe96121980d60e3a47861e9d899abc2",
        "geno.txt.gz": "e7aa8ce7eae9d70a997098d5f5867b540bc0bb4b4b401553adbde9616bcb06c2",
        "pheno.txt": "1dce675dff6b3c386ada2ad5bf7b869588c80aa828fc90168412d354c38ceeae",
    },
    # 100 chunks, PLINK only
    (100, 1000000, True): {
        "bed": "4122e54f07507ca2c8ba567f4dba1bf4dd13182e7edcafd897a405dcf5dd0942",
        "bim": "af9c068093f0273cdde4b52acaed9a42fe4f794122c347ac3ee12b829196becf",
        "causal.txt": "6fdf75a1a3b05c61c7de8b279ce57eafc37e03b4631624b2a928d3a54b4e9b0b",
        "cov.txt": "6455d814fe38466c322d8749552c925f138e7ae070c38443cfba27fce08c517e",
        "fam": "ff4dd02c11569a8854d3b6caf9e5fea169399f28572d4cd86296d5119cf5cc59",
        "pheno.txt": "7893f3750f9aadad5fbd8aa5dd94b1e664b3fb8f74f6ca8ba7a70314dfc05c70",
    },
}

# Peak RSS of the n = 100, p = 1,000,000 run: the v07 simulator held the 100 x 10^6 genotype
# and missingness matrices plus the packed copies (395 MB); streaming by 10,000-SNP chunks
# needs a few chunk-sized arrays (8 MB each) on top of Python and numpy (~40 MB).
MAX_RSS_MB = 150

RUN_WITH_RSS = (
    "import resource, runpy, sys\n"
    "sys.argv = sys.argv[1:]\n"
    "runpy.run_path(sys.argv[0], run_name='__main__')\n"
    "print('MAXRSS_KB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)\n"
)


def sha(path):
    if path.endswith(".gz"):
        with gzip.open(path, "rb") as f:
            data = f.read()
    else:
        with open(path, "rb") as f:
            data = f.read()
    return hashlib.sha256(data).hexdigest()


def run(n, p, out, no_bimbam):
    cmd = [sys.executable, "-I", "-c", RUN_WITH_RSS, SIM, "--n", str(n), "--p", str(p),
           "--out", out] + (["--no-bimbam"] if no_bimbam else [])
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise AssertionError("simulate_human.py failed:\n" + r.stdout + r.stderr)
    kb = [int(l.split()[1]) for l in r.stdout.splitlines() if l.startswith("MAXRSS_KB")]
    return kb[0] / 1024.0


class SimulateHuman(unittest.TestCase):
    def check(self, n, p, no_bimbam):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "h")
            rss = run(n, p, out, no_bimbam)
            want = EXPECTED[(n, p, no_bimbam)]
            got = sorted(f[len("h."):] for f in os.listdir(d))
            self.assertEqual(got, sorted(want))
            for ext, h in sorted(want.items()):
                self.assertEqual(sha(out + "." + ext), h, "%s differs (n=%d p=%d)" % (ext, n, p))
            return rss, out

    def test_golden_size_bytes_unchanged(self):
        self.check(1000, 5000, False)

    def test_golden_data_files_match(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "h")
            run(1000, 5000, out, True)
            for ext in ("bed", "bim", "fam", "cov.txt", "causal.txt"):
                with open(out + "." + ext, "rb") as a, \
                        open(os.path.join(GOLDEN, "human1000." + ext), "rb") as b:
                    self.assertEqual(a.read(), b.read(), ext)

    def test_chunk_boundaries_bytes_unchanged(self):
        self.check(37, 23001, False)

    def test_many_chunks_streamed(self):
        rss, _ = self.check(100, 1000000, True)
        self.assertLess(rss, MAX_RSS_MB, "peak RSS %.0f MB: genotypes not streamed" % rss)

    def test_never_overwrites(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "h")
            open(out + ".bed", "w").close()
            r = subprocess.run([sys.executable, "-I", SIM, "--n", "10", "--p", "10", "--out", out],
                               capture_output=True, text=True)
            self.assertNotEqual(r.returncode, 0)
            self.assertEqual(os.path.getsize(out + ".bed"), 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
