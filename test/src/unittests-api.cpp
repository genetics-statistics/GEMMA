// Unit tests of the library entry point (1.1, src/gemma_api.h): in-memory inputs give
// the results of the same data in files (filters included), runs in one process do not
// affect each other, BSLMM depends on -seed only, -threads does not change results, and
// errors arrive as gemma::Error with the state reset for the next run.
#include <catch2/catch.hpp>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <random>
#include <string>
#include <unistd.h> // mkdtemp (macOS)
#include <vector>

#include "gemma_api.h"
#include "gemma_error.h"
#include "gemma_log.h"
#include "gemma_memfs.h"

namespace {

const double NA = std::numeric_limits<double>::quiet_NaN();

// n x p dosages with some missing values and a few rare SNPs (for -miss / -maf)
struct Data {
  size_t n, p;
  std::vector<double> x, y, anno_pos;
  std::vector<std::string> rs, a1, a0, anno;
  Data(size_t n_ = 90, size_t p_ = 150) : n(n_), p(p_) {
    std::mt19937 r(3);
    std::uniform_real_distribution<double> u(0, 1);
    std::normal_distribution<double> z(0, 1);
    x.resize(n * p);
    for (size_t j = 0; j < p; j++) {
      double f = j % 25 == 0 ? 0.004 : 0.05 + 0.45 * u(r); // a few rare SNPs
      for (size_t i = 0; i < n; i++) {
        double g = (u(r) < f) + (u(r) < f);
        if (u(r) < (j % 30 == 1 ? 0.1 : 0.01)) // some SNPs fail -miss 0.05
          g = NA;
        x[i + j * n] = g;
      }
      rs.push_back("rs" + std::to_string(j + 1));
      a1.push_back("A");
      a0.push_back("G");
      anno.push_back(rs.back() + ", " + std::to_string(1000 * (j + 1)) + ", " +
                     std::to_string(1 + (j >= p / 2)));
    }
    for (size_t i = 0; i < n; i++) {
      double v = z(r);
      for (size_t j = 2; j < p; j += 7)
        if (!std::isnan(x[i + j * n]))
          v += 0.15 * x[i + j * n];
      y.push_back(i % 17 == 5 ? NA : v); // a few missing phenotypes
    }
  }
  void register_mem() const {
    gemma::memfs_register("mem:geno", gemma::bimbam_source(n, p, x.data(), rs, a1, a0));
    gemma::memfs_register("mem:pheno", gemma::matrix_source(n, 1, y.data()));
    gemma::memfs_register("mem:anno", gemma::lines_source(anno));
  }
  // the same text in files
  std::string write_files() const {
    char tmpl[] = "/tmp/gemma-api-XXXXXX";
    std::string d = mkdtemp(tmpl);
    register_mem();
    for (auto f : {"geno", "pheno", "anno"}) {
      auto src = gemma::memfs_find(std::string("mem:") + f);
      std::ofstream out(d + "/" + f + ".txt");
      std::string l;
      for (size_t i = 0; i < src->lines(); i++) {
        l.clear();
        src->line(i, l);
        out << l << "\n";
      }
    }
    gemma::memfs_clear();
    return d;
  }
};

struct Quiet {
  Quiet() { gemma::set_log_callbacks([](const char *, size_t, void *) {},
                                     [](const char *, size_t, void *) {}, nullptr); }
  ~Quiet() {
    gemma::set_log_callbacks(nullptr, nullptr, nullptr);
    gemma::memfs_clear();
  }
};

void same(double a, double b) {
  if (std::isnan(a))
    CHECK(std::isnan(b));
  else
    CHECK(a == b);
}

void same_table(const gemma::SnpTable &a, const gemma::SnpTable &b) {
  REQUIRE(a.size() == b.size());
  CHECK(a.rs == b.rs);
  CHECK(a.names == b.names);
  for (auto &n : a.names)
    for (size_t i = 0; i < a.size(); i++)
      same(a.col.at(n)[i], b.col.at(n)[i]);
}

} // namespace

TEST_CASE("library runs: memory = files, repeatable, threads, seeds, errors", "[api]") {
  Quiet q;
  Data D;
  const std::string dir = D.write_files();
  gemma::Results r1, r2, rk;
  gemma::RunSummary s1, s2, sk;

  // kinship from files and from memory
  gemma::run({"-g", dir + "/geno.txt", "-p", dir + "/pheno.txt", "-gk", "1"}, rk, sk);
  D.register_mem();
  gemma::run({"-g", "mem:geno", "-p", "mem:pheno", "-gk", "1"}, r1, s1);
  REQUIRE(r1.matrices.count("cXX"));
  CHECK(r1.matrices["cXX"].x == rk.matrices["cXX"].x);
  CHECK(s1.value["ns_test"] == sk.value["ns_test"]);
  CHECK(s1.value["ns_test"] < D.p); // the -miss and -maf filters removed SNPs

  // K in memory for the LMM
  const gemma::Matrix K = r1.matrices["cXX"];
  gemma::memfs_register("mem:K", gemma::matrix_source(K.nrow, K.ncol, K.x.data()));
  std::vector<std::string> lmm = {"-g", "mem:geno", "-p", "mem:pheno", "-a", "mem:anno",
                                  "-k", "mem:K", "-lmm", "4"};
  gemma::run(lmm, r1, s1);
  CHECK(r1.assoc.size() == (size_t)s1.value["ns_test"]);
  CHECK(std::isfinite(s1.value["pve_null"]));
  // again in the same process, and with 2 threads: identical
  gemma::run(lmm, r2, s2);
  same_table(r1.assoc, r2.assoc);
  CHECK(s1.value == s2.value);
  std::vector<std::string> lmm2 = lmm;
  lmm2.insert(lmm2.end(), {"-threads", "2"});
  gemma::run(lmm2, r2, s2);
  same_table(r1.assoc, r2.assoc);
  // the same from files (K written at full precision)
  {
    std::ofstream kf(dir + "/K.txt");
    kf.precision(17);
    for (size_t i = 0; i < K.nrow; i++) {
      for (size_t j = 0; j < K.ncol; j++)
        kf << (j ? "\t" : "") << K.x[i + j * K.nrow];
      kf << "\n";
    }
  }
  gemma::run({"-g", dir + "/geno.txt", "-p", dir + "/pheno.txt", "-a", dir + "/anno.txt",
              "-k", dir + "/K.txt", "-lmm", "4"}, r2, s2);
  same_table(r1.assoc, r2.assoc);
  CHECK(r1.assoc.chr == r2.assoc.chr);
  CHECK(r1.assoc.ps == r2.assoc.ps);

  // BSLMM: the same seed gives the same chain, another seed another one
  std::vector<std::string> b = {"-g", "mem:geno", "-p", "mem:pheno", "-bslmm", "1",
                                "-w", "50", "-s", "100", "-rpace", "5", "-seed", "42"};
  gemma::run(b, r1, s1);
  gemma::run(b, r2, s2);
  REQUIRE(r1.hyp.size() == 20);
  CHECK(r1.hyp == r2.hyp);
  same_table(r1.param, r2.param);
  b.back() = "43";
  gemma::run(b, r2, s2);
  CHECK(r1.hyp != r2.hyp);

  // errors: a gemma::Error with the message; the next run is not affected
  try {
    gemma::run({"-g", "mem:geno", "-p", "mem:pheno", "-k", "mem:nothing", "-lmm", "1"},
               r2, s2);
    FAIL("no error");
  } catch (const gemma::Error &e) {
    CHECK(std::string(e.what()).find("mem:nothing") != std::string::npos);
  }
  CHECK_THROWS_AS(gemma::run({"-g", "mem:geno", "-p", "mem:pheno", "-eigen"}, r2, s2),
                  gemma::Error);
  gemma::run(lmm, r2, s2);
  gemma::Results r3;
  gemma::RunSummary s3;
  gemma::run(lmm, r3, s3);
  same_table(r2.assoc, r3.assoc);
  CHECK(s2.warnings == s3.warnings);
  CHECK(system(("rm -rf " + dir).c_str()) == 0);
}
