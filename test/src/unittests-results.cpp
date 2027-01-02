// Unit tests of results as data (1.1, src/gemma_results.h): with PARAM::results set,
// the relatedness matrix, the LMM rows and the BSLMM draws and summaries arrive as
// data, equal to the files of the same run within their printed precision, and no
// files are written.
#include <catch2/catch.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <unistd.h> // mkdtemp (macOS declares it here)
#include <vector>

#include "gemma.h"
#include "gemma_error.h"
#include "gemma_log.h"
#include "gemma_results.h"
#include "param.h"

namespace {

// Small BIMBAM data set in a temporary directory: n individuals, p SNPs on two
// chromosomes, a phenotype with a polygenic part and one larger effect.
struct Fixture {
  std::string dir;
  Fixture(size_t n = 80, size_t p = 120) {
    char tmpl[] = "/tmp/gemma-results-XXXXXX";
    dir = mkdtemp(tmpl);
    std::mt19937 r(7);
    std::uniform_real_distribution<double> u(0, 1);
    std::normal_distribution<double> z(0, 1);
    std::vector<std::vector<int>> X(p, std::vector<int>(n));
    std::ofstream g(dir + "/g.txt"), a(dir + "/a.txt"), y(dir + "/p.txt");
    for (size_t j = 0; j < p; j++) {
      double f = 0.1 + 0.4 * u(r);
      g << "rs" << j + 1 << ", A, G";
      for (size_t i = 0; i < n; i++) {
        X[j][i] = (u(r) < f) + (u(r) < f);
        g << ", " << X[j][i];
      }
      g << "\n";
      a << "rs" << j + 1 << ", " << 1000 * (j + 1) << ", " << 1 + (j >= p / 2) << "\n";
    }
    for (size_t i = 0; i < n; i++) {
      double v = 0.9 * X[3][i] + z(r);
      for (size_t j = 0; j < p; j += 5)
        v += 0.1 * X[j][i];
      y << v << "\n";
    }
  }
  ~Fixture() {
    std::string cmd = "rm -rf " + dir;
    if (system(cmd.c_str()) != 0)
      WARN("could not remove " << dir);
  }
};

// Runs GEMMA in-process with the given arguments (as the command line after the
// program name); res != nullptr: results as data.
void run(const std::vector<std::string> &args, gemma::Results *res) {
  std::vector<std::string> a = {"gemma"};
  a.insert(a.end(), args.begin(), args.end());
  std::vector<char *> argv;
  for (auto &s : a)
    argv.push_back(const_cast<char *>(s.c_str()));
  argv.push_back(nullptr); // as for main()
  GEMMA g;
  PARAM p;
  g.Assign((int)argv.size() - 1, argv.data(), p);
  mkdir(p.path_out.c_str(), 0700);
  p.results = res;
  p.CheckParam();
  REQUIRE(!p.error);
  g.BatchRun(p);
  REQUIRE(!p.error);
}

std::vector<std::vector<std::string>> read_table(const std::string &f) {
  std::ifstream in(f);
  REQUIRE(in);
  std::vector<std::vector<std::string>> t;
  std::string line, tok;
  while (std::getline(in, line)) {
    std::istringstream s(line);
    std::vector<std::string> row;
    while (s >> tok)
      row.push_back(tok);
    t.push_back(row);
  }
  return t;
}

// a value printed with %.6e (or %.3f: half a unit of the third decimal) matches the double
bool printed(const std::string &tok, double v) {
  if (tok == "nan" || tok == "-nan")
    return std::isnan(v);
  double d = std::strtod(tok.c_str(), nullptr);
  return std::fabs(d - v) <= 1e-6 * std::fabs(v) + 1e-9 ||
         std::fabs(d - v) <= 5e-4 + 1e-12 && tok.find('e') == std::string::npos &&
             tok.find('.') != std::string::npos && tok.size() - tok.find('.') == 4;
}

struct Silence { // the runs print their usual progress; keep the test log short
  Silence() { gemma::set_log_callbacks([](const char *, size_t, void *) {},
                                       [](const char *, size_t, void *) {}, nullptr); }
  ~Silence() { gemma::set_log_callbacks(nullptr, nullptr, nullptr); }
};

bool exists(const std::string &f) {
  struct stat s;
  return stat(f.c_str(), &s) == 0;
}

} // namespace

TEST_CASE("kinship, LMM and BSLMM results equal the files", "[results]") {
  Fixture fx;
  Silence quiet;
  const std::string d = fx.dir, in = "-g " + d + "/g.txt";
  auto args = [&](const std::string &extra, const std::string &out) {
    std::vector<std::string> v = {"-g", d + "/g.txt", "-p", d + "/p.txt", "-a", d + "/a.txt",
                                  "-outdir", d + "/out", "-o", out};
    std::istringstream s(extra);
    std::string t;
    while (s >> t)
      v.push_back(t);
    return v;
  };

  // relatedness matrix
  run(args("-gk 1", "k"), nullptr);
  gemma::Results rk;
  run(args("-gk 1", "k_mem"), &rk);
  CHECK(!exists(d + "/out/k_mem.cXX.txt"));
  REQUIRE(rk.matrices.count("cXX"));
  const gemma::Matrix &K = rk.matrices["cXX"];
  auto kt = read_table(d + "/out/k.cXX.txt");
  REQUIRE(K.nrow == kt.size());
  REQUIRE(K.ncol == kt[0].size());
  for (size_t i = 0; i < K.nrow; i++)
    for (size_t j = 0; j < K.ncol; j++)
      CHECK(std::fabs(std::strtod(kt[i][j].c_str(), nullptr) - K.x[i + j * K.nrow]) <=
            1e-9 * (1 + std::fabs(K.x[i + j * K.nrow])));

  // LMM, all tests
  const std::string k = "-k " + d + "/out/k.cXX.txt";
  run(args(k + " -lmm 4", "l"), nullptr);
  gemma::Results rl;
  run(args(k + " -lmm 4", "l_mem"), &rl);
  CHECK(!exists(d + "/out/l_mem.assoc.txt"));
  auto at = read_table(d + "/out/l.assoc.txt");
  const gemma::SnpTable &A = rl.assoc;
  REQUIRE(A.size() + 1 == at.size());
  const std::vector<std::string> cols = {"chr", "rs", "ps", "n_miss", "allele1", "allele0",
                                         "af", "beta", "se", "logl_H1", "l_remle", "l_mle",
                                         "p_wald", "p_lrt", "p_score"};
  REQUIRE(at[0] == cols);
  CHECK(A.names == std::vector<std::string>(cols.begin() + 7, cols.end()));
  for (size_t r = 0; r < A.size(); r++) {
    const auto &row = at[r + 1];
    CHECK(row[0] == A.chr[r]);
    CHECK(row[1] == A.rs[r]);
    CHECK(std::stol(row[2]) == A.ps[r]);
    CHECK(std::stod(row[3]) == A.n_miss[r]);
    CHECK(row[4] == A.allele1[r]);
    CHECK(row[5] == A.allele0[r]);
    CHECK(printed(row[6], A.af[r]));
    for (size_t c = 7; c < cols.size(); c++)
      CHECK(printed(row[c], A.col.at(cols[c])[r]));
  }

  // BSLMM: hyperparameter draws, per-SNP summaries and breeding values
  const std::string b = "-bslmm 1 -w 100 -s 200 -rpace 10 -wpace 50 -seed 11";
  run(args(b, "b"), nullptr);
  gemma::Results rb;
  run(args(b, "b_mem"), &rb);
  CHECK(!exists(d + "/out/b_mem.hyp.txt"));
  auto ht = read_table(d + "/out/b.hyp.txt");
  REQUIRE(rb.hyp.size() + 1 == ht.size());
  CHECK(rb.hyp_names == std::vector<std::string>{"h", "pve", "rho", "pge", "pi", "n_gamma"});
  for (size_t r = 0; r < rb.hyp.size(); r++)
    for (size_t c = 0; c < 6; c++)
      CHECK(printed(ht[r + 1][c], rb.hyp[r][c]));
  auto pt = read_table(d + "/out/b.param.txt");
  REQUIRE(rb.param.size() + 1 == pt.size());
  for (size_t r = 0; r < rb.param.size(); r++) {
    CHECK(pt[r + 1][1] == rb.param.rs[r]);
    CHECK(printed(pt[r + 1][4], rb.param.col.at("alpha")[r]));
    CHECK(printed(pt[r + 1][5], rb.param.col.at("beta")[r]));
    CHECK(printed(pt[r + 1][6], rb.param.col.at("gamma")[r]));
  }
  auto bt = read_table(d + "/out/b.bv.txt");
  REQUIRE(rb.bv.size() == bt.size());
  for (size_t i = 0; i < bt.size(); i++)
    CHECK(printed(bt[i][0], rb.bv[i]));
}
