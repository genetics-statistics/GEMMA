// Unit tests of the in-memory inputs (1.1, src/gemma_memfs.h): a registered name is
// read by igzstream and itextstream as the text of a file; the readers of phenotypes
// and covariates give the same values from memory as from the same text in a file.
#include <catch2/catch.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <string>
#include <unistd.h> // mkstemp, close (macOS)
#include <vector>

#include "gemma_io.h"
#include "gemma_memfs.h"
#include "gzstream.h"

namespace {
std::vector<std::string> read_lines(std::istream &in) {
  std::vector<std::string> v;
  std::string s;
  while (std::getline(in, s))
    v.push_back(s);
  return v;
}
std::string temp_file(const std::string &text) {
  char name[] = "/tmp/gemma-memfs-XXXXXX";
  int fd = mkstemp(name);
  REQUIRE(fd >= 0);
  FILE *f = fdopen(fd, "w");
  fputs(text.c_str(), f);
  fclose(f);
  return name;
}
const double NA = std::numeric_limits<double>::quiet_NaN();
} // namespace

TEST_CASE("numbers read back as the same double; NaN is NA", "[memfs]") {
  const double v[] = {0.002, 0.1, 1.0 / 3.0, 2.0, -1e-300, 1.7976931348623157e308};
  for (double d : v) {
    std::string s;
    gemma::append_number(s, d);
    CHECK(strtod(s.c_str(), nullptr) == d);
  }
  std::string s;
  gemma::append_number(s, NA);
  CHECK(s == "NA");
}

TEST_CASE("igzstream and itextstream read registered sources", "[memfs]") {
  // 3 individuals x 2 SNPs, column-major; one missing genotype
  const double x[] = {0, 1, 2, 0.5, NA, 1.25};
  gemma::memfs_register("mem:geno", gemma::bimbam_source(3, 2, x, {"rs1", "rs2"},
                                                         {"A", "C"}, {"G", "T"}));
  igzstream g("mem:geno");
  REQUIRE(g);
  CHECK(read_lines(g) == std::vector<std::string>{"rs1,A,G,0,1,2", "rs2,C,T,0.5,NA,1.25"});
  g.close();
  // a second open starts again at the first line
  igzstream g2("mem:geno");
  CHECK(read_lines(g2).size() == 2);

  const double m[] = {1, 2, 3, 4, 5, 6}; // 3 x 2
  gemma::memfs_register("mem:m", gemma::matrix_source(3, 2, m));
  gemma::itextstream t("mem:m");
  REQUIRE(t);
  CHECK(read_lines(t) == std::vector<std::string>{"1\t4", "2\t5", "3\t6"});
  gemma::itextstream missing("/nonexistent/gemma-memfs-file");
  CHECK(!missing);
  CHECK(gemma::memfs_exists("mem:m"));
  gemma::memfs_clear();
  CHECK(!gemma::memfs_exists("mem:m"));
}

TEST_CASE("phenotypes and covariates: memory equals file", "[memfs]") {
  const double p[] = {1.5, NA, -0.25, 3, 2, NA, 0.125, 7}; // 4 x 2
  const double c[] = {1, 1, 1, 1, 0.3, -1.2, 2.5, 0.7};    // 4 x 2
  gemma::memfs_register("mem:pheno", gemma::matrix_source(4, 2, p));
  gemma::memfs_register("mem:cvt", gemma::matrix_source(4, 2, c));
  std::string ptext, ctext, l;
  for (size_t i = 0; i < 4; i++) {
    l.clear();
    gemma::memfs_find("mem:pheno")->line(i, l);
    ptext += l + "\n";
    l.clear();
    gemma::memfs_find("mem:cvt")->line(i, l);
    ctext += l + "\n";
  }
  const std::string pf = temp_file(ptext), cf = temp_file(ctext);

  std::vector<std::vector<int>> ind_m, ind_f;
  std::vector<std::vector<double>> ph_m, ph_f;
  const std::vector<size_t> cols = {1, 2};
  REQUIRE(ReadFile_pheno("mem:pheno", ind_m, ph_m, cols));
  REQUIRE(ReadFile_pheno(pf, ind_f, ph_f, cols));
  CHECK(ind_m == ind_f);
  CHECK(ph_m == ph_f);

  std::vector<int> ic_m, ic_f;
  std::vector<std::vector<double>> cv_m, cv_f;
  size_t n_m = 0, n_f = 0;
  REQUIRE(ReadFile_cvt("mem:cvt", ic_m, cv_m, n_m));
  REQUIRE(ReadFile_cvt(cf, ic_f, cv_f, n_f));
  CHECK(n_m == 2);
  CHECK(n_m == n_f);
  CHECK(ic_m == ic_f);
  CHECK(cv_m == cv_f);
  remove(pf.c_str());
  remove(cf.c_str());
  gemma::memfs_clear();
}
