// Unit tests of the v08 memory options: the genotype block from -mem-limit
// (PARAM::SetSnpBlock) and the -kbin binary relatedness file (PARAM::WriteMatrixBinary,
// ReadFile_kin). One file per topic, so that merges do not touch other tests' files.
#include <catch2/catch.hpp>

#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <unistd.h>
#include <vector>

#include "gsl/gsl_matrix.h"

#include "gemma_io.h"
#include "lmm.h"
#include "param.h"

using namespace std;

static size_t block_for(size_t n, size_t mem_limit) {
  PARAM p;
  p.ni_test = n;
  p.mem_limit = mem_limit;
  p.SetSnpBlock();
  return p.snp_block;
}

TEST_CASE("genotype block from the memory budget", "[memory]") {
  const size_t d = sizeof(double);
  // default budget 2 GiB for the X and UtX blocks, capped at LMM_BATCH_SIZE
  REQUIRE(block_for(5000, 0) == LMM_BATCH_SIZE);
  REQUIRE(block_for(10000, 0) == (size_t)(2147483648.0 / (2.0 * 10000 * d)));
  REQUIRE(block_for(1000000, 0) == 134); // 2^31 / (2 x 10^6 x 8)
  // -mem-limit: what is left after K and U (2 n^2 doubles), 2 n doubles per SNP
  const size_t n = 40;
  REQUIRE(block_for(n, 2 * n * n * d + 7 * 2 * n * d) == 7);
  REQUIRE(block_for(n, 2 * n * n * d + 7 * 2 * n * d + 2 * n * d - 1) == 7);
  REQUIRE(block_for(n, 2 * n * n * d + 2 * n * d) == 1);
  REQUIRE(block_for(n, (size_t)1 << 40) == LMM_BATCH_SIZE);
}

TEST_CASE("binary relatedness file round trip (-kbin)", "[memory]") {
  char dir[] = "/tmp/gemma_ut_kbin_XXXXXX";
  REQUIRE(mkdtemp(dir) != nullptr);
  const size_t n = 5;
  gsl_matrix *K = gsl_matrix_alloc(n, n);
  for (size_t i = 0; i < n; i++)
    for (size_t j = 0; j <= i; j++) {
      // values that text output would round
      const double v = (i == j) ? 1.0 / 3.0 + i : 0.1 * (i + 1) / (j + 7.0);
      gsl_matrix_set(K, i, j, v);
      gsl_matrix_set(K, j, i, v);
    }
  PARAM p;
  p.path_out = dir;
  p.file_out = "k";
  p.WriteMatrixBinary(K, "cXX");
  const string file = string(dir) + "/k.cXX.bin";
  FILE *f = fopen(file.c_str(), "rb");
  REQUIRE(f != nullptr);
  fseek(f, 0, SEEK_END);
  REQUIRE(ftell(f) == (long)(24 + 8 * n * (n + 1) / 2));
  fclose(f);

  map<string, int> ids;
  bool error = false;
  SECTION("all individuals: exact doubles") {
    vector<int> ind(n, 1);
    gsl_matrix *G = gsl_matrix_calloc(n, n);
    ReadFile_kin(file, ind, ids, 1, error, G);
    REQUIRE_FALSE(error);
    for (size_t i = 0; i < n; i++)
      for (size_t j = 0; j < n; j++)
        REQUIRE(gsl_matrix_get(G, i, j) == gsl_matrix_get(K, i, j));
    gsl_matrix_free(G);
  }
  SECTION("analysed individuals only") {
    vector<int> ind = {1, 0, 1, 1, 0};
    const size_t sel[] = {0, 2, 3};
    gsl_matrix *G = gsl_matrix_calloc(3, 3);
    ReadFile_kin(file, ind, ids, 1, error, G);
    REQUIRE_FALSE(error);
    for (size_t i = 0; i < 3; i++)
      for (size_t j = 0; j < 3; j++)
        REQUIRE(gsl_matrix_get(G, i, j) == gsl_matrix_get(K, sel[i], sel[j]));
    gsl_matrix_free(G);
  }
  gsl_matrix_free(K);
  remove(file.c_str());
  rmdir(dir);
}
