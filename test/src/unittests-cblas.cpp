// CBLAS shim over Fortran BLAS (library layer, A6): compiled here with prefixed names
// (gemma_shim_cblas_*) and compared with the CBLAS of the linked BLAS library.

#define GEMMA_CBLAS_SHIM_PREFIX
#include "../../src/cblas_shim.cpp"

#include <catch2/catch.hpp>

#include <cmath>
#include <random>
#include <vector>

namespace {
std::vector<double> rnd(size_t n, unsigned seed) {
  std::mt19937 g(seed);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  std::vector<double> v(n);
  for (auto &x : v)
    x = u(g);
  return v;
}
void same(const std::vector<double> &a, const std::vector<double> &b) {
  REQUIRE(a.size() == b.size());
  for (size_t i = 0; i < a.size(); i++)
    REQUIRE(std::fabs(a[i] - b[i]) <= 1e-12 * (1.0 + std::fabs(b[i])));
}
const CBLAS_ORDER orders[] = {CblasRowMajor, CblasColMajor};
const CBLAS_TRANSPOSE transes[] = {CblasNoTrans, CblasTrans};
const CBLAS_UPLO uplos[] = {CblasUpper, CblasLower};
const CBLAS_SIDE sides[] = {CblasLeft, CblasRight};
const CBLAS_DIAG diags[] = {CblasNonUnit, CblasUnit};
} // namespace

TEST_CASE("CBLAS shim level 1 equals library CBLAS", "[cblas]") {
  auto x = rnd(30, 1), y = rnd(30, 2);
  REQUIRE(gemma_shim_cblas_ddot(10, x.data(), 3, y.data(), 2) ==
          Approx(cblas_ddot(10, x.data(), 3, y.data(), 2)).epsilon(1e-13));
  REQUIRE(gemma_shim_cblas_dnrm2(15, x.data(), 2) ==
          Approx(cblas_dnrm2(15, x.data(), 2)).epsilon(1e-13));
  REQUIRE(gemma_shim_cblas_dasum(30, x.data(), 1) ==
          Approx(cblas_dasum(30, x.data(), 1)).epsilon(1e-13));
  REQUIRE(gemma_shim_cblas_idamax(30, x.data(), 1) == cblas_idamax(30, x.data(), 1));
  auto y1 = y, y2 = y;
  gemma_shim_cblas_daxpy(10, 0.7, x.data(), 2, y1.data(), 3);
  cblas_daxpy(10, 0.7, x.data(), 2, y2.data(), 3);
  same(y1, y2);
  gemma_shim_cblas_dscal(30, -1.3, y1.data(), 1);
  cblas_dscal(30, -1.3, y2.data(), 1);
  same(y1, y2);
  gemma_shim_cblas_dcopy(15, x.data(), 2, y1.data(), 1);
  cblas_dcopy(15, x.data(), 2, y2.data(), 1);
  same(y1, y2);
  auto x1 = x, x2 = x;
  gemma_shim_cblas_dswap(30, x1.data(), 1, y1.data(), 1);
  cblas_dswap(30, x2.data(), 1, y2.data(), 1);
  same(x1, x2);
  same(y1, y2);
  gemma_shim_cblas_drot(30, x1.data(), 1, y1.data(), 1, 0.6, 0.8);
  cblas_drot(30, x2.data(), 1, y2.data(), 1, 0.6, 0.8);
  same(x1, x2);
  same(y1, y2);
}

TEST_CASE("CBLAS shim level 2 equals library CBLAS", "[cblas]") {
  const int M = 7, N = 5, ld = 9; // ld > both dims: leading dimension is honoured
  auto A = rnd(ld * ld, 3), S = rnd(ld * ld, 4), x = rnd(2 * ld, 5), y = rnd(2 * ld, 6);
  for (auto o : orders) {
    for (auto t : transes) {
      auto y1 = y, y2 = y;
      gemma_shim_cblas_dgemv(o, t, M, N, 0.5, A.data(), ld, x.data(), 2, 0.3, y1.data(), 1);
      cblas_dgemv(o, t, M, N, 0.5, A.data(), ld, x.data(), 2, 0.3, y2.data(), 1);
      same(y1, y2);
    }
    {
      auto A1 = A, A2 = A;
      gemma_shim_cblas_dger(o, M, N, 0.4, x.data(), 1, y.data(), 2, A1.data(), ld);
      cblas_dger(o, M, N, 0.4, x.data(), 1, y.data(), 2, A2.data(), ld);
      same(A1, A2);
    }
    for (auto u : uplos) {
      auto y1 = y, y2 = y;
      gemma_shim_cblas_dsymv(o, u, N, 0.5, S.data(), ld, x.data(), 1, 0.2, y1.data(), 1);
      cblas_dsymv(o, u, N, 0.5, S.data(), ld, x.data(), 1, 0.2, y2.data(), 1);
      same(y1, y2);
      auto S1 = S, S2 = S;
      gemma_shim_cblas_dsyr(o, u, N, 0.6, x.data(), 2, S1.data(), ld);
      cblas_dsyr(o, u, N, 0.6, x.data(), 2, S2.data(), ld);
      same(S1, S2);
      gemma_shim_cblas_dsyr2(o, u, N, 0.6, x.data(), 1, y.data(), 1, S1.data(), ld);
      cblas_dsyr2(o, u, N, 0.6, x.data(), 1, y.data(), 1, S2.data(), ld);
      same(S1, S2);
      for (auto t : transes)
        for (auto d : diags) {
          // well-conditioned triangle for the solve
          auto T = S;
          for (int i = 0; i < N; i++)
            T[i * ld + i] += 4.0;
          auto x1 = x, x2 = x;
          gemma_shim_cblas_dtrmv(o, u, t, d, N, T.data(), ld, x1.data(), 1);
          cblas_dtrmv(o, u, t, d, N, T.data(), ld, x2.data(), 1);
          same(x1, x2);
          gemma_shim_cblas_dtrsv(o, u, t, d, N, T.data(), ld, x1.data(), 2);
          cblas_dtrsv(o, u, t, d, N, T.data(), ld, x2.data(), 2);
          same(x1, x2);
        }
    }
  }
}

TEST_CASE("CBLAS shim level 3 equals library CBLAS", "[cblas]") {
  const int M = 6, N = 4, K = 5, ld = 8;
  auto A = rnd(ld * ld, 7), B = rnd(ld * ld, 8), C = rnd(ld * ld, 9);
  auto T = rnd(ld * ld, 10);
  for (int i = 0; i < ld; i++)
    T[i * ld + i] += 4.0;
  for (auto o : orders) {
    for (auto ta : transes)
      for (auto tb : transes) {
        auto C1 = C, C2 = C;
        gemma_shim_cblas_dgemm(o, ta, tb, M, N, K, 0.7, A.data(), ld, B.data(), ld, 0.4,
                               C1.data(), ld);
        cblas_dgemm(o, ta, tb, M, N, K, 0.7, A.data(), ld, B.data(), ld, 0.4, C2.data(), ld);
        same(C1, C2);
      }
    for (auto u : uplos) {
      for (auto t : transes) {
        auto C1 = C, C2 = C;
        gemma_shim_cblas_dsyrk(o, u, t, N, K, 0.7, A.data(), ld, 0.4, C1.data(), ld);
        cblas_dsyrk(o, u, t, N, K, 0.7, A.data(), ld, 0.4, C2.data(), ld);
        same(C1, C2);
        gemma_shim_cblas_dsyr2k(o, u, t, N, K, 0.7, A.data(), ld, B.data(), ld, 0.4,
                                C1.data(), ld);
        cblas_dsyr2k(o, u, t, N, K, 0.7, A.data(), ld, B.data(), ld, 0.4, C2.data(), ld);
        same(C1, C2);
      }
      for (auto s : sides) {
        auto C1 = C, C2 = C;
        gemma_shim_cblas_dsymm(o, s, u, M, N, 0.7, A.data(), ld, B.data(), ld, 0.4,
                               C1.data(), ld);
        cblas_dsymm(o, s, u, M, N, 0.7, A.data(), ld, B.data(), ld, 0.4, C2.data(), ld);
        same(C1, C2);
        for (auto t : transes)
          for (auto d : diags) {
            auto B1 = B, B2 = B;
            gemma_shim_cblas_dtrmm(o, s, u, t, d, M, N, 0.9, T.data(), ld, B1.data(), ld);
            cblas_dtrmm(o, s, u, t, d, M, N, 0.9, T.data(), ld, B2.data(), ld);
            same(B1, B2);
            gemma_shim_cblas_dtrsm(o, s, u, t, d, M, N, 0.9, T.data(), ld, B1.data(), ld);
            cblas_dtrsm(o, s, u, t, d, M, N, 0.9, T.data(), ld, B2.data(), ld);
            same(B1, B2);
          }
      }
    }
  }
}
