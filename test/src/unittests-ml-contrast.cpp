// Unit tests of -ml-contrast (v10b B5.1, src/lmm.cpp): ML on contrasts. The r directions
// of null(K) that col(W) spans (r = cols(W) - rank of the rotated W on the coordinates
// with eigenvalue != 0) are removed before the ML fits. The tests build the reduced data
// explicitly (the coordinates with eigenvalue 0 replaced by the |N| - r contrasts
// orthogonal to W~_N A, the covariates by W~ B) and check that the ML fit of the full data
// with the option equals the ML fit of the reduced data without it; that REML is
// unchanged; and that the option changes nothing when r = 0.
#include <catch2/catch.hpp>

#include <cmath>

#include "gsl/gsl_blas.h"
#include "gsl/gsl_linalg.h"
#include "gsl/gsl_matrix.h"
#include "gsl/gsl_permutation.h"
#include "gsl/gsl_vector.h"

#include <vector>
using namespace std; // the GEMMA headers below use vector unqualified

#include "debug.h"
#include "lapack.h"
#include "lmm.h"
#include "mathfunc.h"

namespace {

const size_t N = 8;
// K = A A' / 3 (A 8 x 3), centred: rank 2 or 3, so 5 or 6 eigenvalues are 0
const double AK[N][3] = {{1.0, 0.2, -0.5}, {0.4, 1.1, 0.3}, {-0.7, 0.5, 0.9},
                         {0.1, -1.2, 0.6}, {0.8, 0.3, -0.2}, {-0.3, 0.6, 1.3},
                         {0.5, -0.4, -1.0}, {-0.9, 0.7, 0.2}};
const double COV1[N] = {4.2, 5.1, 6.3, 3.9, 5.5, 4.8, 6.0, 5.2};
const double COV2[N] = {0, 1, 1, 0, 1, 0, 0, 1};
const double Y0[N] = {0.31, -1.20, 0.75, 1.42, -0.18, 0.66, -0.94, 0.27};

// eigendecomposition of the centred K (+ ridge * I), zeroed as in GEMMA
void eigen(double ridge, gsl_matrix *U, gsl_vector *eval) {
  gsl_matrix *K = gsl_matrix_alloc(N, N);
  for (size_t i = 0; i < N; i++)
    for (size_t j = 0; j < N; j++) {
      double s = 0;
      for (size_t k = 0; k < 3; k++)
        s += AK[i][k] * AK[j][k];
      gsl_matrix_set(K, i, j, s / 3.0);
    }
  CenterMatrix(K);
  for (size_t i = 0; i < N; i++)
    gsl_matrix_set(K, i, i, gsl_matrix_get(K, i, i) + ridge);
  EigenDecomp_Zeroed(K, U, eval, 0);
  gsl_matrix_free(K);
}

gsl_matrix *covariates(bool intercept) {
  gsl_matrix *W = gsl_matrix_alloc(N, intercept ? 3 : 2);
  for (size_t i = 0; i < N; i++) {
    size_t j = 0;
    if (intercept)
      gsl_matrix_set(W, i, j++, 1.0);
    gsl_matrix_set(W, i, j++, COV1[i]);
    gsl_matrix_set(W, i, j, COV2[i]);
  }
  return W;
}

struct Rotated {
  gsl_matrix *UtW;
  gsl_vector *Uty;
  gsl_vector *eval;
  Rotated(const gsl_matrix *U, const gsl_vector *ev, const gsl_matrix *W)
      : UtW(gsl_matrix_alloc(N, W->size2)), Uty(gsl_vector_alloc(N)),
        eval(gsl_vector_alloc(N)) {
    gsl_vector_memcpy(eval, ev);
    gsl_blas_dgemm(CblasTrans, CblasNoTrans, 1.0, U, W, 0.0, UtW);
    gsl_vector *y = gsl_vector_alloc(N);
    for (size_t i = 0; i < N; i++)
      gsl_vector_set(y, i, Y0[i]);
    gsl_blas_dgemv(CblasTrans, 1.0, U, y, 0.0, Uty);
    gsl_vector_free(y);
  }
  ~Rotated() {
    gsl_matrix_free(UtW);
    gsl_vector_free(Uty);
    gsl_vector_free(eval);
  }
};

// Uab of (W~, y~) as the null-model fits build it
gsl_matrix *uab(const Rotated &r) {
  const size_t c = r.UtW->size2;
  gsl_matrix *Uab = gsl_matrix_calloc(N, (c + 3) * (c + 2) / 2);
  CalcUab(r.UtW, r.Uty, Uab);
  return Uab;
}

// the reduced data of the contrasts (explicit, as in the B5 design and the A1 study)
struct Reduced {
  gsl_matrix *W;
  gsl_vector *y, *eval;
  size_t r;
  explicit Reduced(const Rotated &rot) : W(nullptr), y(nullptr), eval(nullptr), r(0) {
    const size_t c = rot.UtW->size2;
    vector<size_t> plus, zero;
    for (size_t i = 0; i < N; i++)
      (gsl_vector_get(rot.eval, i) == 0.0 ? zero : plus).push_back(i);
    // SVD of W~_+ (|plus| x c, |plus| >= c here): right singular vectors
    gsl_matrix *A = gsl_matrix_alloc(plus.size(), c), *V = gsl_matrix_alloc(c, c);
    gsl_vector *S = gsl_vector_alloc(c), *work = gsl_vector_alloc(c);
    for (size_t i = 0; i < plus.size(); i++)
      for (size_t j = 0; j < c; j++)
        gsl_matrix_set(A, i, j, gsl_matrix_get(rot.UtW, plus[i], j));
    gsl_linalg_SV_decomp(A, V, S, work);
    const double smax = gsl_vector_get(S, 0);
    size_t rank = 0;
    for (size_t j = 0; j < c; j++)
      if (gsl_vector_get(S, j) > 1e-8 * smax)
        rank++;
    r = c - rank;
    // V(:, rank..) = A (null directions), V(:, 0..rank) = B
    const size_t nz = zero.size();
    gsl_matrix *Vn = gsl_matrix_alloc(nz, r); // W~_N A
    for (size_t i = 0; i < nz; i++)
      for (size_t k = 0; k < r; k++) {
        double s = 0;
        for (size_t j = 0; j < c; j++)
          s += gsl_matrix_get(rot.UtW, zero[i], j) * gsl_matrix_get(V, j, rank + k);
        gsl_matrix_set(Vn, i, k, s);
      }
    gsl_matrix *Q = gsl_matrix_alloc(nz, nz), *R = gsl_matrix_alloc(nz, r);
    gsl_vector *tau = gsl_vector_alloc(r);
    gsl_linalg_QR_decomp(Vn, tau);
    gsl_linalg_QR_unpack(Vn, tau, Q, R);
    const size_t m = N - r;
    W = gsl_matrix_alloc(m, rank);
    y = gsl_vector_alloc(m);
    eval = gsl_vector_calloc(m);
    auto wb = [&](size_t i, size_t k) { // (W~ B)(i, k)
      double s = 0;
      for (size_t j = 0; j < c; j++)
        s += gsl_matrix_get(rot.UtW, i, j) * gsl_matrix_get(V, j, k);
      return s;
    };
    size_t row = 0;
    for (size_t i : plus) {
      for (size_t k = 0; k < rank; k++)
        gsl_matrix_set(W, row, k, wb(i, k));
      gsl_vector_set(y, row, gsl_vector_get(rot.Uty, i));
      gsl_vector_set(eval, row, gsl_vector_get(rot.eval, i));
      row++;
    }
    for (size_t q = r; q < nz; q++) { // Q_c' times the zero-eigenvalue coordinates
      for (size_t k = 0; k < rank; k++) {
        double s = 0;
        for (size_t i = 0; i < nz; i++)
          s += gsl_matrix_get(Q, i, q) * wb(zero[i], k);
        gsl_matrix_set(W, row, k, s);
      }
      double s = 0;
      for (size_t i = 0; i < nz; i++)
        s += gsl_matrix_get(Q, i, q) * gsl_vector_get(rot.Uty, zero[i]);
      gsl_vector_set(y, row, s);
      row++;
    }
    gsl_matrix_free(A);
    gsl_matrix_free(V);
    gsl_vector_free(S);
    gsl_vector_free(work);
    gsl_matrix_free(Vn);
    gsl_matrix_free(Q);
    gsl_matrix_free(R);
    gsl_vector_free(tau);
  }
  ~Reduced() {
    gsl_matrix_free(W);
    gsl_vector_free(y);
    gsl_vector_free(eval);
  }
};

struct MlContrastOff { // restore the default after each test
  ~MlContrastOff() { set_ml_contrast(false); }
};

} // namespace

TEST_CASE("ml-contrast: r = directions of null(K) spanned by the covariates",
          "[ml-contrast]") {
  gsl_matrix *U = gsl_matrix_alloc(N, N);
  gsl_vector *ev = gsl_vector_alloc(N);
  eigen(0.0, U, ev);
  for (bool icept : {true, false}) {
    gsl_matrix *W = covariates(icept);
    Rotated rot(U, ev, W);
    gsl_matrix *Uab = uab(rot);
    // the intercept lies in null(K) of the centred K; the other covariates do not
    REQUIRE(ml_contrast_drop(rot.eval, Uab, W->size2) == (icept ? 1u : 0u));
    gsl_matrix_free(Uab);
    gsl_matrix_free(W);
  }
  eigen(0.5, U, ev); // K + 0.5 I: no zero eigenvalue
  gsl_matrix *W = covariates(true);
  Rotated rot(U, ev, W);
  gsl_matrix *Uab = uab(rot);
  REQUIRE(ml_contrast_drop(rot.eval, Uab, W->size2) == 0u);
  gsl_matrix_free(Uab);
  gsl_matrix_free(W);
  gsl_matrix_free(U);
  gsl_vector_free(ev);
}

TEST_CASE("ml-contrast: r with rounding noise in the zero eigenvalues of K",
          "[ml-contrast]") {
  // A K read back from a text file (-gk, then -k) is centred only to its printed digits:
  // the eigenvalues of null(K) come out as noise of order 1e-10, some above GEMMA's
  // zeroing cut (1e-10), and the intercept spreads over those coordinates. Its direction is
  // still null for the ML fit (lambda d <= 1e5 x 1e-9), so r must stay 1; the covariates
  // with weight in range(K) must not be counted.
  gsl_matrix *U = gsl_matrix_alloc(N, N);
  gsl_vector *ev = gsl_vector_alloc(N);
  eigen(0.0, U, ev);
  size_t zeros = 0;
  for (size_t i = 0; i < N; i++)
    if (gsl_vector_get(ev, i) == 0.0)
      gsl_vector_set(ev, i, 2e-10 * (1.0 + (double)zeros++));
  REQUIRE(zeros >= 2);
  for (bool icept : {true, false}) {
    gsl_matrix *W = covariates(icept);
    Rotated rot(U, ev, W);
    gsl_matrix *Uab = uab(rot);
    REQUIRE(ml_contrast_drop(rot.eval, Uab, W->size2) == (icept ? 1u : 0u));
    gsl_matrix_free(Uab);
    gsl_matrix_free(W);
  }
  gsl_matrix_free(U);
  gsl_vector_free(ev);
}

TEST_CASE("ml-contrast: ML of the full data = ML of the explicit contrasts",
          "[ml-contrast]") {
  MlContrastOff restore;
  gsl_matrix *U = gsl_matrix_alloc(N, N);
  gsl_vector *ev = gsl_vector_alloc(N);
  eigen(0.0, U, ev);
  gsl_matrix *W = covariates(true);
  Rotated rot(U, ev, W);
  Reduced red(rot);
  REQUIRE(red.r == 1);
  double l_red, logl_red, l_full, logl_full, l_def, logl_def;
  set_ml_contrast(false);
  CalcLambda('L', red.eval, red.W, red.y, 1e-5, 1e5, 10, l_red, logl_red);
  CalcLambda('L', rot.eval, rot.UtW, rot.Uty, 1e-5, 1e5, 10, l_def, logl_def);
  set_ml_contrast(true);
  CalcLambda('L', rot.eval, rot.UtW, rot.Uty, 1e-5, 1e5, 10, l_full, logl_full);
  // the option changes the ML fit (n - r instead of n) ...
  REQUIRE(logl_full != logl_def);
  // ... to the ML fit of the contrasts
  REQUIRE(l_full == Approx(l_red).epsilon(1e-6));
  REQUIRE(logl_full == Approx(logl_red).epsilon(1e-10));
  gsl_matrix_free(W);
  gsl_matrix_free(U);
  gsl_vector_free(ev);
}

TEST_CASE("ml-contrast: REML unchanged; nothing changes when r = 0", "[ml-contrast]") {
  MlContrastOff restore;
  gsl_matrix *U = gsl_matrix_alloc(N, N);
  gsl_vector *ev = gsl_vector_alloc(N);
  for (double ridge : {0.0, 0.5}) {
    eigen(ridge, U, ev);
    for (bool icept : {true, false}) {
      gsl_matrix *W = covariates(icept);
      Rotated rot(U, ev, W);
      double l0, f0, l1, f1;
      set_ml_contrast(false);
      CalcLambda('R', rot.eval, rot.UtW, rot.Uty, 1e-5, 1e5, 10, l0, f0);
      set_ml_contrast(true);
      CalcLambda('R', rot.eval, rot.UtW, rot.Uty, 1e-5, 1e5, 10, l1, f1);
      REQUIRE(l1 == l0); // bit for bit
      REQUIRE(f1 == f0);
      const bool r0 = ridge > 0 || !icept;
      if (r0) { // r = 0: the ML fit is the same bit for bit
        set_ml_contrast(false);
        CalcLambda('L', rot.eval, rot.UtW, rot.Uty, 1e-5, 1e5, 10, l0, f0);
        set_ml_contrast(true);
        CalcLambda('L', rot.eval, rot.UtW, rot.Uty, 1e-5, 1e5, 10, l1, f1);
        REQUIRE(l1 == l0);
        REQUIRE(f1 == f0);
      }
      gsl_matrix_free(W);
    }
  }
  gsl_matrix_free(U);
  gsl_vector_free(ev);
}
