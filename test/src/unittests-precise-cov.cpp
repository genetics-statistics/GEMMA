// Unit tests of -precise-cov (v10b B5.2, src/precise_cov.cpp): centre y and the covariates
// when W has an intercept, replace W by Q of its QR, before the rotation by U. In exact
// arithmetic nothing changes (col(Q) = col(W); GEMMA's REML subtracts log|W'W|), so the
// tests compare with the untransformed computation on well-conditioned toy data, and show
// that a phenotype shifted by 1e6 gives the unshifted results with the transform.
#include <catch2/catch.hpp>

#include <cmath>

#include "gsl/gsl_blas.h"
#include "gsl/gsl_matrix.h"
#include "gsl/gsl_permutation.h"
#include "gsl/gsl_vector.h"

#include <vector>
using namespace std; // the GEMMA headers below use vector unqualified

#include "debug.h"
#include "lapack.h"
#include "lmm.h"
#include "mathfunc.h"
#include "precise_cov.h"

namespace {

const size_t N = 8, C = 3;
// K = A A' / 3 (A 8 x 3), centred as GEMMA does with -k
const double AK[N][3] = {{1.0, 0.2, -0.5}, {0.4, 1.1, 0.3}, {-0.7, 0.5, 0.9},
                         {0.1, -1.2, 0.6}, {0.8, 0.3, -0.2}, {-0.3, 0.6, 1.3},
                         {0.5, -0.4, -1.0}, {-0.9, 0.7, 0.2}};
// covariates: intercept, a covariate with mean ~5, a 0/1 covariate
const double COV1[N] = {4.2, 5.1, 6.3, 3.9, 5.5, 4.8, 6.0, 5.2};
const double COV2[N] = {0, 1, 1, 0, 1, 0, 0, 1};
const double Y0[N] = {0.31, -1.20, 0.75, 1.42, -0.18, 0.66, -0.94, 0.27};

gsl_matrix *cov_matrix(bool intercept) {
  gsl_matrix *W = gsl_matrix_alloc(N, intercept ? C : C - 1);
  for (size_t i = 0; i < N; i++) {
    size_t j = 0;
    if (intercept)
      gsl_matrix_set(W, i, j++, 1.0);
    gsl_matrix_set(W, i, j++, COV1[i]);
    gsl_matrix_set(W, i, j, COV2[i]);
  }
  return W;
}

gsl_matrix *pheno(double shift) {
  gsl_matrix *Y = gsl_matrix_alloc(N, 2);
  for (size_t i = 0; i < N; i++) {
    gsl_matrix_set(Y, i, 0, Y0[i] + shift);
    gsl_matrix_set(Y, i, 1, 2.0 * Y0[(i + 3) % N] - 0.5 * COV1[i]);
  }
  return Y;
}

// centred K, its eigendecomposition (zeroed as in GEMMA)
void eigen(gsl_matrix *U, gsl_vector *eval) {
  gsl_matrix *K = gsl_matrix_alloc(N, N);
  for (size_t i = 0; i < N; i++)
    for (size_t j = 0; j < N; j++) {
      double s = 0;
      for (size_t k = 0; k < 3; k++)
        s += AK[i][k] * AK[j][k];
      gsl_matrix_set(K, i, j, s / 3.0);
    }
  CenterMatrix(K);
  EigenDecomp_Zeroed(K, U, eval, 0);
  gsl_matrix_free(K);
}

// the null-model fit of phenotype column j as the main -lmm track computes it
struct Fit {
  double l_remle, logl_remle, l_mle, logl_mle, vg, ve;
  gsl_vector *beta, *se;
  Fit(size_t c) : beta(gsl_vector_alloc(c)), se(gsl_vector_alloc(c)) {}
  ~Fit() {
    gsl_vector_free(beta);
    gsl_vector_free(se);
  }
};

void fit(const gsl_matrix *U, const gsl_vector *eval, const gsl_matrix *W,
         const gsl_matrix *Y, size_t j, Fit &f, gsl_matrix *UtW, gsl_matrix *UtY) {
  CalcUtX(U, W, UtW);
  CalcUtX(U, Y, UtY);
  gsl_vector_view uty = gsl_matrix_column(UtY, j);
  CalcLambda('L', eval, UtW, &uty.vector, 1e-5, 1e5, 10, f.l_mle, f.logl_mle);
  CalcLambda('R', eval, UtW, &uty.vector, 1e-5, 1e5, 10, f.l_remle, f.logl_remle);
  CalcLmmVgVeBeta(eval, UtW, &uty.vector, f.l_remle, f.vg, f.ve, f.beta, f.se);
}

double max_offdiag_QtQ(const gsl_matrix *Q) {
  double m = 0.0;
  for (size_t a = 0; a < Q->size2; a++)
    for (size_t b = 0; b < Q->size2; b++) {
      double s = 0.0;
      for (size_t i = 0; i < Q->size1; i++)
        s += gsl_matrix_get(Q, i, a) * gsl_matrix_get(Q, i, b);
      m = std::max(m, std::fabs(s - (a == b ? 1.0 : 0.0)));
    }
  return m;
}

// largest residual of the columns of W after projecting on the orthonormal Q
double residual_outside(const gsl_matrix *W, const gsl_matrix *Q) {
  double m = 0.0;
  for (size_t c = 0; c < W->size2; c++) {
    gsl_vector *r = gsl_vector_alloc(W->size1);
    gsl_matrix_get_col(r, W, c);
    double nrm = gsl_blas_dnrm2(r);
    for (size_t a = 0; a < Q->size2; a++) {
      gsl_vector_const_view q = gsl_matrix_const_column(Q, a);
      double d;
      gsl_blas_ddot(&q.vector, r, &d);
      gsl_blas_daxpy(-d, &q.vector, r);
    }
    m = std::max(m, gsl_blas_dnrm2(r) / nrm);
    gsl_vector_free(r);
  }
  return m;
}

} // namespace

TEST_CASE("precise-cov: with an intercept, y and the covariates are centred and W -> Q",
          "[precise-cov]") {
  gsl_matrix *W = cov_matrix(true), *W0 = cov_matrix(true), *Y = pheno(1e6);
  PreciseCov m;
  precise_cov_transform(W, Y, m);
  REQUIRE(m.centred);
  REQUIRE(m.k == 0);
  REQUIRE(m.w0 == 1.0);
  REQUIRE(m.ybar.size() == 2);
  double s = 0;
  for (size_t i = 0; i < N; i++)
    s += Y0[i] + 1e6;
  REQUIRE(m.ybar[0] == Approx(s / N).epsilon(1e-15));
  for (size_t j = 0; j < 2; j++) {
    double mean = 0;
    for (size_t i = 0; i < N; i++)
      mean += gsl_matrix_get(Y, i, j) / N;
    REQUIRE(std::fabs(mean) < 1e-9);
  }
  REQUIRE(max_offdiag_QtQ(W) < 1e-14);        // orthonormal columns
  REQUIRE(residual_outside(W0, W) < 1e-14);   // same column space as the original W
  gsl_matrix_free(W);
  gsl_matrix_free(W0);
  gsl_matrix_free(Y);
}

TEST_CASE("precise-cov: without a constant column only W -> Q, y unchanged",
          "[precise-cov]") {
  gsl_matrix *W = cov_matrix(false), *W0 = cov_matrix(false), *Y = pheno(0.0),
             *Y0m = pheno(0.0);
  PreciseCov m;
  precise_cov_transform(W, Y, m);
  REQUIRE_FALSE(m.centred);
  for (size_t i = 0; i < N; i++)
    for (size_t j = 0; j < 2; j++)
      REQUIRE(gsl_matrix_get(Y, i, j) == gsl_matrix_get(Y0m, i, j));
  REQUIRE(max_offdiag_QtQ(W) < 1e-14);
  REQUIRE(residual_outside(W0, W) < 1e-14);
  gsl_matrix_free(W);
  gsl_matrix_free(W0);
  gsl_matrix_free(Y);
  gsl_matrix_free(Y0m);
}

TEST_CASE("precise-cov: lambda, log-likelihoods, ve and the covariate effects are unchanged",
          "[precise-cov]") {
  gsl_matrix *U = gsl_matrix_alloc(N, N);
  gsl_vector *eval = gsl_vector_alloc(N);
  eigen(U, eval);
  for (bool intercept : {true, false}) {
    for (size_t j = 0; j < 2; j++) {
      gsl_matrix *W = cov_matrix(intercept), *Y = pheno(0.0);
      const size_t c = W->size2;
      gsl_matrix *UtW = gsl_matrix_alloc(N, c), *UtY = gsl_matrix_alloc(N, 2);
      Fit ref(c), got(c);
      fit(U, eval, W, Y, j, ref, UtW, UtY);
      PreciseCov m;
      precise_cov_transform(W, Y, m);
      fit(U, eval, W, Y, j, got, UtW, UtY);
      INFO("intercept " << intercept << " phenotype " << j);
      REQUIRE(got.l_remle == Approx(ref.l_remle).epsilon(1e-6));
      REQUIRE(got.l_mle == Approx(ref.l_mle).epsilon(1e-6));
      REQUIRE(got.logl_remle == Approx(ref.logl_remle).epsilon(1e-10));
      REQUIRE(got.logl_mle == Approx(ref.logl_mle).epsilon(1e-10));
      // the same lambda for the effects, so they compare exactly
      double vg, ve;
      gsl_vector *gamma = gsl_vector_alloc(c), *se_g = gsl_vector_alloc(c);
      gsl_vector_view uty = gsl_matrix_column(UtY, j);
      CalcLmmVgVeBeta(eval, UtW, &uty.vector, ref.l_remle, vg, ve, gamma, se_g);
      REQUIRE(ve == Approx(ref.ve).epsilon(1e-10));
      gsl_vector *beta = gsl_vector_alloc(c), *se = gsl_vector_alloc(c);
      precise_cov_null_beta(m, j, eval, UtW, &uty.vector, ref.l_remle, ve, beta, se);
      for (size_t a = 0; a < c; a++) {
        INFO("covariate " << a);
        REQUIRE(gsl_vector_get(beta, a) ==
                Approx(gsl_vector_get(ref.beta, a)).epsilon(1e-9).margin(1e-12));
        REQUIRE(gsl_vector_get(se, a) == Approx(gsl_vector_get(ref.se, a)).epsilon(1e-9));
      }
      for (gsl_vector *v : {gamma, se_g, beta, se})
        gsl_vector_free(v);
      gsl_matrix_free(UtW);
      gsl_matrix_free(UtY);
      gsl_matrix_free(W);
      gsl_matrix_free(Y);
    }
  }
  gsl_matrix_free(U);
  gsl_vector_free(eval);
}

TEST_CASE("precise-cov: a phenotype shifted by 1e6 gives the unshifted fit",
          "[precise-cov]") {
  gsl_matrix *U = gsl_matrix_alloc(N, N);
  gsl_vector *eval = gsl_vector_alloc(N);
  eigen(U, eval);
  gsl_matrix *W = cov_matrix(true), *Y = pheno(0.0);
  gsl_matrix *UtW = gsl_matrix_alloc(N, C), *UtY = gsl_matrix_alloc(N, 2);
  Fit ref(C), got(C);
  fit(U, eval, W, Y, 0, ref, UtW, UtY);
  gsl_matrix *Ws = cov_matrix(true), *Ys = pheno(1e6);
  PreciseCov m;
  precise_cov_transform(Ws, Ys, m);
  fit(U, eval, Ws, Ys, 0, got, UtW, UtY);
  REQUIRE(got.l_remle == Approx(ref.l_remle).epsilon(1e-6));
  REQUIRE(got.logl_remle == Approx(ref.logl_remle).epsilon(1e-9));
  REQUIRE(got.ve == Approx(ref.ve).epsilon(1e-9));
  gsl_vector *beta = gsl_vector_alloc(C), *se = gsl_vector_alloc(C);
  gsl_vector_view uty = gsl_matrix_column(UtY, 0);
  precise_cov_null_beta(m, 0, eval, UtW, &uty.vector, got.l_remle, got.ve, beta, se);
  // the intercept carries the shift; the other effects are the unshifted ones
  REQUIRE(gsl_vector_get(beta, 0) == Approx(gsl_vector_get(ref.beta, 0) + 1e6).epsilon(1e-12));
  for (size_t a = 1; a < C; a++)
    REQUIRE(gsl_vector_get(beta, a) == Approx(gsl_vector_get(ref.beta, a)).epsilon(1e-7));
  for (size_t a = 0; a < C; a++)
    REQUIRE(gsl_vector_get(se, a) == Approx(gsl_vector_get(ref.se, a)).epsilon(1e-7));
  gsl_vector_free(beta);
  gsl_vector_free(se);
  for (gsl_matrix *x : {W, Y, Ws, Ys, UtW, UtY, U})
    gsl_matrix_free(x);
  gsl_vector_free(eval);
}
