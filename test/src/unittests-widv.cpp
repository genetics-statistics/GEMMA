// Unit tests of the residual weights (-widv, v10a A5, src/widv.cpp). Model:
//   Var(y) = tau^-1 (lambda K + D),  D = diag(w)  (a high weight = a high residual variance)
// GEMMA eigendecomposes K* = D^-1/2 K D^-1/2 = U E U' and rotates the data with
// (D^-1/2 U)'. Then the rotated covariance (D^-1/2 U)' (lambda K + D) (D^-1/2 U) must be
// diagonal and equal to lambda E + I, as without weights.
#include <catch2/catch.hpp>

#include <cmath>

#include "gsl/gsl_blas.h"
#include "gsl/gsl_eigen.h"
#include "gsl/gsl_matrix.h"
#include "gsl/gsl_vector.h"

#include "widv.h"

namespace {

const size_t N = 6;
// a fixed positive semi-definite K (A A' / 3 with A 6 x 3) and weights in [0.5, 3]
const double A[N][3] = {{1.0, 0.2, -0.5}, {0.4, 1.1, 0.3}, {-0.7, 0.5, 0.9},
                        {0.1, -1.2, 0.6}, {0.8, 0.3, -0.2}, {-0.3, 0.6, 1.3}};
const double W[N] = {0.5, 1.0, 3.0, 2.2, 0.8, 1.6};

gsl_matrix *kinship() {
  gsl_matrix *K = gsl_matrix_alloc(N, N);
  for (size_t i = 0; i < N; i++)
    for (size_t j = 0; j < N; j++) {
      double s = 0;
      for (size_t k = 0; k < 3; k++)
        s += A[i][k] * A[j][k];
      gsl_matrix_set(K, i, j, s / 3.0);
    }
  return K;
}

gsl_vector *weights() {
  gsl_vector *w = gsl_vector_alloc(N);
  for (size_t i = 0; i < N; i++)
    gsl_vector_set(w, i, W[i]);
  return w;
}

} // namespace

TEST_CASE("widv: the kinship matrix is whitened, K*_ij = K_ij / sqrt(w_i w_j)", "[widv]") {
  gsl_matrix *K = kinship(), *Ks = kinship();
  gsl_vector *w = weights();
  widv_whiten_kinship(Ks, w);
  for (size_t i = 0; i < N; i++)
    for (size_t j = 0; j < N; j++)
      REQUIRE(gsl_matrix_get(Ks, i, j) ==
              Approx(gsl_matrix_get(K, i, j) / std::sqrt(W[i] * W[j])).margin(1e-15));
  gsl_matrix_free(K);
  gsl_matrix_free(Ks);
  gsl_vector_free(w);
}

TEST_CASE("widv: the rotated covariance is diagonal, lambda E + I", "[widv]") {
  gsl_matrix *K = kinship(), *Ks = kinship();
  gsl_vector *w = weights();
  widv_whiten_kinship(Ks, w);
  gsl_matrix *U = gsl_matrix_alloc(N, N);
  gsl_vector *e = gsl_vector_alloc(N);
  gsl_eigen_symmv_workspace *ws = gsl_eigen_symmv_alloc(N);
  gsl_matrix *tmp = gsl_matrix_alloc(N, N);
  gsl_matrix_memcpy(tmp, Ks);
  gsl_eigen_symmv(tmp, e, U, ws);
  widv_scale_eigenvectors(U, w);
  for (double lambda : {0.01, 0.5, 2.0, 50.0}) {
    // V = lambda K + D; C = U' V U
    gsl_matrix *V = gsl_matrix_alloc(N, N), *VU = gsl_matrix_alloc(N, N),
               *C = gsl_matrix_alloc(N, N);
    gsl_matrix_memcpy(V, K);
    gsl_matrix_scale(V, lambda);
    for (size_t i = 0; i < N; i++)
      gsl_matrix_set(V, i, i, gsl_matrix_get(V, i, i) + W[i]);
    gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, V, U, 0.0, VU);
    gsl_blas_dgemm(CblasTrans, CblasNoTrans, 1.0, U, VU, 0.0, C);
    for (size_t i = 0; i < N; i++)
      for (size_t j = 0; j < N; j++) {
        const double expect = i == j ? lambda * gsl_vector_get(e, i) + 1.0 : 0.0;
        INFO("lambda " << lambda << " entry " << i << "," << j);
        REQUIRE(gsl_matrix_get(C, i, j) == Approx(expect).margin(1e-10));
      }
    gsl_matrix_free(V);
    gsl_matrix_free(VU);
    gsl_matrix_free(C);
  }
  gsl_eigen_symmv_free(ws);
  gsl_matrix_free(tmp);
  gsl_matrix_free(U);
  gsl_vector_free(e);
  gsl_matrix_free(K);
  gsl_matrix_free(Ks);
  gsl_vector_free(w);
}
