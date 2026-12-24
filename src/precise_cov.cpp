/*
    Genome-wide Efficient Mixed Model Association (GEMMA)
    Copyright (C) 2011-2026, Xiang Zhou

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program. If not, see <http://www.gnu.org/licenses/>.
*/

// -precise-cov (v10b B5.2): see precise_cov.h for the transform and why it is exact.
#include <cmath>
#include <vector>

#include "gsl/gsl_linalg.h"
#include "gsl/gsl_permutation.h"

#include "precise_cov.h"

using namespace std; // GEMMA headers use vector unqualified

#include "debug.h"
#include "mathfunc.h"

PreciseCov::~PreciseCov() {
  if (A)
    gsl_matrix_free(A);
}

// The first column of W whose entries are all equal and non-zero (the intercept), or -1.
static long constant_column(const gsl_matrix *W) {
  for (size_t k = 0; k < W->size2; k++) {
    const double v = gsl_matrix_get(W, 0, k);
    if (v == 0.0)
      continue;
    bool same = true;
    for (size_t i = 1; i < W->size1 && same; i++)
      same = gsl_matrix_get(W, i, k) == v;
    if (same)
      return (long)k;
  }
  return -1;
}

static double column_mean(const gsl_matrix *X, size_t j) {
  double s = 0.0;
  for (size_t i = 0; i < X->size1; i++)
    s += gsl_matrix_get(X, i, j);
  return s / (double)X->size1;
}

void precise_cov_transform(gsl_matrix *W, gsl_matrix *Y, PreciseCov &m) {
  const size_t n = W->size1, c = W->size2;
  enforce_msg(c >= 1 && n > c, "-precise-cov: needs at least one covariate and n > c");
  if (m.A)
    gsl_matrix_free(m.A);
  m.A = gsl_matrix_alloc(c, c);
  gsl_matrix *T = gsl_matrix_alloc(c, c); // W_c = W T
  gsl_matrix_set_identity(T);
  m.ybar.assign(Y->size2, 0.0);

  // 1. centring when W has an intercept: col_j -= mean_j = (mean_j / w0) col_k
  const long kc = constant_column(W);
  m.centred = kc >= 0;
  if (m.centred) {
    m.k = (size_t)kc;
    m.w0 = gsl_matrix_get(W, 0, m.k);
    for (size_t j = 0; j < c; j++) {
      if (j == m.k)
        continue;
      const double mj = column_mean(W, j);
      for (size_t i = 0; i < n; i++)
        gsl_matrix_set(W, i, j, gsl_matrix_get(W, i, j) - mj);
      gsl_matrix_set(T, m.k, j, -mj / m.w0);
    }
    for (size_t j = 0; j < Y->size2; j++) {
      const double yj = column_mean(Y, j);
      m.ybar[j] = yj;
      for (size_t i = 0; i < n; i++)
        gsl_matrix_set(Y, i, j, gsl_matrix_get(Y, i, j) - yj);
    }
  }

  // 2. Householder QR of W_c; W <- Q (thin: Q applied to the first c unit vectors)
  gsl_matrix *QR = gsl_matrix_alloc(n, c);
  gsl_vector *tau = gsl_vector_alloc(c);
  gsl_matrix_memcpy(QR, W);
  gsl_linalg_QR_decomp(QR, tau);
  gsl_vector *e = gsl_vector_alloc(n);
  for (size_t j = 0; j < c; j++) {
    gsl_vector_set_basis(e, j);
    gsl_linalg_QR_Qvec(QR, tau, e);
    gsl_matrix_set_col(W, j, e);
  }

  // 3. A = T R^-1 (R upper triangular c x c): solve A R = T column by column
  for (size_t j = 0; j < c; j++) {
    const double rjj = gsl_matrix_get(QR, j, j);
    enforce_msg(rjj != 0.0, "-precise-cov: the covariates are collinear");
    for (size_t a = 0; a < c; a++) {
      double s = gsl_matrix_get(T, a, j);
      for (size_t l = 0; l < j; l++)
        s -= gsl_matrix_get(m.A, a, l) * gsl_matrix_get(QR, l, j);
      gsl_matrix_set(m.A, a, j, s / rjj);
    }
  }
  gsl_vector_free(e);
  gsl_vector_free(tau);
  gsl_matrix_free(QR);
  gsl_matrix_free(T);
}

void precise_cov_null_beta(const PreciseCov &m, size_t j, const gsl_vector *eval,
                           const gsl_matrix *UtQ, const gsl_vector *Uty, double lambda,
                           double ve, gsl_vector *beta, gsl_vector *se_beta) {
  const size_t n = UtQ->size1, c = UtQ->size2;
  // gamma = (Q'H^-1 Q)^-1 Q'H^-1 y, Var(gamma) = ve (Q'H^-1 Q)^-1, H = lambda D + I
  gsl_matrix *M = gsl_matrix_calloc(c, c), *Vg = gsl_matrix_alloc(c, c);
  gsl_vector *b = gsl_vector_calloc(c), *gamma = gsl_vector_alloc(c);
  for (size_t i = 0; i < n; i++) {
    const double hi = 1.0 / (lambda * gsl_vector_get(eval, i) + 1.0);
    for (size_t a = 0; a < c; a++) {
      const double qa = gsl_matrix_get(UtQ, i, a) * hi;
      gsl_vector_set(b, a, gsl_vector_get(b, a) + qa * gsl_vector_get(Uty, i));
      for (size_t l = 0; l < c; l++)
        gsl_matrix_set(M, a, l, gsl_matrix_get(M, a, l) + qa * gsl_matrix_get(UtQ, i, l));
    }
  }
  gsl_permutation *p = gsl_permutation_alloc(c);
  int sig;
  gsl_linalg_LU_decomp(M, p, &sig);
  gsl_linalg_LU_solve(M, p, b, gamma);
  gsl_linalg_LU_invert(M, p, Vg);
  gsl_matrix_scale(Vg, ve);
  // beta = A gamma + shift e_k; Var(beta) = A Vg A'
  gsl_matrix *AV = gsl_matrix_alloc(c, c);
  for (size_t a = 0; a < c; a++) {
    double s = 0.0;
    for (size_t l = 0; l < c; l++)
      s += gsl_matrix_get(m.A, a, l) * gsl_vector_get(gamma, l);
    if (m.centred && a == m.k)
      s += m.ybar[j] / m.w0;
    gsl_vector_set(beta, a, s);
    for (size_t l = 0; l < c; l++) {
      double t = 0.0;
      for (size_t r = 0; r < c; r++)
        t += gsl_matrix_get(m.A, a, r) * gsl_matrix_get(Vg, r, l);
      gsl_matrix_set(AV, a, l, t);
    }
  }
  for (size_t a = 0; a < c; a++) {
    double v = 0.0;
    for (size_t l = 0; l < c; l++)
      v += gsl_matrix_get(AV, a, l) * gsl_matrix_get(m.A, a, l);
    gsl_vector_set(se_beta, a, safe_sqrt(v)); // as CalcLmmVgVeBeta (#309)
  }
  gsl_matrix_free(AV);
  gsl_permutation_free(p);
  gsl_vector_free(gamma);
  gsl_vector_free(b);
  gsl_matrix_free(Vg);
  gsl_matrix_free(M);
}
