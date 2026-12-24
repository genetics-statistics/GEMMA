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

// -precise-cov (v10b B5.2, opt-in): better-conditioned covariates for the univariate LMM.
//
// Before the rotation by the eigenvectors of K:
//   1. if W has a constant column (the intercept, value w0 at column k), every phenotype
//      column of Y and every other column of W is centred (its mean subtracted);
//   2. W is replaced by Q of its Householder QR, W_c = Q R (n x c, orthonormal columns).
// col(Q) = col(W) and y - ybar 1 = y - (ybar / w0) W e_k, so the projection P of the LMM,
// every likelihood (GEMMA's REML subtracts log|W'W|), lambda and every per-SNP statistic
// are unchanged in exact arithmetic; only rounding differs (y'Py and x'Py no longer come
// from differences of large numbers). The null-model covariate effects are mapped back:
//   beta = A gamma + (ybar / w0) e_k,  Var(beta) = A Var(gamma) A',  A = T R^-1,
// where W_c = W T (T: the centring, unit diagonal) and gamma are the effects of Q.
#ifndef __PRECISE_COV_H__
#define __PRECISE_COV_H__

#include <vector>

#include "gsl/gsl_matrix.h"
#include "gsl/gsl_vector.h"

struct PreciseCov {
  bool centred = false;      // W had a constant column; Y and the other columns centred
  size_t k = 0;              // the constant column
  double w0 = 1.0;           // its value
  std::vector<double> ybar;  // the means subtracted from the phenotype columns
  gsl_matrix *A = nullptr;   // c x c, beta = A gamma + shift
  ~PreciseCov();
};

// In place: centres Y (and W's non-constant columns) when W has a constant column, then
// replaces W by Q of its QR. Fills m. W must have full column rank (GEMMA stops earlier
// on collinear covariates).
void precise_cov_transform(gsl_matrix *W, gsl_matrix *Y, PreciseCov &m);

// The covariate effects of the original W and their standard errors for phenotype column
// j, from the null-model fit on Q (UtQ = U'Q, Uty = U'(y - ybar)) at lambda with residual
// variance ve (as CalcLmmVgVeBeta returns them for Q).
void precise_cov_null_beta(const PreciseCov &m, size_t j, const gsl_vector *eval,
                           const gsl_matrix *UtQ, const gsl_vector *Uty, double lambda,
                           double ve, gsl_vector *beta, gsl_vector *se_beta);

#endif
